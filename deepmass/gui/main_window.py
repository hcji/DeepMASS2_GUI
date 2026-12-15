# -*- coding: utf-8 -*-
"""DeepMASS v2.1 desktop GUI (PyQt5).

The window is a redesigned version of the original deepmass GUI: the same
identification / matching / table / plot / save workflow, plus the v3 mechanism
terms and the local explanation agent.
"""
from __future__ import annotations

import html
import os
import re
import sys
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtCore import Qt, QThread, pyqtSignal

from deepmass import __version__
from deepmass.explain.agent import MechanismAgent
from deepmass.explain.llm import get_llm
from deepmass.gui import i18n, theme
from deepmass.gui.widgets import (Card, MoleculeView, PlotCanvas, ScoreCard,
                                    brand_pixmap)
from deepmass.identification.engine import (
    load_resources,
    identify_spectrum,
    match_spectrum_with_resources,
)
from deepmass.io.loaders import load_from_files
from deepmass.paths import examples_dir

def _icon_dir() -> Path:
    candidates = []
    if getattr(sys, "_MEIPASS", None):
        base = Path(sys._MEIPASS)
        candidates.extend([base / "deepmass" / "gui" / "resources",
                           base / "resources"])
    candidates.append(Path(__file__).resolve().parent / "resources")
    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    return candidates[0]


ICON_DIR = _icon_dir()
APP_TITLE = f"DeepMASS v2.1 · MS/MS Annotation Studio"
EMPTY_ANNOTATION = ["Title", "MolecularFormula", "CanonicalSMILES", "InChIKey"]


def _icon(name: str) -> QtGui.QIcon:
    path = ICON_DIR / name
    return QtGui.QIcon(str(path)) if path.exists() else QtGui.QIcon()


def _sanitize_name(name: str) -> str:
    return re.sub(r"[^ \w+]", "", str(name))


def _fmt(value, digits: int = 3) -> str:
    try:
        number = float(value)
    except Exception:
        return "—"
    return f"{number:.{digits}f}" if np.isfinite(number) else "—"


def _text(value) -> str:
    if value is None:
        return ""
    try:
        if isinstance(value, float) and np.isnan(value):
            return ""
    except Exception:
        pass
    text = str(value).strip()
    return "" if text in ("nan", "<NA>", "None") else text


class ResourceThread(QThread):
    ready = pyqtSignal(object)
    failed = pyqtSignal(str)

    def __init__(self, data_dir=None):
        super().__init__()
        self.data_dir = data_dir

    def run(self):
        try:
            resources = load_resources(verbose=False, data_dir=self.data_dir)
            self.ready.emit(resources)
        except Exception as exc:
            self.failed.emit(str(exc))


class IdentifyThread(QThread):
    progress = pyqtSignal(int, str)
    done = pyqtSignal(object)
    failed = pyqtSignal(str)

    def __init__(self, spectra, resources, mechanism: bool):
        super().__init__()
        self.spectra = list(spectra)
        self.resources = resources
        self.mechanism = mechanism
        self.errors: list[str] = []

    def run(self):
        results = []
        total = max(1, len(self.spectra))
        for i, spectrum in enumerate(self.spectra):
            name = (spectrum.metadata or {}).get("compound_name", f"spectrum_{i+1}")
            self.progress.emit(int(100 * i / total), i18n.tr("identifying", name=name))
            try:
                results.append(identify_spectrum(
                    spectrum, self.resources, mechanism=self.mechanism,
                    allow_pubchem=False))
            except Exception as exc:
                self.errors.append(f"{name}: {exc}")
                results.append(spectrum)
        self.progress.emit(100, i18n.tr("done_spectra", n=len(results)))
        self.done.emit(results)


class SpecMatchingThread(QThread):
    progress = pyqtSignal(int, str)
    done = pyqtSignal(object)
    failed = pyqtSignal(str)

    def __init__(self, spectra, resources):
        super().__init__()
        self.spectra = list(spectra)
        self.resources = resources
        self.errors: list[str] = []

    def run(self):
        results = []
        total = max(1, len(self.spectra))
        for i, spectrum in enumerate(self.spectra):
            name = (spectrum.metadata or {}).get("compound_name", f"spectrum_{i+1}")
            self.progress.emit(int(100 * i / total), i18n.tr("matching", name=name))
            try:
                results.append(match_spectrum_with_resources(
                    spectrum, self.resources, allow_pubchem=False))
            except Exception as exc:
                self.errors.append(f"{name}: {exc}")
                results.append(spectrum)
        self.progress.emit(100, i18n.tr("done_spectra", n=len(results)))
        self.done.emit(results)


class AgentThread(QThread):
    result = pyqtSignal(object)
    failed = pyqtSignal(str)

    def __init__(self, spectrum, candidate_index: int, language: str, regenerate: bool):
        super().__init__()
        self.spectrum = spectrum
        self.candidate_index = candidate_index
        self.language = language
        self.regenerate = regenerate

    def run(self):
        try:
            payload = MechanismAgent().explain(
                self.spectrum, self.candidate_index, self.language,
                regenerate=self.regenerate).as_dict()
            self.result.emit(payload)
        except Exception as exc:
            self.failed.emit(str(exc))


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, load_assets: bool = True, theme_name: str = "light",
                 language: str | None = "en", data_dir=None, parent=None):
        super().__init__(parent)
        self.data_dir = data_dir
        self.gui_language = i18n.set_language(language or i18n.system_language())
        # The explanation agent follows the interface language, so switching
        # the GUI also switches the language of the agent output.
        self.agent_language = self.gui_language
        self._agent_pending_language = False
        self.db_pill_key = "database_loading"
        self.db_pill_style = "PillWarn"
        self.setWindowTitle(i18n.tr("app_title"))
        self.setWindowIcon(_icon("favicon.ico"))
        self.resize(1520, 940)
        self.setMinimumSize(1220, 760)
        self._center_on_screen()

        self.theme_name = theme_name
        self.load_assets = load_assets
        self.resources = None
        self.resource_thread = None
        self.work_thread = None
        self.agent_thread = None
        self.agent_result = None
        self.spectrums = []
        self.identified = []
        self.current_index = -1
        self.current_spectrum = None
        self.current_annotation = None
        self.display_df = pd.DataFrame()
        self.references = []
        self.selected_candidate = None
        self.selected_reference = None
        self.selected_formula = None
        self.mode = "mechanism"

        self._build_ui()
        self._clear_detail()
        self._apply_theme()
        self._update_status_pills()
        if self.load_assets:
            QtCore.QTimer.singleShot(120, self._start_resources)
        else:
            self.db_pill_key, self.db_pill_style = "preview_mode", "Pill"
            self.db_pill.setText(i18n.tr(self.db_pill_key))
            self.db_pill.setObjectName(self.db_pill_style)
            self._refresh_widget_style(self.db_pill)
            self.status_label.setText(i18n.tr("preview_hint"))

    # ------------------------------------------------------------------ UI
    def _build_ui(self):
        root = QtWidgets.QWidget()
        root.setObjectName("Root")
        self.setCentralWidget(root)
        outer = QtWidgets.QVBoxLayout(root)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        outer.addWidget(self._build_header())

        body = QtWidgets.QSplitter(Qt.Horizontal)
        body.setChildrenCollapsible(False)
        body.addWidget(self._build_sidebar())
        body.addWidget(self._build_center())
        body.addWidget(self._build_detail())
        body.setStretchFactor(0, 0)
        body.setStretchFactor(1, 5)
        body.setStretchFactor(2, 4)
        body.setSizes([330, 690, 480])
        outer.addWidget(body, 1)

        status = self.statusBar()
        status.showMessage(i18n.tr("ready"))

    def _build_header(self):
        header = QtWidgets.QFrame()
        header.setObjectName("Header")
        header.setFixedHeight(72)
        row = QtWidgets.QHBoxLayout(header)
        row.setContentsMargins(18, 10, 18, 10)
        row.setSpacing(12)

        logo = QtWidgets.QLabel()
        logo.setFixedSize(42, 42)
        logo.setPixmap(brand_pixmap(42))
        row.addWidget(logo)

        title_box = QtWidgets.QVBoxLayout()
        title_box.setSpacing(1)
        title = QtWidgets.QLabel("DeepMASS")
        title.setObjectName("BrandTitle")
        self.brand_subtitle = QtWidgets.QLabel(i18n.tr("brand_subtitle"))
        self.brand_subtitle.setObjectName("BrandSubtitle")
        title_box.addWidget(title)
        title_box.addWidget(self.brand_subtitle)
        row.addLayout(title_box)
        row.addStretch(1)

        self.language_combo = QtWidgets.QComboBox()
        self.language_combo.addItems(["中文", "English"])
        self.language_combo.setFixedWidth(92)
        self.language_combo.setCurrentIndex(0 if self.gui_language == "zh" else 1)
        self.language_combo.setToolTip(i18n.tr("language"))
        self.language_combo.currentIndexChanged.connect(self._change_gui_language)
        row.addWidget(self.language_combo)

        self.db_pill = QtWidgets.QLabel(i18n.tr(self.db_pill_key))
        self.db_pill.setObjectName(self.db_pill_style)
        self.agent_pill = QtWidgets.QLabel("Agent …")
        self.agent_pill.setObjectName("Pill")
        row.addWidget(self.db_pill)
        row.addWidget(self.agent_pill)

        self.theme_button = QtWidgets.QPushButton()
        self.theme_button.setObjectName("GhostButton")
        self.theme_button.setFixedWidth(92)
        self.theme_button.clicked.connect(self._toggle_theme)
        row.addWidget(self.theme_button)
        return header

    def _build_sidebar(self):
        side = QtWidgets.QFrame()
        side.setObjectName("Sidebar")
        side.setMinimumWidth(300)
        side.setMaximumWidth(370)
        layout = QtWidgets.QVBoxLayout(side)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(10)

        self.query_card = Card(i18n.tr("query_spectra"), i18n.tr("formats"))
        query_card = self.query_card
        self.spectrum_list = QtWidgets.QListWidget()
        self.spectrum_list.setMinimumHeight(150)
        self.spectrum_list.currentRowChanged.connect(self._select_spectrum)
        query_card.add(self.spectrum_list, 1)

        btn_row = QtWidgets.QHBoxLayout()
        btn_row.setSpacing(6)
        self.open_button = QtWidgets.QPushButton(f" {i18n.tr('open')}")
        self.open_button.setObjectName("GhostButton")
        self.open_button.setIcon(_icon("opened-folder.png"))
        self.open_button.clicked.connect(self._load_files)
        self.save_button = QtWidgets.QPushButton(f" {i18n.tr('save')}")
        self.save_button.setObjectName("GhostButton")
        self.save_button.setIcon(_icon("save.png"))
        self.save_button.clicked.connect(self._save_results)
        btn_row.addWidget(self.open_button)
        btn_row.addWidget(self.save_button)
        query_card.add_layout(btn_row)

        self.run_button = QtWidgets.QPushButton(i18n.tr("run_deepmass"))
        self.run_button.setObjectName("PrimaryButton")
        self.run_button.setIcon(_icon("start.png"))
        self.run_button.clicked.connect(self._run_identification)
        query_card.add(self.run_button)

        self.specmatching_button = QtWidgets.QPushButton(
            i18n.tr("run_specmatching"))
        self.specmatching_button.setObjectName("GhostButton")
        self.specmatching_button.clicked.connect(self._run_specmatching)
        query_card.add(self.specmatching_button)

        self.sample_button = QtWidgets.QPushButton(i18n.tr("load_sample"))
        self.sample_button.setObjectName("GhostButton")
        self.sample_button.clicked.connect(self._load_sample)
        query_card.add(self.sample_button)

        mode_row = QtWidgets.QHBoxLayout()
        mode_row.setSpacing(3)
        self.mode_group = QtWidgets.QButtonGroup(self)
        self.mode_group.setExclusive(True)
        self.mode_buttons = {}
        for key in ("legacy", "mechanism"):
            button = QtWidgets.QPushButton(i18n.tr(key))
            button.setObjectName("ModeButton")
            button.setCheckable(True)
            button.setProperty("mode", key)
            button.setProperty("active", key == self.mode)
            button.clicked.connect(lambda _checked, k=key: self._set_mode(k))
            self.mode_group.addButton(button)
            self.mode_buttons[key] = button
            mode_row.addWidget(button)
            if key == self.mode:
                button.setChecked(True)
        query_card.add_layout(mode_row)
        self.mode_hint = QtWidgets.QLabel(i18n.tr("mode_hint_mechanism"))
        self.mode_hint.setObjectName("Faint")
        self.mode_hint.setWordWrap(True)
        query_card.add(self.mode_hint)
        layout.addWidget(query_card, 1)

        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        layout.addWidget(self.progress)
        self.status_label = QtWidgets.QLabel(i18n.tr("loading_assets"))
        self.status_label.setObjectName("Muted")
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)

        return side

    def _build_center(self):
        tabs = QtWidgets.QTabWidget()
        tabs.setDocumentMode(True)

        candidate_page = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(candidate_page)
        v.setContentsMargins(8, 8, 8, 8)
        v.setSpacing(8)

        toolbar = QtWidgets.QHBoxLayout()
        self.filter_edit = QtWidgets.QLineEdit()
        self.filter_edit.setPlaceholderText(i18n.tr("filter"))
        self.filter_edit.textChanged.connect(self._render_candidates)
        self.count_label = QtWidgets.QLabel(i18n.tr("count_candidates", n=0))
        self.count_label.setObjectName("Muted")
        toolbar.addWidget(self.filter_edit, 1)
        toolbar.addWidget(self.count_label)
        v.addLayout(toolbar)

        self.candidate_table = QtWidgets.QTableWidget()
        self.candidate_table.setColumnCount(7)
        self.candidate_table.setHorizontalHeaderLabels(self._candidate_headers())
        self.candidate_table.verticalHeader().setVisible(False)
        self.candidate_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.candidate_table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.candidate_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.candidate_table.setAlternatingRowColors(True)
        self.candidate_table.setShowGrid(False)
        self.candidate_table.setWordWrap(False)
        self.candidate_table.verticalHeader().setDefaultSectionSize(30)
        header = self.candidate_table.horizontalHeader()
        header.setSectionResizeMode(0, QtWidgets.QHeaderView.Fixed)
        header.setSectionResizeMode(1, QtWidgets.QHeaderView.Stretch)
        header.setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeToContents)
        for col in (3, 4, 5, 6):
            header.setSectionResizeMode(col, QtWidgets.QHeaderView.ResizeToContents)
        self.candidate_table.setColumnWidth(0, 42)
        self.candidate_table.cellClicked.connect(self._select_candidate)
        v.addWidget(self.candidate_table, 1)
        tabs.addTab(candidate_page, i18n.tr("candidates"))

        formula_page = QtWidgets.QWidget()
        fv = QtWidgets.QVBoxLayout(formula_page)
        fv.setContentsMargins(8, 8, 8, 8)
        self.formula_table = QtWidgets.QTableWidget()
        self.formula_table.setColumnCount(3)
        self.formula_table.setHorizontalHeaderLabels(self._formula_headers())
        self.formula_table.verticalHeader().setVisible(False)
        self.formula_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.formula_table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.formula_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.formula_table.setShowGrid(False)
        self.formula_table.horizontalHeader().setSectionResizeMode(
            0, QtWidgets.QHeaderView.Stretch)
        self.formula_table.cellClicked.connect(self._select_formula)
        fv.addWidget(self.formula_table)
        tabs.addTab(formula_page, i18n.tr("formulas"))

        reference_page = QtWidgets.QWidget()
        rv = QtWidgets.QVBoxLayout(reference_page)
        rv.setContentsMargins(8, 8, 8, 8)
        self.reference_table = QtWidgets.QTableWidget()
        self.reference_table.setColumnCount(5)
        self.reference_table.setHorizontalHeaderLabels(self._reference_headers())
        self.reference_table.verticalHeader().setVisible(False)
        self.reference_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.reference_table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.reference_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.reference_table.setShowGrid(False)
        self.reference_table.setWordWrap(False)
        self.reference_table.horizontalHeader().setSectionResizeMode(
            2, QtWidgets.QHeaderView.Stretch)
        for col in (0, 1, 3, 4):
            self.reference_table.horizontalHeader().setSectionResizeMode(
                col, QtWidgets.QHeaderView.ResizeToContents)
        self.reference_table.cellClicked.connect(self._select_reference)
        rv.addWidget(self.reference_table)
        tabs.addTab(reference_page, i18n.tr("references"))

        self.center_tabs = tabs
        return tabs

    def _build_detail(self):
        tabs = QtWidgets.QTabWidget()
        tabs.setDocumentMode(True)

        # Overview ---------------------------------------------------------
        overview_scroll = QtWidgets.QScrollArea()
        overview_scroll.setWidgetResizable(True)
        overview_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        overview_scroll.setStyleSheet(
            "QScrollArea { border: 0; background: transparent; }"
            "QScrollArea > QWidget > QWidget { background: transparent; }")
        content = QtWidgets.QWidget()
        content.setObjectName("Root")
        ov = QtWidgets.QVBoxLayout(content)
        ov.setContentsMargins(12, 12, 12, 12)
        ov.setSpacing(10)

        self.overview_title = QtWidgets.QLabel(i18n.tr("select_candidate"))
        self.overview_title.setObjectName("CardTitle")
        self.overview_title.setWordWrap(True)
        self.overview_meta = QtWidgets.QLabel(i18n.tr("load_and_run"))
        self.overview_meta.setObjectName("Muted")
        self.overview_meta.setWordWrap(True)
        ov.addWidget(self.overview_title)
        ov.addWidget(self.overview_meta)

        score_row = QtWidgets.QHBoxLayout()
        score_row.setSpacing(8)
        self.formula_card = ScoreCard(i18n.tr("formula_score"))
        self.structure_card = ScoreCard(i18n.tr("structure_score"))
        self.consensus_card = ScoreCard(i18n.tr("consensus_score"), accent=True)
        for card in (self.formula_card, self.structure_card, self.consensus_card):
            score_row.addWidget(card, 1)
        ov.addLayout(score_row)

        self.metadata_table = QtWidgets.QTableWidget(0, 2)
        self.metadata_table.setHorizontalHeaderLabels(
            [i18n.tr("meta_field"), i18n.tr("meta_value")])
        self.metadata_table.verticalHeader().setVisible(False)
        self.metadata_table.setEditTriggers(
            QtWidgets.QAbstractItemView.NoEditTriggers)
        self.metadata_table.setSelectionBehavior(
            QtWidgets.QAbstractItemView.SelectRows)
        self.metadata_table.setShowGrid(False)
        self.metadata_table.setWordWrap(True)
        self.metadata_table.horizontalHeader().setSectionResizeMode(
            0, QtWidgets.QHeaderView.ResizeToContents)
        self.metadata_table.horizontalHeader().setSectionResizeMode(
            1, QtWidgets.QHeaderView.Stretch)
        self.metadata_table.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.metadata_table.setMinimumHeight(120)
        ov.addWidget(self.metadata_table)
        ov.addStretch(1)
        overview_scroll.setWidget(content)
        tabs.addTab(overview_scroll, i18n.tr("overview"))

        # Spectrum ---------------------------------------------------------
        spectrum_page = QtWidgets.QWidget()
        sv = QtWidgets.QVBoxLayout(spectrum_page)
        sv.setContentsMargins(10, 10, 10, 10)
        self.plot_canvas = PlotCanvas()
        self.plot_canvas.clear(i18n.tr("load_and_run"))
        sv.addWidget(self.plot_canvas, 1)
        plot_buttons = QtWidgets.QHBoxLayout()
        self.spectrum_button = QtWidgets.QPushButton(i18n.tr("spectrum"))
        self.spectrum_button.setObjectName("GhostButton")
        self.spectrum_button.clicked.connect(lambda: self._plot(loss=False))
        self.loss_button = QtWidgets.QPushButton("Loss")
        self.loss_button.setObjectName("GhostButton")
        self.loss_button.clicked.connect(lambda: self._plot(loss=True))
        plot_buttons.addStretch(1)
        plot_buttons.addWidget(self.spectrum_button)
        plot_buttons.addWidget(self.loss_button)
        sv.addLayout(plot_buttons)
        tabs.addTab(spectrum_page, i18n.tr("spectrum"))

        # Structure --------------------------------------------------------
        structure_page = QtWidgets.QWidget()
        stv = QtWidgets.QVBoxLayout(structure_page)
        stv.setContentsMargins(10, 10, 10, 10)
        views = QtWidgets.QHBoxLayout()
        left_box = QtWidgets.QVBoxLayout()
        self.annotated_title = QtWidgets.QLabel(i18n.tr("annotated_structure"))
        self.annotated_title.setObjectName("Muted")
        left_title = self.annotated_title
        self.anno_view = MoleculeView("Annotated")
        left_box.addWidget(left_title)
        left_box.addWidget(self.anno_view, 1)
        right_box = QtWidgets.QVBoxLayout()
        self.reference_title = QtWidgets.QLabel(i18n.tr("reference_structure"))
        self.reference_title.setObjectName("Muted")
        right_title = self.reference_title
        self.ref_view = MoleculeView("Reference")
        right_box.addWidget(right_title)
        right_box.addWidget(self.ref_view, 1)
        views.addLayout(left_box, 1)
        views.addLayout(right_box, 1)
        stv.addLayout(views, 1)
        highlight_row = QtWidgets.QHBoxLayout()
        self.highlight_button = QtWidgets.QPushButton(i18n.tr("highlight_mcs"))
        self.highlight_button.setObjectName("GhostButton")
        self.highlight_button.clicked.connect(self._highlight_mcs)
        highlight_row.addStretch(1)
        highlight_row.addWidget(self.highlight_button)
        stv.addLayout(highlight_row)
        tabs.addTab(structure_page, i18n.tr("structure"))

        # Agent ------------------------------------------------------------
        agent_page = QtWidgets.QWidget()
        av = QtWidgets.QVBoxLayout(agent_page)
        av.setContentsMargins(10, 10, 10, 10)
        controls = QtWidgets.QHBoxLayout()
        self.agent_heading = QtWidgets.QLabel(i18n.tr("mechanism_agent"))
        self.agent_heading.setObjectName("SectionTitle")
        controls.addWidget(self.agent_heading)
        controls.addStretch(1)
        self.agent_language_label = QtWidgets.QLabel(
            i18n.tr("agent_language", lang=i18n.tr_for(
                self.agent_language, "language_name")))
        self.agent_language_label.setObjectName("Muted")
        self.agent_regenerate = QtWidgets.QCheckBox(i18n.tr("regenerate"))
        self.agent_button = QtWidgets.QPushButton(i18n.tr("explain"))
        self.agent_button.setObjectName("PrimaryButton")
        self.agent_button.clicked.connect(self._run_agent)
        controls.addWidget(self.agent_language_label)
        controls.addWidget(self.agent_regenerate)
        controls.addWidget(self.agent_button)
        av.addLayout(controls)
        self.agent_output = QtWidgets.QTextBrowser()
        self.agent_output.setOpenExternalLinks(False)
        self.agent_output.setHtml(self._agent_placeholder_html())
        av.addWidget(self.agent_output, 1)
        tabs.addTab(agent_page, i18n.tr("agent"))

        self.detail_tabs = tabs
        return tabs

    # ------------------------------------------------------------ i18n
    @staticmethod
    def _structure_score_key(data) -> str:
        columns = data.keys() if hasattr(data, "keys") else ()
        return "SpecMatching Score" if "SpecMatching Score" in columns else "Structure Score"

    @staticmethod
    def _candidate_headers() -> list[str]:
        return [i18n.tr("col_rank"), i18n.tr("col_structure"),
                i18n.tr("col_formula"), i18n.tr("col_fscore"),
                i18n.tr("col_sscore"), i18n.tr("col_consensus"),
                i18n.tr("col_multiplier")]

    @staticmethod
    def _formula_headers() -> list[str]:
        return [i18n.tr("col_formula"), i18n.tr("formula_mass"),
                i18n.tr("formula_error")]

    @staticmethod
    def _reference_headers() -> list[str]:
        return [i18n.tr("ref_name"), i18n.tr("ref_adduct"),
                i18n.tr("ref_smiles"), i18n.tr("ref_parent"),
                i18n.tr("ref_database")]

    def _agent_placeholder_html(self) -> str:
        return f"<p style='color:#7c8fa8'>{html.escape(i18n.tr('agent_placeholder'))}</p>"

    def _change_gui_language(self, index: int):
        language = "zh" if index == 0 else "en"
        if language == self.gui_language:
            return
        self.gui_language = i18n.set_language(language)
        self.agent_language = self.gui_language
        self.language_combo.blockSignals(True)
        self.language_combo.setCurrentIndex(0 if language == "zh" else 1)
        self.language_combo.blockSignals(False)
        self._retranslate_ui()
        self._refresh_agent_language()

    def _retranslate_ui(self):
        self.setWindowTitle(i18n.tr("app_title"))
        self.brand_subtitle.setText(i18n.tr("brand_subtitle"))
        self.language_combo.setToolTip(i18n.tr("language"))
        self.db_pill.setText(i18n.tr(self.db_pill_key))
        self.db_pill.setObjectName(self.db_pill_style)
        self._refresh_widget_style(self.db_pill)
        self.query_card.set_titles(i18n.tr("query_spectra"), i18n.tr("formats"))
        self.open_button.setText(f" {i18n.tr('open')}")
        self.save_button.setText(f" {i18n.tr('save')}")
        self.run_button.setText(i18n.tr("run_deepmass"))
        self.specmatching_button.setText(i18n.tr("run_specmatching"))
        self.sample_button.setText(i18n.tr("load_sample"))
        for key, button in self.mode_buttons.items():
            button.setText(i18n.tr(key))
        self.mode_hint.setText(i18n.tr(f"mode_hint_{self.mode}"))
        self.center_tabs.setTabText(0, i18n.tr("candidates"))
        self.center_tabs.setTabText(1, i18n.tr("formulas"))
        self.center_tabs.setTabText(2, i18n.tr("references"))
        self.filter_edit.setPlaceholderText(i18n.tr("filter"))
        self.candidate_table.setHorizontalHeaderLabels(self._candidate_headers())
        self.formula_table.setHorizontalHeaderLabels(self._formula_headers())
        self.reference_table.setHorizontalHeaderLabels(self._reference_headers())
        self.count_label.setText(i18n.tr("count_candidates", n=len(self.display_df)))
        self.detail_tabs.setTabText(0, i18n.tr("overview"))
        self.detail_tabs.setTabText(1, i18n.tr("spectrum"))
        self.detail_tabs.setTabText(2, i18n.tr("structure"))
        self.detail_tabs.setTabText(3, i18n.tr("agent"))
        self.formula_card.set_label(i18n.tr("formula_score"))
        self.structure_card.set_label(i18n.tr("structure_score"))
        self.consensus_card.set_label(i18n.tr("consensus_score"))
        self.metadata_table.setHorizontalHeaderLabels(
            [i18n.tr("meta_field"), i18n.tr("meta_value")])
        self.annotated_title.setText(i18n.tr("annotated_structure"))
        self.reference_title.setText(i18n.tr("reference_structure"))
        self.spectrum_button.setText(i18n.tr("spectrum"))
        self.loss_button.setText(i18n.tr("loss"))
        self.highlight_button.setText(i18n.tr("highlight_mcs"))
        self.agent_heading.setText(i18n.tr("mechanism_agent"))
        self.agent_language_label.setText(
            i18n.tr("agent_language", lang=i18n.tr_for(
                self.agent_language, "language_name")))
        self.agent_regenerate.setText(i18n.tr("regenerate"))
        self.agent_button.setText(i18n.tr("explain"))
        if ((self.agent_thread is None or not self.agent_thread.isRunning())
                and self.agent_result is None):
            self.agent_output.setHtml(self._agent_placeholder_html())
        self.theme_button.setText(
            i18n.tr("light_theme") if self.theme_name == "dark"
            else i18n.tr("dark_theme"))
        self._update_status_pills()
        if self.selected_candidate is not None:
            self._render_overview(self.selected_candidate)
        else:
            self._clear_detail()
        if not self.load_assets:
            self.status_label.setText(i18n.tr("preview_hint"))
        elif self.resources is None:
            self.status_label.setText(i18n.tr("loading_assets"))
        elif self.identified:
            self.status_label.setText(i18n.tr("finished", n=len(self.identified)))
        else:
            self.status_label.setText(i18n.tr("ready"))
        if not self.spectrums:
            self.statusBar().showMessage(i18n.tr("ready"))

    # ------------------------------------------------------------ lifecycle
    def _start_resources(self):
        self.status_label.setText(i18n.tr("loading_assets"))
        self.db_pill_key, self.db_pill_style = "database_loading", "PillWarn"
        self.db_pill.setText(i18n.tr(self.db_pill_key))
        self.db_pill.setObjectName(self.db_pill_style)
        self._refresh_widget_style(self.db_pill)
        self.resource_thread = ResourceThread(self.data_dir)
        self.resource_thread.ready.connect(self._resources_ready)
        self.resource_thread.failed.connect(self._resources_failed)
        self.resource_thread.start()

    def _resources_ready(self, resources):
        self.resources = resources
        self.db_pill_key, self.db_pill_style = "database_ready", "PillOk"
        self.db_pill.setText(i18n.tr(self.db_pill_key))
        self.db_pill.setObjectName(self.db_pill_style)
        self._refresh_widget_style(self.db_pill)
        self.status_label.setText(i18n.tr("database_ready"))
        self.progress.setValue(0)
        self._update_status_pills()
        self.statusBar().showMessage(i18n.tr("ready"))

    def _resources_failed(self, message):
        self.db_pill_key, self.db_pill_style = "database_missing", "PillWarn"
        self.db_pill.setText(i18n.tr(self.db_pill_key))
        self.db_pill.setObjectName(self.db_pill_style)
        self._refresh_widget_style(self.db_pill)
        self.status_label.setText(message)
        QtWidgets.QMessageBox.critical(self, "DeepMASS", message)

    def _update_status_pills(self):
        try:
            llm_ok = get_llm().available
        except Exception:
            llm_ok = False
        self.agent_pill.setText(
            i18n.tr("agent_ready") if llm_ok else i18n.tr("agent_draft"))
        self.agent_pill.setObjectName("PillOk" if llm_ok else "PillWarn")
        self._refresh_widget_style(self.agent_pill)

    def _center_on_screen(self):
        screen = QtWidgets.QApplication.primaryScreen()
        if screen is None:
            return
        geo = screen.availableGeometry()
        self.move(geo.center() - self.rect().center())

    # ------------------------------------------------------------ theme
    def _apply_theme(self):
        app = QtWidgets.QApplication.instance()
        if app is not None:
            app.setPalette(theme.palette(self.theme_name))
            app.setStyleSheet(theme.qss(self.theme_name))
        self.theme_button.setText(
            i18n.tr("light_theme") if self.theme_name == "dark"
            else i18n.tr("dark_theme"))
        if hasattr(self, "plot_canvas"):
            self.plot_canvas.set_theme(self.theme_name)

    def _toggle_theme(self):
        self.theme_name = "light" if self.theme_name == "dark" else "dark"
        self._apply_theme()

    @staticmethod
    def _refresh_widget_style(widget):
        widget.style().unpolish(widget)
        widget.style().polish(widget)
        widget.update()

    # ------------------------------------------------------------ data
    def _load_files(self):
        options = QtWidgets.QFileDialog.Options()
        options |= QtWidgets.QFileDialog.DontUseNativeDialog
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, i18n.tr("load_title"), "", i18n.tr("load_filter"),
            options=options)
        if not files:
            return
        try:
            spectra = load_from_files(files)
        except Exception as exc:
            QtWidgets.QMessageBox.critical(self, i18n.tr("load_failed"), str(exc))
            return
        if not spectra:
            QtWidgets.QMessageBox.warning(self, i18n.tr("load_title"),
                                          i18n.tr("no_spectra"))
            return
        self.spectrums = spectra
        self.identified = []
        self.spectrum_list.blockSignals(True)
        self.spectrum_list.clear()
        for spectrum in spectra:
            self.spectrum_list.addItem(
                str((spectrum.metadata or {}).get("compound_name", "spectrum")))
        self.spectrum_list.blockSignals(False)
        self.spectrum_list.setCurrentRow(0)
        self.statusBar().showMessage(i18n.tr("loaded", n=len(spectra)))

    def _load_sample(self):
        path = examples_dir() / "all_casmi" / "all_casmi.mgf"
        if not path.exists():
            QtWidgets.QMessageBox.warning(self, i18n.tr("load_sample"),
                                          i18n.tr("not_found", path=path))
            return
        spectra = load_from_files([str(path)])
        if not spectra:
            return
        chosen = next(
            (s for s in spectra
             if str((s.metadata or {}).get("compound_name", "")).strip().lower()
             == "challenge_2"),
            spectra[2] if len(spectra) > 2 else spectra[0])
        self.spectrums = [chosen]
        self.identified = []
        self.spectrum_list.clear()
        self.spectrum_list.addItem(
            str((chosen.metadata or {}).get("compound_name", "challenge_2")))
        self.spectrum_list.setCurrentRow(0)

    def _select_spectrum(self, index: int):
        if index < 0 or index >= len(self.spectrums):
            return
        self.current_index = index
        if index < len(self.identified) and self.identified[index] is not None:
            self.current_spectrum = self.identified[index]
        else:
            self.current_spectrum = self.spectrums[index]
        self.current_annotation = self.current_spectrum.metadata.get("annotation")
        references = self.current_spectrum.metadata.get("reference")
        self.references = list(references) if references is not None else []
        self.selected_candidate = None
        self.selected_reference = None
        self.selected_formula = None
        self.agent_result = None
        self._agent_pending_language = False
        self.agent_output.setHtml(self._agent_placeholder_html())
        self._clear_detail()
        self._render_candidates()
        self._render_formulas()
        self._render_references()
        self.statusBar().showMessage(
            _text((self.current_spectrum.metadata or {}).get("compound_name", "")))

    def _render_candidates(self, *_):
        self.candidate_table.setRowCount(0)
        if self.current_annotation is None or self.current_annotation.empty:
            self.display_df = pd.DataFrame()
            self.count_label.setText(i18n.tr("count_candidates", n=0))
            self.candidate_table.setVisible(False)
            return
        self.candidate_table.setVisible(True)
        df = self.current_annotation.copy().reset_index(drop=True)
        df["_candidate_index"] = range(len(df))
        if "SpecMatching Score" in df.columns:
            df = df.sort_values("SpecMatching Score", ascending=False, kind="mergesort")
        elif "Consensus Score" in df.columns:
            df = df.sort_values("Consensus Score", ascending=False, kind="mergesort")
        query = self.filter_edit.text().strip().lower()
        if query:
            mask = df.apply(lambda row: any(
                query in str(row.get(col, "")).lower()
                for col in ("Title", "MolecularFormula", "InChIKey", "Database IDs")), axis=1)
            df = df[mask]
        if self.selected_formula:
            df = df[df["MolecularFormula"] == self.selected_formula]
        self.display_df = df.reset_index(drop=True)
        self.count_label.setText(i18n.tr("count_candidates", n=len(self.display_df)))
        self.candidate_table.setRowCount(len(self.display_df))
        structure_key = self._structure_score_key(self.display_df)
        for row_idx, candidate in self.display_df.iterrows():
            rank_item = QtWidgets.QTableWidgetItem(str(row_idx + 1))
            rank_item.setTextAlignment(Qt.AlignCenter)
            self.candidate_table.setItem(row_idx, 0, rank_item)
            title = _text(candidate.get("Title")) or "(unnamed)"
            title_item = QtWidgets.QTableWidgetItem(title)
            title_item.setToolTip(title)
            self.candidate_table.setItem(row_idx, 1, title_item)
            self.candidate_table.setItem(
                row_idx, 2, QtWidgets.QTableWidgetItem(
                    _text(candidate.get("MolecularFormula")) or "—"))
            for col, key in ((3, "Formula Score"), (4, structure_key),
                             (5, "Consensus Score")):
                item = QtWidgets.QTableWidgetItem(_fmt(candidate.get(key)))
                item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.candidate_table.setItem(row_idx, col, item)
            mult = candidate.get("Mechanism Multiplier")
            mult_item = QtWidgets.QTableWidgetItem(
                f"×{float(mult):.3f}" if pd.notna(mult) else "—")
            mult_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.candidate_table.setItem(row_idx, 6, mult_item)
        self.candidate_table.setColumnHidden(6, self.mode == "legacy")
        if len(self.display_df):
            self.candidate_table.selectRow(0)
            self._select_candidate(0, 0)

    def _render_formulas(self):
        self.formula_table.setRowCount(0)
        if self.current_annotation is None or self.current_annotation.empty:
            return
        formula_col = "MolecularFormula"
        if formula_col not in self.current_annotation.columns:
            return
        formulas = sorted(set(
            str(x) for x in self.current_annotation[formula_col].dropna().tolist()))
        parent = self.current_spectrum.get("parent_mass") if self.current_spectrum else None
        rows = []
        for formula in formulas:
            try:
                from molmass import Formula
                mass = Formula(formula).isotope.mass
            except Exception:
                try:
                    from deepmass.chemistry.isotopes import formula_exact_mass
                    mass = float(formula_exact_mass(formula))
                except Exception:
                    mass = float("nan")
            error = abs(mass - float(parent)) * 1000 if parent and np.isfinite(mass) else float("nan")
            rows.append((formula, mass, error))
        rows.sort(key=lambda item: (not np.isfinite(item[2]), item[2]))
        self.formula_table.setRowCount(len(rows))
        for row_idx, (formula, mass, error) in enumerate(rows):
            self.formula_table.setItem(row_idx, 0, QtWidgets.QTableWidgetItem(formula))
            item = QtWidgets.QTableWidgetItem(_fmt(mass, 5))
            item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.formula_table.setItem(row_idx, 1, item)
            error_item = QtWidgets.QTableWidgetItem(_fmt(error, 2))
            error_item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.formula_table.setItem(row_idx, 2, error_item)

    def _render_references(self):
        self.reference_table.setRowCount(0)
        if not self.references:
            return
        self.reference_table.setRowCount(len(self.references))
        for row_idx, reference in enumerate(self.references):
            md = reference.metadata or {}
            values = [
                str(md.get("compound_name") or md.get("smiles") or ""),
                str(md.get("adduct") or ""),
                str(md.get("smiles") or ""),
                _fmt(md.get("parent_mass"), 4),
                str(md.get("database") or ""),
            ]
            for col, value in enumerate(values):
                item = QtWidgets.QTableWidgetItem(value)
                if col == 3:
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.reference_table.setItem(row_idx, col, item)
        self.reference_table.selectRow(0)
        self._select_reference(0, 0)

    def _select_formula(self, row: int, _column: int):
        item = self.formula_table.item(row, 0)
        if item is None:
            return
        self.selected_formula = item.text()
        self._render_candidates()
        self.center_tabs.setCurrentIndex(0)

    def _select_candidate(self, row: int, _column: int):
        if row < 0 or row >= len(self.display_df):
            return
        candidate = self.display_df.iloc[row].to_dict()
        self.selected_candidate = candidate
        self.agent_result = None
        self._agent_pending_language = False
        self._render_overview(candidate)
        self._draw_structures()
        self.agent_output.setHtml(self._agent_placeholder_html())
        self.detail_tabs.setCurrentIndex(0)

    def _select_reference(self, row: int, _column: int):
        if row < 0 or row >= len(self.references):
            return
        self.selected_reference = self.references[row]
        self._draw_structures()
        if self.detail_tabs.currentIndex() == 1:
            self._plot(loss=False)

    # ------------------------------------------------------------ overview
    def _clear_detail(self):
        self.overview_title.setText(i18n.tr("select_candidate"))
        self.overview_meta.setText(i18n.tr("load_and_run"))
        self.metadata_table.setRowCount(0)
        self.metadata_table.setFixedHeight(120)
        self.structure_card.set_label(i18n.tr("structure_score"))
        for card in (self.formula_card, self.structure_card, self.consensus_card):
            card.set_value(None)
        self.anno_view.clear_view()
        self.ref_view.clear_view()
        self.plot_canvas.clear(i18n.tr("load_and_run"))

    def _render_overview(self, candidate: dict):
        self.overview_title.setText(_text(candidate.get("Title")) or "(unnamed)")
        self.overview_meta.setText(
            f"{_text(candidate.get('MolecularFormula')) or '—'} · "
            f"{_text(candidate.get('InChIKey')) or 'no InChIKey'}")
        self.formula_card.set_value(candidate.get("Formula Score"))
        structure_key = self._structure_score_key(candidate)
        self.structure_card.set_label(
            i18n.tr("specmatching_score")
            if structure_key == "SpecMatching Score"
            else i18n.tr("structure_score"))
        self.structure_card.set_value(candidate.get(structure_key))
        self.consensus_card.set_value(candidate.get("Consensus Score"))

        metadata = (self.current_spectrum.metadata or {}) if self.current_spectrum else {}
        rows = [
            ("meta_compound_name", metadata.get("compound_name")),
            ("meta_precursor_mz", metadata.get("precursor_mz")),
            ("meta_parent_mass", metadata.get("parent_mass")),
            ("meta_ionmode", metadata.get("ionmode")),
            ("meta_adduct", metadata.get("adduct")),
            ("meta_formula", candidate.get("MolecularFormula") or metadata.get("formula")),
            ("meta_inchikey", candidate.get("InChIKey") or metadata.get("inchikey")),
            ("meta_smiles", candidate.get("CanonicalSMILES")),
            ("meta_database", candidate.get("Database IDs")),
        ]
        rows = [(key, value) for key, value in rows
                if value not in (None, "") and not (isinstance(value, float) and pd.isna(value))]
        self.metadata_table.setRowCount(len(rows))
        for row_idx, (key, value) in enumerate(rows):
            label_item = QtWidgets.QTableWidgetItem(i18n.tr(key))
            value_item = QtWidgets.QTableWidgetItem(str(value))
            value_item.setTextAlignment(Qt.AlignLeft | Qt.AlignVCenter)
            self.metadata_table.setItem(row_idx, 0, label_item)
            self.metadata_table.setItem(row_idx, 1, value_item)
        self.metadata_table.resizeRowsToContents()
        total_height = self.metadata_table.horizontalHeader().height()
        total_height += sum(self.metadata_table.rowHeight(i) for i in range(len(rows)))
        self.metadata_table.setFixedHeight(max(120, total_height + 6))

    # ------------------------------------------------------------ plots
    def _plot(self, loss: bool = False):
        if self.current_spectrum is None:
            return
        self.plot_canvas.plot(self.current_spectrum, self.selected_reference, loss=loss)
        self.detail_tabs.setCurrentIndex(1)

    def _draw_structures(self):
        candidate = self.selected_candidate or {}
        reference = self.selected_reference
        cand_smiles = _text(candidate.get("CanonicalSMILES"))
        ref_smiles = _text((reference.metadata or {}).get("smiles")) if reference else ""
        if cand_smiles:
            self.anno_view.set_molecule(cand_smiles)
        else:
            self.anno_view.clear_view(i18n.tr("no_candidate"))
        if ref_smiles:
            self.ref_view.set_molecule(ref_smiles)
        else:
            self.ref_view.clear_view(i18n.tr("no_reference"))

    def _highlight_mcs(self):
        candidate = self.selected_candidate or {}
        reference = self.selected_reference
        cand_smiles = _text(candidate.get("CanonicalSMILES"))
        ref_smiles = _text((reference.metadata or {}).get("smiles")) if reference else ""
        if not cand_smiles or not ref_smiles:
            return
        self.anno_view.set_molecule(cand_smiles, highlight=True, partner_smiles=ref_smiles)
        self.ref_view.set_molecule(ref_smiles, highlight=True, partner_smiles=cand_smiles)

    # ------------------------------------------------------------ run
    def _set_mode(self, mode: str):
        self.mode = mode
        for button in self.mode_group.buttons():
            active = button.property("mode") == mode
            button.setProperty("active", bool(active))
            self._refresh_widget_style(button)
        self.mode_hint.setText(i18n.tr(f"mode_hint_{mode}"))
        self.candidate_table.setColumnHidden(6, mode == "legacy")
        if self.selected_candidate:
            self._render_overview(self.selected_candidate)

    def _set_busy(self, busy: bool, message: str = ""):
        for widget in (self.open_button, self.save_button, self.run_button,
                       self.specmatching_button):
            widget.setEnabled(not busy)
        if busy:
            self.progress.setValue(0)
            self.status_label.setText(message or i18n.tr("running_identify"))

    def _run_identification(self):
        if self.resources is None:
            QtWidgets.QMessageBox.warning(self, "DeepMASS", i18n.tr("no_assets"))
            return
        if not self.spectrums:
            QtWidgets.QMessageBox.warning(self, "DeepMASS", i18n.tr("no_spectra_loaded"))
            return
        self._set_busy(True, i18n.tr("running_identify"))
        self.work_thread = IdentifyThread(
            self.spectrums, self.resources, mechanism=self.mode != "legacy")
        self.work_thread.progress.connect(self._on_progress)
        self.work_thread.done.connect(self._identification_done)
        self.work_thread.start()

    def _run_specmatching(self):
        if self.resources is None:
            QtWidgets.QMessageBox.warning(self, "DeepMASS", i18n.tr("no_assets"))
            return
        if not self.spectrums:
            QtWidgets.QMessageBox.warning(self, "DeepMASS", i18n.tr("no_spectra_loaded"))
            return
        self._set_busy(True, i18n.tr("running_specmatching"))
        self.work_thread = SpecMatchingThread(self.spectrums, self.resources)
        self.work_thread.progress.connect(self._on_progress)
        self.work_thread.done.connect(self._identification_done)
        self.work_thread.start()

    def _on_progress(self, percent: int, message: str):
        self.progress.setValue(percent)
        self.status_label.setText(message)

    def _identification_done(self, results):
        self.identified = list(results)
        self._set_busy(False)
        self.status_label.setText(i18n.tr("finished", n=len(results)))
        self.progress.setValue(100)
        errors = getattr(self.work_thread, "errors", [])
        if errors:
            QtWidgets.QMessageBox.warning(
                self, "DeepMASS",
                i18n.tr("errors", n=len(errors)) + "\n".join(errors[:5]))
        if self.spectrum_list.count():
            self.spectrum_list.setCurrentRow(0)
            self._select_spectrum(0)

    # ------------------------------------------------------------ agent
    def _refresh_agent_language(self):
        """Keep a shown explanation in the current interface language."""
        if self.agent_thread is not None and self.agent_thread.isRunning():
            self._agent_pending_language = True
            return
        if (self.agent_result is None or self.current_spectrum is None
                or not self.selected_candidate):
            return
        self._run_agent()

    def _agent_thread_finished(self):
        if not self._agent_pending_language:
            return
        self._agent_pending_language = False
        if self.current_spectrum is not None and self.selected_candidate:
            self._run_agent()

    def _run_agent(self):
        if self.current_spectrum is None or not self.selected_candidate:
            QtWidgets.QMessageBox.warning(self, "DeepMASS", i18n.tr("select_candidate_first"))
            return
        if self.agent_thread is not None and self.agent_thread.isRunning():
            return
        language = self.agent_language
        index = int(self.selected_candidate.get("_candidate_index", 0))
        self.agent_result = None
        self.agent_button.setEnabled(False)
        self.agent_output.setHtml(
            f"<p style='color:#7c8fa8'>{html.escape(i18n.tr('agent_running'))}</p>")
        self.agent_thread = AgentThread(
            self.current_spectrum, index, language,
            regenerate=self.agent_regenerate.isChecked())
        self.agent_thread.result.connect(self._agent_done)
        self.agent_thread.failed.connect(self._agent_failed)
        self.agent_thread.finished.connect(self._agent_thread_finished)
        self.agent_thread.start()

    def _agent_done(self, payload):
        self.agent_result = payload
        self.agent_button.setEnabled(True)
        self.agent_output.setHtml(self._agent_html(payload))

    def _agent_failed(self, message):
        self.agent_button.setEnabled(True)
        self.agent_output.setHtml(
            f"<p style='color:#ff7d92'>{html.escape(i18n.tr('agent_failed'))}: "
            f"{html.escape(message)}</p>")

    def _agent_html(self, payload: dict) -> str:
        t = lambda key: i18n.tr_for(self.agent_language, key)
        text = payload.get("explanation") or payload.get("draft") or ""
        blocks = []
        for line in text.split("\n"):
            line = line.strip()
            if not line:
                continue
            for label in ("总体判断：", "关键碎片与丢失：", "与参考谱一致性：",
                          "局限与替代解释：", "Overall:", "Fragments and losses:",
                          "Reference agreement:", "Limitations:"):
                if line.startswith(label):
                    line = f"<b style='color:#3ce1c4'>{html.escape(label)}</b>" + \
                           html.escape(line[len(label):].strip())
                    break
            else:
                line = html.escape(line)
            blocks.append(f"<p style='line-height:1.6'>{line}</p>")
        meta = []
        if payload.get("model"):
            meta.append(str(payload["model"]))
        if payload.get("seconds") is not None:
            meta.append(f"{payload['seconds']} s")
        if payload.get("cached"):
            meta.append(t("cached"))
        if payload.get("available") is False:
            meta.append(t("draft_fallback"))
        if meta:
            blocks.append("<p style='color:#7c8fa8'>" + " · ".join(
                html.escape(item) for item in meta) + "</p>")
        evidence = payload.get("evidence")
        if evidence:
            blocks.append(self._evidence_html(evidence))
        return "".join(blocks)

    def _evidence_html(self, ev: dict) -> str:
        t = lambda key: i18n.tr_for(self.agent_language, key)
        fragments = ev.get("fragments") or {}
        losses = ev.get("losses") or []
        peaks = ev.get("peaks") or []
        neighbors = ev.get("neighbors") or []
        parts = [f"<h4>{html.escape(t('evidence'))}</h4>"]
        parts.append(
            f"<p>{html.escape(t('predicted_fragments'))} "
            f"<b>{fragments.get('n_predicted', '—')}</b> · "
            f"{html.escape(t('matched'))} <b>{fragments.get('n_matched', '—')}</b> · "
            f"{html.escape(t('query_peaks'))} <b>{fragments.get('n_query_peaks', '—')}</b> · "
            f"{html.escape(t('matched_peaks'))} <b>{fragments.get('n_query_matched', '—')}</b></p>")
        if peaks:
            parts.append(f"<p><b>{html.escape(t('peaks'))}</b></p><ul>")
            for peak in peaks[:8]:
                tag = t("matched") if peak.get("matched") else t("unmatched")
                comp = peak.get("frag_composition") or ""
                parts.append(
                    f"<li>{peak.get('mz')} · {peak.get('intensity')} · {html.escape(tag)}"
                    + (f" · {html.escape(comp)}" if comp else "") + "</li>")
            parts.append("</ul>")
        if losses:
            parts.append(f"<p><b>{html.escape(t('neutral_losses'))}</b></p><ul>")
            for loss in losses[:8]:
                groups = ", ".join(loss.get("groups") or []) or t("no_group")
                support = t("supported") if loss.get("has_group") else t("not_supported")
                parts.append(
                    f"<li>{html.escape(str(loss.get('label', '')))} · "
                    f"{loss.get('mass')} Da · {html.escape(support)} · "
                    f"{html.escape(groups)} · "
                    f"{loss.get('neighbors_with')}/{loss.get('neighbors_total')} "
                    f"{html.escape(t('neighbours'))}</li>")
            parts.append("</ul>")
        if neighbors:
            parts.append(f"<p><b>{html.escape(t('reference_neighbours'))}</b></p><ul>")
            for nb in neighbors[:6]:
                shared = ", ".join(nb.get("shared_losses") or []) or t("none")
                parts.append(
                    f"<li>{html.escape(str(nb.get('name', ''))[:80])} · "
                    f"{html.escape(t('sim'))} {nb.get('sim')} · "
                    f"{html.escape(t('shared_peaks'))} {nb.get('shared_peaks')} · "
                    f"{html.escape(t('shared_losses'))} {html.escape(shared)}</li>")
            parts.append("</ul>")
        return "".join(parts)

    # ------------------------------------------------------------ save
    def _save_results(self):
        options = QtWidgets.QFileDialog.Options()
        options |= QtWidgets.QFileDialog.DontUseNativeDialog
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, i18n.tr("save_title"), options=options)
        if not folder:
            return
        count = 0
        for spectrum in self.identified:
            annotation = spectrum.metadata.get("annotation")
            name = _sanitize_name(
                _text((spectrum.metadata or {}).get("compound_name")) or "Unknown")
            if annotation is None:
                annotation = pd.DataFrame(columns=EMPTY_ANNOTATION)
            annotation.to_csv(Path(folder) / f"{name}.csv")
            count += 1
        self.statusBar().showMessage(i18n.tr("saved", n=count, folder=folder))
        QtWidgets.QMessageBox.information(
            self, i18n.tr("save_done"), i18n.tr("saved", n=count, folder=folder))

