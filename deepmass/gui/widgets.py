# -*- coding: utf-8 -*-
"""Reusable Qt widgets for the desktop GUI."""
from __future__ import annotations

import io
import traceback
from typing import Optional

import numpy as np
from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtCore import Qt
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar
from matplotlib.figure import Figure

from deepmass.gui import i18n, theme


def _use_cjk_matplotlib_font() -> None:
    """Let matplotlib render Chinese labels (QSS fonts do not apply to plots)."""
    try:
        import matplotlib
        from matplotlib import font_manager
    except Exception:  # pragma: no cover - matplotlib is a GUI dependency
        return
    available = {font.name for font in font_manager.fontManager.ttflist}
    preferred = [name for name in (
        "Microsoft YaHei", "SimHei", "Noto Sans CJK SC",
        "Source Han Sans SC", "PingFang SC", "WenQuanYi Micro Hei",
    ) if name in available]
    if not preferred:
        return
    current = list(matplotlib.rcParams.get("font.sans-serif", []))
    if current[:1] == preferred[:1]:
        return
    matplotlib.rcParams["font.sans-serif"] = preferred + current
    matplotlib.rcParams["axes.unicode_minus"] = False


_use_cjk_matplotlib_font()


def brand_pixmap(size: int = 42) -> QtGui.QPixmap:
    """Square molecule mark used in the header (no external asset needed)."""
    pix = QtGui.QPixmap(size, size)
    pix.fill(Qt.transparent)
    painter = QtGui.QPainter(pix)
    painter.setRenderHint(QtGui.QPainter.Antialiasing, True)
    rect = QtCore.QRectF(0, 0, size, size)
    gradient = QtGui.QLinearGradient(rect.topLeft(), rect.bottomRight())
    gradient.setColorAt(0.0, QtGui.QColor("#3ce1c4"))
    gradient.setColorAt(0.58, QtGui.QColor("#66a9ff"))
    gradient.setColorAt(1.0, QtGui.QColor("#b18cff"))
    painter.setPen(Qt.NoPen)
    painter.setBrush(QtGui.QBrush(gradient))
    painter.drawRoundedRect(rect, size * 0.28, size * 0.28)

    pen = QtGui.QPen(QtGui.QColor(255, 255, 255, 235))
    pen.setWidthF(max(1.0, size * 0.035))
    painter.setPen(pen)
    painter.setBrush(QtGui.QColor(7, 18, 33))
    cx = cy = size / 2.0
    nodes = [(0.30, 0.30), (0.72, 0.30), (0.30, 0.72), (0.72, 0.72)]
    for nx, ny in nodes:
        painter.drawLine(QtCore.QPointF(cx, cy), QtCore.QPointF(nx * size, ny * size))
    for nx, ny in nodes:
        radius = size * 0.075
        painter.drawEllipse(QtCore.QPointF(nx * size, ny * size), radius, radius)
    painter.setBrush(QtGui.QColor(255, 255, 255, 245))
    painter.drawEllipse(QtCore.QPointF(cx, cy), size * 0.11, size * 0.11)
    painter.end()
    return pix


class Card(QtWidgets.QFrame):
    """Rounded panel with an optional title row."""

    def __init__(self, title: str = "", subtitle: str = "", parent=None):
        super().__init__(parent)
        self.setObjectName("Card")
        self.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.layout = QtWidgets.QVBoxLayout(self)
        self.layout.setContentsMargins(14, 12, 14, 14)
        self.layout.setSpacing(8)
        self.title_label = None
        self.subtitle_label = None
        if title:
            head = QtWidgets.QHBoxLayout()
            head.setSpacing(8)
            self.title_label = QtWidgets.QLabel(title)
            self.title_label.setObjectName("CardTitle")
            head.addWidget(self.title_label)
            head.addStretch(1)
            if subtitle:
                self.subtitle_label = QtWidgets.QLabel(subtitle)
                self.subtitle_label.setObjectName("Muted")
                head.addWidget(self.subtitle_label)
            self.layout.addLayout(head)

    def set_titles(self, title: str, subtitle: str = ""):
        if self.title_label is not None:
            self.title_label.setText(title)
        if self.subtitle_label is not None:
            self.subtitle_label.setText(subtitle)

    def add(self, widget, stretch: int = 0):
        self.layout.addWidget(widget, stretch)
        return widget

    def add_layout(self, layout, stretch: int = 0):
        self.layout.addLayout(layout, stretch)
        return layout


class ScoreCard(QtWidgets.QFrame):
    def __init__(self, label: str, accent: bool = False, parent=None):
        super().__init__(parent)
        self.setObjectName("ScoreCard")
        self.setProperty("accent", accent)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 9)
        layout.setSpacing(3)
        self.label = QtWidgets.QLabel(label.upper())
        self.label.setObjectName("ScoreLabel")
        self.value = QtWidgets.QLabel("—")
        self.value.setObjectName("ScoreValueAccent" if accent else "ScoreValue")
        self.bar = QtWidgets.QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setTextVisible(False)
        self.bar.setFixedHeight(4)
        layout.addWidget(self.label)
        layout.addWidget(self.value)
        layout.addWidget(self.bar)

    def set_label(self, label: str):
        self.label.setText(label.upper())

    def set_value(self, value, digits: int = 3):
        try:
            number = float(value)
        except Exception:
            self.value.setText("—")
            self.bar.setValue(0)
            return
        if not np.isfinite(number):
            self.value.setText("—")
            self.bar.setValue(0)
            return
        self.value.setText(f"{number:.{digits}f}")
        self.bar.setValue(int(max(0.0, min(1.0, number)) * 1000))


class PlotCanvas(QtWidgets.QWidget):
    """Mirror plot of query vs reference (or neutral losses)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.theme = "dark"
        self.figure = Figure(figsize=(6, 3.6), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.toolbar = NavigationToolbar(self.canvas, self)
        # Matplotlib's stock toolbar icons are dark and unreadable on the dark
        # theme; the Spectrum/Loss buttons cover the common actions.
        self.toolbar.hide()
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas, 1)
        self.axes = self.figure.add_subplot(111)

    def set_theme(self, theme_name: str):
        self.theme = theme_name
        self._style()

    def _style(self):
        c = theme.LIGHT if self.theme == "light" else theme.DARK
        self.figure.patch.set_facecolor(c["panel"])
        self.axes.set_facecolor(c["panel"])
        for spine in self.axes.spines.values():
            spine.set_color(c["stroke2"])
            spine.set_linewidth(0.7)
        self.axes.tick_params(colors=c["muted"], labelsize=7, width=0.6)
        self.axes.xaxis.label.set_color(c["muted"])
        self.axes.yaxis.label.set_color(c["muted"])
        self.axes.title.set_color(c["text"])
        self.canvas.draw_idle()

    def clear(self, message: str | None = None):
        message = message or i18n.tr("load_and_run")
        self.figure.clear()
        self.axes = self.figure.add_subplot(111)
        self._style()
        self.axes.text(0.5, 0.5, message, ha="center", va="center",
                       color=theme.LIGHT["faint"] if self.theme == "light" else theme.DARK["faint"],
                       fontsize=9, transform=self.axes.transAxes)
        self.axes.set_xticks([])
        self.axes.set_yticks([])
        self.canvas.draw_idle()

    def plot(self, query, reference=None, loss: bool = False):
        import matchms.filtering as msfilters

        c = theme.LIGHT if self.theme == "light" else theme.DARK
        self.figure.clear()
        self.axes = self.figure.add_subplot(111)
        self._style()
        try:
            q_spec, r_spec = query, reference
            if loss:
                q_spec = msfilters.add_parent_mass(q_spec)
                q_spec = msfilters.add_losses(q_spec, loss_mz_from=10.0, loss_mz_to=2000.0)
                if reference is not None:
                    r_spec = msfilters.add_parent_mass(reference)
                    r_spec = msfilters.add_losses(r_spec, loss_mz_from=10.0, loss_mz_to=2000.0)
                    q_mz, q_int = q_spec.losses.mz, q_spec.losses.intensities
                    r_mz, r_int = r_spec.losses.mz, r_spec.losses.intensities
                else:
                    q_mz, q_int = q_spec.losses.mz, q_spec.losses.intensities
                    r_mz, r_int = np.array([]), np.array([])
            else:
                q_mz, q_int = q_spec.peaks.mz, q_spec.peaks.intensities
                if reference is not None:
                    r_mz, r_int = reference.peaks.mz, reference.peaks.intensities
                else:
                    r_mz, r_int = np.array([]), np.array([])
            if len(q_mz):
                q_int = np.asarray(q_int, dtype=float)
                q_int = q_int / (q_int.max() or 1.0)
                self.axes.vlines(q_mz, 0, q_int, color=c["danger"], lw=0.7, alpha=0.95)
            if len(r_mz):
                r_int = np.asarray(r_int, dtype=float)
                r_int = r_int / (r_int.max() or 1.0)
                self.axes.vlines(r_mz, 0, -r_int, color=c["accent2"], lw=0.7, alpha=0.95)
            self.axes.axhline(0, color=c["stroke2"], lw=0.7)
            self.axes.set_xlabel("m/z", fontsize=8)
            self.axes.set_ylabel("abundance", fontsize=8)
            self.axes.set_ylim(-1.08, 1.08)
            self.axes.grid(False)
        except Exception:
            traceback.print_exc()
            self.axes.text(0.5, 0.5, i18n.tr("cannot_plot"),
                           ha="center", va="center", color=c["faint"],
                           fontsize=9, transform=self.axes.transAxes)
        self.canvas.draw_idle()


class MoleculeView(QtWidgets.QLabel):
    def __init__(self, title: str, parent=None):
        super().__init__(parent)
        self.setMinimumSize(260, 220)
        self.setAlignment(Qt.AlignCenter)
        self.setWordWrap(True)
        self.setStyleSheet("border: 1px solid rgba(90,120,160,.35); border-radius: 10px; background: #ffffff;")
        self._title = title
        self._smiles = ""
        self._pixmap: Optional[QtGui.QPixmap] = None

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self._pixmap is not None and not self._pixmap.isNull():
            self.setPixmap(self._pixmap.scaled(
                self.size(), Qt.KeepAspectRatio, Qt.SmoothTransformation))

    def clear_view(self, message: str | None = None):
        message = message or i18n.tr("no_structure")
        self._pixmap = None
        self.setPixmap(QtGui.QPixmap())
        self.setText(message)
        self.setStyleSheet("border: 1px solid rgba(90,120,160,.35); border-radius: 10px; color: #7c8fa8;")

    def set_molecule(self, smiles: str, highlight: bool = False, partner_smiles: str = ""):
        self._smiles = smiles
        try:
            from rdkit import Chem
            from rdkit.Chem import Draw, rdFMCS

            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                self.clear_view(i18n.tr("invalid_smiles"))
                return
            highlight_atoms = ()
            if highlight and partner_smiles:
                partner = Chem.MolFromSmiles(partner_smiles)
                if partner is not None:
                    mcs = rdFMCS.FindMCS(
                        [mol, partner],
                        bondCompare=rdFMCS.BondCompare.CompareOrderExact,
                        matchValences=True,
                        ringMatchesRingOnly=True,
                    )
                    if mcs.smartsString:
                        pattern = Chem.MolFromSmarts(mcs.smartsString)
                        if pattern is not None:
                            matches = mol.GetSubstructMatches(pattern)
                            if matches:
                                highlight_atoms = tuple(matches[0])
            image = Draw.MolToImage(mol, size=(420, 300), highlightAtoms=highlight_atoms)
            buffer = io.BytesIO()
            image.convert("RGBA").save(buffer, format="PNG")
            pix = QtGui.QPixmap()
            pix.loadFromData(buffer.getvalue(), "PNG")
            self._pixmap = pix
            self.setPixmap(pix.scaled(self.size(), Qt.KeepAspectRatio, Qt.SmoothTransformation))
            self.setStyleSheet("border: 1px solid rgba(90,120,160,.35); border-radius: 10px; background: #ffffff;")
        except Exception:
            traceback.print_exc()
            self.clear_view(i18n.tr("cannot_render"))
