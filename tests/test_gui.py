# -*- coding: utf-8 -*-
"""Headless smoke test for the PyQt desktop GUI."""
from __future__ import annotations

import importlib.util
import os
from pathlib import Path

import pytest


def test_gui_builds_without_assets():
    if importlib.util.find_spec("PyQt5") is None:
        pytest.skip("PyQt5 is not installed")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    if os.name == "nt":
        os.environ.setdefault("QT_QPA_FONTDIR",
                              str(Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"))
    from PyQt5 import QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from deepmass.gui.main_window import MainWindow

    window = MainWindow(load_assets=False, language="en")
    try:
        assert window.candidate_table.columnCount() == 7
        assert window.spectrum_list.count() == 0
        assert window.theme_name in ("dark", "light")
        assert window.db_pill.text() == "Preview mode"
        assert window.language_combo.count() == 2
        assert len(window.mode_buttons) == 2
        assert window.mode == "mechanism"
        assert window.metadata_table.columnCount() == 2
        window._set_mode("legacy")
        window._set_mode("mechanism")
        assert window.agent_language == "en"
        assert window.agent_language_label.text() == "Output: English (follows UI)"
        assert window.specmatching_button.text() == "Run SpecMatching"
        window._change_gui_language(0)
        assert window.db_pill.text() == "预览模式"
        assert window.agent_language == "zh"
        assert window.agent_language_label.text() == "输出语言：中文（跟随界面）"
        assert window.mode_buttons["legacy"].text() == "传统"
        assert window.specmatching_button.text() == "运行 SpecMatching"
        window.grab()  # force a render pass
    finally:
        window.close()
        app.processEvents()
