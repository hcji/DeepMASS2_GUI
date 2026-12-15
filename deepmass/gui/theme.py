# -*- coding: utf-8 -*-
"""Qt stylesheets for the DeepMASS v2.1 desktop GUI."""
from __future__ import annotations

DARK = {
    "bg": "#050b14",
    "bg2": "#081525",
    "panel": "#0c1a2e",
    "panel2": "#11233a",
    "stroke": "#1c3350",
    "stroke2": "#2a4a70",
    "text": "#eaf3ff",
    "muted": "#91a8c7",
    "faint": "#607897",
    "accent": "#3ce1c4",
    "accent2": "#66a9ff",
    "accent3": "#b18cff",
    "ok": "#54e3a1",
    "warn": "#ffc46b",
    "danger": "#ff7d92",
    "selection": "#123b4a",
    "header": "#071221",
}
LIGHT = {
    "bg": "#f3f7fc",
    "bg2": "#e9f1fb",
    "panel": "#ffffff",
    "panel2": "#f4f9ff",
    "stroke": "#d9e4f1",
    "stroke2": "#b9cee4",
    "text": "#0b1a2c",
    "muted": "#5a708c",
    "faint": "#7c8fa8",
    "accent": "#0aa88f",
    "accent2": "#2f75d6",
    "accent3": "#7554c8",
    "ok": "#0c8f61",
    "warn": "#b97910",
    "danger": "#c63c56",
    "selection": "#dff3ef",
    "header": "#ffffff",
}


def palette(theme_name: str = "light"):
    """Application palette so dialogs and item views follow the theme too."""
    from PyQt5 import QtGui
    c = LIGHT if theme_name == "light" else DARK
    palette = QtGui.QPalette()
    palette.setColor(QtGui.QPalette.Window, QtGui.QColor(c["bg"]))
    palette.setColor(QtGui.QPalette.WindowText, QtGui.QColor(c["text"]))
    palette.setColor(QtGui.QPalette.Base, QtGui.QColor(c["bg2"]))
    palette.setColor(QtGui.QPalette.AlternateBase, QtGui.QColor(c["panel2"]))
    palette.setColor(QtGui.QPalette.ToolTipBase, QtGui.QColor(c["panel"]))
    palette.setColor(QtGui.QPalette.ToolTipText, QtGui.QColor(c["text"]))
    palette.setColor(QtGui.QPalette.Text, QtGui.QColor(c["text"]))
    palette.setColor(QtGui.QPalette.Button, QtGui.QColor(c["panel2"]))
    palette.setColor(QtGui.QPalette.ButtonText, QtGui.QColor(c["text"]))
    palette.setColor(QtGui.QPalette.BrightText, QtGui.QColor(c["danger"]))
    palette.setColor(QtGui.QPalette.Highlight, QtGui.QColor(c["accent"]))
    palette.setColor(QtGui.QPalette.HighlightedText, QtGui.QColor("#04111d"))
    for role in (QtGui.QPalette.Text, QtGui.QPalette.ButtonText,
                 QtGui.QPalette.WindowText):
        palette.setColor(QtGui.QPalette.Disabled, role, QtGui.QColor(c["faint"]))
    return palette


def qss(theme: str = "light") -> str:
    c = LIGHT if theme == "light" else DARK
    return f"""
* {{
    font-family: "Microsoft YaHei UI", "Segoe UI", "PingFang SC", sans-serif;
    font-size: 14px;
    color: {c['text']};
}}
QMainWindow, QWidget#Root {{
    background: {c['bg']};
}}
QFrame#Header {{
    background: {c['header']};
    border-bottom: 1px solid {c['stroke']};
}}
QLabel#BrandTitle {{
    font-size: 22px;
    font-weight: 700;
    letter-spacing: 0.2px;
}}
QLabel#BrandSubtitle {{
    color: {c['muted']};
    font-size: 11.5px;
    letter-spacing: 0.4px;
}}
QLabel#SectionTitle {{
    font-size: 15px;
    font-weight: 650;
}}
QLabel#CardTitle {{
    font-size: 16px;
    font-weight: 650;
}}
QLabel#Muted, QLabel.Muted {{
    color: {c['muted']};
    font-size: 12px;
}}
QLabel#Faint {{
    color: {c['faint']};
    font-size: 12.5px;
}}
QLabel#Accent {{
    color: {c['accent']};
    font-weight: 650;
}}
QLabel#Pill {{
    padding: 5px 10px;
    border: 1px solid {c['stroke']};
    border-radius: 11px;
    color: {c['muted']};
    background: {c['panel2']};
    font-size: 12.5px;
}}
QLabel#PillOk {{
    padding: 5px 10px;
    border: 1px solid {c['ok']};
    border-radius: 11px;
    color: {c['ok']};
    background: {c['panel2']};
    font-size: 12.5px;
}}
QLabel#PillWarn {{
    padding: 5px 10px;
    border: 1px solid {c['warn']};
    border-radius: 11px;
    color: {c['warn']};
    background: {c['panel2']};
    font-size: 12.5px;
}}
QFrame#Card, QFrame#Sidebar {{
    background: {c['panel']};
    border: 1px solid {c['stroke']};
    border-radius: 14px;
}}
QFrame#ScoreCard {{
    background: {c['panel2']};
    border: 1px solid {c['stroke']};
    border-radius: 10px;
}}
QFrame#ScoreCard[accent="true"] {{
    border: 1px solid {c['accent']};
}}
QLabel#ScoreLabel {{
    color: {c['faint']};
    font-size: 10.5px;
    letter-spacing: 0.7px;
}}
QLabel#ScoreValue {{
    font-family: "Cascadia Code", Consolas, monospace;
    font-size: 22px;
    font-weight: 650;
}}
QLabel#ScoreValueAccent {{
    font-family: "Cascadia Code", Consolas, monospace;
    font-size: 22px;
    font-weight: 650;
    color: {c['accent']};
}}
QPushButton {{
    border: 1px solid {c['stroke']};
    border-radius: 9px;
    padding: 8px 12px;
    background: {c['panel2']};
    color: {c['text']};
    font-weight: 550;
}}
QPushButton:hover {{
    border-color: {c['stroke2']};
    background: {c['selection']};
}}
QPushButton:pressed {{
    background: {c['stroke']};
}}
QPushButton:disabled {{
    color: {c['faint']};
    background: {c['panel2']};
    border-color: {c['stroke']};
}}
QPushButton#PrimaryButton {{
    border: 0;
    border-radius: 10px;
    padding: 10px 14px;
    font-weight: 700;
    color: #04111d;
    background: {c['accent']};
}}
QPushButton#PrimaryButton:hover {{
    background: {c['accent2']};
}}
QPushButton#PrimaryButton:disabled {{
    color: {c['faint']};
    background: {c['panel2']};
}}
QPushButton#GhostButton {{
    background: transparent;
    border: 1px solid {c['stroke']};
    color: {c['muted']};
    font-weight: 500;
}}
QPushButton#GhostButton:hover {{
    color: {c['text']};
    border-color: {c['stroke2']};
}}
QPushButton#ModeButton {{
    border: 0;
    border-radius: 7px;
    padding: 7px 10px;
    background: transparent;
    color: {c['muted']};
    font-size: 12px;
}}
QPushButton#ModeButton:hover {{
    color: {c['text']};
}}
QPushButton#ModeButton[active="true"] {{
    color: #04111d;
    background: {c['accent']};
    font-weight: 700;
}}
QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox {{
    border: 1px solid {c['stroke']};
    border-radius: 8px;
    padding: 7px 9px;
    background: {c['bg2']};
    selection-background-color: {c['accent']};
    selection-color: #04111d;
}}
QLineEdit:focus, QComboBox:focus {{
    border-color: {c['accent']};
}}
QComboBox::drop-down {{
    border: 0;
    width: 20px;
}}
QComboBox QAbstractItemView {{
    background: {c['panel']};
    border: 1px solid {c['stroke']};
    selection-background-color: {c['selection']};
    outline: 0;
}}
QListWidget {{
    border: 1px solid {c['stroke']};
    border-radius: 9px;
    background: {c['bg2']};
    outline: 0;
    padding: 4px;
}}
QListWidget::item {{
    padding: 7px 8px;
    border-radius: 6px;
}}
QListWidget::item:hover {{
    background: {c['selection']};
}}
QListWidget::item:selected {{
    background: {c['selection']};
    color: {c['text']};
    border-left: 2px solid {c['accent']};
}}
QTableWidget {{
    border: 1px solid {c['stroke']};
    border-radius: 10px;
    background: {c['bg2']};
    gridline-color: {c['stroke']};
    outline: 0;
    alternate-background-color: {c['panel2']};
}}
QTableWidget::item {{
    padding: 5px 6px;
    border-bottom: 1px solid {c['stroke']};
}}
QTableWidget::item:selected {{
    background: {c['selection']};
    color: {c['text']};
}}
QHeaderView::section {{
    background: {c['panel2']};
    color: {c['faint']};
    border: 0;
    border-bottom: 1px solid {c['stroke']};
    padding: 6px 6px;
    font-size: 11px;
    font-weight: 650;
    text-transform: uppercase;
}}
QTableCornerButton::section {{
    background: {c['panel2']};
    border: 0;
}}
QTabWidget::pane {{
    border: 1px solid {c['stroke']};
    border-radius: 10px;
    background: {c['panel']};
    top: -1px;
}}
QTabBar::tab {{
    padding: 8px 13px;
    color: {c['muted']};
    background: transparent;
    border: 0;
    border-bottom: 2px solid transparent;
    font-size: 12.5px;
}}
QTabBar::tab:hover {{
    color: {c['text']};
}}
QTabBar::tab:selected {{
    color: {c['accent']};
    border-bottom: 2px solid {c['accent']};
}}
QGroupBox {{
    border: 1px solid {c['stroke']};
    border-radius: 10px;
    margin-top: 12px;
    padding-top: 8px;
    color: {c['muted']};
}}
QGroupBox::title {{
    subcontrol-origin: margin;
    left: 10px;
    padding: 0 4px;
    color: {c['muted']};
}}
QProgressBar {{
    border: 1px solid {c['stroke']};
    border-radius: 7px;
    background: {c['bg2']};
    text-align: center;
    color: {c['muted']};
    font-size: 11px;
    min-height: 14px;
    max-height: 14px;
}}
QProgressBar::chunk {{
    border-radius: 6px;
    background: {c['accent']};
}}
QSplitter::handle {{
    background: transparent;
    width: 4px;
    height: 4px;
}}
QSplitter::handle:hover {{
    background: {c['stroke']};
}}
QScrollBar:vertical {{
    background: transparent;
    width: 9px;
    margin: 2px;
}}
QScrollBar::handle:vertical {{
    background: {c['stroke2']};
    border-radius: 4px;
    min-height: 24px;
}}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {{
    height: 0;
}}
QScrollBar:horizontal {{
    background: transparent;
    height: 9px;
    margin: 2px;
}}
QScrollBar::handle:horizontal {{
    background: {c['stroke2']};
    border-radius: 4px;
    min-width: 24px;
}}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {{
    width: 0;
}}
QTextBrowser {{
    border: 1px solid {c['stroke']};
    border-radius: 10px;
    background: {c['bg2']};
    padding: 10px;
}}
QStatusBar {{
    background: {c['header']};
    border-top: 1px solid {c['stroke']};
    color: {c['muted']};
    font-size: 12.5px;
}}
QToolTip {{
    background: {c['panel']};
    color: {c['text']};
    border: 1px solid {c['stroke2']};
    padding: 5px;
}}
QFileDialog {{
    background: {c['bg2']};
    color: {c['text']};
}}
QDialog, QMessageBox {{
    background: {c['bg2']};
    color: {c['text']};
}}
QFileDialog QLabel, QFileDialog QCheckBox, QFileDialog QRadioButton {{
    color: {c['text']};
    background: transparent;
}}
QFileDialog QAbstractItemView {{
    background: {c['bg2']};
    color: {c['text']};
    alternate-background-color: {c['panel2']};
    selection-background-color: {c['selection']};
    selection-color: {c['text']};
    outline: 0;
}}
QFileDialog QAbstractItemView::item {{
    color: {c['text']};
    padding: 4px 6px;
}}
QFileDialog QTreeView::branch {{
    background: {c['bg2']};
}}
QFileDialog QTreeView, QFileDialog QListView {{
    background: {c['bg2']};
    color: {c['text']};
    alternate-background-color: {c['panel2']};
    border: 1px solid {c['stroke']};
    selection-background-color: {c['selection']};
    selection-color: {c['text']};
}}
QFileDialog QTreeView::item, QFileDialog QListView::item {{
    color: {c['text']};
    padding: 4px 6px;
}}
QFileDialog QTreeView::item:hover, QFileDialog QListView::item:hover {{
    background: {c['selection']};
}}
QFileDialog QHeaderView::section {{
    background: {c['panel2']};
    color: {c['muted']};
    border: 0;
    border-bottom: 1px solid {c['stroke']};
    padding: 5px 6px;
}}
QFileDialog QLineEdit, QFileDialog QComboBox {{
    background: {c['panel']};
    color: {c['text']};
    border: 1px solid {c['stroke']};
    border-radius: 7px;
    padding: 5px 7px;
}}
QFileDialog QComboBox QAbstractItemView {{
    background: {c['panel']};
    color: {c['text']};
    selection-background-color: {c['selection']};
}}
QFileDialog QPushButton, QFileDialog QToolButton {{
    background: {c['panel2']};
    color: {c['text']};
    border: 1px solid {c['stroke']};
    border-radius: 7px;
    padding: 6px 10px;
}}
QFileDialog QPushButton:hover, QFileDialog QToolButton:hover {{
    background: {c['selection']};
}}
QFileDialog QSplitter::handle {{
    background: {c['stroke']};
}}
"""


