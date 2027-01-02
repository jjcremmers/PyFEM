# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The Windows look of the PyFEM GUI.

On Windows, Qt draws the real controls of the system (its style "windows11",
or "windowsvista" on Windows 10), and :func:`apply_style` only adds the
headings and panels of PyFEM itself. Qt does not have these styles on other
systems. There, a style sheet on top of the style "Fusion" imitates Windows 11.

Text uses Segoe UI and icons come from the icon font of Windows. PyFEM may
not distribute these fonts: in WSL they are read from the Windows that it
runs on, and elsewhere similar fonts and the icons of Qt are used.
"""

import sys
from pathlib import Path
from typing import Optional

from PySide6.QtCore import QRect, Qt
from PySide6.QtGui import (QColor, QFont, QFontDatabase, QIcon, QPainter, QPalette,
                           QPixmap)
from PySide6.QtWidgets import QApplication, QStyle

ICONS = Path(__file__).resolve().parent / "icons"
WSL_FONTS = Path("/mnt/c/Windows/Fonts")
FONT_FILES = ("segoeui.ttf", "segoeuib.ttf", "segoeuii.ttf", "seguisb.ttf",
              "SegoeIcons.ttf", "segmdl2.ttf", "consola.ttf", "consolab.ttf")
TEXT_FONTS = ["Segoe UI", "Selawik", "Inter", "Open Sans", "Noto Sans"]
CODE_FONTS = ["Consolas", "Cascadia Mono", "DejaVu Sans Mono", "Courier New"]
# The icon fonts of Windows 11 and 10, with the same characters.
ICON_FONTS = ["Segoe Fluent Icons", "Segoe MDL2 Assets"]

# The colours of the light theme of Windows 11.
ACCENT = "#0067c0"
TEXT = "#1b1b1b"
SECONDARY = "#5d5d5d"
ERROR = "#c42b1c"
WARNING = "#9d5d00"
WINDOW = "#f3f3f3"

# The character in the icon font, and the icon of Qt when there is no such font.
_GLYPHS = {
    "new": ("\ue7c3", QStyle.StandardPixmap.SP_FileIcon),
    "open": ("\ue838", QStyle.StandardPixmap.SP_DialogOpenButton),
    "save": ("\ue74e", QStyle.StandardPixmap.SP_DialogSaveButton),
    "run": ("\ue768", QStyle.StandardPixmap.SP_MediaPlay),
    "stop": ("\ue71a", QStyle.StandardPixmap.SP_MediaStop),
    "undo": ("\ue7a7", QStyle.StandardPixmap.SP_ArrowBack),
    "redo": ("\ue7a6", QStyle.StandardPixmap.SP_ArrowForward),
    "mesh": ("\ue80a", QStyle.StandardPixmap.SP_FileDialogListView),
    "edit": ("\ue70f", QStyle.StandardPixmap.SP_FileDialogDetailedView),
    "chart": ("\ue9d2", QStyle.StandardPixmap.SP_FileDialogContentsView),
    "report": ("\ue9f9", QStyle.StandardPixmap.SP_FileDialogInfoView),
    "messages": ("\ue8bd", QStyle.StandardPixmap.SP_MessageBoxInformation),
    "import": ("\ue8b5", QStyle.StandardPixmap.SP_ArrowDown),
}
_ICON_COLOURS = {"run": "#0f7b0f", "stop": ERROR}


def _family(candidates) -> Optional[str]:
    available = set(QFontDatabase.families())
    return next((name for name in candidates if name in available), None)


def code_font() -> QFont:
    """The font of the input file and of the messages."""
    font = QFont(_family(CODE_FONTS) or "monospace", 10)
    font.setStyleHint(QFont.StyleHint.Monospace)
    return font


def icon(name: str) -> QIcon:
    """An icon of Windows, or a similar one of Qt without the font for it."""
    character, standard = _GLYPHS[name]
    family = _family(ICON_FONTS)
    if family is None:
        return QApplication.style().standardIcon(standard)
    result = QIcon()
    for mode, colour in ((QIcon.Mode.Normal, _ICON_COLOURS.get(name, TEXT)),
                         (QIcon.Mode.Disabled, "#a0a0a0")):
        for size in (16, 20, 24, 32, 48, 64):
            pixmap = QPixmap(size, size)
            pixmap.fill(Qt.GlobalColor.transparent)
            painter = QPainter(pixmap)
            painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
            font = QFont(family)
            font.setPixelSize(size)
            painter.setFont(font)
            painter.setPen(QColor(colour))
            painter.drawText(QRect(0, 0, size, size), Qt.AlignmentFlag.AlignCenter, character)
            painter.end()
            result.addPixmap(pixmap, mode)
    return result


def apply_style(app: QApplication) -> None:
    """Give all windows of the application the look of Windows."""
    hints = app.styleHints()
    if hasattr(hints, "setColorScheme"):  # Qt 6.8; the drawings of PyFEM are light
        hints.setColorScheme(Qt.ColorScheme.Light)
    # Ask before setting a style sheet: the style has no name after that.
    if sys.platform == "win32" and app.style().name().startswith("windows"):
        app.setStyleSheet(_OWN_PARTS)
        return
    if _family(TEXT_FONTS[:1]) is None and WSL_FONTS.is_dir():
        for name in FONT_FILES:
            if (WSL_FONTS / name).is_file():
                QFontDatabase.addApplicationFont(str(WSL_FONTS / name))
    app.setStyle("Fusion")
    app.setPalette(_palette())
    family = _family(TEXT_FONTS)
    if family is not None:
        app.setFont(QFont(family, 9))
    app.setStyleSheet(_WINDOWS_11.replace("ICONS", ICONS.as_posix()) + _OWN_PARTS)


def _palette() -> QPalette:
    palette = QPalette()
    role = QPalette.ColorRole
    for name, colour in (
        (role.Window, WINDOW), (role.WindowText, TEXT), (role.Base, "#ffffff"),
        (role.AlternateBase, "#f9f9f9"), (role.Text, TEXT), (role.Button, "#fdfdfd"),
        (role.ButtonText, TEXT), (role.Highlight, ACCENT),
        (role.HighlightedText, "#ffffff"), (role.Link, ACCENT),
        (role.ToolTipBase, "#f9f9f9"), (role.ToolTipText, TEXT),
        (role.PlaceholderText, "#767676"),
    ):
        palette.setColor(name, QColor(colour))
    for name in (role.WindowText, role.Text, role.ButtonText):
        palette.setColor(QPalette.ColorGroup.Disabled, name, QColor("#a0a0a0"))
    return palette


# The parts that Windows does not have: the panels and headings of PyFEM.
_OWN_PARTS = """
#panelFrame { background: #ffffff; border: 1px solid #e5e5e5; border-radius: 8px; }
#panelTitle { font-size: 14px; font-weight: 600; padding-bottom: 2px; }
#workspaceHeader { font-size: 16px; font-weight: 600; padding: 4px 0 2px 2px; }
QGroupBox { background: #fbfbfb; border: 1px solid #e5e5e5; border-radius: 6px;
            margin-top: 22px; padding: 8px 6px 6px 6px; font-weight: 600; }
QGroupBox::title { subcontrol-origin: margin; subcontrol-position: top left;
                   left: 2px; padding: 2px 0; }
"""

_WINDOWS_11 = """
QDialogButtonBox { dialogbuttonbox-buttons-have-icons: 0; }
QMainWindow, QDialog, QMessageBox { background: #f3f3f3; }
QToolTip { background: #f9f9f9; color: #1b1b1b; border: 1px solid #d9d9d9; padding: 4px; }

QMenuBar { background: #f3f3f3; padding: 2px; }
QMenuBar::item { background: transparent; padding: 5px 10px; border-radius: 4px; }
QMenuBar::item:selected { background: #e9e9e9; }
QMenu { background: #f9f9f9; border: 1px solid #d9d9d9; padding: 4px; }
QMenu::item { padding: 6px 28px 6px 28px; border-radius: 4px; }
QMenu::item:selected { background: #ebebeb; color: #1b1b1b; }
QMenu::item:disabled { color: #a0a0a0; }
QMenu::separator { height: 1px; background: #e5e5e5; margin: 4px 0; }
QStatusBar { background: #f3f3f3; }
QStatusBar::item { border: none; }

QToolBar { background: #f3f3f3; border: none; border-bottom: 1px solid #e5e5e5;
           padding: 3px; spacing: 2px; }
QToolBar::separator { background: #d9d9d9; width: 1px; margin: 5px 2px; }
QToolButton { background: transparent; border: 1px solid transparent;
              border-radius: 4px; padding: 5px 7px; }
QToolButton:hover { background: #e9e9e9; }
QToolButton:pressed { background: #ededed; color: #5d5d5d; }
QToolButton:checked { background: #e0e0e0; border-color: #d6d6d6; }
QToolButton:disabled { color: #a0a0a0; }

QPushButton { background: #fdfdfd; border: 1px solid #d3d3d3; border-bottom-color: #bababa;
              border-radius: 4px; padding: 5px 12px; min-height: 16px; }
QPushButton:hover { background: #f6f6f6; }
QPushButton:pressed { background: #f0f0f0; color: #5d5d5d; }
QPushButton:default { background: #0067c0; color: #ffffff; border-color: #0067c0;
                      border-bottom-color: #003e73; }
QPushButton:default:hover { background: #1975c5; }
QPushButton:disabled { background: #f5f5f5; color: #a0a0a0; border-color: #e5e5e5; }

QLineEdit, QAbstractSpinBox, QComboBox {
    background: #ffffff; border: 1px solid #e0e0e0; border-bottom-color: #868686;
    border-radius: 4px; padding: 3px 6px; min-height: 18px;
    selection-background-color: #0067c0; selection-color: #ffffff; }
QLineEdit:hover, QAbstractSpinBox:hover, QComboBox:hover { background: #f9f9f9; }
QLineEdit:focus, QAbstractSpinBox:focus { background: #ffffff;
    border-bottom: 2px solid #0067c0; padding-bottom: 2px; }
QLineEdit:disabled, QAbstractSpinBox:disabled, QComboBox:disabled {
    background: #f5f5f5; color: #a0a0a0; border-color: #e5e5e5; }
QLineEdit:read-only { background: #f9f9f9; }
QComboBox { border-color: #d3d3d3; border-bottom-color: #bababa; }
QComboBox::drop-down { border: none; width: 22px; }
QComboBox::down-arrow { image: url("ICONS/chevron-down.svg"); width: 16px; height: 16px; }
QComboBox QAbstractItemView { background: #f9f9f9; border: 1px solid #d9d9d9; outline: none;
    selection-background-color: #ebebeb; selection-color: #1b1b1b; }
QAbstractSpinBox { padding-right: 20px; }
QAbstractSpinBox::up-button, QAbstractSpinBox::down-button { border: none; width: 18px; }
QAbstractSpinBox::up-arrow { image: url("ICONS/chevron-up.svg"); width: 14px; height: 14px; }
QAbstractSpinBox::down-arrow { image: url("ICONS/chevron-down.svg"); width: 14px; height: 14px; }

QCheckBox::indicator { width: 16px; height: 16px; border: 1px solid #868686;
                       border-radius: 4px; background: #f9f9f9; }
QCheckBox::indicator:checked { background: #0067c0; border-color: #0067c0;
                               image: url("ICONS/check.svg"); }
QRadioButton::indicator { width: 10px; height: 10px; border: 4px solid #ffffff;
                          border-radius: 9px; background: #ffffff; }
QRadioButton::indicator:unchecked { width: 16px; height: 16px; border: 1px solid #868686;
                                    background: #f9f9f9; }
QRadioButton::indicator:checked { border-color: #0067c0; }
QRadioButton::indicator:disabled { border-color: #c8c8c8; }

QTreeView, QListView, QTableView, QPlainTextEdit, QTextEdit {
    background: #ffffff; border: 1px solid #e5e5e5; border-radius: 4px;
    selection-background-color: #0067c0; selection-color: #ffffff; }
QTreeView, QListView { outline: none; show-decoration-selected: 1; }
QTreeView::item { min-height: 24px; border: none; }
QTreeView::item:hover, QTreeView::branch:hover { background: #f5f5f5; }
QTreeView::item:selected, QTreeView::branch:selected { background: #e5f1fb; color: #1b1b1b; }
QTreeView::branch:has-children:closed { image: url("ICONS/chevron-right.svg"); }
QTreeView::branch:has-children:open { image: url("ICONS/chevron-down.svg"); }
QHeaderView::section { background: #ffffff; border: none; border-bottom: 1px solid #e5e5e5;
                       border-right: 1px solid #e5e5e5; padding: 4px 6px; }

QTabWidget::pane { border: none; border-top: 1px solid #e5e5e5; }
QTabBar { qproperty-drawBase: 0; }
QTabBar::tab { background: transparent; color: #5d5d5d; padding: 7px 14px 5px 14px;
               border: none; border-bottom: 3px solid transparent; }
QTabBar::tab:hover { color: #1b1b1b; background: #ebebeb; }
QTabBar::tab:selected { color: #1b1b1b; border-bottom-color: #0067c0; }

QScrollArea { background: transparent; border: none; }
QScrollBar:vertical { background: transparent; width: 12px; margin: 0; }
QScrollBar:horizontal { background: transparent; height: 12px; margin: 0; }
QScrollBar::handle { background: #b9b9b9; border-radius: 3px; margin: 3px; }
QScrollBar::handle:hover { background: #8a8a8a; }
QScrollBar::handle:vertical { min-height: 30px; }
QScrollBar::handle:horizontal { min-width: 30px; }
QScrollBar::add-line, QScrollBar::sub-line { width: 0; height: 0; }
QScrollBar::add-page, QScrollBar::sub-page { background: transparent; }
QSlider::groove:horizontal { height: 4px; background: #c4c4c4; border-radius: 2px; }
QSlider::sub-page:horizontal { background: #0067c0; border-radius: 2px; }
QSlider::sub-page:horizontal:disabled { background: #c4c4c4; }
QSlider::handle:horizontal { width: 10px; height: 10px; margin: -7px 0; border-radius: 9px;
                             border: 4px solid #ffffff; background: #0067c0; }
QSlider::handle:horizontal:disabled { background: #a0a0a0; }
QProgressBar { background: #d9d9d9; border: none; border-radius: 2px; max-height: 4px; }
QProgressBar::chunk { background: #0067c0; border-radius: 2px; }
QSplitter::handle { background: transparent; }
QDockWidget { font-weight: 600; }
QDockWidget::title { background: #f3f3f3; padding: 6px; }
"""
