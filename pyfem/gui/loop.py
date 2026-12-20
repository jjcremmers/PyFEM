# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The analysis loop panel of the PyFEM GUI.

PyFEM runs an analysis as a loop: in every step, as long as the analysis is
active, it runs the solver and then each output module of ``outputModules``,
in order. :class:`LoopPanel` draws this loop as a column of cards with an
arrow back to the top, and lets the user change it:

* drag a module from the palette below the loop into it: an output module is
  added where it is dropped, a solver replaces the solver;
* drag an output module to another place in the loop to change the order;
* drag an output module out of the loop onto the palette, click its x or
  press Delete to remove it.

The panel does not change the input file itself: it emits a request, and the
window carries it out on its :class:`~pyfem.gui.project.Project`.
"""

from typing import List, Optional

from PySide6.QtCore import QMimeData, QPoint, QPointF, QRect, QSize, Qt, Signal
from PySide6.QtGui import QColor, QDrag, QFont, QPainter, QPainterPath, QPen, QPolygonF
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QLabel,
    QLayout,
    QListWidget,
    QListWidgetItem,
    QSizePolicy,
    QStyle,
    QStyledItemDelegate,
    QVBoxLayout,
    QWidget,
    QWidgetItem,
)

from pyfem.gui.project import LoopModule, available_output_modules, available_solvers

# The drag-and-drop data of a module: "output:<type>" or "solver:<type>" from
# the palette, "move:<name>" for a module of the loop.
MIME_TYPE = "application/x-pyfem-loop-module"

DESCRIPTIONS = {
    "GraphWriter": "Writes chosen values, such as a load and a displacement, "
                   "as one line per step.",
    "MeshWriter": "Writes the mesh and the results to VTK files (ParaView).",
    "OutputWriter": "Writes a table with the state of all nodes.",
    "HDF5Writer": "Writes the mesh and the results to one HDF5 file.",
    "ContourWriter": "Writes the results at a list of nodes, for example along a line.",
    "DataDump": "Writes the complete state, to restart the analysis from.",
    "ROMSnapshotWriter": "Collects snapshots for a reduced-order model.",
    "LinearSolver": "Solves a linear problem in one step.",
    "NonlinearSolver": "Newton-Raphson solver for quasi-static non-linear problems.",
    "RiksSolver": "Path-following (arc-length) solver.",
    "DissipatedEnergySolver": "Path-following solver controlled by the dissipated energy.",
    "ExplicitSolver": "Explicit time integration of the equations of motion.",
    "StaggeredSolver": "Solves a coupled problem field by field.",
    "DynEigSolver": "Natural frequencies and vibration modes.",
    "BuckEigSolver": "Linear buckling loads and modes.",
    "ReducedOrderSolver": "Newton-Raphson solver on a reduced basis.",
    "ROMBasisBuilder": "Computes a reduced basis from full-order snapshots.",
    "MultiSolver": "Runs several solvers one after the other.",
}

SOLVER_COLOUR = QColor("#2f6db5")
OUTPUT_COLOUR = QColor("#2e8b57")
ARROW_COLOUR = QColor("#7a8a99")

# Item data of a card.
MODULE_ROLE = Qt.UserRole + 10

# Room on the left for the arrow back to the top, and the gap with the arrow
# between two cards.
LOOP_MARGIN = 26
CARD_GAP = 12
CARD_HEIGHT = 50


def _tint(colour: QColor, amount: float) -> QColor:
    """``colour`` mixed with white: 0 is the colour, 1 is white."""
    return QColor.fromRgbF(*(c + (1.0 - c) * amount for c in colour.getRgbF()[:3]))


def _payload(event) -> Optional[str]:
    data = event.mimeData()
    if not data.hasFormat(MIME_TYPE):
        return None
    return bytes(data.data(MIME_TYPE)).decode("utf-8")


def _start_drag(source: QWidget, payload: str, pixmap=None) -> None:
    data = QMimeData()
    data.setData(MIME_TYPE, payload.encode("utf-8"))
    drag = QDrag(source)
    drag.setMimeData(data)
    if pixmap is not None:
        drag.setPixmap(pixmap)
    # The target carries out the change; whatever it reports, the source
    # changes nothing itself.
    drag.exec(Qt.CopyAction | Qt.MoveAction, Qt.CopyAction)


# -- the loop -----------------------------------------------------------------


class _CardDelegate(QStyledItemDelegate):
    """Draws a module of the loop as a card, with an arrow from the card
    above."""

    def sizeHint(self, option, index):
        return QSize(200, CARD_HEIGHT + CARD_GAP)

    @staticmethod
    def card_rect(rect: QRect) -> QRect:
        return rect.adjusted(LOOP_MARGIN, CARD_GAP, -4, 0)

    @staticmethod
    def close_rect(rect: QRect) -> QRect:
        card = _CardDelegate.card_rect(rect)
        return QRect(card.right() - 22, card.top() + 4, 18, 18)

    def paint(self, painter: QPainter, option, index) -> None:
        module: LoopModule = index.data(MODULE_ROLE)
        if module is None:
            return
        painter.save()
        painter.setRenderHint(QPainter.Antialiasing)
        card = self.card_rect(option.rect)
        colour = SOLVER_COLOUR if module.role == "solver" else OUTPUT_COLOUR

        # The arrow from the card above.
        if index.row() > 0:
            x = card.center().x()
            painter.setPen(QPen(ARROW_COLOUR, 1.4))
            painter.drawLine(x, option.rect.top() + 1, x, card.top() - 2)
            _arrow_head(painter, QPointF(x, card.top() - 1), "down")

        selected = bool(option.state & QStyle.State_Selected)
        painter.setPen(QPen(colour if selected else _tint(colour, 0.55),
                            2.0 if selected else 1.0))
        painter.setBrush(_tint(colour, 0.9))
        painter.drawRoundedRect(card.adjusted(0, 0, -1, -1), 6, 6)
        painter.fillRect(QRect(card.left() + 1, card.top() + 6, 4, card.height() - 12), colour)

        text = card.adjusted(12, 5, -28, -5)
        title = QFont(option.font)
        title.setBold(True)
        painter.setFont(title)
        painter.setPen(QColor("#1d3143"))
        role = "Solver" if module.role == "solver" else "Output"
        painter.drawText(text, Qt.AlignLeft | Qt.AlignTop,
                         painter.fontMetrics().elidedText(
                             f"{module.type}", Qt.ElideRight, text.width()))
        painter.setFont(option.font)
        painter.setPen(QColor("#53657a"))
        second = f"{role}: {module.name}"
        if module.details:
            second += f"  ({module.details})"
        painter.drawText(text, Qt.AlignLeft | Qt.AlignBottom,
                         painter.fontMetrics().elidedText(second, Qt.ElideRight, text.width()))

        if module.role == "output" and getattr(self.parent(), "editable", True):
            close = self.close_rect(option.rect)
            painter.setPen(QPen(QColor("#7b8794"), 1.6))
            painter.drawLine(close.adjusted(5, 5, -5, -5).topLeft(),
                             close.adjusted(5, 5, -5, -5).bottomRight())
            painter.drawLine(close.adjusted(5, 5, -5, -5).topRight(),
                             close.adjusted(5, 5, -5, -5).bottomLeft())
        painter.restore()


def _arrow_head(painter: QPainter, tip: QPointF, direction: str, size: float = 5.0) -> None:
    dx, dy = {"down": (0, -1), "right": (-1, 0), "up": (0, 1)}[direction]
    back = QPointF(tip.x() + dx * size * 1.4, tip.y() + dy * size * 1.4)
    side = QPointF(-dy * size * 0.8, dx * size * 0.8)
    painter.save()
    painter.setBrush(painter.pen().color())
    painter.drawPolygon(QPolygonF([tip, back + side, back - side]))
    painter.restore()


class LoopList(QListWidget):
    """The modules of the loop, as cards, with drag and drop."""

    add_requested = Signal(str, int)       # output module type, position
    move_requested = Signal(str, int)      # module name, new position
    remove_requested = Signal(str)         # module name
    solver_requested = Signal(str)         # solver type

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setItemDelegate(_CardDelegate(self))
        self.setSelectionMode(QAbstractItemView.SingleSelection)
        self.setDragEnabled(True)
        self.setAcceptDrops(True)
        self.setDragDropMode(QAbstractItemView.DragDrop)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setFrameShape(QListWidget.NoFrame)
        self.setMouseTracking(True)
        self.setStyleSheet("QListWidget { background: transparent; border: none; }")
        self._drop_row: Optional[int] = None
        self.modules: List[LoopModule] = []
        self.editable = True

    # -- contents ---------------------------------------------------------------

    def set_modules(self, modules: List[LoopModule]) -> None:
        self.modules = list(modules)
        self.clear()
        for module in modules:
            item = QListWidgetItem(module.name)
            item.setData(MODULE_ROLE, module)
            tip = DESCRIPTIONS.get(module.type, "")
            if module.details:
                tip += f"\n{module.details}"
            if module.role == "output":
                tip += "\nDrag to change the order; drag out, click x or press Delete to remove."
            else:
                tip += "\nDrop a solver from the palette here to replace it."
            item.setToolTip(tip.strip())
            flags = Qt.ItemIsEnabled | Qt.ItemIsSelectable
            if module.role == "output":
                flags |= Qt.ItemIsDragEnabled
            item.setFlags(flags)
            self.addItem(item)
        height = max(len(modules), 1) * (CARD_HEIGHT + CARD_GAP) + CARD_GAP
        self.setFixedHeight(height)

    @property
    def solver_rows(self) -> int:
        """The number of rows above the output modules (the solver)."""
        return sum(1 for m in self.modules if m.role == "solver")

    def module_at(self, row: int) -> Optional[LoopModule]:
        return self.modules[row] if 0 <= row < len(self.modules) else None

    # -- dropping ---------------------------------------------------------------

    def drop_row(self, pos: QPoint) -> int:
        """The row before which a module dropped at ``pos`` is placed."""
        item = self.itemAt(pos)
        if item is None:
            row = self.count()
        else:
            row = self.row(item)
            if pos.y() >= self.visualItemRect(item).center().y():
                row += 1
        return max(row, self.solver_rows)

    def handle_drop(self, payload: str, row: int) -> bool:
        """Carry out a drop of ``payload`` before ``row``; False when the
        payload is not something the loop takes."""
        kind, _, value = payload.partition(":")
        index = row - self.solver_rows
        if kind == "output":
            self.add_requested.emit(value, index)
        elif kind == "solver":
            self.solver_requested.emit(value)
        elif kind == "move":
            names = [m.name for m in self.modules if m.role == "output"]
            if value not in names:
                return False
            if names.index(value) < index:
                index -= 1
            if names.index(value) != index:
                self.move_requested.emit(value, index)
        else:
            return False
        return True

    def mimeTypes(self):
        return [MIME_TYPE]

    def startDrag(self, supported_actions) -> None:
        item = self.currentItem()
        module = item.data(MODULE_ROLE) if item is not None else None
        if module is None or module.role != "output":
            return
        rect = self.visualItemRect(item)
        pixmap = self.viewport().grab(_CardDelegate.card_rect(rect))
        _start_drag(self, f"move:{module.name}", pixmap)

    def dragEnterEvent(self, event) -> None:
        if _payload(event) is not None:
            event.acceptProposedAction()
        else:
            event.ignore()

    def dragMoveEvent(self, event) -> None:
        payload = _payload(event)
        if payload is None:
            event.ignore()
            return
        self._drop_row = None if payload.startswith("solver:") else self.drop_row(
            event.position().toPoint())
        self.viewport().update()
        event.acceptProposedAction()

    def dragLeaveEvent(self, event) -> None:
        self._drop_row = None
        self.viewport().update()

    def dropEvent(self, event) -> None:
        payload = _payload(event)
        row = self.drop_row(event.position().toPoint())
        self._drop_row = None
        self.viewport().update()
        if payload is not None and self.handle_drop(payload, row):
            event.setDropAction(Qt.CopyAction)
            event.accept()
        else:
            event.ignore()

    # -- removing ---------------------------------------------------------------

    def mouseReleaseEvent(self, event) -> None:
        pos = event.position().toPoint()
        item = self.itemAt(pos)
        if item is not None and event.button() == Qt.LeftButton and self.editable:
            module = item.data(MODULE_ROLE)
            if module.role == "output" and _CardDelegate.close_rect(
                    self.visualItemRect(item)).contains(pos):
                self.remove_requested.emit(module.name)
                return
        super().mouseReleaseEvent(event)

    def keyPressEvent(self, event) -> None:
        if event.key() in (Qt.Key_Delete, Qt.Key_Backspace) and self.editable:
            module = self.module_at(self.currentRow())
            if module is not None and module.role == "output":
                self.remove_requested.emit(module.name)
                return
        super().keyPressEvent(event)

    # -- drawing ----------------------------------------------------------------

    def paintEvent(self, event) -> None:
        super().paintEvent(event)
        if self.count() == 0:
            return
        painter = QPainter(self.viewport())
        painter.setRenderHint(QPainter.Antialiasing)

        # The arrow from the last module back to the first: the loop.
        first = _CardDelegate.card_rect(self.visualItemRect(self.item(0)))
        last = _CardDelegate.card_rect(self.visualItemRect(self.item(self.count() - 1)))
        x = LOOP_MARGIN / 2
        y_top = first.top() + 14
        y_bottom = last.bottom() - 14 if self.count() > 1 else first.bottom() - 6
        painter.setPen(QPen(ARROW_COLOUR, 1.4))
        path = QPainterPath(QPointF(last.left(), y_bottom))
        path.lineTo(x + 6, y_bottom)
        path.quadTo(x, y_bottom, x, y_bottom - 6)
        path.lineTo(x, y_top + 6)
        path.quadTo(x, y_top, x + 6, y_top)
        path.lineTo(first.left() - 2, y_top)
        painter.drawPath(path)
        _arrow_head(painter, QPointF(first.left() - 1, y_top), "right")

        # Where a dragged module will go.
        if self._drop_row is not None:
            if self._drop_row < self.count():
                y = self.visualItemRect(self.item(self._drop_row)).top() + CARD_GAP / 2
            else:
                y = last.bottom() + CARD_GAP / 2
            painter.setPen(QPen(OUTPUT_COLOUR, 2.5))
            painter.drawLine(QPointF(LOOP_MARGIN, y), QPointF(self.viewport().width() - 4, y))
        painter.end()


# -- the palette --------------------------------------------------------------


class _FlowLayout(QLayout):
    """Places widgets in rows, like words in a paragraph."""

    def __init__(self, parent=None, spacing: int = 4):
        super().__init__(parent)
        self._items = []
        self.setSpacing(spacing)
        self.setContentsMargins(0, 0, 0, 0)

    def addItem(self, item) -> None:
        self._items.append(item)

    def addWidget(self, widget) -> None:
        self.addChildWidget(widget)
        self.addItem(QWidgetItem(widget))

    def count(self) -> int:
        return len(self._items)

    def itemAt(self, index):
        return self._items[index] if 0 <= index < len(self._items) else None

    def takeAt(self, index):
        return self._items.pop(index) if 0 <= index < len(self._items) else None

    def expandingDirections(self):
        return Qt.Orientation(0)

    def hasHeightForWidth(self) -> bool:
        return True

    def heightForWidth(self, width: int) -> int:
        return self._place(QRect(0, 0, width, 0), move=False)

    def setGeometry(self, rect: QRect) -> None:
        super().setGeometry(rect)
        self._place(rect, move=True)

    def sizeHint(self) -> QSize:
        return self.minimumSize()

    def minimumSize(self) -> QSize:
        size = QSize()
        for item in self._items:
            size = size.expandedTo(item.minimumSize())
        return size

    def _place(self, rect: QRect, move: bool) -> int:
        x, y, line = rect.x(), rect.y(), 0
        for item in self._items:
            hint = item.sizeHint()
            if x + hint.width() > rect.right() + 1 and line > 0:
                x, y, line = rect.x(), y + line + self.spacing(), 0
            if move:
                item.setGeometry(QRect(QPoint(x, y), hint))
            x += hint.width() + self.spacing()
            line = max(line, hint.height())
        return y + line - rect.y()


class _Chip(QLabel):
    """A module of the palette: drag it into the loop, or double-click it."""

    def __init__(self, kind: str, module_type: str, palette: "ModulePalette"):
        super().__init__(module_type)
        self.payload = f"{kind}:{module_type}"
        self._palette = palette
        self._press: Optional[QPoint] = None
        colour = SOLVER_COLOUR if kind == "solver" else OUTPUT_COLOUR
        self.setObjectName("loopChip")
        self.setStyleSheet(
            f"#loopChip {{ background: {_tint(colour, 0.9).name()};"
            f" border: 1px solid {_tint(colour, 0.55).name()}; border-radius: 9px;"
            f" padding: 2px 8px; color: #1d3143; }}"
            f"#loopChip:hover {{ border-color: {colour.name()}; }}")
        where = "to replace the solver" if kind == "solver" else "to add it"
        self.setToolTip(f"{DESCRIPTIONS.get(module_type, module_type)}\n"
                        f"Drag into the loop, or double-click, {where}.")
        self.setCursor(Qt.OpenHandCursor)

    def mousePressEvent(self, event) -> None:
        if event.button() == Qt.LeftButton:
            self._press = event.position().toPoint()

    def mouseMoveEvent(self, event) -> None:
        if self._press is None:
            return
        if (event.position().toPoint() - self._press).manhattanLength() < \
                QApplication.startDragDistance():
            return
        self._press = None
        _start_drag(self, self.payload, self.grab())

    def mouseReleaseEvent(self, event) -> None:
        self._press = None

    def mouseDoubleClickEvent(self, event) -> None:
        self._palette.chosen.emit(self.payload)


class ModulePalette(QWidget):
    """The modules that can be put in the loop. Dropping a module of the
    loop here removes it from the loop."""

    chosen = Signal(str)             # payload of a double-clicked module
    remove_requested = Signal(str)   # name of a module dragged out of the loop

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setAcceptDrops(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        self.chips = []
        for title, kind, names in (("Output modules", "output", available_output_modules()),
                                   ("Solvers", "solver", available_solvers())):
            label = QLabel(title)
            label.setStyleSheet("color: #53657a; font-weight: 600;")
            layout.addWidget(label)
            row = QWidget()
            flow = _FlowLayout(row)
            for name in names:
                chip = _Chip(kind, name, self)
                flow.addWidget(chip)
                self.chips.append(chip)
            row.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)
            layout.addWidget(row)

    def dragEnterEvent(self, event) -> None:
        payload = _payload(event)
        if payload is not None and payload.startswith("move:"):
            event.acceptProposedAction()
        else:
            event.ignore()

    dragMoveEvent = dragEnterEvent

    def dropEvent(self, event) -> None:
        payload = _payload(event)
        if payload is not None and payload.startswith("move:"):
            self.remove_requested.emit(payload.partition(":")[2])
            event.setDropAction(Qt.CopyAction)
            event.accept()


# -- the panel ----------------------------------------------------------------


class LoopPanel(QWidget):
    """The loop with its palette, and a line that explains it."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        self.caption = QLabel("Every step, while the analysis is active:")
        self.caption.setWordWrap(True)
        self.caption.setStyleSheet("color: #53657a;")
        self.loop = LoopList()
        self.message = QLabel()
        self.message.setWordWrap(True)
        self.message.setStyleSheet("color: #8a5a00;")
        self.palette = ModulePalette()
        hint = QLabel("Drag a module into the loop. Drag a module out of the loop, "
                      "click its x or press Delete to remove it.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color: #7b8794; font-size: 11px;")
        for widget in (self.caption, self.loop, self.message, self.palette, hint):
            layout.addWidget(widget)
        self.palette.remove_requested.connect(self.loop.remove_requested)

    def set_modules(self, modules: List[LoopModule], message: str = "") -> None:
        """Show ``modules``; ``message`` explains why the loop cannot be
        changed, if it cannot."""
        self.loop.set_modules(modules)
        self.message.setText(message)
        self.message.setVisible(bool(message))
        editable = not message
        self.loop.editable = editable
        self.loop.setAcceptDrops(editable)
        self.loop.setDragEnabled(editable)
        self.palette.setEnabled(editable)
