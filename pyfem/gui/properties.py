# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The properties panel of the PyFEM GUI: a form with the parameters of the
part of the model that is selected (an element group, a material, the
solver, an output module, ...).

The form is built from the parameter declaration of the class of the part
(:mod:`pyfem.util.parameters`): a field per parameter, with its default,
its unit and a check of its value. A class that does not declare its
parameters yet gets a field for each key that is in the input file.

The panel does not change the input file itself: it emits a request, and the
window carries it out on its :class:`~pyfem.gui.project.Project`.
"""

from typing import Dict, List, Optional, Sequence, Tuple

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QFormLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from pyfem.gui.mesh import NodeTable
from pyfem.gui.project import Component, Project, _types_in, PACKAGES
from pyfem.util.fileParser import parseText
from pyfem.util.parameters import (
    Parameter,
    declares_parameters,
    format_value,
    parameters_of,
    summary_of,
)

ERROR_STYLE = "border: 1px solid #c0392b; background: #fdecea;"
NOTE_STYLE = "color: #53657a;"


def parse_value(text: str):
    """The value of ``text`` as PyFEM reads it from an input file."""
    return getattr(parseText(f"x = {text};"), "x")


def value_text(parameter: Parameter, text: str) -> Optional[str]:
    """The input-file text for what the user typed in the field of
    ``parameter``; None for an empty field (the default)."""
    text = text.strip()
    if not text:
        return None
    if parameter.kind == "str":
        return format_value(text.strip('"'))
    if parameter.kind == "list":
        items = [item.strip().strip('"') for item in text.strip("[]").split(",") if item.strip()]
        values = []
        for item in items:
            try:
                values.append(int(item) if item.lstrip("-").isdigit() else float(item))
            except ValueError:
                values.append(item)
        return format_value(values)
    return text


def shown_text(parameter: Optional[Parameter], text: Optional[str]) -> str:
    """How a value from the input file is shown in its field."""
    if text is None:
        return ""
    if parameter is not None and parameter.kind == "str":
        return text.strip().strip('"')
    if parameter is not None and parameter.kind == "list":
        return text.strip().strip("[]").replace('"', "").strip()
    return text


_UNREADABLE = object()


def _kind_problem(parameter: Parameter, value) -> Optional[str]:
    """A message when ``value`` is not of the kind of ``parameter``."""
    if value is _UNREADABLE:
        return f"{parameter.name}: this cannot be read"
    number = isinstance(value, (int, float)) and not isinstance(value, bool)
    if parameter.kind in ("float", "int") and not number:
        return f"{parameter.name} must be a number"
    if parameter.kind == "int" and int(value) != value:
        return f"{parameter.name} must be a whole number"
    if parameter.kind == "bool" and not isinstance(value, bool):
        return f"{parameter.name} must be true or false"
    return None


class PropertiesPanel(QWidget):
    """The form of the selected part of the model."""

    value_changed = Signal(tuple, str, str)    # path, key, value as in the file
    value_removed = Signal(tuple, str)         # path, key
    type_changed = Signal(tuple, str)          # path, new type
    component_requested = Signal(tuple)        # path of a part to select

    def __init__(self, parent=None):
        super().__init__(parent)
        self.layout_ = QVBoxLayout(self)
        self.layout_.setContentsMargins(0, 0, 0, 0)
        self.layout_.setSpacing(6)

        self.title = QLabel()
        self.title.setStyleSheet("font-weight: 700; font-size: 13px; color: #1e3247;")
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.summary.setStyleSheet(NOTE_STYLE)
        self.type_box = QComboBox()
        self.type_box.setToolTip("The class of this part. Changing it keeps the other keys.")
        self.type_box.activated.connect(self._type_chosen)
        self.form_host = QWidget()
        self.form = QFormLayout(self.form_host)
        self.form.setContentsMargins(0, 0, 0, 0)
        self.form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Node", "DOF", "Value"])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.message = QLabel()
        self.message.setWordWrap(True)
        self.message.setStyleSheet("color: #c0392b;")
        self.note = QLabel()
        self.note.setWordWrap(True)
        self.note.setStyleSheet("color: #7b8794; font-size: 11px;")
        for widget in (self.title, self.summary, self.type_box, self.form_host,
                       self.table, self.message, self.note):
            self.layout_.addWidget(widget)

        self.path: Optional[Tuple[str, ...]] = None
        self.type_name: Optional[str] = None
        self.field_names: Tuple[str, ...] = ()
        self.editors: Dict[str, QWidget] = {}
        self.parameters: Dict[str, Optional[Parameter]] = {}
        self.show_nothing()

    # -- what is shown ----------------------------------------------------------

    def _clear(self) -> None:
        while self.form.rowCount():
            self.form.removeRow(0)
        self.editors, self.parameters = {}, {}
        self.path = self.type_name = self.failure_name = None
        self.field_names = ()
        self.strict = False
        self.message.clear()
        for widget in (self.summary, self.type_box, self.form_host, self.table,
                       self.message, self.note):
            widget.hide()

    def show_nothing(self, text: str = "Select a part of the model on the left.") -> None:
        self._clear()
        self.title.setText("No selection")
        self.note.setText(text)
        self.note.show()

    def show_text(self, title: str, text: str) -> None:
        self._clear()
        self.title.setText(title)
        self.summary.setText(text)
        self.summary.show()

    def show_table(self, table: NodeTable, mesh_file: str) -> None:
        """Show the entries of a section of the mesh file."""
        self._clear()
        self.title.setText(table.title)
        self.summary.setText(f"<{table.section}> in {mesh_file}: {len(table.entries)} entries.")
        self.summary.show()
        self.table.setRowCount(len(table.entries))
        for row, (dof, node, value) in enumerate(table.entries):
            for column, text in enumerate((node, dof, value)):
                self.table.setItem(row, column, QTableWidgetItem(text))
        self.table.show()
        self.note.setText("These values are in the mesh file; edit them there.")
        self.note.show()

    def show_component(self, project: Project, component: Component, cls,
                       failure_cls=None, fields: Sequence[Parameter] = (),
                       reader: str = "") -> None:
        """Show the form of ``component``; ``cls`` is its class, or None when
        it cannot be found; ``failure_cls`` is the class of the failure
        criterion of a material, whose parameters are in the same block;
        ``fields`` are keys of the block that the element ``reader`` reads
        itself (see :attr:`Parameter.fields`).
        When the same part with the same type is shown already, only the
        values are brought up to date, so a field that is being edited keeps
        the focus."""
        keys = [key for key, _ in component.block.values if key != "type"]
        failure_name = failure_cls.__name__ if failure_cls is not None else None
        field_names = tuple(p.name for p in fields)
        same = (self.path == component.path and self.type_name == component.type
                and self.failure_name == failure_name and self.field_names == field_names
                and all(key in self.editors for key in keys))
        if same:
            self._update_values(project, component)
            return

        self._clear()
        self.path, self.type_name = component.path, component.type
        self.failure_name = failure_name
        self.field_names = field_names
        # Keys that are not declared are marked only when the class declares
        # its parameters, or when the block has no type and the element
        # declares its keys.
        self.strict = ((cls is not None and declares_parameters(cls))
                       or (component.type is None and bool(fields)))
        self.title.setText(component.name)
        self.title.show()

        choices = _types_in(PACKAGES.get(component.category, ""))
        if component.type and choices:
            self.type_box.clear()
            self.type_box.addItems(choices if component.type in choices
                                   else [component.type] + choices)
            self.type_box.setCurrentText(component.type)
            self.type_box.show()

        declared: List[Parameter] = parameters_of(cls) if cls is not None else []
        if cls is not None:
            self.summary.setText(summary_of(cls))
            self.summary.setVisible(bool(self.summary.text()))
        for parameter in declared:
            self._add_row(parameter.name, parameter, component)
        if fields:
            if declared:
                self._add_heading(f"Read by the {reader} element")
            elif reader:
                self.summary.setText(f"The properties that the {reader} element reads.")
                self.summary.show()
            for parameter in fields:
                if parameter.name not in self.parameters:
                    self._add_row(parameter.name, parameter, component)
                    declared.append(parameter)
        if failure_cls is not None:
            # The parameters of the failure criterion, in the same block.
            self._add_heading(f"Failure criterion {failure_name}: {summary_of(failure_cls)}")
            for parameter in parameters_of(failure_cls):
                if parameter.name not in self.parameters:
                    self._add_row(parameter.name, parameter, component)
                    declared.append(parameter)
        others = [key for key in keys if key not in {p.name for p in declared}]
        for key in others:
            self._add_row(key, None, component)
        nested = [b for b in component.block.blocks if b.name not in self.editors]
        for block in nested:
            self._add_block_row(block.name, f"{block.name} ({block.type})" if block.type
                                else block.name, component)
        self.form_host.setVisible(self.form.rowCount() > 0)

        if cls is None and not self.strict:
            self.note.setText(f"PyFEM has no class {component.type!r} here: "
                              "the keys are shown as they are written.")
        elif cls is None and others:
            self.note.setText(f"Keys marked with ! are not read by the {reader} "
                              "element; PyFEM does not use them.")
        elif cls is None:
            self.note.setText("Empty fields use the default; * marks a required parameter.")
        elif not declares_parameters(cls):
            self.note.setText(f"{component.type} does not declare its parameters yet: the "
                              "keys are shown as they are written in the input file.")
        elif others:
            self.note.setText("Keys marked with ! are not parameters of "
                              f"{component.type}; PyFEM may not use them.")
        else:
            self.note.setText("Empty fields use the default; * marks a required parameter.")
        self.note.show()
        self._update_values(project, component)

    # -- the rows ---------------------------------------------------------------

    def _add_heading(self, text: str) -> None:
        heading = QLabel(text)
        heading.setWordWrap(True)
        heading.setStyleSheet("font-weight: 600; color: #1e3247; padding-top: 6px;")
        self.form.addRow(heading)

    def _add_row(self, key: str, parameter: Optional[Parameter], component: Component) -> None:
        self.parameters[key] = parameter
        if parameter is not None and parameter.kind == "block":
            block = next((b for b in component.block.blocks if b.name == key), None)
            label = f"{key} ({block.type})" if block is not None and block.type else key
            self._add_block_row(key, label, component, parameter)
            return
        if parameter is not None and (parameter.kind == "bool" or parameter.choices):
            editor = QComboBox()
            options = parameter.choices or (True, False)
            editor.addItem(f"default ({parameter.describe_default()})", None)
            for option in options:
                editor.addItem(format_value(option).strip('"'), format_value(option))
            editor.activated.connect(lambda _i, k=key: self._combo_changed(k))
        else:
            editor = QLineEdit()
            if parameter is not None:
                default = parameter.describe_default()
                editor.setPlaceholderText(default.strip('"') if parameter.kind == "str"
                                          else default)
            editor.editingFinished.connect(lambda k=key: self._line_changed(k))
        label = QLabel(self._label(key, parameter))
        tip = self._tooltip(parameter)
        label.setToolTip(tip)
        editor.setToolTip(tip)
        self.editors[key] = editor
        self.form.addRow(label, editor)

    def _add_block_row(self, key: str, label: str, component: Component,
                       parameter: Optional[Parameter] = None) -> None:
        button = QPushButton(label if any(b.name == key for b in component.block.blocks)
                             else f"{key}: missing")
        button.setToolTip("Show the parameters of this block.")
        button.clicked.connect(lambda _c=False, path=component.path + (key,):
                               self.component_requested.emit(path))
        self.editors[key] = button
        # A nested block that is not declared often has a name chosen by the
        # user (a layer, a sub-material): it is not marked.
        label = self._label(key, parameter) if parameter is not None else key
        self.form.addRow(QLabel(label), button)

    def _label(self, key: str, parameter: Optional[Parameter]) -> str:
        if parameter is None:
            return f"! {key}" if self.strict else key
        return f"{key} *" if parameter.required else key

    def _tooltip(self, parameter: Optional[Parameter]) -> str:
        if parameter is None:
            return "Not a parameter of this class." if self.strict else ""
        lines = [parameter.description, f"Default: {parameter.describe_default()}"]
        if parameter.unit:
            lines.append(f"Unit: {parameter.unit}")
        return "\n".join(line for line in lines if line)

    def _update_values(self, project: Project, component: Component) -> None:
        problems = []
        for key, editor in self.editors.items():
            parameter = self.parameters.get(key)
            text = project.value_text(component.path, key)
            if isinstance(editor, QLineEdit):
                if not editor.hasFocus():
                    editor.setText(shown_text(parameter, text))
                problem = self._problem(parameter, text)
                editor.setStyleSheet(ERROR_STYLE if problem else "")
            elif isinstance(editor, QComboBox):
                index = editor.findData(text) if text is not None else 0
                editor.setCurrentIndex(max(index, 0))
                problem = self._problem(parameter, text)
            else:
                problem = None
                if parameter is not None and parameter.required and not any(
                        b.name == key for b in component.block.blocks):
                    problem = f"{key} is required"
            if problem:
                problems.append(problem)
        self.message.setText("\n".join(problems))
        self.message.setVisible(bool(problems))

    @staticmethod
    def _problem(parameter: Optional[Parameter], text: Optional[str]) -> Optional[str]:
        if parameter is None:
            return None
        if text is None:
            return f"{parameter.name} is required" if parameter.required else None
        try:
            value = parse_value(text)
        except Exception:
            return f"{parameter.name}: {text} cannot be read"
        if parameter.kind == "float" and isinstance(value, int) and not isinstance(value, bool):
            value = float(value)
        return parameter.check(value)

    # -- changes ----------------------------------------------------------------

    def _line_changed(self, key: str) -> None:
        editor = self.editors.get(key)
        if self.path is None or not isinstance(editor, QLineEdit):
            return
        parameter = self.parameters.get(key)
        text = value_text(parameter, editor.text()) if parameter is not None \
            else (editor.text().strip() or None)
        if text is None:
            if parameter is not None and parameter.required:
                self.message.setText(f"{key} is required")
                self.message.show()
                editor.setStyleSheet(ERROR_STYLE)
                return
            self.value_removed.emit(self.path, key)
            return
        # Text PyFEM cannot read, or a value of the wrong kind, is not
        # written; a value out of its range is written and marked.
        try:
            value = parse_value(text)
        except Exception:
            value = _UNREADABLE
        problem = _kind_problem(parameter, value) if parameter is not None else (
            f"{key}: {text} cannot be read" if value is _UNREADABLE else None)
        if problem:
            self.message.setText(problem)
            self.message.show()
            editor.setStyleSheet(ERROR_STYLE)
            return
        self.value_changed.emit(self.path, key, text)

    def _combo_changed(self, key: str) -> None:
        editor = self.editors.get(key)
        if self.path is None or not isinstance(editor, QComboBox):
            return
        data = editor.currentData()
        if data is None:
            self.value_removed.emit(self.path, key)
        else:
            self.value_changed.emit(self.path, key, data)

    def _type_chosen(self) -> None:
        if self.path is not None and self.type_box.currentText() != self.type_name:
            self.type_changed.emit(self.path, self.type_box.currentText())
