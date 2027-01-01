# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Forms that edit a dictionary of parameters."""

from collections.abc import Callable

from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QVBoxLayout,
    QWidget,
)

from pyfem.mesher.core.errors import MesherError

AXES = {"x": 0, "y": 1, "z": 2}


def _parse(text: str, kind: type, name: str):
    try:
        return kind(text)
    except ValueError:
        what = "a whole number" if kind is int else "a number"
        raise MesherError(f"{name}: {text!r} is not {what}") from None


class Form(QWidget):
    """One row per parameter. The type of each value sets the kind of input.

    ``choices`` gives the options of a parameter as ``{label: value}``.
    ``optional`` gives the type of parameters that are None when left empty.
    """

    def __init__(
        self,
        values: dict,
        choices: dict[str, dict] | None = None,
        optional: dict[str, type] | None = None,
    ):
        super().__init__()
        self._optional = optional or {}
        self._readers: dict[str, Callable] = {}
        self.inputs: dict[str, list[QWidget]] = {}
        layout = QFormLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        for name, value in values.items():
            title = name.replace("_", " ").capitalize()
            layout.addRow(
                title, self._row(name, title, value, (choices or {}).get(name))
            )

    def values(self) -> dict:
        """Return the current input, or raise an error for an invalid number."""
        return {name: read() for name, read in self._readers.items()}

    def _row(self, name: str, title: str, value, options: dict | None) -> QWidget:
        if options is not None:
            box = QComboBox()
            for label, data in options.items():
                box.addItem(label, data)
            box.setCurrentIndex(list(options.values()).index(value))
            self.inputs[name] = [box]
            self._readers[name] = box.currentData
            return box

        if isinstance(value, tuple):
            kinds = [type(part) for part in value]
            edits = [self._edit(part) for part in value]
            row = QWidget()
            layout = QHBoxLayout(row)
            layout.setContentsMargins(0, 0, 0, 0)
            for edit in edits:
                layout.addWidget(edit)
            self.inputs[name] = edits
            self._readers[name] = lambda: tuple(
                _parse(edit.text(), kind, title)
                for edit, kind in zip(edits, kinds, strict=True)
            )
            return row

        edit = self._edit("" if value is None else value)
        self.inputs[name] = [edit]
        if name in self._optional:
            kind = self._optional[name]
            self._readers[name] = lambda: (
                _parse(edit.text(), kind, title) if edit.text().strip() else None
            )
            return edit
        kind = type(value)
        self._readers[name] = lambda: _parse(edit.text(), kind, title)
        return edit

    @staticmethod
    def _edit(value) -> QLineEdit:
        # ``repr`` shows every digit, so that applying a form changes nothing.
        text = value if isinstance(value, str) else repr(value)
        edit = QLineEdit(text.removesuffix(".0"))
        edit.setMinimumWidth(50)
        return edit


class FormDialog(QDialog):
    """A form that stays open, with the reason, until its input is accepted."""

    def __init__(self, parent, title: str, form: Form, submit: Callable[[dict], None]):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.form = form
        self._submit = submit
        self.error = QLabel()
        self.error.setWordWrap(True)
        self.error.setStyleSheet("color: #c92a2a")
        self.error.hide()
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        for widget in (form, self.error, buttons):
            layout.addWidget(widget)

    def accept(self) -> None:
        """Submit the input and close the dialog if that works."""
        try:
            self._submit(self.form.values())
        except MesherError as error:
            self.error.setText(str(error))
            self.error.show()
        else:
            super().accept()
