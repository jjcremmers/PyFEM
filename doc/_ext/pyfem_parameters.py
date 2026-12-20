# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Sphinx directive that writes the parameter table of a PyFEM class from
its declaration (the ``parameters`` at the end of the class; see
pyfem.util.parameters), so that the manual and the code cannot disagree.

In a Markdown page::

    ```{pyfem-parameters} pyfem.materials.PlaneStress
    ```

The argument is the module of the class (the class has the name of its
module), or the full path of the class.

Options:

``:no-type:``
    Leave out the first row, the ``type`` key with the name of the class
    (for a table of keys that is not a type of its own, such as the keys
    that every material has).

Parameters that a class inherits from a base class that is listed in
:data:`SHARED` are left out of its table; a sentence after the table links
to the table of the base class instead. The keys that a class reads from a
nested block itself (:attr:`Parameter.fields`) get a second table.
"""

import importlib
from typing import List

from docutils import nodes
from docutils.parsers.rst import directives
from sphinx import addnodes
from sphinx.util.docutils import SphinxDirective

from pyfem.util.parameters import REQUIRED, Parameter, format_value

# Base classes whose parameters every subclass has; their table is in the
# manual once, at the label given here.
SHARED = {
    "BaseMaterial": ("materials-common-keys", "the keys of every material"),
}

KIND_NAMES = {"float": "Float", "int": "Integer", "bool": "Boolean", "str": "String",
              "list": "List", "block": "Block"}

HEADER = ("Parameter", "Description", "Type", "Default")
WIDTHS = (18, 52, 10, 30)


def _import(path: str):
    """The class at ``path``: a module path such as pyfem.materials.PlaneStress
    (the class with the name of the module), or the path of the class itself
    (pyfem.materials.SOVS.SkorohodOlevsky)."""
    try:
        module = importlib.import_module(path)
    except ModuleNotFoundError:
        module_name, _, class_name = path.rpartition(".")
        return getattr(importlib.import_module(module_name), class_name)
    return getattr(module, path.rpartition(".")[2])


def _own_and_shared(cls) -> (List[Parameter], List[type]):
    """The parameters of ``cls`` without those of the :data:`SHARED` base
    classes, and those base classes."""
    found, shared = {}, []
    for klass in cls.__mro__:
        declared = klass.__dict__.get("parameters", ())
        if klass is not cls and klass.__name__ in SHARED:
            if declared:
                shared.append(klass)
            continue
        for parameter in declared:
            found.setdefault(parameter.name, parameter)
    return list(found.values()), shared


def _cell(*parts) -> nodes.entry:
    """A table cell; a part is text, or ("code", text) for a literal."""
    paragraph = nodes.paragraph()
    for part in parts:
        if isinstance(part, tuple):
            paragraph += nodes.literal(text=part[1])
        else:
            paragraph += nodes.Text(part)
    entry = nodes.entry()
    entry += paragraph
    return entry


def _default_parts(parameter: Parameter) -> list:
    if parameter.default is REQUIRED:
        parts = ["Required"]
    elif parameter.default is None:
        text = parameter.default_text or "not used unless given"
        parts = [text[0].upper() + text[1:]]
    else:
        parts = ["Default ", ("code", format_value(parameter.default))]
    if parameter.choices:
        parts.append("; one of ")
        for i, choice in enumerate(parameter.choices):
            parts += [", "] if i else []
            parts.append(("code", format_value(choice)))
    if parameter.describe_range():
        parts += ["; valid for ", ("code", parameter.describe_range())]
    if parameter.unit:
        parts.append(f"; in units of {parameter.unit}")
    return parts + ["."]


def _table(rows: List[list]) -> nodes.table:
    table = nodes.table(classes=["pyfem-parameters"])
    group = nodes.tgroup(cols=len(HEADER))
    table += group
    for width in WIDTHS:
        group += nodes.colspec(colwidth=width)
    head = nodes.thead()
    row = nodes.row()
    for title in HEADER:
        row += _cell(title)
    head += row
    group += head
    body = nodes.tbody()
    for cells in rows:
        row = nodes.row()
        for cell in cells:
            row += cell
        body += row
    group += body
    return table


def _row(parameter: Parameter) -> list:
    return [_cell(("code", parameter.name)), _cell(parameter.description),
            _cell(KIND_NAMES.get(parameter.kind, parameter.kind)),
            _cell(*_default_parts(parameter))]


class PyfemParameters(SphinxDirective):
    """``{pyfem-parameters} module.Class``: the parameter table of a class."""

    required_arguments = 1
    has_content = False
    option_spec = {"no-type": directives.flag}

    def run(self) -> List[nodes.Node]:
        path = self.arguments[0]
        try:
            cls = _import(path)
        except Exception as error:  # a wrong path in the manual
            return [self.state.document.reporter.error(
                f"pyfem-parameters: cannot import {path}: {error}", line=self.lineno)]
        if not any("parameters" in klass.__dict__ for klass in cls.__mro__):
            return [self.state.document.reporter.warning(
                f"pyfem-parameters: {path} does not declare its parameters", line=self.lineno)]

        parameters, shared = _own_and_shared(cls)
        rows = []
        if "no-type" not in self.options:
            rows.append([_cell(("code", "type")), _cell("The type of the block."),
                         _cell("String"), _cell("Required; ", ("code", f'"{cls.__name__}"'), ".")])
        rows += [_row(p) for p in parameters]
        result: List[nodes.Node] = [_table(rows)] if rows else [
            nodes.paragraph(text=f"{cls.__name__} has no parameters.")]

        for klass in shared:
            label, words = SHARED[klass.__name__]
            paragraph = nodes.paragraph()
            paragraph += nodes.Text("The block also accepts ")
            reference = addnodes.pending_xref("", refdomain="std", reftype="ref",
                                              reftarget=label, refexplicit=True,
                                              refwarn=True)
            reference += nodes.inline(text=words)
            paragraph += reference
            paragraph += nodes.Text(": ")
            for i, parameter in enumerate(klass.__dict__["parameters"]):
                paragraph += nodes.Text(", " if i else "")
                paragraph += nodes.literal(text=parameter.name)
            paragraph += nodes.Text(".")
            result.append(paragraph)

        for parameter in parameters:
            if parameter.fields:
                paragraph = nodes.paragraph()
                paragraph += nodes.Text(f"{cls.__name__} itself reads these keys from its ")
                paragraph += nodes.literal(text=parameter.name)
                paragraph += nodes.Text(" block:")
                result += [paragraph, _table([_row(f) for f in parameter.fields])]
        return result


def setup(app):
    app.add_directive("pyfem-parameters", PyfemParameters)
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
