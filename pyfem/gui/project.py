# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The model behind the PyFEM GUI: one .pro input file being edited.

A :class:`Project` holds the text of the input file, where it is stored and
whether it has unsaved changes, and the structure of the file: its top-level
values (such as ``input`` and ``outputModules``) and its blocks (such as an
element group, ``solver`` or ``GraphWriter``) with their keys and nested
blocks.

The structure comes from PyFEM's own parser
(:func:`pyfem.util.fileParser.parseText`), so the GUI shows what the solver
reads. Text that is being edited is often incomplete; the parser then fails,
and :func:`top_level_blocks` still finds the names of the blocks.

This module does not use Qt: the windows of the GUI read from a Project, and
the Project can be tested without them.
"""

import pkgutil
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, List, Optional, Tuple, Union

from pyfem.util.fileParser import parseText
from pyfem.util.parameters import fields_of

# A new model: the input of the "New" action.
TEMPLATE = (
    'input = "mesh.dat";\n'
    "\n"
    "solver =\n"
    "{\n"
    '  type = "NonlinearSolver";\n'
    "  maxCycle = 20;\n"
    "};\n"
    "\n"
    'outputModules = [ "MeshWriter" , "OutputWriter" ];\n'
)

# Tokens of a .pro file that matter for its block structure: a comment line,
# a string (whose braces do not count), the start of a named block, or a
# single brace.
_BLOCK_TOKENS = re.compile(
    r'^[ \t]*(?:#|//)[^\n]*|"[^"\n]*"|([A-Za-z_][\w.]*)\s*=\s*\{|\{|\}', re.MULTILINE)
_INPUT_STATEMENT = re.compile(r'^[ \t]*input\s*=\s*[^;{]*;[ \t]*\n?', re.MULTILINE)
_INPUT_PATTERN = re.compile(r'^\s*input\s*=\s*"([^"]+)"\s*;', re.MULTILINE)
# The end of a block after its closing brace: the semicolon and the line end.
_BLOCK_END = re.compile(r'[ \t]*;?[ \t]*(?:\n|$)')
_OUTPUT_MODULES = re.compile(r'^[ \t]*outputModules\s*=\s*\[[^\]]*\]\s*;[ \t]*\n?',
                             re.MULTILINE)


@dataclass
class _Span:
    """Where a block is in the text: ``text[start:end]`` is the whole block
    up to and including its line end, ``text[body_start:body_end]`` what is
    between its braces. ``end`` is None for a block that is not closed."""

    name: str
    start: int
    body_start: int
    end: Optional[int] = None
    body_end: Optional[int] = None


def _block_spans(text: str, lo: int = 0, hi: Optional[int] = None) -> List[_Span]:
    """The blocks at the first level of ``text[lo:hi]``."""
    hi = len(text) if hi is None else hi
    blocks: List[_Span] = []
    depth = 0
    for match in _BLOCK_TOKENS.finditer(text, lo, hi):
        token = match.group(0)
        if token.startswith('"') or token.lstrip().startswith(("#", "//")):
            continue
        if token == "}":
            depth = max(depth - 1, 0)
            if depth == 0 and blocks and blocks[-1].end is None:
                blocks[-1].body_end = match.start()
                blocks[-1].end = _BLOCK_END.match(text, match.end(), hi).end()
            continue
        if match.group(1) and depth == 0:
            blocks.append(_Span(match.group(1), match.start(), match.end()))
        depth += 1
    return blocks


def _scan_blocks(text: str) -> List[Tuple[str, int, Optional[int]]]:
    """The top-level blocks of ``text`` as ``(name, start, end)`` (see
    :class:`_Span`)."""
    return [(b.name, b.start, b.end) for b in _block_spans(text)]


def _find_block(text: str, path: Tuple[str, ...]) -> Optional[_Span]:
    """The closed block at ``path``, such as ``("ContElem", "material")``."""
    lo, hi, span = 0, len(text), None
    for name in path:
        found = [b for b in _block_spans(text, lo, hi) if b.name == name and b.end is not None]
        if not found:
            return None
        span = found[0]
        lo, hi = span.body_start, span.body_end
    return span


def _key_statement(text: str, span: _Span, key: str):
    """The statement ``key = ...;`` at the first level of the block, or
    None."""
    pattern = re.compile(r"^([ \t]*)(" + re.escape(key) + r"\s*=\s*)[^;{]*;[ \t]*\n?",
                         re.MULTILINE)
    nested = [(b.start, b.end or span.body_end)
              for b in _block_spans(text, span.body_start, span.body_end)]
    for match in pattern.finditer(text, span.body_start, span.body_end):
        if not any(start <= match.start() < end for start, end in nested):
            return match
    return None


def top_level_blocks(text: str) -> List[str]:
    """Return the names of the top-level blocks (``name = { ... };``) of a
    .pro file, in order.

    Unlike the parser, this never fails, whatever the text. The brace may be
    on the line of the name or on a later line; nested blocks such as
    ``material`` are skipped. Lines starting with ``#`` or ``//`` are
    comments.
    """
    return [name for name, _, _ in _scan_blocks(text)]


# -- the modules of the analysis loop -------------------------------------------

# Modules of pyfem.io and pyfem.solvers that cannot be used in the loop.
_NOT_OUTPUT_MODULES = {"InputReader", "OutputManager"}
# ModalSolver cannot be imported (see the manual page of ModalSolver).
_NOT_SOLVERS = {"Solver", "MultiSolver", "ModalSolver"}

# Short block names for new output modules.
_MODULE_NAMES = {
    "GraphWriter": "graph", "MeshWriter": "vtk", "OutputWriter": "output",
    "HDF5Writer": "hdf5", "ContourWriter": "contour", "DataDump": "dump",
    "ROMSnapshotWriter": "snapshots",
}

# Keys a new output module needs before it can run; {node} is a node of the
# mesh.
_STARTER_KEYS = {
    "GraphWriter": (
        '  columns = [ "disp" , "load" ];\n'
        "\n"
        "  # Choose the node and degree of freedom of each column.\n"
        "  disp =\n"
        "  {{\n"
        '    type = "state";\n'
        "    node = {node};\n"
        "    dof  = 'u';\n"
        "  }};\n"
        "\n"
        "  load =\n"
        "  {{\n"
        '    type = "fint";\n'
        "    node = {node};\n"
        "    dof  = 'u';\n"
        "  }};\n"
    ),
    "ContourWriter": "  # The nodes of the contour, in order.\n  nodes = [ {node} ];\n",
}


def _module_names(package: str, exclude: set) -> List[str]:
    import importlib

    path = importlib.import_module(package).__path__
    return sorted(m.name for m in pkgutil.iter_modules(path)
                  if m.name[0].isupper() and m.name not in exclude)


def available_output_modules() -> List[str]:
    """The output modules of pyfem.io that can be put in the loop."""
    return _module_names("pyfem.io", _NOT_OUTPUT_MODULES)


def available_solvers() -> List[str]:
    """The solvers of pyfem.solvers that can run the loop."""
    return _module_names("pyfem.solvers", _NOT_SOLVERS)


# -- the parts of a model -------------------------------------------------------

# The package of the classes of each kind of part.
PACKAGES = {
    "element": "pyfem.elements",
    "load": "pyfem.elements",
    "material": "pyfem.materials",
    "solver": "pyfem.solvers",
    "output": "pyfem.io",
    "model": "pyfem.models",
}


# Element types that apply a load or a boundary condition.
LOAD_ELEMENTS = {"DistributedLoad", "ThermalBC"}


@dataclass
class Component:
    """A part of the model with a block of its own: an element group, its
    material, the solver, an output module, a model, or another block.

    ``path`` leads to the block, for example ``("ContElem", "material")``.
    """

    category: str
    path: Tuple[str, ...]
    block: "Block"

    @property
    def name(self) -> str:
        return self.path[-1]

    @property
    def type(self) -> Optional[str]:
        return self.block.type


def _types_in(package: str) -> List[str]:
    import importlib

    try:
        path = importlib.import_module(package).__path__
    except ImportError:
        return []
    return sorted(m.name for m in pkgutil.iter_modules(path) if m.name[0].isupper())


def component_class(category: str, type_name: Optional[str]):
    """The class of a part (for its parameter declaration), or None when it
    cannot be imported."""
    import importlib

    package = PACKAGES.get(category)
    if package is None or not type_name:
        return None
    try:
        return getattr(importlib.import_module(f"{package}.{type_name}"), type_name)
    except Exception:  # a missing module, or one that fails to import
        return None


@dataclass
class LoopModule:
    """A module that runs in every step of the analysis: the solver, or one
    of the output modules, in the order PyFEM runs them."""

    name: str              # the name in the input file
    type: str              # the class that runs
    role: str              # "solver" or "output"
    has_block: bool = True
    details: str = ""      # for example the solvers of a MultiSolver


@dataclass
class Block:
    """A block of an input file, such as ``solver = { ... };``.

    ``items`` holds its contents in the order of the file: a value as a
    ``(key, value)`` pair, a nested block as a Block.
    """

    name: str
    items: List[Union["Block", tuple]] = field(default_factory=list)

    @property
    def type(self) -> Optional[str]:
        """The value of the key ``type``, if the block has one."""
        return self.value("type")

    def value(self, key: str, default: Any = None) -> Any:
        """The value of ``key`` in this block (not in nested blocks)."""
        for item in self.items:
            if isinstance(item, tuple) and item[0] == key:
                return item[1]
        return default

    @property
    def values(self) -> List[tuple]:
        """The ``(key, value)`` pairs of this block, without nested blocks."""
        return [item for item in self.items if isinstance(item, tuple)]

    @property
    def blocks(self) -> List["Block"]:
        """The nested blocks of this block."""
        return [item for item in self.items if isinstance(item, Block)]


def _is_block(value: Any) -> bool:
    # Properties (from the parser) is the only kind of value with attributes.
    return hasattr(value, "__dict__") and not isinstance(value, type)


def _to_block(name: str, props: Any) -> Block:
    items: List[Union[Block, tuple]] = []
    for key, value in vars(props).items():
        items.append(_to_block(key, value) if _is_block(value) else (key, value))
    return Block(name, items)


class Project:
    """One .pro input file: its text, its file and its structure.

    The structure is updated whenever the text changes (:meth:`set_text`):

    * ``root`` is a Block that holds the whole file, or None when the text
      cannot be parsed;
    * ``parse_error`` describes why the text cannot be parsed, or is None;
    * ``block_names`` lists the top-level blocks, also when the text cannot
      be parsed.
    """

    def __init__(self, text: str = "", path: Optional[Union[str, Path]] = None):
        self.path: Optional[Path] = Path(path) if path is not None else None
        self.text = ""
        self.modified = False
        self.root: Optional[Block] = None
        self.parse_error: Optional[str] = None
        self.block_names: List[str] = []
        self.set_text(text)
        self.modified = False

    # -- files ---------------------------------------------------------------

    @classmethod
    def new(cls) -> "Project":
        """A new, unsaved model from :data:`TEMPLATE`."""
        project = cls(TEMPLATE)
        project.modified = True
        return project

    @classmethod
    def open(cls, path: Union[str, Path]) -> "Project":
        """Read the input file ``path``."""
        path = Path(path)
        return cls(path.read_text(encoding="utf-8"), path)

    def save(self, path: Optional[Union[str, Path]] = None) -> Path:
        """Write the text to ``path`` (default: the file of the project)."""
        if path is not None:
            self.path = Path(path)
        if self.path is None:
            raise ValueError("the project has no file yet; give a path")
        self.path.write_text(self.text, encoding="utf-8")
        self.modified = False
        return self.path

    @property
    def has_unsaved_changes(self) -> bool:
        """Whether closing the project would lose work: it was changed since
        it was saved. An untouched new model does not count."""
        return self.modified and not (self.path is None and self.text == TEMPLATE)

    @property
    def name(self) -> str:
        """The file name, or "Untitled" for a project that was never saved."""
        return self.path.name if self.path is not None else "Untitled"

    # -- text and structure --------------------------------------------------

    def set_text(self, text: str) -> None:
        """Replace the text and update the structure."""
        if text == self.text and (self.root is not None or self.parse_error):
            return
        self.text = text
        self.modified = True
        self.block_names = top_level_blocks(text)
        try:
            self.root = _to_block("", parseText(text))
            self.parse_error = None
        except Exception as exc:  # the parser fails on incomplete text
            self.root = None
            self.parse_error = f"{type(exc).__name__}: {exc}"

    @property
    def blocks(self) -> List[Block]:
        """The top-level blocks, when the text can be parsed."""
        return self.root.blocks if self.root is not None else []

    def block(self, name: str) -> Optional[Block]:
        """The top-level block ``name``, or None."""
        for block in self.blocks:
            if block.name == name:
                return block
        return None

    @property
    def mesh_file(self) -> Optional[str]:
        """The value of ``input``: the mesh file of the model."""
        if self.root is not None:
            value = self.root.value("input")
            return str(value) if value is not None else None
        match = _INPUT_PATTERN.search(self.text)
        return match.group(1) if match else None

    @property
    def solver_type(self) -> Optional[str]:
        """The ``type`` of the ``solver`` block."""
        solver = self.block("solver")
        return solver.type if solver is not None else None

    @property
    def components(self) -> List[Component]:
        """The parts of the model, in the order of the file: element groups
        and their materials, the solver (and the solvers of a MultiSolver),
        output modules, models and other blocks."""
        elements = set(_types_in("pyfem.elements"))
        materials = set(_types_in("pyfem.materials"))
        solvers = set(_types_in("pyfem.solvers"))
        models = {str(m) for m in _as_list(self.root.value("models", []))} if self.root else set()
        outputs = set(self.output_modules)
        parts = []
        for block in self.blocks:
            path = (block.name,)
            if block.name == "solver":
                parts.append(Component("solver", path, block))
                parts += [Component("solver", path + (b.name,), b)
                          for b in block.blocks if b.type in solvers]
            elif block.name in outputs:
                parts.append(Component("output", path, block))
            elif block.name in models:
                parts.append(Component("model", path, block))
            elif block.type in LOAD_ELEMENTS:
                parts.append(Component("load", path, block))
            elif block.type in elements:
                parts.append(Component("element", path, block))
                # Its material: a block with a material type, or a block
                # without a type whose keys the element reads itself (the
                # thermal elements).
                cls = component_class("element", block.type)
                parts += [Component("material", path + (b.name,), b)
                          for b in block.blocks
                          if b.type in materials or (b.type is None and fields_of(cls, b.name))]
            else:
                parts.append(Component("other", path, block))
        return parts

    def component(self, path: Tuple[str, ...]) -> Optional[Component]:
        for part in self.components:
            if part.path == tuple(path):
                return part
        return None

    def set_value(self, path: Tuple[str, ...], key: str, value: str) -> None:
        """Set ``key`` of the block at ``path`` to ``value``, the text of a
        value as it is written in an input file (``1.e6``, ``"binary"``,
        ``true``, ``[1, 2]``)."""
        self._require_structure()
        span = _find_block(self.text, tuple(path))
        if span is None:
            raise ValueError(f"there is no block {'.'.join(path)}")
        text = self.text
        match = _key_statement(text, span, key)
        if match is not None:
            # Keep the indentation and the spacing around "=".
            line_end = "\n" if match.group(0).endswith("\n") else ""
            text = (text[:match.start()] + f"{match.group(1)}{match.group(2)}{value};{line_end}"
                    + text[match.end():])
        else:
            statement = f"{self._key_column(span, key)}{value};"
            close_line = text.rfind("\n", span.body_start, span.body_end) + 1
            if close_line > 0 and not text[close_line:span.body_end].strip():
                # Before the line with the closing brace.
                text = (text[:close_line] + f"{self._indent(span)}{statement}\n"
                        + text[close_line:])
            else:  # a block on one line
                body = text[span.body_start:span.body_end].rstrip()
                text = (text[:span.body_start] + f"{body} {statement} "
                        + text[span.body_end:])
        self.set_text(text)

    def value_text(self, path: Tuple[str, ...], key: str) -> Optional[str]:
        """The value of ``key`` of the block at ``path`` as it is written in
        the file (``1.e6`` rather than ``1000000.0``), or None."""
        span = _find_block(self.text, tuple(path))
        match = _key_statement(self.text, span, key) if span is not None else None
        if match is None:
            return None
        return self.text[match.end(2):match.end()].strip().rstrip(";").strip()

    def remove_value(self, path: Tuple[str, ...], key: str) -> None:
        """Remove ``key`` from the block at ``path``: the default is used."""
        self._require_structure()
        span = _find_block(self.text, tuple(path))
        match = _key_statement(self.text, span, key) if span is not None else None
        if match is not None:
            self.set_text(self.text[:match.start()] + self.text[match.end():])

    def _key_column(self, span: _Span, key: str) -> str:
        """``key =`` for a new statement, aligned like the others of the
        block when they are aligned."""
        nested = [(b.start, b.end or span.body_end)
                  for b in _block_spans(self.text, span.body_start, span.body_end)]
        columns = set()
        for match in re.finditer(r"^[ \t]*(\w+\s*)=[^{\n]*;", self.text[:span.body_end],
                                 re.MULTILINE):
            if match.start() < span.body_start or any(a <= match.start() < b for a, b in nested):
                continue
            columns.add(len(match.group(1)))
        if len(columns) == 1 and len(key) < min(columns):
            return f"{key:<{min(columns)}}= "
        return f"{key} = "

    def _indent(self, span: _Span) -> str:
        """The indentation of the lines of a block."""
        body = self.text[span.body_start:span.body_end]
        found = re.search(r"^([ \t]+)\S", body, re.MULTILINE)
        if found:
            return found.group(1)
        line_start = self.text.rfind("\n", 0, span.start) + 1
        outer = re.match(r"[ \t]*", self.text[line_start:span.start]).group(0)
        return outer + "  "

    @property
    def loop(self) -> List[LoopModule]:
        """The modules of the analysis loop: the solver, then the output
        modules in order. PyFEM runs them all once per step, as long as the
        analysis is active."""
        modules = []
        solver = self.block("solver")
        if solver is not None:
            details = ""
            if solver.type == "MultiSolver":
                details = " \u2192 ".join(
                    f"{name} ({getattr(solver_block(solver, name), 'type', None) or '?'})"
                    for name in _as_list(solver.value("solvers", [])))
            modules.append(LoopModule("solver", solver.type or "?", "solver", True, details))
        for name in self.output_modules:
            block = self.block(name)
            module_type = (block.type if block is not None else None) or name
            modules.append(LoopModule(name, module_type, "output", block is not None))
        return modules

    @property
    def output_modules(self) -> List[str]:
        """The names in ``outputModules``."""
        if self.root is None:
            return []
        return [str(item) for item in _as_list(self.root.value("outputModules", []))]

    # -- editing the analysis loop ---------------------------------------------
    #
    # These change the text of the input file and leave the rest of it as it
    # is. They need text that can be read: they raise ValueError otherwise.

    def _require_structure(self) -> None:
        if self.root is None:
            raise ValueError("the input file cannot be read; correct it first")

    def set_output_modules(self, names: List[str]) -> None:
        """Make ``outputModules`` list ``names``, in this order."""
        self._require_structure()
        if names == self.output_modules:
            return
        match = self._top_level(_OUTPUT_MODULES)
        # Keep the spacing of the list as it is in the file.
        pad, separator = " ", " , "
        if match is not None:
            old = match.group(0)
            pad = re.search(r"\[([ \t]*)", old).group(1)
            between = re.search(r'"([ \t]*,[ \t]*)"', old)
            separator = between.group(1) if between else separator
        statement = ""
        if names:
            items = separator.join(f'"{n}"' for n in names)
            statement = f"outputModules = [{pad}{items}{pad}];\n"
        text = self.text
        if match is not None:
            text = text[:match.start()] + statement + text[match.end():]
        elif statement:
            text = text.rstrip("\n") + "\n\n" + statement
        self.set_text(text)

    def add_output_module(self, module_type: str, index: Optional[int] = None,
                          node: Any = 1) -> str:
        """Add an output module of ``module_type`` at position ``index`` of
        the loop's output modules (default: last), with a block of its own
        holding the keys it needs; ``node`` is used where a key needs a node.
        Returns the name of the new module."""
        self._require_structure()
        base = _MODULE_NAMES.get(module_type, module_type[0].lower() + module_type[1:])
        taken = set(self.block_names) | set(self.output_modules) | {
            item[0] for item in self.root.values}
        name, number = base, 1
        while name in taken:
            number += 1
            name = f"{base}{number}"
        keys = _STARTER_KEYS.get(module_type, "").format(node=node)
        block = f'{name} =\n{{\n  type = "{module_type}";\n' + (
            "\n" + keys if keys else "") + "};\n"
        names = self.output_modules
        names.insert(len(names) if index is None else max(0, min(index, len(names))), name)
        self.set_output_modules(names)
        # The block goes right after the list, where PyFEM reads it even when
        # a later part of the file is not complete.
        match = self._top_level(_OUTPUT_MODULES)
        text = self.text
        if match is not None and match.group(0).endswith("\n"):
            text = text[:match.end()] + "\n" + block + text[match.end():]
        else:
            text = text.rstrip("\n") + "\n\n" + block
        self.set_text(text)
        return name

    def remove_output_module(self, name: str) -> None:
        """Take output module ``name`` out of the loop and delete its block."""
        self._require_structure()
        self.set_output_modules([n for n in self.output_modules if n != name])
        spans = [(start, end) for block, start, end in _scan_blocks(self.text)
                 if block == name and end is not None]
        if spans:
            start, end = spans[0]
            # Also remove the empty line that separated it from the block before.
            if self.text[:start].endswith("\n\n"):
                start -= 1
            self.set_text(self.text[:start] + self.text[end:])

    def move_output_module(self, name: str, index: int) -> None:
        """Move output module ``name`` to position ``index`` of the output
        modules."""
        names = [n for n in self.output_modules if n != name]
        names.insert(max(0, min(index, len(names))), name)
        self.set_output_modules(names)

    def set_solver_type(self, solver_type: str) -> None:
        """Make the solver of the loop a ``solver_type``; other keys of the
        solver block stay."""
        self._require_structure()
        spans = [(start, end) for block, start, end in _scan_blocks(self.text)
                 if block == "solver" and end is not None]
        if not spans:
            block = f'solver =\n{{\n  type = "{solver_type}";\n}};\n'
            self.set_text(block + "\n" + self.text)
            return
        start, end = spans[0]
        body = self.text[start:end]
        # The first "type" at the first level of the block.
        depth, position = 0, None
        for match in re.finditer(r'"[^"\n]*"|\{|\}|^[ \t]*type\s*=\s*"[^"]*"\s*;',
                                 body, re.MULTILINE):
            token = match.group(0)
            if token == "{":
                depth += 1
            elif token == "}":
                depth -= 1
            elif not token.startswith('"') and depth == 1:
                position = match
                break
        if position is not None:
            indent = position.group(0)[:len(position.group(0)) - len(position.group(0).lstrip())]
            body = (body[:position.start()] + f'{indent}type = "{solver_type}";'
                    + body[position.end():])
        else:
            brace = body.index("{") + 1
            body = body[:brace] + f'\n  type = "{solver_type}";' + body[brace:]
        self.set_text(self.text[:start] + body + self.text[end:])

    # -- the mesh ----------------------------------------------------------------

    def set_mesh_file(self, name: str) -> None:
        """Make ``name``, relative to the folder of the input file, the mesh
        file of the model."""
        self._require_structure()
        if re.search(r'[\s;"]', name):
            raise ValueError(f"PyFEM cannot read a mesh file with a space, ';' or '\"' "
                             f"in its path: {name}")
        if name == self.mesh_file:
            return
        statement = f'input = "{name}";\n'
        match = self._top_level(_INPUT_STATEMENT)
        if match is None:
            self.set_text(f"{statement}\n{self.text}")
        else:
            self.set_text(self.text[:match.start()] + statement + self.text[match.end():])

    def add_mesh_groups(self, elements: List[str], surfaces: List[str]) -> List[str]:
        """Add a block for each group of a 3D mesh that has none: a
        SmallStrainContinuum with an Isotropic material for the groups
        ``elements``, a DistributedLoad for the groups ``surfaces``. The
        material constants and the loads are left for the user to fill in.
        Returns the names of the new blocks."""
        self._require_structure()
        blocks, names = [], []
        parts = {part.name: part for part in self.components if len(part.path) == 1}
        values = {key for key, _ in self.root.values}
        for name in [*elements, *surfaces]:
            used = name in values or name == "solver" or name in self.output_modules
            if name in parts:
                used = used or parts[name].category in ("solver", "output", "model")
            if used:
                raise ValueError(f"the mesh has a group '{name}', but the input file uses "
                                 "that name for something else; rename the group")
            if name in parts:
                continue
            if name in surfaces:
                body = '  type = "DistributedLoad";\n'
            else:
                body = ('  type = "SmallStrainContinuum";\n\n'
                        '  material =\n  {\n    type = "Isotropic";\n  };\n')
            blocks.append(f"{name} =\n{{\n{body}}};\n")
            names.append(name)
        if blocks:
            match = self._top_level(_INPUT_STATEMENT)
            at = match.end() if match is not None else 0
            before, after = self.text[:at], self.text[at:]
            if before and not before.endswith("\n"):
                before += "\n"
            start = "\n" if before else ""
            end = "" if after.startswith("\n") else "\n"
            self.set_text(before + start + "\n".join(blocks) + end + after)
        return names

    def _top_level(self, pattern: "re.Pattern"):
        """The first match of ``pattern`` outside every block."""
        spans = [(start, end) for _, start, end in _scan_blocks(self.text)]
        for match in pattern.finditer(self.text):
            if not any(start <= match.start() < (end if end is not None else len(self.text))
                       for start, end in spans):
                return match
        return None


def _as_list(value: Any) -> list:
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def solver_block(solver: Block, name: str) -> Optional[Block]:
    """The nested block ``name`` of a solver block, or None."""
    for block in solver.blocks:
        if block.name == str(name):
            return block
    return None
