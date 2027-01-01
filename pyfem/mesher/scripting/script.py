# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Write a project as a Python script that builds the same model."""

import re
from pathlib import Path

from pyfem.mesher.core.errors import MesherError
from pyfem.mesher.core.project import (
    Boolean,
    BoundaryFaces,
    Box,
    Combined,
    Copy,
    Cylinder,
    CylindricalFaces,
    Grid,
    ImportStep,
    InheritedFaces,
    Layers,
    Partition,
    PlanarFaces,
    Project,
    Ref,
    Rotate,
    Rule,
    SolidNodes,
    Translate,
)

_WIDTH = 88
_OPERATORS = {"union": "|", "intersection": "&", "difference": "-"}


def write_script(path, project: Project) -> Path:
    """Write the script, and imported STEP files in a folder next to it.

    The names of solids in the script have the numbers that the application
    shows in its model tree.
    """
    path = Path(path)
    folder = path.with_name(f"{path.stem}_files")
    files = _step_files(project)
    text = _script(project, folder.name, files)
    if files:
        folder.mkdir(exist_ok=True)
        for index, name in files.items():
            (folder / name).write_bytes(project.operations[index].content)
    path.write_text(text, encoding="utf-8")
    return path


def _step_files(project: Project) -> dict[int, str]:
    """Return a safe and unique file name for each imported file."""
    files: dict[int, str] = {}
    for index, operation in enumerate(project.operations):
        if isinstance(operation, ImportStep):
            # The name comes from a project file, so it could hold any path.
            name = re.sub(r"[^\w.-]", "_", Path(operation.name).name).lstrip(".")
            if not name or name.lower() in {other.lower() for other in files.values()}:
                name = f"{index}_{name or 'import.step'}"
            files[index] = name
    return files


def _script(project: Project, folder: str, files: dict[int, str]) -> str:
    names = _names(project)
    lines = ['"""A geometry written by PyFEM."""', ""]
    if files:
        lines += ["from pathlib import Path", ""]
    lines += ["from pyfem.mesher import Model", ""]
    if files:
        lines += [f"FILES = Path(__file__).parent / {_text(folder)}", ""]
    arguments = [_text(project.name), _text(project.units)]
    if project.tolerance != 1e-6:
        arguments.append(f"tolerance={_value(project.tolerance)}")
    lines.append(_call("model = Model", arguments))

    slots = _statements(project, names)
    lines += slots[0]
    for index, operation in enumerate(project.operations):
        results = ", ".join(names[ref] for ref in project.outputs(index))
        method, arguments = _operation(operation, names, files.get(index))
        lines.append(_call(f"{results} = model.{method}", arguments))
        if slots[index + 1]:
            lines += ["", *slots[index + 1]]
            if index + 1 < len(project.operations):
                lines.append("")

    lines += ["", *_mesh_settings(project)]
    return "\n".join(lines).rstrip() + "\n"


def _names(project: Project) -> dict[Ref, str]:
    names = {}
    for index, operation in enumerate(project.operations):
        kind = type(operation).__name__.lower()
        if isinstance(operation, Boolean):
            kind = operation.kind
        elif isinstance(operation, ImportStep):
            kind = "imported"
        outputs = project.outputs(index)
        for ref in outputs:
            suffix = "" if len(outputs) == 1 else f"_{ref.output}"
            if isinstance(operation, Partition):
                suffix = ("_below", "_above")[ref.output]
            names[ref] = f"{kind}_{index}{suffix}"
    return names


def _operation(operation, names, file: str | None) -> tuple[str, list[str]]:
    """Return the method of the model and its arguments."""
    match operation:
        case Box(origin, size):
            return "box", [_value(origin), _value(size)]
        case Cylinder(origin, axis, radius):
            return "cylinder", [_value(origin), _value(axis), _value(radius)]
        case ImportStep():
            arguments = [f"FILES / {_text(file)}"]
            if operation.solids != 1:
                arguments.append(f"solids={_value(operation.solids)}")
            return "import_step", arguments
        case Copy(solid):
            return "copy", [names[solid]]
        case Translate(solid, vector):
            return "translate", [names[solid], _value(vector)]
        case Rotate(solid, origin, axis, angle):
            values = [_value(value) for value in (origin, axis, angle)]
            return "rotate", [names[solid], *values]
        case Partition(solid, axis, value):
            return "partition", [names[solid], f"{'xyz'[axis]}={_value(value)}"]
        case Boolean():
            return operation.kind, [names[ref] for ref in operation.inputs]
    raise MesherError(f"Cannot write {type(operation).__name__} in a script")


def _statements(project: Project, names) -> list[list[str]]:
    """Return the statements that follow each number of operations.

    A group can only be made while its solid is still in the model, so some
    must come before a later operation. Statements of one kind keep their order,
    because it sets the order of the exported groups.
    """
    kinds: list[list[tuple[tuple[Ref, ...], str]]] = [
        [
            (bond, _call("model.bond", [names[ref] for ref in bond]))
            for bond in project.bonds
        ],
        [
            (_solids(rule), _group("node_group", name, _rule(rule, names)))
            for name, rule in project.node_groups.items()
        ],
        [
            ((ref,), _group("element_group", name, names[ref]))
            for name, ref in project.element_groups.items()
        ],
        [
            (_solids(rule), _group("surface_group", name, _rule(rule, names)))
            for name, rule in project.surface_groups.items()
        ],
        [
            (
                _solids(refinement.faces),
                _call(
                    "model.mesh.refine",
                    [
                        _rule(refinement.faces, names),
                        *_options(refinement, "size", "distance", "growth"),
                    ],
                ),
            )
            for refinement in project.refinements
        ],
        [
            ((ref,), _divisions(grid, f"solid={names[ref]}"))
            for ref, grid in project.local_grids.items()
        ],
        [
            ((ref,), _layers(layers, f"solid={names[ref]}"))
            for ref, layers in project.local_layers.items()
        ],
    ]
    count = len(project.operations)
    # The number of operations after which a solid has gone.
    gone = {
        ref: index
        for index, operation in enumerate(project.operations)
        for ref in operation.consumed
    }
    slots: list[list[str]] = [[] for _ in range(count + 1)]
    for statements in kinds:
        # As late as possible, which keeps the operations together.
        latest = count
        placed = []
        for solids, text in reversed(statements):
            latest = min([latest, *(gone.get(ref, count) for ref in solids)])
            if latest <= max(ref.operation for ref in solids):
                raise MesherError(
                    "The groups of this project cannot be written in one script"
                )
            placed.append((latest, text))
        for slot, text in reversed(placed):
            slots[slot].append(text)
    return slots


def _solids(rule: Rule) -> tuple[Ref, ...]:
    return tuple(leaf.solid for leaf in rule.leaves())


def _group(method: str, name: str, selection: str) -> str:
    return _call(f"model.{method}", [_text(name), selection])


def _rule(rule: Rule, names) -> str:
    if isinstance(rule, Combined):
        parts = [
            f"({text})" if isinstance(part, Combined) and len(part.rules) > 1 else text
            for part in rule.rules
            for text in [_rule(part, names)]
        ]
        return f" {_OPERATORS[rule.kind]} ".join(parts)
    solid = names[rule.solid]
    match rule:
        case SolidNodes():
            return f"{solid}.nodes"
        case PlanarFaces(_, axis, value):
            return f"{solid}.faces.at({'xyz'[axis]}={_value(value)})"
        case CylindricalFaces(_, axis, radius, count):
            arguments = [_value(axis), _value(radius)]
            if count != 1:
                arguments.append(f"count={_value(count)}")
            return f"{solid}.faces.cylindrical({', '.join(arguments)})"
        case InheritedFaces(_, source, index, n_faces):
            arguments = [names[source]]
            if index is not None:
                arguments += [f"face={_value(index)}", f"n_faces={_value(n_faces)}"]
            return f"{solid}.faces.inherited_from({', '.join(arguments)})"
        case BoundaryFaces(_, exterior):
            return f"{solid}.faces.{'exterior' if exterior else 'all'}()"
    raise MesherError(f"Cannot write {type(rule).__name__} in a script")


def _divisions(grid: Grid, *more: str) -> str:
    arguments = [_value(n) for n in grid.divisions]
    if grid.grading != (1, 1, 1):
        arguments.append(f"grading={_value(grid.grading)}")
    return _call("model.mesh.set_divisions", [*arguments, *more])


def _layers(layers: Layers, *more: str) -> str:
    arguments = [_value(layers.count)]
    if layers.grading != 1:
        arguments.append(f"grading={_value(layers.grading)}")
    return _call("model.mesh.set_layers", [*arguments, *more])


def _options(item, *fields: str) -> list[str]:
    values = {name: getattr(item, name) for name in fields}
    return [f"{k}={_value(v)}" for k, v in values.items() if v is not None]


def _mesh_settings(project: Project) -> list[str]:
    lines = []
    if project.size is not None:
        lines.append(f"model.mesh.set_size({_value(project.size)})")
    if project.curvature is not None:
        options = _options(project.curvature, "elements", "min_size", "growth")
        lines.append(_call("model.mesh.refine_curvature", options))
    if project.grid is not None:
        lines.append(_divisions(project.grid))
    if project.layers is not None:
        lines.append(_layers(project.layers))
    if project.sweep_axis != 2:
        lines.append(f'model.mesh.set_sweep_axis("{"xyz"[project.sweep_axis]}")')
    if project.mesh_type is None or not project.operations:
        return lines
    if not _ready(project):
        return [*lines, "# Set the size of the elements before generating a mesh."]
    element, swept = project.mesh_type
    arguments = [_text(element), *(["swept=True"] if swept else [])]
    return [
        *lines,
        _call("model.mesh.generate", arguments),
        "model.mesh.validate(raise_on_error=True)",
        "",
        "# Export the mesh, for example:",
        '# model.export("mesh.dat", format="dawn")',
        '# model.export("mesh.vtu")',
    ]


def _ready(project: Project) -> bool:
    """Return whether the project has the settings that its mesh type needs."""
    element, swept = project.mesh_type
    solids = project.active_solids()
    if element == "Hex8" and not swept:
        return all(project.grid_of(ref) for ref in solids)
    has_layers = not swept or all(project.layers_of(ref) for ref in solids)
    return project.size is not None and has_layers


def _text(value) -> str:
    """Return a string literal in double quotes where that is possible."""
    text = repr(str(value))
    if text[0] == "'" and '"' not in text and "\\'" not in text:
        return f'"{text[1:-1]}"'
    return text


def _value(value) -> str:
    """Return a literal that gives exactly the same number."""
    if isinstance(value, tuple):
        return f"({', '.join(map(_value, value))})"
    if isinstance(value, float) and value.is_integer() and 0 < abs(value) < 1e15:
        return str(int(value))
    if isinstance(value, float) and repr(value) == "0.0":
        return "0"
    return repr(value)


def _call(function: str, arguments: list[str]) -> str:
    """Return a call, with one argument per line if it does not fit on one."""
    line = f"{function}({', '.join(arguments)})"
    if len(line) <= _WIDTH:
        return line
    rows = []
    for argument in arguments:
        if len(argument) > _WIDTH - 5:
            argument = _broken(argument)
        rows.append(f"    {argument},")
    return "\n".join([f"{function}(", *rows, ")"])


def _broken(selection: str) -> str:
    """Put each part of a combination of selections on its own line."""
    depth, parts = 0, [""]
    for word in selection.split(" "):
        if depth == 0 and word in _OPERATORS.values():
            parts.append("")
        parts[-1] += f"{word} "
        depth += word.count("(") - word.count(")")
    return "\n    ".join(part.rstrip() for part in parts)
