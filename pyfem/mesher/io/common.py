# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Helpers shared by the writers."""

import os
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

from pyfem.mesher.mesh.data import Mesh


@dataclass(frozen=True)
class ExportSummary:
    """Counts of what was written. ``elements`` counts volume elements only."""

    path: Path
    nodes: int
    elements: int
    node_groups: dict[str, int]
    element_groups: dict[str, int]
    surface_groups: dict[str, int]


def write(path, mesh: Mesh, lines: Iterable[str]) -> ExportSummary:
    """Write lines to a temporary file, then replace the destination."""
    path = Path(path)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with open(temporary, "w", encoding="utf-8", newline="\n") as file:
            file.writelines(f"{line}\n" for line in lines)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return ExportSummary(
        path=path,
        nodes=mesh.n_nodes,
        elements=mesh.n_elements,
        node_groups={name: len(ids) for name, ids in mesh.node_groups.items()},
        element_groups={name: len(ids) for name, ids in mesh.element_groups.items()},
        surface_groups={name: len(rows) for name, rows in mesh.surface_groups.items()},
    )


def node_lines(mesh: Mesh) -> Iterator[str]:
    """Yield the node block; ``repr`` keeps the coordinates exact."""
    yield "<Nodes>"
    for index, (x, y, z) in enumerate(mesh.nodes.tolist()):
        yield f"  {index} {x!r} {y!r} {z!r} ;"
    yield "</Nodes>"


def surface_elements(mesh: Mesh) -> Iterator[tuple[str, int, list[int]]]:
    """Yield the group, ID and nodes of every surface element.

    Their IDs follow those of the volume elements. A face in two groups gives
    two elements, because a solver needs separate elements for each load.
    """
    index = mesh.n_elements
    for name in mesh.surface_groups:
        for nodes in mesh.surface_faces(name):
            yield name, index, nodes
            index += 1


def group_lines(kind: str, groups) -> Iterator[str]:
    """Yield group blocks. PyFEM ignores IDs that are separated by commas."""
    for name, ids in groups.items():
        yield ""
        yield f'<{kind} name = "{name}">'
        yield "{"
        values = ids.tolist()
        for start in range(0, len(values), 10):
            yield "  " + " ".join(map(str, values[start : start + 10]))
        yield "}"
        yield f"</{kind}>"
