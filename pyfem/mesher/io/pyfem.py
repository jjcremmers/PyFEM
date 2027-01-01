# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Writer for PyFEM ``.dat`` files."""

import numpy as np

from pyfem.mesher.core.errors import ExportError
from pyfem.mesher.io.common import (
    ExportSummary,
    group_lines,
    node_lines,
    surface_elements,
    write,
)
from pyfem.mesher.mesh.data import Mesh

# Wedges need PyFEM 646dae7 or newer. Older versions give them twice their
# stiffness; see docs/file-contracts.md.
TOPOLOGIES = frozenset({"Tet4", "Hex8", "Wedge6"})

# PyFEM numbers a wedge in pairs of a bottom and a top node. The other
# topologies have the node ordering of Gmsh.
_ORDER = {"Wedge6": [0, 3, 1, 4, 2, 5]}


def write_pyfem(path, mesh: Mesh) -> ExportSummary:
    """Write a valid mesh for PyFEM.

    PyFEM stores the group name on each element line and uses it to find the
    element model in the ``.pro`` file, so every element needs one group.
    """
    for name in mesh.surface_groups:
        sizes = {len(nodes) for nodes in mesh.surface_faces(name)}
        if sizes != {4}:
            raise ExportError(
                f"Surface group '{name}' has 3-node faces, and the surface elements "
                "of PyFEM only work with 4 nodes in 3D. Use Hex8 elements, or for "
                "wedges only name faces along the sweep axis"
            )
    return write(path, mesh, _lines(mesh, _element_models(mesh)))


def _element_models(mesh: Mesh) -> list[str]:
    counts = np.zeros(mesh.n_elements, dtype=int)
    models = np.empty(mesh.n_elements, dtype=object)
    for name, ids in mesh.element_groups.items():
        counts[ids] += 1
        models[ids] = name
    if (counts == 0).any():
        raise ExportError(
            f"PyFEM needs an element group for every element; "
            f"{(counts == 0).sum()} elements have none"
        )
    if (counts > 1).any():
        raise ExportError("PyFEM cannot represent overlapping element groups")
    return models.tolist()


def _lines(mesh: Mesh, models: list[str]):
    yield from node_lines(mesh)
    yield ""
    yield "<Elements>"
    index = 0
    for block in mesh.blocks:
        order = _ORDER.get(block.topology.name, slice(None))
        for nodes in block.connectivity[:, order].tolist():
            yield f"  {index} '{models[index]}' {' '.join(map(str, nodes))} ;"
            index += 1
    for name, index, nodes in surface_elements(mesh):
        yield f"  {index} '{name}' {' '.join(map(str, nodes))} ;"
    yield "</Elements>"
    yield from group_lines("NodeGroup", mesh.node_groups)
