# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Writer for Dawn ``.dat`` files."""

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

# Dawn uses the node ordering of Gmsh for all supported topologies, so no
# permutation is needed. See docs/file-contracts.md.
TOPOLOGIES = frozenset({"Tet4", "Hex8", "Wedge6"})


def write_dawn(path, mesh: Mesh) -> ExportSummary:
    """Write a valid mesh for Dawn."""
    grouped = [ids for ids in mesh.element_groups.values()]
    n_grouped = len(np.unique(np.concatenate(grouped))) if grouped else 0
    if mesh.surface_groups and n_grouped < mesh.n_elements:
        # Otherwise only "all" could select the volume, with the surfaces in it.
        raise ExportError(
            "A mesh with surface groups needs an element group for every element; "
            f"{mesh.n_elements - n_grouped} elements have none"
        )
    for name in mesh.surface_groups:
        if len({len(nodes) for nodes in mesh.surface_faces(name)}) > 1:
            raise ExportError(
                f"Surface group '{name}' mixes 3-node and 4-node faces, but Dawn "
                "uses one shape for a whole load. Name the ends and sides separately"
            )
    return write(path, mesh, _lines(mesh))


def _lines(mesh: Mesh):
    yield from node_lines(mesh)
    yield ""
    yield "<Elements>"
    for index, nodes in mesh.elements():
        yield f"  {index} {' '.join(map(str, nodes))} ;"
    surfaces: dict[str, list[int]] = {name: [] for name in mesh.surface_groups}
    for name, index, nodes in surface_elements(mesh):
        surfaces[name].append(index)
        yield f"  {index} {' '.join(map(str, nodes))} ;"
    yield "</Elements>"
    yield from group_lines("ElementGroup", mesh.element_groups)
    ids = {name: np.array(indices) for name, indices in surfaces.items()}
    yield from group_lines("ElementGroup", ids)
    yield from group_lines("NodeGroup", mesh.node_groups)
