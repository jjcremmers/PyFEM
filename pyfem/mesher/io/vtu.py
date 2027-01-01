# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Writer for ASCII VTU files, for inspection in ParaView."""

import numpy as np

from pyfem.mesher.io.common import ExportSummary, surface_elements, write
from pyfem.mesher.mesh.data import Mesh
from pyfem.mesher.mesh.quality import element_quality, element_volumes
from pyfem.mesher.mesh.sizes import element_sizes

TOPOLOGIES = frozenset({"Tet4", "Hex8", "Wedge6"})

# VTK cell types of surface elements, by number of nodes.
_FACE_TYPES = {3: 5, 4: 9}


def write_vtu(path, mesh: Mesh) -> ExportSummary:
    """Write a mesh with its groups as 0/1 fields, element volumes, sizes
    and quality.

    Surface elements are extra cells, with zeros for the last three.
    """
    return write(path, mesh, _lines(mesh))


def _array(name: str, kind: str, rows, components: int = 1):
    yield (
        f'<DataArray type="{kind}" Name="{name}" '
        f'NumberOfComponents="{components}" format="ascii">'
    )
    for row in rows:
        yield " ".join(map(repr, row)) if isinstance(row, list) else repr(row)
    yield "</DataArray>"


def _flags(prefix: str, groups, size: int):
    for name, ids in groups.items():
        flags = np.zeros(size, dtype=int)
        flags[ids] = 1
        yield from _array(f"{prefix}:{name}", "UInt8", flags.tolist())


def _lines(mesh: Mesh):
    surfaces = list(surface_elements(mesh))
    n_cells = mesh.n_elements + len(surfaces)
    connectivity = [nodes for _, nodes in mesh.elements()]
    connectivity += [nodes for _, _, nodes in surfaces]
    types = [b.topology.vtk_type for b in mesh.blocks for _ in b.connectivity]
    types += [_FACE_TYPES[len(nodes)] for _, _, nodes in surfaces]
    volumes = [*element_volumes(mesh).tolist(), *(0.0 for _ in surfaces)]
    sizes = [*element_sizes(mesh).tolist(), *(0.0 for _ in surfaces)]
    quality = {
        name: [*values.tolist(), *(0.0 for _ in surfaces)]
        for name, values in element_quality(mesh).items()
    }
    ids = {name: [] for name in mesh.surface_groups}
    for name, index, _ in surfaces:
        ids[name].append(index)

    yield '<?xml version="1.0"?>'
    yield '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">'
    yield "<UnstructuredGrid>"
    yield f'<Piece NumberOfPoints="{mesh.n_nodes}" NumberOfCells="{n_cells}">'
    yield "<Points>"
    yield from _array("Points", "Float64", mesh.nodes.tolist(), 3)
    yield "</Points>"
    yield "<Cells>"
    yield from _array("connectivity", "Int64", connectivity)
    offsets = np.cumsum([len(nodes) for nodes in connectivity]).tolist()
    yield from _array("offsets", "Int64", offsets)
    yield from _array("types", "UInt8", types)
    yield "</Cells>"
    yield "<PointData>"
    yield from _flags("node_group", mesh.node_groups, mesh.n_nodes)
    yield "</PointData>"
    yield "<CellData>"
    yield from _array("volume", "Float64", volumes)
    yield from _array("size", "Float64", sizes)
    for name, values in quality.items():
        yield from _array(name, "Float64", values)
    yield from _flags("element_group", mesh.element_groups, n_cells)
    yield from _flags("surface_group", ids, n_cells)
    yield "</CellData>"
    yield "</Piece>"
    yield "</UnstructuredGrid>"
    yield "</VTKFile>"
