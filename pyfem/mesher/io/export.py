# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Choose a writer and check the mesh before anything is written."""

from pathlib import Path

from pyfem.mesher.core.errors import ExportError
from pyfem.mesher.io import dawn, pyfem, vtu
from pyfem.mesher.io.common import ExportSummary
from pyfem.mesher.mesh.data import Mesh
from pyfem.mesher.mesh.quality import require_valid

WRITERS = {
    "dawn": (dawn.write_dawn, dawn.TOPOLOGIES),
    "pyfem": (pyfem.write_pyfem, pyfem.TOPOLOGIES),
    "vtu": (vtu.write_vtu, vtu.TOPOLOGIES),
}


def export(path, mesh: Mesh, format: str | None = None) -> ExportSummary:
    """Validate and write a mesh. Dawn and PyFEM share the ``.dat`` suffix, so
    those need an explicit format."""
    name = format or Path(path).suffix.lstrip(".")
    if name not in WRITERS:
        raise ExportError(f"Give a format for {path}: {', '.join(WRITERS)}")
    writer, supported = WRITERS[name]
    for block in mesh.blocks:
        if block.topology.name not in supported:
            raise ExportError(f"{name} does not support {block.topology.name}")
    require_valid(mesh)
    return writer(path, mesh)
