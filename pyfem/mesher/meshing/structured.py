# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Structured hexahedral meshes in boxes."""

import numpy as np

from pyfem.mesher.core.errors import MeshingError
from pyfem.mesher.core.project import Project
from pyfem.mesher.geometry import occ


def constrain(gmsh, project: Project, geometry: occ.Geometry) -> None:
    """Apply transfinite constraints to axis-aligned boxes."""
    if project.refinements:
        raise MeshingError("Structured Hex8 meshes do not support local refinement")

    model = gmsh.model
    chosen: dict[int, tuple] = {}
    for solid, volumes in geometry.solids.items():
        label = project.label(solid)
        grid = project.grid_of(solid)
        if grid is None:
            raise MeshingError("Set the element divisions first")
        for volume in volumes:
            faces = model.getBoundary([(3, volume)], oriented=False)
            edges = model.getBoundary(faces, combined=False, oriented=False)
            curves = {tag for _, tag in edges}
            if len(faces) != 6 or len(curves) != 12:
                raise MeshingError(
                    f"Structured Hex8 meshes need solids that are boxes, but {label} "
                    f"has {len(faces)} faces and {len(curves)} edges. Boxes that "
                    "touch must share whole faces"
                )
            for curve in curves:
                axis = abs(_direction(gmsh, curve, project.tolerance)) - 1
                wanted = grid.divisions[axis], grid.grading[axis]
                other, found = chosen.setdefault(curve, (label, wanted))
                for value, needed, what in zip(
                    wanted, found, ("divisions", "a grading of"), strict=True
                ):
                    # The grading has no meaning for a single element.
                    if value != needed and (what == "divisions" or wanted[0] > 1):
                        pair = f"{needed:g} and {value:g}"
                        text = (
                            f"{pair} divisions"
                            if what == "divisions"
                            else f"{what} {pair}"
                        )
                        raise MeshingError(
                            f"{other} and {label} share an edge along "
                            f"{'xyz'[axis]} but have {text} there"
                        )

    for curve, (_, (count, grading)) in chosen.items():
        ratio = grading ** (1 / max(count - 1, 1))
        if _direction(gmsh, curve, project.tolerance) < 0:
            ratio = 1 / ratio
        # N elements along an open edge need N + 1 points.
        model.mesh.setTransfiniteCurve(curve, count + 1, "Progression", ratio)
    for _, surface in model.getEntities(2):
        model.mesh.setTransfiniteSurface(surface)
        model.mesh.setRecombine(2, surface)
    for _, volume in model.getEntities(3):
        model.mesh.setTransfiniteVolume(volume)


def _direction(gmsh, curve: int, tolerance: float) -> int:
    """Return 1, 2 or 3 for a curve along x, y or z, negative if reversed."""
    if gmsh.model.getType(1, curve) != "Line":
        raise MeshingError("Structured Hex8 meshes need straight edges")
    low, high = gmsh.model.getParametrizationBounds(1, curve)
    ends = np.reshape(gmsh.model.getValue(1, curve, [low[0], high[0]]), (2, 3))
    step = ends[1] - ends[0]
    axes = np.flatnonzero(np.abs(step) > tolerance)
    if len(axes) != 1:
        raise MeshingError("Structured Hex8 meshes need axis-aligned edges")
    return int(axes[0] + 1) * (1 if step[axes[0]] > 0 else -1)
