# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Measure the geometry of a project without meshing it."""

from dataclasses import dataclass

import numpy as np

from pyfem.mesher.core.errors import GeometryError
from pyfem.mesher.core.project import Project, Ref, Vector
from pyfem.mesher.geometry import occ
from pyfem.mesher.geometry.session import gmsh_session


@dataclass(frozen=True)
class SolidInfo:
    """Measurements of a solid in project units."""

    volume: float
    lower: Vector
    upper: Vector
    n_faces: int


def inspect(project: Project) -> dict[Ref, SolidInfo]:
    """Build the geometry and measure every active solid."""
    with gmsh_session(GeometryError) as gmsh:
        geometry = occ.build(gmsh, project)
        return {
            ref: measure(gmsh, tags) for ref, tags in sorted(geometry.solids.items())
        }


def measure(gmsh, tags: list[int]) -> SolidInfo:
    """Measure the volumes that form one solid."""
    volumes = [(3, tag) for tag in tags]
    boxes = np.array([gmsh.model.occ.getBoundingBox(*volume) for volume in volumes])
    return SolidInfo(
        volume=sum(gmsh.model.occ.getMass(*volume) for volume in volumes),
        lower=tuple(boxes[:, :3].min(axis=0).tolist()),
        upper=tuple(boxes[:, 3:].max(axis=0).tolist()),
        n_faces=len(gmsh.model.getBoundary(volumes, oriented=False)),
    )
