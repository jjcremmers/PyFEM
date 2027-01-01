# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Element sizes that vary in space."""

import numpy as np

from pyfem.mesher.core.errors import MeshingError
from pyfem.mesher.core.project import Project

Entity = tuple[int, int]


def apply_sizes(gmsh, project: Project, refined: list[list[Entity]], dim: int) -> None:
    """Apply the global size, the refinements and the curvature.

    ``refined`` gives the surfaces or curves of every refinement. Curvature is
    taken from all entities of dimension ``dim``.
    """
    if project.size is None:
        raise MeshingError("Set the global element size first")

    for option, value in {
        "Mesh.MeshSizeMax": project.size,
        "Mesh.MeshSizeMin": 0,
        "Mesh.MeshSizeExtendFromBoundary": 0,
        "Mesh.MeshSizeFromPoints": 0,
        "Mesh.MeshSizeFromCurvature": 0,
    }.items():
        gmsh.option.setNumber(option, value)

    fields = []
    for refinement, entities in zip(project.refinements, refined, strict=True):
        if refinement.size > project.size:
            raise MeshingError("A refinement size exceeds the global element size")
        slope = refinement.slope(project.size)
        fields.append(_grow(gmsh, entities, refinement.size, slope))
    if project.curvature is not None:
        slope = project.curvature.growth - 1
        for size, entities in _curved(gmsh, project, dim).items():
            fields.append(_grow(gmsh, entities, size, slope))

    if fields:
        field = gmsh.model.mesh.field
        smallest = field.add("Min")
        field.setNumbers(smallest, "FieldsList", fields)
        field.setAsBackgroundMesh(smallest)


def _grow(gmsh, entities: list[Entity], size: float, slope: float) -> int:
    """Return a field with a size at entities that increases with the distance."""
    boxes = np.array([gmsh.model.getBoundingBox(*entity) for entity in entities])
    length = np.linalg.norm(boxes[:, 3:] - boxes[:, :3], axis=1).max()
    field = gmsh.model.mesh.field
    distance = field.add("Distance")
    for dim, name in ((1, "CurvesList"), (2, "SurfacesList")):
        field.setNumbers(distance, name, sorted({t for d, t in entities if d == dim}))
    # Gmsh measures the distance to points on the entities. Points that are much
    # further apart than the elements would make the refinement patchy.
    samples = int(np.clip(2 * length / size, 100, 400))
    field.setNumber(distance, "Sampling", samples)
    result = field.add("MathEval")
    field.setString(result, "F", f"{size!r} + {float(slope)!r} * F{distance}")
    return result


def _curved(gmsh, project: Project, dim: int) -> dict[float, list[Entity]]:
    """Return the curved entities that need refinement, by element size.

    The smallest radius on an entity sets the size for all of it.
    """
    control = project.curvature
    floor = project.size / 10 if control.min_size is None else control.min_size
    if floor > project.size:
        raise MeshingError("The smallest size exceeds the global element size")

    found: dict[float, list[Entity]] = {}
    steps = np.linspace(0.02, 0.98, 15)
    for _, tag in gmsh.model.getEntities(dim):
        if gmsh.model.getType(dim, tag) in ("Plane", "Line"):
            continue
        lower, upper = map(np.array, gmsh.model.getParametrizationBounds(dim, tag))
        grid = np.stack(np.meshgrid(*[steps] * dim), axis=-1).reshape(-1, dim)
        points = (lower + grid * (upper - lower)).ravel()
        if dim == 1:
            values = np.abs(gmsh.model.getCurvature(1, tag, points))
        else:
            values = np.abs(gmsh.model.getPrincipalCurvatures(tag, points)[:2])
        values = values[np.isfinite(values)]
        largest = values.max() if len(values) else 0.0
        if largest <= 0:
            continue
        size = max(2 * np.pi / largest / control.elements, floor)
        if size < project.size:
            found.setdefault(float(f"{size:.6g}"), []).append((dim, tag))
    return found
