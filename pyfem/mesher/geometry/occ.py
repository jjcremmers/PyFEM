# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Build a project in the OpenCASCADE kernel of Gmsh and resolve face rules.

Entity tags are only meaningful within one Gmsh session and must not leave the
geometry and meshing packages.
"""

import math
from dataclasses import dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pyfem.mesher.core.errors import GeometryError, SelectionError, MesherError
from pyfem.mesher.core.project import (
    Boolean,
    BoundaryFaces,
    Box,
    Copy,
    Cylinder,
    ImportStep,
    InheritedFaces,
    Partition,
    PlanarFaces,
    Project,
    Ref,
    Rotate,
    Rule,
    SolidNodes,
    Translate,
)

_OCC_UNITS = {"um": "UM", "mm": "MM", "cm": "CM", "m": "M", "in": "INCH"}


@dataclass
class Geometry:
    """Kernel tags of a built project.

    ``problems`` holds the reason for each rule that could not be resolved.
    ``origins`` gives a lasting rule for faces, by solid and surface tag.
    """

    solids: dict[Ref, list[int]]
    faces: dict[Rule, list[int]] = field(default_factory=dict)
    problems: dict[Rule, str] = field(default_factory=dict)
    origins: dict[tuple[Ref, int], InheritedFaces | None] = field(default_factory=dict)


class Snapshot:
    """A copy of a solid as it was when an operation created it.

    Its faces have a fixed order, which survives editing of the parameters.
    """

    def __init__(self, gmsh, volumes: list[int]):
        self.volumes = volumes
        self.faces = boundary(gmsh, volumes)
        boxes = [gmsh.model.getBoundingBox(2, face) for face in self.faces]
        self.boxes = np.reshape(boxes, (-1, 6))

    def matches(self, gmsh, points, tolerance: float) -> list[int]:
        """Return the indices of the faces that contain all points."""
        points = np.asarray(points)
        near = (self.boxes[:, :3] <= points.min(axis=0) + tolerance).all(axis=1) & (
            self.boxes[:, 3:] >= points.max(axis=0) - tolerance
        ).all(axis=1)
        return [
            int(index)
            for index in np.flatnonzero(near)
            if all(self._on_face(gmsh, index, p, tolerance) for p in points)
        ]

    def _on_face(self, gmsh, index: int, point, tolerance: float) -> bool:
        face = self.faces[index]
        # Each test alone ignores the trimming of some kinds of surface.
        closest = gmsh.model.getClosestPoint(2, face, point)[0]
        return (
            np.linalg.norm(closest - point) <= tolerance
            and gmsh.model.isInside(2, face, point)
            and _inside(gmsh, self.volumes, point)
        )


def build(gmsh, project: Project, for_display: bool = False) -> Geometry:
    """Create the geometry, make bonded solids conform and resolve all rules.

    For display, unresolved rules are collected instead of raised, and the
    origin of every face is traced.
    """
    occ = gmsh.model.occ
    selections = [
        *project.node_groups.values(),
        *(r.faces for r in project.refinements),
    ]
    selections += project.surface_groups.values()
    rules = {leaf for selection in selections for leaf in selection.leaves()}
    sources = {rule.source for rule in rules if isinstance(rule, InheritedFaces)}
    if for_display:
        for ref in project.active_solids():
            sources.update(project.ancestors(ref))

    solids: dict[Ref, list[int]] = {}
    copies: dict[Ref, list[int]] = {}
    for index, operation in enumerate(project.operations):
        outputs = _apply(gmsh, project, operation, solids)
        for ref, tags in zip(project.outputs(index), outputs, strict=True):
            if not tags:
                raise GeometryError(f"{project.label(ref)} is empty")
            solids[ref] = tags
            if ref in sources:
                copies[ref] = _tags(occ.copy(_volumes(tags)))

    _bond(gmsh, project, solids)
    occ.synchronize()
    _check_bonds(gmsh, project, solids)

    snapshots = {ref: Snapshot(gmsh, tags) for ref, tags in copies.items()}
    geometry = Geometry(solids)
    for rule in rules:
        try:
            geometry.faces[rule] = _resolve(gmsh, project, solids, snapshots, rule)
        except MesherError as error:
            if not for_display:
                raise
            geometry.faces[rule] = []
            geometry.problems[rule] = str(error)
    if for_display:
        for ref, volumes in solids.items():
            for face in boundary(gmsh, volumes):
                origin = _origin(gmsh, project, snapshots, ref, face, volumes)
                geometry.origins[ref, face] = origin

    if copies:
        occ.remove(
            _volumes(v for tags in copies.values() for v in tags), recursive=True
        )
        occ.synchronize()
    return geometry


def _origin(gmsh, project, snapshots, ref, face, volumes) -> InheritedFaces | None:
    """Trace a face to the first operation that made it."""
    try:
        points = _samples(gmsh, face, volumes)
    except SelectionError:
        return None
    for source in project.ancestors(ref):
        snapshot = snapshots[source]
        found = snapshot.matches(gmsh, points, project.tolerance)
        if len(found) == 1:
            return InheritedFaces(ref, source, found[0], len(snapshot.faces))
    return None


def _volumes(tags) -> list[tuple[int, int]]:
    return [(3, tag) for tag in tags]


def _tags(entities) -> list[int]:
    return [tag for dim, tag in entities if dim == 3]


def _apply(gmsh, project: Project, operation, solids) -> list[list[int]]:
    """Run one operation and return the volume tags of each output."""
    occ = gmsh.model.occ
    if isinstance(operation, Box):
        return [[occ.addBox(*operation.origin, *operation.size)]]
    if isinstance(operation, Cylinder):
        return [[occ.addCylinder(*operation.origin, *operation.axis, operation.radius)]]
    if isinstance(operation, ImportStep):
        return _import_step(gmsh, project, operation)
    if isinstance(operation, Copy):
        return [_tags(occ.copy(_volumes(solids[operation.solid])))]

    if isinstance(operation, Boolean):
        target = _volumes(solids.pop(operation.target))
        tools = [v for ref in operation.tools for v in _volumes(solids.pop(ref))]
        function = {
            "subtract": occ.cut,
            "union": occ.fuse,
            "intersect": occ.intersect,
        }[operation.kind]
        return [_tags(function(target, tools)[0])]

    volumes = _volumes(solids.pop(operation.solid))
    if isinstance(operation, Translate):
        occ.translate(volumes, *operation.vector)
    elif isinstance(operation, Rotate):
        angle = math.radians(operation.angle)
        occ.rotate(volumes, *operation.origin, *operation.axis, angle)
    elif isinstance(operation, Partition):
        return _partition(occ, project, operation, volumes)
    else:
        raise TypeError(f"Unknown operation {operation!r}")
    return [_tags(volumes)]


def _import_step(gmsh, project: Project, operation: ImportStep) -> list[list[int]]:
    gmsh.option.setString("Geometry.OCCTargetUnit", _OCC_UNITS[project.units])
    with TemporaryDirectory(prefix="pyfem-mesher-") as folder:
        path = Path(folder) / "import.step"
        path.write_bytes(operation.content)
        tags = _tags(gmsh.model.occ.importShapes(str(path), format="step"))
    if len(tags) != operation.solids:
        raise GeometryError(
            f"{operation.name} contains {len(tags)} closed solids, "
            f"but the model expects {operation.solids}"
        )
    return [[tag] for tag in tags]


def _partition(occ, project: Project, operation: Partition, volumes):
    """Intersect a solid with a box on either side of the plane.

    The halves are separate here. The bond step joins them afterwards, so that
    later operations on one half cannot leave a mismatch.
    """
    boxes = np.array([occ.getBoundingBox(*volume) for volume in volumes])
    low, high = boxes[:, :3].min(axis=0), boxes[:, 3:].max(axis=0)
    axis, value = operation.axis, operation.value
    if not low[axis] + project.tolerance < value < high[axis] - project.tolerance:
        raise GeometryError(
            f"The plane {'xyz'[axis]} = {value:g} does not cut the solid, which "
            f"spans {low[axis]:g} to {high[axis]:g}"
        )

    margin = (high - low).max()
    low, high = low - margin, high + margin
    below, above = high.copy(), low.copy()
    below[axis] = above[axis] = value
    halves = []
    for start, end, part in (
        (low, below, occ.copy(volumes)),
        (above, high, volumes),
    ):
        side = occ.addBox(*start, *(end - start))
        halves.append(_tags(occ.intersect(part, [(3, side)])[0]))
    return halves


def _bonded_sets(project: Project) -> list[set[Ref]]:
    """Return the sets of active solids that must share their interfaces."""
    bonds = [set(_continued(project, bond)) for bond in project.bonds]
    for index, operation in enumerate(project.operations):
        if isinstance(operation, Partition):
            halves = project.outputs(index)
            bonds.append({s for half in halves for s in project.descendants(half)})

    merged: list[set[Ref]] = []
    for bond in bonds:
        joined = [other for other in merged if other & bond]
        merged = [other for other in merged if not other & bond]
        merged.append(bond.union(*joined))
    return [bond for bond in merged if len(bond) > 1]


def _continued(project: Project, refs) -> list[Ref]:
    result = []
    for ref in refs:
        found = project.descendants(ref)
        if not found:
            raise GeometryError(
                f"{project.label(ref)} no longer exists: it was used as a tool"
            )
        result += found
    return result


def _bond(gmsh, project: Project, solids) -> None:
    """Fragment bonded solids and update the volume tags of each."""
    for bond in _bonded_sets(project):
        parts = [(ref, volume) for ref in sorted(bond) for volume in solids[ref]]
        _, mapping = gmsh.model.occ.fragment(_volumes(v for _, v in parts), [])
        owners: dict[int, Ref] = {}
        for (ref, _), fragments in zip(parts, mapping, strict=True):
            for tag in _tags(fragments):
                if owners.setdefault(tag, ref) != ref:
                    raise GeometryError(
                        f"{project.label(owners[tag])} and {project.label(ref)} "
                        "overlap, so they cannot be bonded"
                    )
        for ref in bond:
            solids[ref] = sorted(tag for tag, owner in owners.items() if owner == ref)


def boundary(gmsh, volumes) -> list[int]:
    """Return the surface tags on the outside of a set of volumes."""
    faces = gmsh.model.getBoundary(_volumes(volumes), oriented=False)
    return sorted({tag for _, tag in faces})


def _check_bonds(gmsh, project: Project, solids) -> None:
    """Check that the solids of every requested bond touch each other."""
    for bond in project.bonds:
        waiting = {
            ref: set(boundary(gmsh, solids[ref])) for ref in _continued(project, bond)
        }
        _, reached = waiting.popitem()
        while touching := [ref for ref, faces in waiting.items() if faces & reached]:
            for ref in touching:
                reached |= waiting.pop(ref)
        if waiting:
            names = ", ".join(map(project.label, waiting))
            raise GeometryError(f"Bonded solids do not share a face: {names}")


def _resolve(gmsh, project: Project, solids, snapshots, rule: Rule) -> list[int]:
    """Return the surface tags that satisfy a simple rule."""
    parents = _continued(project, [rule.solid])
    volumes = [tag for ref in parents for tag in solids[ref]]
    tags = boundary(gmsh, volumes)
    tolerance = project.tolerance
    required = None

    if isinstance(rule, SolidNodes):
        return []
    if isinstance(rule, BoundaryFaces):
        found = tags
        if rule.exterior:
            found = [t for t in tags if len(gmsh.model.getAdjacencies(2, t)[0]) == 1]
    elif isinstance(rule, PlanarFaces):
        found = [t for t in tags if _on_plane(gmsh, t, rule, tolerance)]
    elif isinstance(rule, InheritedFaces):
        source = snapshots[rule.source]
        if rule.index is not None and len(source.faces) != rule.n_faces:
            raise SelectionError(
                f"{project.label(rule.source)} now has {len(source.faces)} faces "
                f"instead of {rule.n_faces}, so a picked face is no longer certain. "
                "Pick it again"
            )
        found = []
        for tag in tags:
            points = _samples(gmsh, tag, volumes)
            matches = source.matches(gmsh, points, tolerance)
            if rule.index in matches or (rule.index is None and matches):
                found.append(tag)
    else:
        found = [t for t in tags if _on_cylinder(gmsh, t, rule, tolerance)]
        required = rule.count

    if not found:
        raise SelectionError(f"No face matches {rule}")
    if required is not None and len(found) != required:
        raise SelectionError(
            f"Expected {required} faces but found {len(found)}: {rule}"
        )
    return found


def _parallel(first, second) -> bool:
    first, second = np.asarray(first), np.asarray(second)
    product = np.linalg.norm(first) * np.linalg.norm(second)
    return np.linalg.norm(np.cross(first, second)) <= 1e-9 * product


def _middle(gmsh, tag: int) -> list[float]:
    low, high = gmsh.model.getParametrizationBounds(2, tag)
    return [(a + b) / 2 for a, b in zip(low, high, strict=True)]


def _on_plane(gmsh, tag: int, rule: PlanarFaces, tolerance: float) -> bool:
    if gmsh.model.getType(2, tag) != "Plane":
        return False
    uv = _middle(gmsh, tag)
    point = gmsh.model.getValue(2, tag, uv)
    return abs(point[rule.axis] - rule.value) <= tolerance and _parallel(
        gmsh.model.getNormal(tag, uv), np.eye(3)[rule.axis]
    )


def _on_cylinder(gmsh, tag: int, rule, tolerance: float) -> bool:
    if gmsh.model.getType(2, tag) != "Cylinder":
        return False
    uv = _middle(gmsh, tag)
    radius = 1 / gmsh.model.getCurvature(2, tag, uv)[0]
    # The second parameter of an OpenCASCADE cylinder runs along its axis.
    axis = gmsh.model.getDerivative(2, tag, uv)[3:]
    return abs(radius - rule.radius) <= tolerance and _parallel(axis, rule.axis)


def _inside(gmsh, volumes, point) -> bool:
    """Whether a point is in or on any of the volumes."""
    return any(gmsh.model.isInside(3, volume, point) for volume in volumes)


def _samples(gmsh, tag: int, volumes) -> list[np.ndarray]:
    """Return up to five points spread over a trimmed face.

    The volume test is needed because Gmsh 4.12 ignores the trimming of some
    surfaces when it tests whether a point is on a face.
    """
    low, high = map(np.array, gmsh.model.getParametrizationBounds(2, tag))
    for n in (6, 25, 100):
        steps = (np.arange(n) + 0.5) / n
        points = []
        for s in steps:
            for t in steps:
                uv = low + (high - low) * [s, t]
                point = gmsh.model.getValue(2, tag, uv)
                if gmsh.model.isInside(2, tag, point) and _inside(gmsh, volumes, point):
                    points.append(point)
        if points:
            chosen = np.linspace(0, len(points) - 1, 5).round().astype(int)
            return [points[i] for i in np.unique(chosen)]
    raise SelectionError(f"Face {tag} is too narrow to compare with another solid")
