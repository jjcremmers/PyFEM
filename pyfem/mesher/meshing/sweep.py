# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Sweep a cross-section along an axis in layers of wedges or hexahedra.

Solids that touch are projected on one plane. That plan is meshed once, and
every node of the result is a node of the plan at a certain level. Solids on
top of each other or side by side therefore share their nodes, as long as they
have the same levels along a shared side.
"""

from dataclasses import dataclass, field

import numpy as np

from pyfem.mesher.core.errors import MeshingError
from pyfem.mesher.core.project import Layers, Project, Ref, face_rules
from pyfem.mesher.geometry import occ
from pyfem.mesher.mesh.topology import Topology
from pyfem.mesher.meshing.entities import EntityMesh
from pyfem.mesher.meshing.fields import apply_sizes

# Values of Mesh.Algorithm, RecombinationAlgorithm and SubdivisionAlgorithm.
_QUADRILATERAL_METHODS = (
    (8, 2, 0),
    (8, 3, 0),
    (6, 3, 0),
    (6, 2, 0),
    (5, 2, 0),
    (8, 1, 1),
    (6, 1, 1),
)
_GOOD_QUALITY = 0.1


@dataclass
class _Column:
    """A volume between two parallel planes. Faces and curves are Gmsh tags."""

    solid: Ref
    volume: int
    bottom: list[int]
    top: list[int]
    sides: list[int]
    levels: np.ndarray


@dataclass
class _Side:
    """A surface parallel to the axis.

    ``curves`` are at its lower end. ``upright`` gives the extent of the others.
    """

    low: float
    high: float
    curves: list[int]
    upright: dict[int, tuple[float, float]] = field(default_factory=dict)


def sweep(
    gmsh, project: Project, geometry: occ.Geometry, topology: Topology
) -> EntityMesh:
    """Mesh all solids in layers along the sweep axis of the project."""
    refined = [
        sorted({tag for rule in face_rules(r.faces) for tag in geometry.faces[rule]})
        for r in project.refinements
    ]
    heights: dict[int, float] = {}
    sides: dict[int, _Side] = {}
    columns = [
        _column(gmsh, project, ref, volume, heights, sides)
        for ref, volumes in geometry.solids.items()
        for volume in volumes
    ]
    _check_levels(project, columns, sides)
    plan = _project(gmsh, project, columns, heights, sides)
    for column in columns:
        lower, upper = (
            {region for face in faces for region in plan[2, face]}
            for faces in (column.bottom, column.top)
        )
        if lower != upper:
            raise _not_sweepable(project, column.solid, "its two ends differ")

    flat = [[e for tag in tags for e in _on_plan(plan, tag)] for tags in refined]
    apply_sizes(gmsh, project, flat, dim=1)
    if topology.name == "Hex8":
        _divide_in_quadrilaterals(gmsh)
    else:
        gmsh.model.mesh.generate(2)
    return _stack(gmsh, project, topology, columns, heights, sides, plan)


def _divide_in_quadrilaterals(gmsh) -> None:
    """Mesh the plan with quadrilaterals only.

    No method of Gmsh always succeeds without triangles, except the last ones,
    which divide every face of a mixed mesh. That gives more and less regular
    elements. The first good result is used, or else the best valid one.
    """
    mesh = gmsh.model.mesh
    gmsh.option.setNumber("Mesh.RecombineAll", 1)

    def attempt(method) -> float:
        """Return the lowest scaled Jacobian, or -1 for an unusable mesh."""
        names = ("Algorithm", "RecombinationAlgorithm", "SubdivisionAlgorithm")
        for name, value in zip(names, method, strict=True):
            gmsh.option.setNumber(f"Mesh.{name}", value)
        mesh.clear()
        try:
            mesh.generate(2)
        except Exception:  # Gmsh has no other type, for example for an odd edge.
            return -1
        triangle, quadrilateral = (
            mesh.getElementType(name, 1) for name in ("Triangle", "Quadrangle")
        )
        if len(mesh.getElementsByType(triangle)[0]):
            return -1
        elements = mesh.getElementsByType(quadrilateral)[0]
        return min(mesh.getElementQualities(elements, "minSJ"), default=-1)

    results = {}
    for method in _QUADRILATERAL_METHODS:
        results[method] = attempt(method)
        if results[method] >= _GOOD_QUALITY:
            return
    best = max(results, key=results.get)
    if results[best] <= 0 or attempt(best) <= 0:
        raise MeshingError(
            "The cross-section could not be divided into quadrilaterals. Change the "
            "element size, or use Wedge6 elements"
        )


def layer_levels(low: float, high: float, layers: Layers) -> np.ndarray:
    """Return the positions of the layer boundaries."""
    steps = np.arange(layers.count) / max(layers.count - 1, 1)
    sizes = layers.grading**steps
    levels = low + (high - low) * np.append(0, np.cumsum(sizes)) / sizes.sum()
    levels[-1] = high
    return levels


def _not_sweepable(project: Project, solid: Ref, reason: str) -> MeshingError:
    axis = "xyz"[project.sweep_axis]
    return MeshingError(
        f"{project.label(solid)} cannot be swept along {axis}: {reason}"
    )


def _column(gmsh, project: Project, solid: Ref, volume: int, heights, sides):
    """Check that a volume is a straight column and collect its surfaces."""
    axis, tolerance = project.sweep_axis, project.tolerance
    flat = {}
    others = []
    for tag in occ.boundary(gmsh, [volume]):
        height = _height(gmsh, tag, axis)
        if height is None:
            others.append(tag)
        else:
            flat[tag] = height
    if not flat:
        raise _not_sweepable(project, solid, "it has no flat ends")
    low, high = min(flat.values()), max(flat.values())
    ends = {
        tag: min((low, high), key=lambda end, h=height: abs(end - h))
        for tag, height in flat.items()
    }
    for tag, height in flat.items():
        if abs(height - ends[tag]) > tolerance:
            name = "xyz"[axis]
            raise _not_sweepable(
                project,
                solid,
                f"its cross-section changes at {name} = {height:g}. "
                "Partition the solid there",
            )
    bottom = [tag for tag, end in ends.items() if end == low]
    top = [tag for tag, end in ends.items() if end == high]
    if not bottom or not top or high - low <= tolerance:
        raise _not_sweepable(project, solid, "it has only one flat end")

    mass = gmsh.model.occ.getMass
    area = sum(mass(2, tag) for tag in bottom)
    if abs(mass(3, volume) / (area * (high - low)) - 1) > 1e-5:
        raise _not_sweepable(project, solid, "its cross-section is not constant")
    layers = project.layers_of(solid)
    if layers is None:
        raise MeshingError("Set the number of layers first")
    for tag in others:
        if tag not in sides:
            sides[tag] = _side(gmsh, project, solid, tag)
    heights.update(ends)
    levels = layer_levels(low, high, layers)
    return _Column(solid, volume, bottom, top, others, levels)


def _height(gmsh, tag: int, axis: int) -> float | None:
    """Return the position of a face that is perpendicular to the axis."""
    if gmsh.model.getType(2, tag) != "Plane":
        return None
    low, high = map(np.array, gmsh.model.getParametrizationBounds(2, tag))
    middle = (low + high) / 2
    normal = gmsh.model.getNormal(tag, middle)
    if abs(abs(normal[axis]) - 1) > 1e-9:
        return None
    return float(gmsh.model.getValue(2, tag, middle)[axis])


def _side(gmsh, project: Project, solid: Ref, tag: int) -> _Side:
    """Find the lower curves and the extent of a surface along the axis."""
    ranges = {}
    curves = gmsh.model.getBoundary([(2, tag)], combined=False, oriented=False)
    for _, curve in set(curves):
        low, high = gmsh.model.getParametrizationBounds(1, curve)
        points = gmsh.model.getValue(1, curve, np.linspace(low[0], high[0], 5))
        along = np.reshape(points, (-1, 3))[:, project.sweep_axis]
        ranges[curve] = float(along.min()), float(along.max())
    low = min(start for start, _ in ranges.values())
    high = max(end for _, end in ranges.values())
    lower = [c for c, (_, end) in ranges.items() if end - low <= project.tolerance]
    if not lower or high - low <= project.tolerance:
        raise _not_sweepable(project, solid, "a side is not parallel to the axis")
    upright = {
        curve: (start, end)
        for curve, (start, end) in ranges.items()
        if end - start > project.tolerance
    }
    return _Side(low, high, lower, upright)


def _within(levels: np.ndarray, low: float, high: float, tolerance: float):
    return levels[(levels >= low - tolerance) & (levels <= high + tolerance)]


def _check_levels(project: Project, columns: list[_Column], sides) -> None:
    """Compare the layers of solids that share a side or an upright edge."""
    seen: dict[tuple[int, int], tuple[_Column, np.ndarray]] = {}
    for column in columns:
        extents = {(2, tag): (sides[tag].low, sides[tag].high) for tag in column.sides}
        for tag in column.sides:
            extents.update({(1, c): e for c, e in sides[tag].upright.items()})
        for entity, (low, high) in extents.items():
            levels = _within(column.levels, low, high, project.tolerance)
            # A neighbour can end halfway, where this column needs a level too.
            ends = np.abs(np.subtract.outer([low, high], levels))
            if len(levels) < 2 or (ends.min(axis=1) > project.tolerance).any():
                raise MeshingError(
                    f"{project.label(column.solid)} needs a layer boundary at "
                    f"{low:g} and {high:g}, where a neighbour starts or ends. "
                    "Change its layers or partition it there"
                )
            other, expected = seen.setdefault(entity, (column, levels))
            pair = f"{project.label(other.solid)} and {project.label(column.solid)}"
            if len(levels) != len(expected):
                raise MeshingError(
                    f"{pair} share a side but have {len(expected) - 1} and "
                    f"{len(levels) - 1} layers there"
                )
            if np.abs(levels - expected).max() > project.tolerance:
                raise MeshingError(
                    f"{pair} share a side but have layers of different height there. "
                    "Give them the same grading"
                )


def _touching(gmsh, columns: list[_Column]) -> list[list[_Column]]:
    """Group the columns that share a point, curve or surface."""
    groups: list[tuple[set, list[_Column]]] = []
    for column in columns:
        entities = set()
        current = [(3, column.volume)]
        while current:
            current = gmsh.model.getBoundary(current, combined=False, oriented=False)
            entities.update(current)
            current = [entity for entity in set(current) if entity[0] > 0]
        joined = [group for group in groups if group[0] & entities]
        groups = [group for group in groups if not group[0] & entities]
        groups.append(
            (
                entities.union(*(group[0] for group in joined)),
                [c for group in joined for c in group[1]] + [column],
            )
        )
    return [members for _, members in groups]


def _project(gmsh, project: Project, columns, heights, sides) -> dict:
    """Replace the solids by their plan.

    Returns the curves or surfaces of the plan for every end face, as key
    ``(2, face)``, and for every side, also as ``(2, face)``.
    """
    kernel = gmsh.model.occ
    copies = []
    for group in _touching(gmsh, columns):
        inputs = {}
        for column in group:
            for tag in column.bottom + column.top:
                inputs[2, tag] = heights[tag]
            for tag in column.sides:
                inputs.update(
                    {(1, curve): sides[tag].low for curve in sides[tag].curves}
                )
        # Fragmenting starts from a surface.
        order = sorted(inputs, key=lambda entity: (-entity[0], entity[1]))
        flat = []
        for entity in order:
            new = kernel.copy([entity])
            shift = np.zeros(3)
            shift[project.sweep_axis] = -inputs[entity]
            kernel.translate(new, *shift)
            flat += new
        copies.append((order, flat))
    kernel.remove([(3, column.volume) for column in columns], recursive=True)

    pieces: dict[tuple[int, int], list[int]] = {}
    for order, flat in copies:
        _, mapping = kernel.fragment(flat[:1], flat[1:])
        for entity, result in zip(order, mapping, strict=True):
            pieces[entity] = [tag for dim, tag in result if dim == entity[0]]
    kernel.synchronize()

    plan = {entity: tags for entity, tags in pieces.items() if entity[0] == 2}
    for tag, side in sides.items():
        plan[2, tag] = sorted({t for curve in side.curves for t in pieces[1, curve]})
    plan["sides"] = set(sides)
    return plan


def _on_plan(plan, tag: int) -> list[tuple[int, int]]:
    dim = 1 if tag in plan["sides"] else 2
    return [(dim, piece) for piece in plan[2, tag]]


def _stack(gmsh, project, topology, columns, heights, sides, plan) -> EntityMesh:
    """Repeat the mesh of the plan at every level."""
    axis, tolerance = project.sweep_axis, project.tolerance
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(tags)
    tags = tags[order]
    points = np.reshape(coordinates, (-1, 3))[order]
    corners = topology.n_nodes // 2

    def cells(dim: int, tag: int) -> np.ndarray:
        n_nodes = 2 if dim == 1 else corners
        types, _, found = gmsh.model.mesh.getElements(dim, tag)
        sizes = {gmsh.model.mesh.getElementProperties(t)[3] for t in types}
        if sizes != {n_nodes}:
            raise MeshingError(
                f"The cross-section could not be divided into {n_nodes}-node faces"
            )
        nodes = np.searchsorted(tags, found[0]).reshape(-1, n_nodes)
        if dim == 2:
            # Counterclockwise around the axis, so that all volumes are positive.
            plane = points[nodes][:, :, [(axis + 1) % 3, (axis + 2) % 3]]
            x, y = np.moveaxis(plane, 2, 0)
            area = (x * np.roll(y, -1, axis=1) - y * np.roll(x, -1, axis=1)).sum(axis=1)
            nodes[area < 0] = nodes[area < 0, ::-1]
        return nodes

    needed = {entity for tag in heights for entity in _on_plan(plan, tag)}
    needed |= {entity for tag in sides for entity in _on_plan(plan, tag)}
    pieces = {entity: cells(*entity) for entity in needed}

    def flat(tag: int) -> np.ndarray:
        return np.vstack([pieces[entity] for entity in _on_plan(plan, tag)])

    # Levels that are equal within the tolerance become one level.
    every = np.sort(np.concatenate([column.levels for column in columns]))
    levels = every[np.append(True, np.diff(every) > tolerance)]

    def index(position) -> np.ndarray:
        return np.abs(np.subtract.outer(position, levels)).argmin(axis=-1)

    def at(nodes: np.ndarray, level) -> np.ndarray:
        return nodes * len(levels) + level

    volumes, surfaces = {}, {}
    for column in columns:
        plan_cells = np.vstack([flat(tag) for tag in column.bottom])
        steps = index(column.levels)
        if (np.diff(steps) < 1).any():
            raise MeshingError("A layer is thinner than the tolerance of the model")
        volumes[column.volume] = np.vstack(
            [
                np.hstack([at(plan_cells, low), at(plan_cells, high)])
                for low, high in zip(steps[:-1], steps[1:], strict=True)
            ]
        )
        for tag in column.bottom + column.top:
            surfaces[tag] = [at(flat(tag), index(heights[tag]))]
        for tag in column.sides:
            lines = flat(tag)
            steps = index(
                _within(column.levels, sides[tag].low, sides[tag].high, tolerance)
            )
            surfaces[tag] = [
                np.vstack(
                    [
                        np.hstack([at(lines, low), at(lines[:, ::-1], high)])
                        for low, high in zip(steps[:-1], steps[1:], strict=True)
                    ]
                )
            ]

    used = np.unique(np.concatenate([v.ravel() for v in volumes.values()]))
    nodes = points[used // len(levels)].copy()
    nodes[:, axis] = levels[used % len(levels)]
    return EntityMesh(
        nodes=nodes,
        volumes={tag: np.searchsorted(used, v) for tag, v in volumes.items()},
        surfaces={
            tag: [np.searchsorted(used, f) for f in faces]
            for tag, faces in surfaces.items()
        },
    )
