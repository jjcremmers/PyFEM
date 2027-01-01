# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Mesh validation and element quality."""

from dataclasses import dataclass, field

import numpy as np

from pyfem.mesher.core.errors import MesherError, ValidationError
from pyfem.mesher.mesh.data import ElementBlock, Mesh

# The determinant of the unit edge vectors at a corner of an ideal element.
_IDEAL = {"Tet4": np.sqrt(1 / 2), "Hex8": 1.0, "Wedge6": np.sqrt(3 / 4)}


@dataclass(frozen=True)
class QualityLimits:
    """Limits beyond which an element is reported as poor. None skips a check.

    A smaller Jacobian or a larger aspect ratio than its limit is poor.
    """

    scaled_jacobian: float | None = 0.1
    jacobian_ratio: float | None = 0.1
    aspect_ratio: float | None = 20.0

    def __post_init__(self):
        for name in ("scaled_jacobian", "jacobian_ratio"):
            value = getattr(self, name)
            if value is not None and not 0 <= value <= 1:
                raise MesherError(f"The limit of the {_title(name)} must be 0 to 1")
        if self.aspect_ratio is not None and not self.aspect_ratio >= 1:
            raise MesherError("The limit of the aspect ratio must be at least 1")


@dataclass(frozen=True)
class Measure:
    """The worst and median value of one quality measure."""

    worst: float
    worst_element: int
    median: float


def _title(name: str) -> str:
    return name.replace("_", " ").replace("jacobian", "Jacobian")


@dataclass
class Report:
    """Result of a mesh check. Errors block export; warnings do not.

    ``poor`` holds the elements that are invalid or beyond a quality limit.
    """

    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    volume: float = float("nan")
    poor: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=int))

    @property
    def ok(self) -> bool:
        """Whether the mesh can be exported."""
        return not self.errors


def _determinants(mesh: Mesh, block: ElementBlock, points) -> np.ndarray:
    """Return Jacobian determinants with shape (n_elements, n_points)."""
    gradients = np.array([block.topology.gradients(xi) for xi in points])
    corners = mesh.nodes[block.connectivity]
    return np.linalg.det(np.einsum("eni,pnj->epij", corners, gradients))


def element_volumes(mesh: Mesh) -> np.ndarray:
    """Return the signed volume of every element."""
    volumes = [
        _determinants(mesh, block, block.topology.points) @ block.topology.weights
        for block in mesh.blocks
    ]
    return np.concatenate(volumes) if volumes else np.empty(0)


def element_quality(mesh: Mesh) -> dict[str, np.ndarray]:
    """Return three quality measures of every element.

    - ``scaled_jacobian``: the lowest value over the corners of the volume
      spanned by the unit edge vectors, divided by that of an ideal corner.
      It is 1 for an ideal element and not positive for an invalid one.
    - ``jacobian_ratio``: the smallest Jacobian determinant divided by the
      largest, at the quadrature points and nodes. It is always 1 for a Tet4.
    - ``aspect_ratio``: the longest edge divided by the shortest.
    """
    scaled, ratio, aspect = [np.empty(0)], [np.empty(0)], [np.empty(0)]
    for block in mesh.blocks:
        topology = block.topology
        x = mesh.nodes[block.connectivity]
        start, end = np.array(topology.edges).T
        lengths = np.linalg.norm(x[:, end] - x[:, start], axis=2)
        shortest = lengths.min(axis=1)
        aspect.append(_divide(lengths.max(axis=1), shortest, np.inf))

        corners = topology.corners
        edges = x[:, corners[:, 1:]] - x[:, corners[:, :1]]
        products = np.linalg.norm(edges, axis=3).prod(axis=2)
        scaled.append(
            _divide(np.linalg.det(edges), products, 0).min(axis=1)
            / _IDEAL[topology.name]
        )

        points = np.vstack([topology.points, topology.reference])
        jacobians = _determinants(mesh, block, points)
        ratio.append(_divide(jacobians.min(axis=1), abs(jacobians).max(axis=1), 0))
    return {
        "scaled_jacobian": np.concatenate(scaled),
        "jacobian_ratio": np.concatenate(ratio),
        "aspect_ratio": np.concatenate(aspect),
    }


def _divide(a, b, otherwise: float) -> np.ndarray:
    return np.divide(a, b, out=np.full(a.shape, float(otherwise)), where=b > 0)


def summarise_quality(mesh: Mesh, elements=None) -> dict[str, Measure]:
    """Summarise the quality of all elements, or of those with the given indices."""
    ids = np.arange(mesh.n_elements) if elements is None else np.asarray(elements)
    if len(ids) == 0:
        raise ValueError("There are no elements to summarise")
    result = {}
    for name, values in element_quality(mesh).items():
        chosen = values[ids]
        worst = chosen.argmax() if name == "aspect_ratio" else chosen.argmin()
        result[name] = Measure(
            float(chosen[worst]), int(ids[worst]), float(np.median(chosen))
        )
    return result


def _check_quality(report: Report, mesh: Mesh, limits: QualityLimits, invalid) -> None:
    """Add a warning per measure, for elements that are not invalid already."""
    poor = [invalid]
    for name, values in element_quality(mesh).items():
        limit = getattr(limits, name)
        if limit is None:
            continue
        high = name == "aspect_ratio"
        bad = np.flatnonzero(values > limit if high else values < limit)
        bad = np.setdiff1d(bad, invalid)
        if len(bad):
            bad = bad[np.argsort(-values[bad] if high else values[bad], kind="stable")]
            report.warnings.append(
                f"{_title(name)[0].upper() + _title(name)[1:]} "
                f"{'above' if high else 'below'} {limit:g} in {len(bad)} elements, "
                f"worst first: {_shown(bad)}"
            )
            poor.append(bad)
    report.poor = np.unique(np.concatenate(poor))


def _shown(ids, limit: int = 10) -> str:
    ids = list(ids)
    return ", ".join(map(str, ids[:limit])) + (", ..." if len(ids) > limit else "")


def _check_groups(report: Report, kind: str, groups, size: int) -> None:
    for name, ids in groups.items():
        if len(ids) == 0:
            report.errors.append(f"{kind} group '{name}' is empty")
        elif ids[0] < 0 or ids[-1] >= size:
            report.errors.append(f"{kind} group '{name}' has indices out of range")


def _check_surfaces(report: Report, mesh: Mesh) -> None:
    n_faces = np.concatenate(
        [np.full(len(b.connectivity), len(b.topology.faces)) for b in mesh.blocks]
        or [np.empty(0, dtype=int)]
    )
    for name, rows in mesh.surface_groups.items():
        elements, faces = rows.T
        if len(rows) == 0:
            report.errors.append(f"Surface group '{name}' is empty")
        elif elements.min() < 0 or elements.max() >= mesh.n_elements:
            report.errors.append(f"Surface group '{name}' has elements out of range")
        elif faces.min() < 0 or (faces >= n_faces[elements]).any():
            report.errors.append(f"Surface group '{name}' has faces out of range")


def validate(mesh: Mesh, limits: QualityLimits | None = None) -> Report:
    """Check coordinates, connectivity, groups, Jacobians and element quality.

    Jacobians are checked at the quadrature points and the nodes, which does
    not prove that they are positive everywhere in a distorted hexahedron.
    Elements beyond the quality limits give a warning.
    """
    report = Report()
    _check_groups(report, "Node", mesh.node_groups, mesh.n_nodes)
    _check_groups(report, "Element", mesh.element_groups, mesh.n_elements)

    _check_surfaces(report, mesh)

    if mesh.n_elements == 0:
        report.errors.append("The mesh has no elements")
        return report

    bad_nodes = np.flatnonzero(~np.isfinite(mesh.nodes).all(axis=1))
    if len(bad_nodes):
        report.errors.append(f"Non-finite coordinates at nodes {_shown(bad_nodes)}")

    used = np.concatenate([block.connectivity.ravel() for block in mesh.blocks])
    if used.min() < 0 or used.max() >= mesh.n_nodes:
        report.errors.append("The connectivity refers to nodes that do not exist")
    if report.errors:
        return report

    unused = np.setdiff1d(np.arange(mesh.n_nodes), used)
    if len(unused):
        report.errors.append(f"Nodes without elements: {_shown(unused)}")

    owners, groups, counts = mesh.face_owners()
    crowded = np.unique(owners[counts[groups] > 2])
    if len(crowded):
        report.errors.append(
            f"Faces shared by more than two elements: {_shown(crowded)}"
        )

    invalid = [np.empty(0, dtype=int)]
    offset = 0
    for block in mesh.blocks:
        points = np.vstack([block.topology.points, block.topology.reference])
        worst = _determinants(mesh, block, points).min(axis=1)
        bad = np.flatnonzero(worst <= 0)
        if len(bad):
            bad = bad[np.argsort(worst[bad])] + offset
            invalid.append(bad)
            report.errors.append(
                f"Non-positive Jacobian in {len(bad)} {block.topology.name} "
                f"elements, worst first: {_shown(bad)}"
            )
        offset += len(block.connectivity)

    _check_quality(report, mesh, limits or QualityLimits(), np.concatenate(invalid))

    duplicates = mesh.n_nodes - len(np.unique(mesh.nodes, axis=0))
    if duplicates:
        report.warnings.append(f"{duplicates} nodes share coordinates with another")

    report.volume = float(element_volumes(mesh).sum())
    return report


def require_valid(mesh: Mesh, limits: QualityLimits | None = None) -> Report:
    """Validate a mesh and raise an error when it cannot be exported."""
    report = validate(mesh, limits)
    if not report.ok:
        raise ValidationError("Invalid mesh: " + "; ".join(report.errors))
    return report
