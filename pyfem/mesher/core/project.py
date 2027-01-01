# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""The modelling history: plain data, without any geometry kernel objects."""

import math
import re
from dataclasses import dataclass, field, fields, replace
from pathlib import Path
from typing import NamedTuple

from pyfem.mesher.core.errors import (
    GeometryError,
    MeshingError,
    SelectionError,
    MesherError,
)

Vector = tuple[float, float, float]

_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")

UNITS = ("um", "mm", "cm", "m", "in")


def vector(values) -> Vector:
    """Convert three finite numbers to a tuple of floats."""
    result = tuple(float(value) for value in values)
    if len(result) != 3 or not all(map(math.isfinite, result)):
        raise GeometryError(f"Expected three finite numbers, got {values!r}")
    return result


def direction(values) -> Vector:
    """Convert a vector that must not be zero."""
    result = vector(values)
    if not any(result):
        raise GeometryError("The axis must not be zero")
    return result


def finite(value, what: str) -> float:
    """Convert a finite number to a float."""
    result = float(value)
    if not math.isfinite(result):
        raise GeometryError(f"The {what} must be finite, got {value!r}")
    return result


def positive(value, what: str) -> float:
    """Convert a finite number above zero to a float."""
    result = float(value)
    if not (math.isfinite(result) and result > 0):
        raise MesherError(f"The {what} must be positive, got {value!r}")
    return result


def _check_axis(axis) -> None:
    if axis not in (0, 1, 2):
        raise GeometryError(f"The axis must be 0, 1 or 2, got {axis!r}")


class Ref(NamedTuple):
    """A solid: one output of an operation. It stays valid when editing."""

    operation: int
    output: int = 0


@dataclass(frozen=True)
class Operation:
    """A step in the modelling history.

    ``consumed`` lists the solids that the operation replaces. The outputs
    continue the first of these: groups on that solid move on to the outputs.
    Any other consumed solid ceases to exist.
    """

    @property
    def inputs(self) -> tuple[Ref, ...]:
        """All solids that the operation needs."""
        return ()

    @property
    def consumed(self) -> tuple[Ref, ...]:
        """The solids that the operation replaces."""
        return self.inputs

    @property
    def n_outputs(self) -> int:
        """Number of solids that the operation creates."""
        return 1

    def parameters(self) -> dict:
        """Return the parameters that can be edited after creation."""
        fixed = {"solid", "target", "tools", "kind", "name", "content", "solids"}
        return {
            f.name: getattr(self, f.name) for f in fields(self) if f.name not in fixed
        }

    def _set(self, **values) -> None:
        for name, value in values.items():
            object.__setattr__(self, name, value)


@dataclass(frozen=True)
class Box(Operation):
    """An axis-aligned box."""

    origin: Vector
    size: Vector

    def __post_init__(self):
        self._set(origin=vector(self.origin), size=vector(self.size))
        if min(self.size) <= 0:
            raise GeometryError(f"The box size must be positive, got {self.size}")


@dataclass(frozen=True)
class Cylinder(Operation):
    """A cylinder; the length of ``axis`` is the height."""

    origin: Vector
    axis: Vector
    radius: float

    def __post_init__(self):
        self._set(
            origin=vector(self.origin),
            axis=direction(self.axis),
            radius=positive(self.radius, "radius"),
        )


@dataclass(frozen=True)
class ImportStep(Operation):
    """Solids from a STEP file, converted to the units of the project.

    The project holds the contents of the file, so that it does not depend on
    the original.
    """

    name: str
    content: bytes = field(repr=False)
    solids: int = 1

    def __post_init__(self):
        if self.solids < 1:
            raise GeometryError("The number of solids must be at least 1")

    @classmethod
    def from_file(cls, path, solids: int = 1) -> "ImportStep":
        """Read a STEP file."""
        path = Path(path)
        if not path.is_file():
            raise GeometryError(f"STEP file not found: {path}")
        return cls(path.name, path.read_bytes(), solids)

    @property
    def n_outputs(self) -> int:
        return self.solids


@dataclass(frozen=True)
class SingleInput(Operation):
    """Base class for operations on one solid."""

    solid: Ref

    @property
    def inputs(self) -> tuple[Ref, ...]:
        return (self.solid,)


@dataclass(frozen=True)
class Copy(SingleInput):
    """A copy; the original stays in the model."""

    @property
    def consumed(self) -> tuple[Ref, ...]:
        return ()


@dataclass(frozen=True)
class Translate(SingleInput):
    """A translation."""

    vector: Vector

    def __post_init__(self):
        self._set(vector=vector(self.vector))


@dataclass(frozen=True)
class Rotate(SingleInput):
    """A right-handed rotation about an axis, in degrees."""

    origin: Vector
    axis: Vector
    angle: float

    def __post_init__(self):
        self._set(
            origin=vector(self.origin),
            axis=direction(self.axis),
            angle=finite(self.angle, "angle"),
        )


@dataclass(frozen=True)
class Partition(SingleInput):
    """Split a solid where coordinate ``axis`` is ``value``.

    Output 0 lies below the plane and output 1 above it.
    """

    axis: int
    value: float

    def __post_init__(self):
        _check_axis(self.axis)
        self._set(value=finite(self.value, "plane position"))

    @property
    def n_outputs(self) -> int:
        return 2


@dataclass(frozen=True)
class Boolean(Operation):
    """A ``subtract``, ``union`` or ``intersect`` of ``target`` with ``tools``."""

    kind: str
    target: Ref
    tools: tuple[Ref, ...]

    def __post_init__(self):
        if self.kind not in ("subtract", "union", "intersect"):
            raise GeometryError(f"Unknown operation {self.kind!r}")
        if not self.tools:
            raise GeometryError(f"Give at least two solids to {self.kind}")
        if len({self.target, *self.tools}) != 1 + len(self.tools):
            raise GeometryError(f"Cannot {self.kind} a solid and itself")

    @property
    def inputs(self) -> tuple[Ref, ...]:
        return (self.target, *self.tools)


class Rule:
    """A selection that is evaluated again for every new geometry.

    Combine rules with ``|`` (union), ``&`` (intersection) and ``-``
    (difference). For node groups these work on nodes, so the intersection of
    two adjacent faces is their common edge.
    """

    def leaves(self) -> tuple["Rule", ...]:
        """Return the simple rules that this rule consists of."""
        return (self,)

    def _combined(self, kind: str, other: "Rule") -> "Combined":
        # A longer chain, such as a | b | c, stays one flat combination.
        chain = isinstance(self, Combined) and self.kind == kind
        return Combined(kind, (*(self.rules if chain else (self,)), other))

    def __or__(self, other: "Rule") -> "Combined":
        return self._combined("union", other)

    def __and__(self, other: "Rule") -> "Combined":
        return self._combined("intersection", other)

    def __sub__(self, other: "Rule") -> "Combined":
        return self._combined("difference", other)


@dataclass(frozen=True)
class PlanarFaces(Rule):
    """All faces of a solid on the plane where coordinate ``axis`` is ``value``."""

    solid: Ref
    axis: int
    value: float

    def __post_init__(self):
        _check_axis(self.axis)


@dataclass(frozen=True)
class CylindricalFaces(Rule):
    """Cylindrical faces of a solid; ``count`` is the required number, if any."""

    solid: Ref
    axis: Vector
    radius: float
    count: int | None


@dataclass(frozen=True)
class InheritedFaces(Rule):
    """Faces of a solid that lie on the boundary of the solid ``source``.

    ``index`` limits this to one face of the source. That face is only
    meaningful while the source has ``n_faces`` faces.
    """

    solid: Ref
    source: Ref
    index: int | None = None
    n_faces: int | None = None


@dataclass(frozen=True)
class BoundaryFaces(Rule):
    """All faces of a solid, optionally without those shared with other solids."""

    solid: Ref
    exterior: bool = False


@dataclass(frozen=True)
class SolidNodes(Rule):
    """All nodes in and on a solid. This is not a selection of faces."""

    solid: Ref


@dataclass(frozen=True)
class Combined(Rule):
    """A ``union``, ``intersection`` or ``difference`` of rules, left to right."""

    kind: str
    rules: tuple[Rule, ...]

    def __post_init__(self):
        if self.kind not in ("union", "intersection", "difference") or not self.rules:
            raise SelectionError(f"Invalid combination {self.kind!r}")

    def leaves(self) -> tuple[Rule, ...]:
        return tuple(leaf for rule in self.rules for leaf in rule.leaves())


def face_rules(rule: Rule) -> tuple[Rule, ...]:
    """Return the simple rules of a selection that must consist of faces."""
    if isinstance(rule, SolidNodes):
        raise SelectionError("Select faces instead of a whole solid")
    if isinstance(rule, Combined):
        if rule.kind != "union":
            raise SelectionError("Only unions of faces can be used here")
        return tuple(leaf for part in rule.rules for leaf in face_rules(part))
    return (rule,)


@dataclass(frozen=True)
class Refinement:
    """Element size at the selected faces, growing to the global size.

    Either the global size is reached at ``distance``, or neighbouring elements
    grow by the factor ``growth``.
    """

    faces: Rule
    size: float
    distance: float | None = None
    growth: float | None = None

    def __post_init__(self):
        face_rules(self.faces)
        if (self.distance is None) == (self.growth is None):
            raise MeshingError("Give a refinement either a distance or a growth rate")
        for name in ("size", "distance"):
            if getattr(self, name) is not None:
                value = positive(getattr(self, name), f"refinement {name}")
                object.__setattr__(self, name, value)
        if self.growth is not None:
            object.__setattr__(self, "growth", _growth(self.growth))

    def slope(self, largest: float) -> float:
        """Return the increase in size per unit of distance from the faces."""
        if self.growth is not None:
            # A next element at distance h is then h * (growth - 1) larger.
            return self.growth - 1
        return (largest - self.size) / self.distance


def _growth(value) -> float:
    result = float(value)
    if not (math.isfinite(result) and result > 1):
        raise MeshingError(f"The growth rate must be above 1, got {value!r}")
    return result


@dataclass(frozen=True)
class Curvature:
    """Refinement of all curved faces.

    ``elements`` is the number of elements along a full circle. Sizes do not go
    below ``min_size``, which is a tenth of the global size if not given.
    """

    elements: int
    min_size: float | None = None
    growth: float = 1.3

    def __post_init__(self):
        if self.elements != int(self.elements) or self.elements < 3:
            raise MeshingError(
                f"Use a whole number of at least 3 elements per circle, "
                f"got {self.elements!r}"
            )
        object.__setattr__(self, "elements", int(self.elements))
        if self.min_size is not None:
            value = positive(self.min_size, "smallest element size")
            object.__setattr__(self, "min_size", value)
        object.__setattr__(self, "growth", _growth(self.growth))


def _whole(value, what: str) -> int:
    if value != int(value) or value < 1:
        raise MeshingError(f"The {what} must be whole and positive, got {value!r}")
    return int(value)


def _ratio(value) -> float:
    result = float(value)
    if not (math.isfinite(result) and result > 0):
        raise MeshingError(f"The grading must be positive, got {value!r}")
    return result


@dataclass(frozen=True)
class Grid:
    """Divisions of a box along x, y and z for structured meshes.

    ``grading`` is the size of the last element divided by that of the first,
    in the positive direction of each axis.
    """

    divisions: tuple[int, int, int]
    grading: Vector = (1.0, 1.0, 1.0)

    def __post_init__(self):
        for name, convert in (
            ("divisions", lambda n: _whole(n, "divisions")),
            ("grading", _ratio),
        ):
            values = tuple(map(convert, getattr(self, name)))
            if len(values) != 3:
                raise MeshingError(f"Give three {name}, along x, y and z")
            object.__setattr__(self, name, values)


@dataclass(frozen=True)
class Layers:
    """Element layers along the sweep axis. ``grading`` is as in ``Grid``."""

    count: int
    grading: float = 1.0

    def __post_init__(self):
        object.__setattr__(self, "count", _whole(self.count, "number of layers"))
        object.__setattr__(self, "grading", _ratio(self.grading))


@dataclass
class Project:
    """Geometry, groups and mesh controls, with a revision number.

    Every change increases the revision, which makes earlier meshes stale.
    """

    name: str
    units: str
    tolerance: float = 1e-6
    revision: int = 0
    operations: list[Operation] = field(default_factory=list)
    bonds: list[tuple[Ref, ...]] = field(default_factory=list)
    node_groups: dict[str, Rule] = field(default_factory=dict)
    element_groups: dict[str, Ref] = field(default_factory=dict)
    surface_groups: dict[str, Rule] = field(default_factory=dict)
    size: float | None = None
    refinements: list[Refinement] = field(default_factory=list)
    grid: Grid | None = None
    curvature: Curvature | None = None
    layers: Layers | None = None
    sweep_axis: int = 2
    local_grids: dict[Ref, Grid] = field(default_factory=dict)
    local_layers: dict[Ref, Layers] = field(default_factory=dict)
    # The element type of the latest mesh and whether it is swept. A change
    # does not make a mesh stale, so it does not increase the revision.
    mesh_type: tuple[str, bool] | None = None

    def __post_init__(self):
        self.tolerance = positive(self.tolerance, "tolerance")
        if self.units not in UNITS:
            raise MesherError(f"Unknown units {self.units!r}: use {', '.join(UNITS)}")

    def configure(self, name: str, units: str) -> None:
        """Set the name and units. The numbers in the model stay the same."""
        if units not in UNITS:
            raise MesherError(f"Unknown units {units!r}: use {', '.join(UNITS)}")
        self.name = name
        self.units = units
        self.revision += 1

    def add_operation(self, operation: Operation) -> list[Ref]:
        """Append an operation and return the solids that it creates."""
        for ref in operation.inputs:
            self.require_active(ref)
        self.operations.append(operation)
        self.revision += 1
        return self.outputs(len(self.operations) - 1)

    def edit_operation(self, index: int, changes: dict) -> None:
        """Change parameters of an operation, but not the solids it works on."""
        operation = self.operations[index]
        allowed = operation.parameters()
        if isinstance(operation, ImportStep):
            allowed = {"name": operation.name, "content": operation.content}
        if not changes or not changes.keys() <= allowed.keys():
            raise GeometryError(
                f"{type(operation).__name__} has these parameters to edit: "
                f"{', '.join(allowed) or 'none'}"
            )
        self.operations[index] = replace(operation, **changes)
        self.revision += 1

    def outputs(self, index: int) -> list[Ref]:
        """Return the solids created by an operation."""
        return [Ref(index, k) for k in range(self.operations[index].n_outputs)]

    def active_solids(self) -> list[Ref]:
        """Return the solids that no operation has consumed."""
        used = {ref for operation in self.operations for ref in operation.consumed}
        everything = (r for i in range(len(self.operations)) for r in self.outputs(i))
        return [ref for ref in everything if ref not in used]

    def descendants(self, ref: Ref) -> list[Ref]:
        """Return the active solids that continue a solid.

        The list is empty for a solid that was used up as a tool.
        """
        for index, operation in enumerate(self.operations):
            if ref in operation.consumed:
                if ref != operation.consumed[0]:
                    return []
                outputs = self.outputs(index)
                return [solid for out in outputs for solid in self.descendants(out)]
        return [ref]

    def require_active(self, ref: Ref) -> None:
        """Raise an error if a solid was consumed by a later operation."""
        if ref not in self.active_solids():
            raise GeometryError(
                f"{self.label(ref)} was used in a later operation; "
                "use its result instead"
            )

    def label(self, ref: Ref) -> str:
        """Describe a solid in messages."""
        kind = type(self.operations[ref.operation]).__name__
        return f"Solid {ref.operation}.{ref.output} ({kind})"

    def add_bond(self, solids: tuple[Ref, ...]) -> None:
        """Require shared nodes where the solids touch."""
        if len(set(solids)) < 2:
            raise GeometryError("Give at least two different solids to bond")
        for ref in solids:
            self.require_active(ref)
        self.bonds.append(tuple(solids))
        self.revision += 1

    def add_node_group(self, name: str, rule: Rule) -> None:
        """Name the selected nodes."""
        self.check_name(name, self.node_groups)
        self._require_active_rule(rule)
        self.node_groups[name] = rule
        self.revision += 1

    def add_element_group(self, name: str, solid: Ref) -> None:
        """Name the elements of a solid."""
        self.check_name(name, self.element_groups | self.surface_groups)
        self.require_active(solid)
        self.element_groups[name] = solid
        self.revision += 1

    def add_surface_group(self, name: str, rule: Rule) -> None:
        """Name the selected element faces.

        They are exported as elements, so they share names with element groups.
        """
        self.check_name(name, self.element_groups | self.surface_groups)
        face_rules(rule)
        self._require_active_rule(rule)
        self.surface_groups[name] = rule
        self.revision += 1

    def set_size(self, size: float) -> None:
        """Set the global element size."""
        self.size = positive(size, "element size")
        self.revision += 1

    @property
    def divisions(self) -> tuple[int, int, int] | None:
        """The number of elements along x, y and z in structured meshes."""
        return None if self.grid is None else self.grid.divisions

    def set_divisions(
        self, divisions, grading=(1.0, 1.0, 1.0), solid: Ref | None = None
    ) -> None:
        """Set the structured divisions of all solids, or of one solid."""
        grid = Grid(tuple(divisions), tuple(grading))
        if solid is None:
            self.grid = grid
        else:
            self.require_active(solid)
            self.local_grids[solid] = grid
        self.revision += 1

    def set_layers(
        self, count: int, grading: float = 1.0, solid: Ref | None = None
    ) -> None:
        """Set the sweep layers of all solids, or of one solid."""
        layers = Layers(count, grading)
        if solid is None:
            self.layers = layers
        else:
            self.require_active(solid)
            self.local_layers[solid] = layers
        self.revision += 1

    def set_sweep_axis(self, axis: int) -> None:
        """Set the direction in which cross-sections are swept."""
        _check_axis(axis)
        self.sweep_axis = axis
        self.revision += 1

    def grid_of(self, solid: Ref) -> Grid | None:
        """Return the divisions that apply to an active solid."""
        return self._local(self.local_grids, solid, self.grid)

    def layers_of(self, solid: Ref) -> Layers | None:
        """Return the layers that apply to an active solid."""
        return self._local(self.local_layers, solid, self.layers)

    def _local(self, controls: dict, solid: Ref, default):
        """Return the setting of the latest step that a solid continues."""
        found = [ref for ref in controls if solid in self.descendants(ref)]
        return controls[max(found)] if found else default

    def set_curvature(self, curvature: Curvature | None) -> None:
        """Refine curved faces, or stop doing so."""
        self.curvature = curvature
        self.revision += 1

    def add_refinement(self, refinement: Refinement) -> None:
        """Add a local refinement."""
        self._require_active_rule(refinement.faces)
        self.refinements.append(refinement)
        self.revision += 1

    def edit_refinement(self, index: int, changes: dict) -> None:
        """Change the size, distance or growth rate of a refinement."""
        self.refinements[index] = replace(self.refinements[index], **changes)
        self.revision += 1

    def remove(self, kind: str, key) -> None:
        """Remove a group, a refinement or the mesh settings of one solid.

        ``kind`` is ``node_group``, ``element_group``, ``surface_group``,
        ``refinement``, ``grid`` or ``layers``.
        """
        collection = {
            "node_group": self.node_groups,
            "element_group": self.element_groups,
            "surface_group": self.surface_groups,
            "refinement": self.refinements,
            "grid": self.local_grids,
            "layers": self.local_layers,
        }[kind]
        del collection[key]
        self.revision += 1

    def ancestors(self, ref: Ref) -> list[Ref]:
        """Return the solids whose faces a solid can have, including itself.

        The faces of a solid from before a translation or rotation are left
        out, because they are in a different place.
        """
        found = {ref}
        waiting = [ref]
        while waiting:
            operation = self.operations[waiting.pop().operation]
            if not isinstance(operation, Translate | Rotate):
                new = set(operation.inputs) - found
                found |= new
                waiting += new
        return sorted(found)

    def _require_active_rule(self, rule: Rule) -> None:
        for leaf in rule.leaves():
            self.require_active(leaf.solid)

    @staticmethod
    def check_name(name: str, existing: dict) -> None:
        """Raise an error for a group name that is invalid or already used."""
        # "all" is a built-in group in Dawn.
        if not _NAME.fullmatch(name) or name == "all":
            raise MesherError(
                f"Invalid group name {name!r}: use letters, digits and underscores, "
                "do not start with a digit, and do not use 'all'"
            )
        if name in existing:
            raise MesherError(f"Group {name!r} already exists")
