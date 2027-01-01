# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""The public modelling API."""

from dataclasses import dataclass
from pathlib import Path

from pyfem.mesher.core.errors import GeometryError, MeshingError, SelectionError
from pyfem.mesher.core.project import (
    Boolean,
    BoundaryFaces,
    Box,
    Copy,
    Curvature,
    Cylinder,
    CylindricalFaces,
    ImportStep,
    InheritedFaces,
    Partition,
    PlanarFaces,
    Project,
    Ref,
    Refinement,
    Rotate,
    Rule,
    SolidNodes,
    Translate,
    direction,
    finite,
    positive,
)
from pyfem.mesher.geometry.inspect import SolidInfo, inspect
from pyfem.mesher.io.common import ExportSummary
from pyfem.mesher.io.export import export
from pyfem.mesher.io.project_file import open_mesh, open_project, save_project
from pyfem.mesher.mesh.data import Mesh
from pyfem.mesher.mesh.quality import (
    Measure,
    QualityLimits,
    Report,
    require_valid,
    summarise_quality,
    validate,
)
from pyfem.mesher.mesh.sizes import SizeSummary, summarise
from pyfem.mesher.meshing import gmsh_adapter
from pyfem.mesher.scripting.script import write_script


def _plane(coordinate: dict[str, float]) -> tuple[int, float]:
    if len(coordinate) != 1 or not coordinate.keys() <= set("xyz"):
        raise SelectionError("Give exactly one of x, y or z")
    [(axis, value)] = coordinate.items()
    return "xyz".index(axis), finite(value, "plane position")


@dataclass(frozen=True)
class Faces:
    """Rules that select faces of a solid. They are resolved when meshing."""

    solid: "Solid"

    def at(self, **coordinate: float) -> PlanarFaces:
        """Select the faces on a coordinate plane, such as ``at(x=0)``."""
        return PlanarFaces(self.solid.ref, *_plane(coordinate))

    def cylindrical(
        self, axis, radius: float, count: int | None = 1
    ) -> CylindricalFaces:
        """Select cylindrical faces by axis direction and radius.

        Meshing fails unless exactly ``count`` faces match. Use ``None`` to
        accept any number of faces above zero.
        """
        return CylindricalFaces(
            self.solid.ref, direction(axis), positive(radius, "radius"), count
        )

    def all(self) -> BoundaryFaces:
        """Select every face of the solid."""
        return BoundaryFaces(self.solid.ref)

    def exterior(self) -> BoundaryFaces:
        """Select the faces that are not shared with a bonded solid."""
        return BoundaryFaces(self.solid.ref, exterior=True)

    def inherited_from(
        self, source: "Solid", face: int | None = None, n_faces: int | None = None
    ) -> InheritedFaces:
        """Select the faces that come from another solid, such as a drilled tool.

        The selection follows the source when its parameters are edited. ``face``
        limits it to one face of the source, which must have ``n_faces`` faces.
        Scripts written by the application use this for picked faces.
        """
        if (face is None) != (n_faces is None):
            raise SelectionError("Give both the face and the number of faces")
        if source.model is not self.solid.model:
            raise GeometryError("The solid belongs to another model")
        return InheritedFaces(self.solid.ref, source.ref, face, n_faces)


@dataclass(frozen=True)
class Solid:
    """A handle to a solid in a model. It stays valid when the model is edited."""

    model: "Model"
    ref: Ref

    @property
    def faces(self) -> Faces:
        """Face selections of this solid."""
        return Faces(self)

    @property
    def nodes(self) -> SolidNodes:
        """All nodes of this solid, to combine with other selections."""
        return SolidNodes(self.ref)


class MeshControls:
    """Mesh settings, generation and validation of a model."""

    def __init__(self, model: "Model"):
        self._model = model
        self._project = model.project
        self._mesh: Mesh | None = None

    @property
    def data(self) -> Mesh:
        """The current mesh. Raises an error if it is missing or stale."""
        if self._mesh is None:
            raise MeshingError("Generate a mesh first")
        if self._mesh.revision != self._project.revision:
            raise MeshingError("The model has changed: generate the mesh again")
        return self._mesh

    def set_size(self, size: float) -> None:
        """Set the global element size for Tet4 meshes."""
        self._project.set_size(size)

    def set_divisions(
        self,
        x: int,
        y: int,
        z: int,
        grading=(1.0, 1.0, 1.0),
        solid: "Solid | None" = None,
    ) -> None:
        """Set the number of elements along each axis for structured meshes.

        ``grading`` gives the size of the last element divided by the first,
        along each axis. With ``solid``, the settings are for that solid and
        its later parts only.
        """
        ref = None if solid is None else self._model._ref(solid)
        self._project.set_divisions((x, y, z), grading, ref)

    def set_layers(
        self, count: int, grading: float = 1.0, solid: "Solid | None" = None
    ) -> None:
        """Set the number of element layers for swept meshes.

        ``grading`` gives the size of the last layer divided by the first.
        With ``solid``, the settings are for that solid and its later parts.
        """
        ref = None if solid is None else self._model._ref(solid)
        self._project.set_layers(count, grading, ref)

    def set_sweep_axis(self, axis: str) -> None:
        """Set the axis along which cross-sections are swept: x, y or z."""
        if axis not in ("x", "y", "z"):
            raise MeshingError(f"The sweep axis must be x, y or z, got {axis!r}")
        self._project.set_sweep_axis("xyz".index(axis))

    def refine(
        self,
        faces: Rule,
        size: float,
        distance: float | None = None,
        growth: float | None = None,
    ) -> None:
        """Refine Tet4 and swept meshes to ``size`` at the faces.

        Give either the ``distance`` at which the global size is reached, or
        the ``growth`` rate between neighbouring elements, such as 1.3.
        """
        self._project.add_refinement(Refinement(faces, size, distance, growth))

    def refine_curvature(
        self, elements: int | None, min_size: float | None = None, growth: float = 1.3
    ) -> None:
        """Refine all curved faces to a number of elements per full circle.

        Sizes stay above ``min_size``, by default a tenth of the global size.
        ``None`` as the number of elements removes this refinement.
        """
        curvature = None
        if elements is not None:
            curvature = Curvature(elements, min_size, growth)
        self._project.set_curvature(curvature)

    def generate(self, element: str = "Tet4", swept: bool = False) -> Mesh:
        """Generate a mesh. A failure keeps the previous mesh.

        Tet4 meshes are unstructured. Hex8 meshes are structured, or swept in
        layers with ``swept``. Wedge6 meshes are always swept.
        """
        self._mesh = gmsh_adapter.generate(self._project, element, swept)
        self._project.mesh_type = (element, swept or element == "Wedge6")
        return self._mesh

    def sizes(self, element_group: str | None = None) -> SizeSummary:
        """Summarise the element sizes of the mesh or of one element group.

        The size of an element is its mean edge length. ``element_sizes`` in
        ``pyfem.mesher.mesh.sizes`` gives the size of every element.
        """
        return summarise(self.data, self._elements(element_group))

    def quality(self, element_group: str | None = None) -> dict[str, Measure]:
        """Summarise the quality of the mesh or of one element group.

        ``element_quality`` in ``pyfem.mesher.mesh.quality`` describes the measures
        and gives them for every element.
        """
        return summarise_quality(self.data, self._elements(element_group))

    def _elements(self, group: str | None):
        if group is None:
            return None
        if group not in self.data.element_groups:
            raise MeshingError(f"There is no element group {group!r}")
        return self.data.element_groups[group]

    def validate(
        self, raise_on_error: bool = False, limits: QualityLimits | None = None
    ) -> Report:
        """Check the current mesh. Elements beyond the limits give a warning."""
        check = require_valid if raise_on_error else validate
        return check(self.data, limits)


class Model:
    """A parametric solid model with named groups and mesh controls."""

    def __init__(self, name: str, units: str = "mm", tolerance: float = 1e-6):
        self.project = Project(name, units, tolerance)
        self.mesh = MeshControls(self)

    def box(self, origin, size) -> Solid:
        """Add an axis-aligned box."""
        return self._add(Box(origin, size))

    def cylinder(self, origin, axis, radius: float) -> Solid:
        """Add a cylinder. The length of ``axis`` sets the height."""
        return self._add(Cylinder(origin, axis, radius))

    def import_step(self, path, solids: int = 1) -> Solid | tuple[Solid, ...]:
        """Import a STEP file and convert it to the units of the model.

        Building the model fails if the file does not contain exactly
        ``solids`` closed solids. More than one solid gives a tuple.
        """
        imported = self._add_all(ImportStep.from_file(path, solids))
        return imported[0] if solids == 1 else imported

    def copy(self, solid: Solid) -> Solid:
        """Copy a solid. The original stays in the model."""
        return self._add(Copy(self._ref(solid)))

    def translate(self, solid: Solid, vector) -> Solid:
        """Move a solid. The result replaces it."""
        return self._add(Translate(self._ref(solid), vector))

    def rotate(self, solid: Solid, origin, axis, angle: float) -> Solid:
        """Rotate a solid about an axis in degrees. The result replaces it."""
        return self._add(Rotate(self._ref(solid), origin, axis, angle))

    def subtract(self, target: Solid, *tools: Solid) -> Solid:
        """Subtract solids from the first one. The result replaces them all."""
        return self._boolean("subtract", target, tools)

    def union(self, target: Solid, *others: Solid) -> Solid:
        """Merge solids into one. Groups on the first solid cover the result."""
        return self._boolean("union", target, others)

    def intersect(self, target: Solid, *others: Solid) -> Solid:
        """Keep what the solids have in common. The result replaces them all."""
        return self._boolean("intersect", target, others)

    def partition(self, solid: Solid, **coordinate: float) -> tuple[Solid, Solid]:
        """Split a solid on a coordinate plane, such as ``x=50``.

        Returns the parts below and above the plane. Their meshes share the
        nodes on the interface.
        """
        return self._add_all(Partition(self._ref(solid), *_plane(coordinate)))

    def bond(self, *solids: Solid) -> None:
        """Share nodes where touching solids meet. By default they stay separate."""
        self.project.add_bond(tuple(self._ref(solid) for solid in solids))

    def edit(self, solid: Solid, **parameters) -> None:
        """Change parameters of the operation that created a solid.

        For example, ``model.edit(tool, radius=15)`` also updates everything
        that was made with the tool. A partition takes a new plane, such as
        ``x=60``, and an imported solid the ``path`` of a new STEP file.
        """
        index = self._ref(solid).operation
        operation = self.project.operations[index]
        if isinstance(operation, Partition):
            axis, value = _plane(parameters)
            parameters = {"axis": axis, "value": value}
        elif isinstance(operation, ImportStep) and parameters.keys() == {"path"}:
            new = ImportStep.from_file(parameters["path"])
            parameters = {"name": new.name, "content": new.content}
        self.project.edit_operation(index, parameters)

    def inspect(self) -> dict[Solid, SolidInfo]:
        """Build the geometry and measure the volume, size and face count."""
        measured = inspect(self.project)
        return {Solid(self, ref): info for ref, info in measured.items()}

    def element_group(self, name: str, solid: Solid) -> None:
        """Name the elements of a solid."""
        self.project.add_element_group(name, self._ref(solid))

    def node_group(self, name: str, selection: Rule | Solid) -> None:
        """Name the nodes on faces, with their edges and corners, or of a solid.

        Combine selections with ``|``, ``&`` and ``-``. For example, the
        intersection of two adjacent faces gives the nodes on their edge.
        """
        if isinstance(selection, Solid):
            selection = SolidNodes(self._ref(selection))
        self.project.add_node_group(name, selection)

    def surface_group(self, name: str, faces: Rule) -> None:
        """Name faces, to apply a load to for example.

        Dawn and PyFEM get these as separate elements in an element group with
        this name. The nodes are ordered so that the normal points out of the
        solid that the faces were selected from.
        """
        self.project.add_surface_group(name, faces)

    @property
    def solids(self) -> list[Solid]:
        """The solids that are currently in the model."""
        return [Solid(self, ref) for ref in self.project.active_solids()]

    def save(self, path) -> None:
        """Save the model to a ``.mproj`` file, with its mesh if that is current."""
        mesh = self.mesh._mesh
        current = mesh is not None and mesh.revision == self.project.revision
        save_project(path, self.project, mesh if current else None)

    def save_script(self, path) -> Path:
        """Write a Python script that builds and meshes the same model.

        Imported STEP files are written to a folder next to the script.
        """
        return write_script(path, self.project)

    @classmethod
    def open(cls, path) -> "Model":
        """Open a ``.mproj`` file, with its mesh if it has one.

        Use ``solids`` to get at the solids of the model.
        """
        model = cls("Model")
        model.project = open_project(path)
        model.mesh = MeshControls(model)
        model.mesh._mesh = open_mesh(path, model.project)
        return model

    def export(self, path, format: str | None = None) -> ExportSummary:
        """Validate the current mesh and write it as dawn, pyfem or vtu."""
        return export(path, self.mesh.data, format)

    def _boolean(self, kind: str, target: Solid, tools) -> Solid:
        refs = tuple(self._ref(tool) for tool in tools)
        return self._add(Boolean(kind, self._ref(target), refs))

    def _add(self, operation) -> Solid:
        [solid] = self._add_all(operation)
        return solid

    def _add_all(self, operation) -> tuple[Solid, ...]:
        refs = self.project.add_operation(operation)
        return tuple(Solid(self, ref) for ref in refs)

    def _ref(self, solid: Solid) -> Ref:
        if solid.model is not self:
            raise GeometryError("The solid belongs to another model")
        return solid.ref
