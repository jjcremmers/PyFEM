# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Draw geometry and meshes with PyVista. This module does not use Qt."""

from collections.abc import Callable

import numpy as np
import pyvista as pv
from vtkmodules.vtkRenderingCore import vtkCellPicker

from pyfem.mesher.core.project import Ref
from pyfem.mesher.geometry.tessellate import Preview
from pyfem.mesher.mesh.data import Mesh
from pyfem.mesher.mesh.quality import element_quality
from pyfem.mesher.mesh.sizes import element_sizes

COLOURS = ("#8fb3d9", "#e3b778", "#93c79a", "#d79a9a", "#b3a3d3", "#c9c07a")
MESH_COLOUR = "#b9c7d6"
HIGHLIGHT = "#f08c00"
EDGES = "#2b3440"

# What the elements can be coloured by, with the title of the colour bar.
FIELDS = {
    "size": "Element size",
    "scaled_jacobian": "Scaled Jacobian",
    "jacobian_ratio": "Jacobian ratio",
    "aspect_ratio": "Aspect ratio",
}


class Scene:
    """The contents of the viewport: the geometry or the mesh."""

    def __init__(self, plotter: pv.BasePlotter):
        self.plotter = plotter
        self.mode = "geometry"
        self.wireframe = False
        self.warning = ""
        self.preview: Preview | None = None
        self.mesh: Mesh | None = None
        self.solids: frozenset[Ref] = frozenset()
        self.faces: frozenset[int] = frozenset()
        self.elements: np.ndarray | None = None
        self.nodes: np.ndarray | None = None
        self.surface: str | None = None
        self.element: int | None = None
        self.colour_by: str | None = None
        # Only these elements are drawn, inside an outline of the whole mesh.
        self.isolated: np.ndarray | None = None
        # The axis and the fraction of the length where the mesh is cut.
        self.cut: tuple[int, float] | None = None
        self.on_click: Callable[[int | None, bool], None] | None = None
        self._pressed: tuple[int, int] | None = None
        self._drawn_faces: dict = {}
        plotter.set_background("white")
        plotter.add_axes()
        plotter.iren.add_observer("LeftButtonPressEvent", self._press)
        plotter.iren.add_observer("LeftButtonReleaseEvent", self._release)

    def draw(self) -> None:
        """Draw everything again, without moving the camera."""
        self.plotter.clear_actors()
        self.plotter.scalar_bars.clear()
        self._drawn_faces.clear()
        if self.mode == "mesh" and self.mesh is not None:
            self._draw_mesh(self.mesh)
        elif self.mode == "geometry" and self.preview is not None:
            self._draw_preview(self.preview)
        if self.warning:
            self.plotter.add_text(
                self.warning, position="upper_left", font_size=10, color="#c92a2a"
            )
        # The clipping planes must follow the new contents.
        self.plotter.renderer.ResetCameraClippingRange()
        self.plotter.render()

    def fit(self) -> None:
        """Show everything from an oblique direction."""
        self.plotter.view_isometric()
        self.plotter.reset_camera()

    def look_along(self, axis: str) -> None:
        """Look along the x, y or z axis."""
        views = {
            "x": self.plotter.view_yz,
            "y": self.plotter.view_xz,
            "z": self.plotter.view_xy,
        }
        views[axis]()

    def pick(self, x: int, y: int) -> int | None:
        """Return the face or element at a position, in pixels from below.

        This is an index in the faces of the preview or in the elements of the
        whole mesh, depending on what is drawn.
        """
        picker = vtkCellPicker()
        picker.SetTolerance(0.0005)
        picker.Pick(x, y, 0, self.plotter.renderer)
        faces = self._drawn_faces.get(picker.GetActor())
        cell = picker.GetCellId()
        return int(faces[cell]) if faces is not None and cell >= 0 else None

    def _press(self, _caller, _event) -> None:
        # VTK may pass the interactor or its style as the caller.
        self._pressed = self.plotter.iren.interactor.GetEventPosition()

    def _release(self, _caller, _event) -> None:
        start, self._pressed = self._pressed, None
        if start is None or self.on_click is None:
            return
        interactor = self.plotter.iren.interactor
        x, y = interactor.GetEventPosition()
        # A drag rotates the view, so only a click in place selects something.
        if abs(x - start[0]) + abs(y - start[1]) <= 4:
            self.on_click(self.pick(x, y), bool(interactor.GetControlKey()))

    def _add(self, data, name: str, **options):
        options.setdefault("pickable", False)
        return self.plotter.add_mesh(
            data, name=name, reset_camera=False, render=False, **options
        )

    def _draw_preview(self, preview: Preview) -> None:
        for index, (ref, triangles) in enumerate(preview.triangles.items()):
            surface = pv.PolyData.from_regular_faces(preview.points, triangles)
            selected = ref in self.solids
            colour = HIGHLIGHT if selected else COLOURS[index % len(COLOURS)]
            face_ids = preview.face_ids[ref]
            picked = np.isin(face_ids, list(self.faces))
            for name, part, tint in (
                ("solid", ~picked, colour),
                ("picked", picked, HIGHLIGHT),
            ):
                # Picked faces stay visible in a wireframe.
                if part.any() and (name == "picked" or not self.wireframe):
                    data = pv.PolyData.from_regular_faces(
                        preview.points, triangles[part]
                    )
                    actor = self._add(data, f"{name}{index}", color=tint, pickable=True)
                    self._drawn_faces[actor] = face_ids[part]
            outline = surface.extract_feature_edges(
                feature_angle=20, manifold_edges=False
            )
            self._add(
                outline,
                f"edges{index}",
                color=HIGHLIGHT if selected else EDGES,
                line_width=3 if selected else 2,
            )

    def _visible(self, mesh: Mesh) -> np.ndarray:
        """Return which elements are isolated and not hidden by the cut."""
        visible = np.ones(mesh.n_elements, dtype=bool)
        if self.isolated is not None:
            visible[:] = False
            visible[self.isolated] = True
        if self.cut is None:
            return visible
        axis, fraction = self.cut
        x = mesh.nodes[:, axis]
        limit = x.min() + fraction * (x.max() - x.min())
        centres = [x[block.connectivity].mean(axis=1) for block in mesh.blocks]
        return visible & (np.concatenate(centres) <= limit)

    def _draw_mesh(self, mesh: Mesh) -> None:
        grid = to_grid(mesh)
        style = {"style": "wireframe"} if self.wireframe else {"show_edges": True}
        visible = self._visible(mesh)
        selected = np.zeros(mesh.n_elements, dtype=bool)
        if self.elements is not None:
            selected[self.elements] = True
        if self.element is not None:
            selected[self.element] = True

        colour = {"color": MESH_COLOUR}
        if self.colour_by is not None:
            name = self.colour_by
            values = element_sizes(mesh) if name == "size" else element_quality(mesh)
            if name != "size":
                values = values[name]
            grid.cell_data[name] = values
            colour = {
                "scalars": name,
                "cmap": "viridis",
                # The colours do not change with the cut or the selection.
                "clim": (values.min(), values.max()),
                "scalar_bar_args": {
                    "title": FIELDS[name],
                    "color": "black",
                    "fmt": "%.3g",
                },
            }
        # Drawing the selection over the full mesh would mix the two colours.
        for name, cells, options in (
            ("mesh", visible & ~selected, colour),
            ("selected", visible & selected, {"color": HIGHLIGHT}),
        ):
            if cells.any():
                ids = np.flatnonzero(cells)
                part = grid.extract_cells(ids)
                actor = self._add(
                    part, name, edge_color=EDGES, pickable=True, **options, **style
                )
                self._drawn_faces[actor] = ids

        if self.isolated is not None:
            outline = grid.extract_surface(algorithm=None).extract_feature_edges(
                feature_angle=20, manifold_edges=False
            )
            self._add(outline, "outline", color=EDGES, line_width=1)
        if self.surface is not None:
            owners = mesh.surface_groups[self.surface][:, 0]
            faces = [
                [len(nodes), *nodes]
                for nodes, owner in zip(
                    mesh.surface_faces(self.surface), owners, strict=True
                )
                if visible[owner]
            ]
            if faces:
                actor = self._add(
                    pv.PolyData(mesh.nodes, faces=np.concatenate(faces)),
                    "surface",
                    color=HIGHLIGHT,
                    edge_color=EDGES,
                    show_edges=True,
                )
                # Draw it just in front of the element faces that it lies on.
                mapper = actor.mapper
                mapper.SetResolveCoincidentTopologyToPolygonOffset()
                mapper.SetRelativeCoincidentTopologyPolygonOffsetParameters(-2, -2)
        if self.nodes is not None:
            used = np.zeros(mesh.n_nodes, dtype=bool)
            offset = 0
            for block in mesh.blocks:
                end = offset + len(block.connectivity)
                used[block.connectivity[visible[offset:end]]] = True
                offset = end
            shown = self.nodes[used[self.nodes]]
            if len(shown):
                self._add(
                    pv.PolyData(mesh.nodes[shown]),
                    "nodes",
                    color=HIGHLIGHT,
                    point_size=9,
                    render_points_as_spheres=True,
                )


def to_grid(mesh: Mesh) -> pv.UnstructuredGrid:
    """Convert a mesh for display. The cells and points keep their numbers."""
    cells, types = [], []
    for block in mesh.blocks:
        n = block.topology.n_nodes
        cells.append(np.insert(block.connectivity, 0, n, axis=1).ravel())
        types.append(np.full(len(block.connectivity), block.topology.vtk_type))
    return pv.UnstructuredGrid(
        np.concatenate(cells), np.concatenate(types).astype(np.uint8), mesh.nodes
    )
