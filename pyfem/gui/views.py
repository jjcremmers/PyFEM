# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The plot views of the PyFEM GUI, drawn with matplotlib.

* :class:`GraphView` plots the columns a GraphWriter wrote, for example the
  load against a displacement.
* :class:`MeshView` draws the mesh of the model or, after an analysis, the
  deformed mesh of a step that MeshWriter wrote, coloured by a nodal field.

The data come from :mod:`pyfem.gui.mesh`.
"""

from typing import List, Optional

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.figure import Figure
from PySide6.QtCore import QLocale
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QRadioButton,
    QVBoxLayout,
    QWidget,
)

from pyfem.gui.mesh import Graph, Mesh, ResultStep, displacement_scale, triangles

# Colours of the element groups (matplotlib's tab10, lightened for the fill).
GROUP_COLOURS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
                 "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]


class _PlotWidget(QWidget):
    """A matplotlib figure with its toolbar, below a row of controls."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.figure = Figure(figsize=(6, 4), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.controls = QHBoxLayout()
        self.controls.setContentsMargins(4, 4, 4, 0)
        self.message = QLabel()
        self.message.setWordWrap(True)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(self.controls)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas, 1)
        layout.addWidget(self.message)

    def show_message(self, text: str) -> None:
        """Empty the figure and show ``text`` in it."""
        self.figure.clear()
        ax = self.figure.add_subplot()
        ax.text(0.5, 0.5, text, ha="center", va="center", wrap=True,
                transform=ax.transAxes, color="#555555")
        ax.set_axis_off()
        self.canvas.draw_idle()


class GraphView(_PlotWidget):
    """Plots the columns of a GraphWriter: one column against another."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.graphs: List[Graph] = []

        self.graph_box = QComboBox()
        self.x_box = QComboBox()
        self.y_box = QComboBox()
        for label, box in (("Graph", self.graph_box), ("x", self.x_box), ("y", self.y_box)):
            self.controls.addWidget(QLabel(label))
            self.controls.addWidget(box)
        self.controls.addStretch(1)

        self.graph_box.currentIndexChanged.connect(self._graph_changed)
        self.x_box.currentIndexChanged.connect(self.redraw)
        self.y_box.currentIndexChanged.connect(self.redraw)
        self.set_graphs([])

    def set_graphs(self, graphs: List[Graph], message: str = "") -> None:
        """Show ``graphs``; ``message`` when there are none."""
        self.graphs = graphs
        self.graph_box.blockSignals(True)
        self.graph_box.clear()
        for graph in graphs:
            self.graph_box.addItem(f"{graph.module} ({graph.path.name})")
        self.graph_box.blockSignals(False)
        for box in (self.graph_box, self.x_box, self.y_box):
            box.setEnabled(bool(graphs))
        if not graphs:
            self.x_box.clear()
            self.y_box.clear()
            self.show_message(message or "No GraphWriter output.\n"
                              "Add a GraphWriter to outputModules and run the analysis.")
            return
        self._graph_changed()

    @property
    def graph(self) -> Optional[Graph]:
        index = self.graph_box.currentIndex()
        return self.graphs[index] if 0 <= index < len(self.graphs) else None

    def _graph_changed(self) -> None:
        graph = self.graph
        if graph is None:
            return
        for box, default in ((self.x_box, 0), (self.y_box, min(1, len(graph.columns) - 1))):
            box.blockSignals(True)
            box.clear()
            box.addItems(graph.columns)
            box.setCurrentIndex(default)
            box.blockSignals(False)
        self.redraw()

    def redraw(self) -> None:
        graph = self.graph
        if graph is None:
            return
        x, y = self.x_box.currentIndex(), self.y_box.currentIndex()
        self.figure.clear()
        ax = self.figure.add_subplot()
        ax.plot(graph.data[:, x], graph.data[:, y], "o-", markersize=3, linewidth=1.2)
        ax.set_xlabel(graph.columns[x])
        ax.set_ylabel(graph.columns[y])
        ax.grid(True, alpha=0.3)
        self.message.setText(f"{graph.path}: {len(graph.data)} steps")
        self.canvas.draw_idle()


class MeshView(_PlotWidget):
    """Draws the mesh, or the deformed mesh of a step with a nodal field."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.mesh: Optional[Mesh] = None
        self.steps: List[ResultStep] = []
        self._step_data = None     # (index, meshio mesh) of the step shown

        self.mesh_button = QRadioButton("Mesh")
        self.result_button = QRadioButton("Results")
        self.mesh_button.setChecked(True)
        self.step_box = QComboBox()
        self.field_box = QComboBox()
        self.scale_box = QDoubleSpinBox()
        self.scale_box.setLocale(QLocale.c())  # 1.000, not 1,000, as in the input file
        self.scale_box.setDecimals(3)
        self.scale_box.setRange(0.0, 1.0e9)
        self.scale_box.setValue(1.0)
        self.scale_box.setToolTip("Scale factor of the displacements")
        for widget in (self.mesh_button, self.result_button, QLabel("Step"),
                       self.step_box, QLabel("Field"), self.field_box,
                       QLabel("Scale"), self.scale_box):
            self.controls.addWidget(widget)
        self.controls.addStretch(1)

        self.mesh_button.toggled.connect(self.redraw)
        self.step_box.currentIndexChanged.connect(self._step_changed)
        self.field_box.currentIndexChanged.connect(self.redraw)
        self.scale_box.valueChanged.connect(self.redraw)
        self.set_mesh(None, "No model loaded.")

    # -- data ------------------------------------------------------------------

    def set_mesh(self, mesh: Optional[Mesh], message: str = "") -> None:
        """Show ``mesh``; ``message`` when there is none (for example why it
        could not be read)."""
        self.mesh = mesh
        self._mesh_message = message
        if self.mesh_button.isChecked() or not self.steps:
            self.redraw()

    def set_steps(self, steps: List[ResultStep]) -> None:
        """Offer the result steps of MeshWriter; shows the last one."""
        self.steps = steps
        self._step_data = None
        self.step_box.blockSignals(True)
        self.step_box.clear()
        self.step_box.addItems([str(s.step) for s in steps])
        self.step_box.setCurrentIndex(len(steps) - 1)
        self.step_box.blockSignals(False)
        self.result_button.setEnabled(bool(steps))
        if steps:
            self._load_step(auto_scale=True)
            self.result_button.setChecked(True)
        else:
            self.mesh_button.setChecked(True)
            self.field_box.clear()
            self.scale_box.blockSignals(True)
            self.scale_box.setValue(1.0)
            self.scale_box.blockSignals(False)
        self._update_controls()
        self.redraw()

    def _step_changed(self) -> None:
        self._load_step(auto_scale=False)
        self.redraw()

    def _load_step(self, auto_scale: bool) -> None:
        index = self.step_box.currentIndex()
        if not 0 <= index < len(self.steps):
            self._step_data = None
            return
        try:
            data = self.steps[index].read()
        except Exception as exc:  # a file being written, or not a VTU file
            self._step_data = None
            self.message.setText(f"Cannot read {self.steps[index].path.name}: {exc}")
            return
        self._step_data = (index, data)

        current = self.field_box.currentText()
        fields = ["none"]
        if "displacements" in data.point_data:
            fields.append("|u|")
        fields += [name for name, values in data.point_data.items()
                   if name != "displacements" and np.ndim(values) == 1]
        self.field_box.blockSignals(True)
        self.field_box.clear()
        self.field_box.addItems(fields)
        default = current if current in fields else ("|u|" if "|u|" in fields else "none")
        self.field_box.setCurrentText(default)
        self.field_box.blockSignals(False)

        if auto_scale and "displacements" in data.point_data:
            self.scale_box.blockSignals(True)
            self.scale_box.setValue(displacement_scale(
                data.points, np.asarray(data.point_data["displacements"])))
            self.scale_box.blockSignals(False)

    def _update_controls(self) -> None:
        results = self.result_button.isChecked() and bool(self.steps)
        for widget in (self.step_box, self.field_box, self.scale_box):
            widget.setEnabled(results)

    # -- drawing ---------------------------------------------------------------

    def redraw(self) -> None:
        self._update_controls()
        if self.result_button.isChecked() and self.steps:
            self._draw_results()
        else:
            self._draw_mesh()

    def _draw_mesh(self) -> None:
        mesh = self.mesh
        if mesh is None:
            self.message.setText("")
            self.show_message(self._mesh_message or "No mesh.")
            return
        self.figure.clear()
        if mesh.dim == 3:
            ax = self.figure.add_subplot(projection="3d")
        else:
            ax = self.figure.add_subplot()
        xyz = mesh.coords if mesh.dim == 3 else mesh.coords[:, :2]

        handles = []
        for g, group in enumerate(mesh.groups):
            colour = GROUP_COLOURS[g % len(GROUP_COLOURS)]
            faces, lines = [], []
            for element in (e for e in mesh.elements if e.group == group):
                kind = mesh.kind(element)
                for nodes in mesh.polylines(element):
                    if kind == "face" and mesh.dim == 2:
                        faces.append(xyz[nodes])
                    else:
                        lines.append(xyz[nodes])
            label = group + (f" ({mesh.group_types[group]})" if group in mesh.group_types else "")
            if mesh.dim == 3:
                from mpl_toolkits.mplot3d.art3d import Line3DCollection

                segments = [seg for line in lines + faces for seg in zip(line[:-1], line[1:])]
                ax.add_collection3d(Line3DCollection(segments, colors=colour, linewidths=0.6))
            else:
                if faces:
                    ax.add_collection(PolyCollection(
                        faces, facecolors=colour, alpha=0.25, edgecolors="none"))
                    ax.add_collection(LineCollection(faces, colors="#30404f", linewidths=0.5))
                if lines:
                    ax.add_collection(LineCollection(lines, colors=colour, linewidths=1.6))
            handles.append(_legend_handle(colour, label))

        if not mesh.elements:
            ax.plot(*xyz.T, ".", color="#30404f", markersize=2)
        self._set_limits(ax, xyz, mesh.dim)
        if handles:
            # Beside the plot, so it never hides part of the mesh.
            self.figure.legend(handles=handles, loc="outside right upper", fontsize="small")
        ax.set_title(mesh.source.name if mesh.source else "")
        self.message.setText(f"{len(mesh.node_ids)} nodes, {len(mesh.elements)} elements, "
                             f"{len(mesh.groups)} element groups")
        self.canvas.draw_idle()

    def _draw_results(self) -> None:
        if self._step_data is None or self._step_data[0] != self.step_box.currentIndex():
            self._load_step(auto_scale=False)
        if self._step_data is None:
            self.show_message("This step cannot be read.")
            return
        data = self._step_data[1]
        points = np.asarray(data.points, dtype=float)
        disp = np.asarray(data.point_data.get("displacements", np.zeros_like(points)), dtype=float)
        deformed = points + self.scale_box.value() * disp[:, :points.shape[1]]
        dim = 3 if points.shape[1] > 2 and np.ptp(points[:, 2]) > 0 else 2

        field = self.field_box.currentText()
        values = None
        if field == "|u|":
            values = np.linalg.norm(disp, axis=1)
        elif field in data.point_data:
            values = np.asarray(data.point_data[field], dtype=float)

        self.figure.clear()
        step = self.steps[self.step_box.currentIndex()]
        if dim == 2:
            ax = self.figure.add_subplot()
            xy = deformed[:, :2]
            tris, outlines = triangles(data.cells)
            if values is not None and len(tris):
                shaded = ax.tripcolor(xy[:, 0], xy[:, 1], tris, values,
                                      shading="gouraud", cmap="viridis")
                self.figure.colorbar(shaded, ax=ax, label=field)
            if outlines:
                ax.add_collection(LineCollection([xy[o] for o in outlines],
                                                 colors="#30404f", linewidths=0.4))
            # The undeformed outline, for comparison.
            ax.add_collection(LineCollection([points[o, :2] for o in outlines],
                                             colors="#999999", linewidths=0.3,
                                             linestyles="dotted"))
            self._set_limits(ax, np.vstack([xy, points[:, :2]]), 2)
        else:
            ax = self.figure.add_subplot(projection="3d")
            kwargs = {"c": values, "cmap": "viridis"} if values is not None else {"color": "#30404f"}
            shaded = ax.scatter(*deformed.T, s=6, **kwargs)
            if values is not None:
                self.figure.colorbar(shaded, ax=ax, label=field, shrink=0.7)
            self._set_limits(ax, deformed, 3)
        ax.set_title(f"Step {step.step}, displacements x {self.scale_box.value():g}")
        self.message.setText(f"{step.path.name}: {len(points)} nodes")
        self.canvas.draw_idle()

    @staticmethod
    def _set_limits(ax, xyz: np.ndarray, dim: int) -> None:
        low, high = xyz.min(axis=0), xyz.max(axis=0)
        pad = 0.05 * max(float(np.max(high - low)), 1e-12)
        ax.set_xlim(low[0] - pad, high[0] + pad)
        ax.set_ylim(low[1] - pad, high[1] + pad)
        if dim == 3:
            ax.set_zlim(low[2] - pad, high[2] + pad)
            ax.set_box_aspect(np.maximum(high - low, 1e-3 * max(high - low)))
        else:
            ax.set_aspect("equal")


def _legend_handle(colour: str, label: str):
    from matplotlib.lines import Line2D

    return Line2D([], [], color=colour, linewidth=3, label=label)
