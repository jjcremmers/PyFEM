# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""The main window: model tree, viewport, properties and messages."""

import math
from collections.abc import Callable
from dataclasses import asdict
from html import escape
from pathlib import Path
from time import perf_counter

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QAction, QActionGroup, QBrush, QColor, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDockWidget,
    QFileDialog,
    QLabel,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QSlider,
    QTextEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from pyfem.mesher.core.document import Document
from pyfem.mesher.core.errors import MesherError
from pyfem.mesher.core.project import (
    UNITS,
    Boolean,
    Box,
    Copy,
    Curvature,
    Cylinder,
    Grid,
    ImportStep,
    Layers,
    Partition,
    PlanarFaces,
    Project,
    Ref,
    Refinement,
    Rotate,
    Rule,
    SolidNodes,
    Translate,
)
from pyfem.mesher.geometry.tessellate import Preview, tessellate
from pyfem.mesher.gui.forms import AXES, Form, FormDialog
from pyfem.mesher.gui.scene import FIELDS, Scene
from pyfem.mesher.io.export import export
from pyfem.mesher.io.project_file import open_mesh, open_project, save_project
from pyfem.mesher.mesh.data import Mesh
from pyfem.mesher.mesh.quality import (
    QualityLimits,
    Report,
    element_quality,
    element_volumes,
    summarise_quality,
    validate,
)
from pyfem.mesher.mesh.sizes import element_sizes, summarise
from pyfem.mesher.meshing.gmsh_adapter import generate
from pyfem.mesher.meshing.worker import Outcome, Worker
from pyfem.mesher.scripting.script import write_script

KEY = Qt.ItemDataRole.UserRole
POLL_MS = 50
# The element type and whether it is swept, for each choice in the toolbar.
MESH_TYPES = {
    "Tet4": ("Tet4", False),
    "Hex8": ("Hex8", False),
    "Hex8 swept": ("Hex8", True),
    "Wedge6 swept": ("Wedge6", True),
}
PROJECT_FILTER = "Geometry files (*.mproj)"
GRADING_HELP = (
    "Grading is the size of the last element divided by that of the first, in the "
    "positive direction of the axis."
)
REFINEMENT_HELP = (
    "Give a growth rate between neighbouring elements, such as 1.3, or the "
    "distance at which the global size is reached. Leave the other empty."
)
REMOVABLE = ("node_group", "element_group", "surface_group", "refinement")
FORMATS = {"dawn": ("Dawn", "dat"), "pyfem": ("PyFEM", "dat"), "vtu": ("VTU", "vtu")}


def _interactor(parent: QWidget):
    from pyvistaqt import QtInteractor

    plotter = QtInteractor(parent, auto_update=False)
    return plotter, plotter


class MainWindow(QMainWindow):
    """Edits a project. All geometry and meshing runs in worker processes.

    ``viewport`` returns a PyVista plotter and the widget that shows it.
    """

    def __init__(self, viewport: Callable = _interactor):
        super().__init__()
        self.document = Document(Project("Model", "mm"))
        self.path: Path | None = None
        self.picked: list[int] = []
        self.mesh: Mesh | None = None
        self.checks: Report | None = None
        self.limits = QualityLimits()
        self.confirm_close = True
        self._previewer, self._mesher = Worker(), Worker()
        self._previewed: int | None = None
        self._started = 0.0

        plotter, widget = viewport(self)
        self.scene = Scene(plotter)
        self.scene.on_click = self.clicked
        self.setCentralWidget(widget)
        self._build_docks()
        self._build_actions()
        self._build_status()

        self._timer = QTimer(self)
        self._timer.timeout.connect(self.poll)
        self._timer.start(POLL_MS)
        self._refresh()

    @property
    def project(self) -> Project:
        """The current state of the project."""
        return self.document.project

    @property
    def mesh_is_current(self) -> bool:
        """Whether the mesh belongs to the current state of the project."""
        return self.mesh is not None and self.mesh.revision == self.project.revision

    # Construction ---------------------------------------------------------

    def _build_docks(self) -> None:
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.itemSelectionChanged.connect(self._tree_clicked)
        self.properties = QWidget()
        QVBoxLayout(self.properties)
        self.messages = QTextEdit(readOnly=True)

        area = Qt.DockWidgetArea
        for title, widget, side in (
            ("Model", self.tree, area.LeftDockWidgetArea),
            ("Properties", self.properties, area.RightDockWidgetArea),
            ("Messages", self.messages, area.BottomDockWidgetArea),
        ):
            dock = QDockWidget(title, self)
            dock.setObjectName(title)
            dock.setWidget(widget)
            self.addDockWidget(side, dock)
            dock.setMinimumWidth(260)
            if widget is self.messages:
                self.resizeDocks([dock], [130], Qt.Orientation.Vertical)
            else:
                self.resizeDocks([dock], [300], Qt.Orientation.Horizontal)
        self.messages.setMinimumHeight(60)

    def _action(self, menu, text: str, slot, shortcut=None, **options) -> QAction:
        action = QAction(text, self, **options)
        if shortcut:
            action.setShortcut(shortcut)
        action.triggered.connect(lambda checked=False: slot())
        menu.addAction(action)
        return action

    def _build_actions(self) -> None:
        bar = self.menuBar()
        bar.setNativeMenuBar(False)  # the window is a part of the PyFEM window
        keys = QKeySequence.StandardKey

        menu = bar.addMenu("&File")
        self._action(menu, "&New", self._ask_new_project, keys.New)
        open_action = self._action(menu, "&Open...", self._ask_open, keys.Open)
        self.save_action = self._action(menu, "&Save", self.save, keys.Save)
        self._action(menu, "Save &as...", self._ask_save, keys.SaveAs)
        menu.addSeparator()
        self._action(menu, "&Import STEP...", self._ask_step)
        menu.addSeparator()
        self.export_actions = [
            self._action(menu, f"Export to {title}...", lambda f=f: self._ask_export(f))
            for f, (title, _) in FORMATS.items()
        ]
        self.script_action = self._action(
            menu, "Export to P&ython script...", self._ask_script
        )

        menu = bar.addMenu("&Edit")
        self.undo_action = self._action(menu, "&Undo", self.undo, keys.Undo)
        self.redo_action = self._action(menu, "&Redo", self.redo, keys.Redo)

        menu = bar.addMenu("&Geometry")
        box = self._action(
            menu, "&Box...", lambda: self._ask_new(Box((0, 0, 0), (10, 10, 10)))
        )
        cylinder = self._action(
            menu,
            "&Cylinder...",
            lambda: self._ask_new(Cylinder((0, 0, 0), (0, 0, 10), 5)),
        )
        menu.addSeparator()
        origin = Ref(0)
        self.single_actions = [
            self._action(menu, text, lambda op=operation: self._ask_new(op))
            for text, operation in (
                ("&Translate...", Translate(origin, (10, 0, 0))),
                ("&Rotate...", Rotate(origin, (0, 0, 0), (0, 0, 1), 90)),
                ("&Partition...", Partition(origin, 0, 5)),
                ("C&opy", Copy(origin)),
            )
        ]
        menu.addSeparator()
        self.boolean_actions = [
            self._action(
                menu, f"{kind.capitalize()}...", lambda k=kind: self._ask_boolean(k)
            )
            for kind in ("subtract", "union", "intersect")
        ]

        menu = bar.addMenu("&Groups")
        self.face_actions = [
            self._action(menu, "Name nodes on picked &faces...", self._ask_face_group),
            self._action(menu, "Name &surface...", self._ask_surface_group),
            self._action(menu, "&Refine at picked faces...", self._ask_refinement),
        ]
        menu.addSeparator()
        self.single_actions += [
            self._action(menu, "Name nodes on a &plane...", self._ask_plane_group),
            self._action(menu, "Name nodes of a &solid...", self._ask_solid_group),
            self._action(menu, "Name &elements of a solid...", self._ask_element_group),
        ]
        menu.addSeparator()
        self.delete_action = self._action(
            menu, "&Delete group or refinement", self.delete_selected, keys.Delete
        )

        menu = bar.addMenu("&Mesh")
        self.generate_action = self._action(menu, "&Generate", self.generate, "F5")
        self.cancel_action = self._action(menu, "&Cancel", self.cancel, "Esc")
        menu.addSeparator()
        self.isolate_action = self._action(
            menu, "&Isolate poor elements", self._toggle_isolation, "I", checkable=True
        )
        self._action(menu, "&Quality limits...", self._ask_limits)

        view = bar.addMenu("&View")
        group = QActionGroup(self)
        self.view_actions = {}
        for mode in ("geometry", "mesh"):
            action = self._action(
                view,
                mode.capitalize(),
                lambda m=mode: self.show_mode(m),
                checkable=True,
                checked=mode == "geometry",
            )
            group.addAction(action)
            self.view_actions[mode] = action
        view.addSeparator()
        self.wireframe_action = self._action(
            view, "&Wireframe", self._toggle_wireframe, "W", checkable=True
        )
        # At most one of these is checked.
        self.colour_actions = QActionGroup(self)
        self.colour_actions.setExclusionPolicy(
            QActionGroup.ExclusionPolicy.ExclusiveOptional
        )
        for name in FIELDS:
            action = self._action(
                view,
                f"Colour by {_lower(name)}",
                self._colour_changed,
                {"size": "C", "scaled_jacobian": "Q"}.get(name),
                checkable=True,
            )
            action.setData(name)
            self.colour_actions.addAction(action)
        self.size_action = self.colour_actions.actions()[0]
        view.addSeparator()
        fit = self._action(view, "&Fit", self.scene.fit, "F")
        for axis in "xyz":
            self._action(
                view,
                f"Look along {axis}",
                lambda a=axis: self.scene.look_along(a),
                axis.upper(),
            )

        self.element = QComboBox()
        self.element.addItems(list(MESH_TYPES))
        self.element.setToolTip(
            "Element type. Hex8 fills boxes with a structured mesh. Swept meshes "
            "repeat a cross-section in layers."
        )
        self.element.currentTextChanged.connect(lambda _: self._selection_changed())

        self.pick_mode = QComboBox()
        self.pick_mode.addItem("Pick faces", "faces")
        self.pick_mode.addItem("Pick solids", "solids")
        self.pick_mode.setToolTip(
            "What a click in the geometry view selects. Hold Ctrl to select more."
        )

        self.cut_axis = QComboBox()
        self.cut_axis.addItem("No cut", None)
        for name, axis in AXES.items():
            self.cut_axis.addItem(f"Cut {name}", axis)
        self.cut_axis.setToolTip("Hide the mesh beyond a position along an axis")
        self.cut_axis.currentIndexChanged.connect(lambda _: self._cut_changed())
        self.cut_position = QSlider(Qt.Orientation.Horizontal)
        self.cut_position.setRange(0, 100)
        self.cut_position.setValue(50)
        self.cut_position.setMaximumWidth(140)
        self.cut_position.valueChanged.connect(lambda _: self._cut_changed())

        tools = self.addToolBar("Main")
        tools.setObjectName("Main")
        for item in (
            open_action,
            self.save_action,
            None,
            box,
            cylinder,
            None,
            self.undo_action,
            self.redo_action,
            None,
            self.element,
            self.generate_action,
            self.cancel_action,
            None,
            self.pick_mode,
            None,
            *self.view_actions.values(),
            self.wireframe_action,
            self.size_action,
            fit,
            None,
            self.cut_axis,
            self.cut_position,
        ):
            if item is None:
                tools.addSeparator()
            elif isinstance(item, QWidget):
                tools.addWidget(item)
            else:
                tools.addAction(item)

    def _build_status(self) -> None:
        self.busy = QProgressBar()
        self.busy.setRange(0, 0)
        self.busy.setMaximumWidth(120)
        self.elapsed = QLabel()
        self.state = QLabel()
        for widget in (self.elapsed, self.busy, self.state):
            self.statusBar().addPermanentWidget(widget)

    # Messages -------------------------------------------------------------

    def report(self, text: str, error: bool = False) -> None:
        """Add a line to the message panel."""
        colour = ' style="color:#c92a2a"' if error else ""
        self.messages.append(f"<span{colour}>{escape(text)}</span>")

    # Changing the project -------------------------------------------------

    def change(self, label: str, function: Callable[[Project], object]):
        """Apply a change that can be undone. Errors go to the caller."""
        result = self.document.apply(label, function)
        self.report(label)
        self._refresh()
        return result

    def undo(self) -> None:
        """Undo the last change."""
        self.document.undo()
        self._refresh()

    def redo(self) -> None:
        """Repeat the last undone change."""
        self.document.redo()
        self._refresh()

    def add(self, operation) -> list[Ref]:
        """Add an operation and select its result."""
        label = f"Add {type(operation).__name__}"
        if isinstance(operation, Boolean):
            label = operation.kind.capitalize()
        refs = self.change(label, lambda project: project.add_operation(operation))
        self.select(*(("solid", ref) for ref in refs))
        return refs

    def _try(self, function: Callable[[], object]) -> None:
        try:
            function()
        except (MesherError, OSError) as error:
            self.report(str(error), error=True)

    def delete_selected(self) -> None:
        """Delete the selected groups and refinements."""
        keys = [key for key in self._selected_keys() if key[0] in REMOVABLE]
        if not keys:
            return

        def remove(project: Project) -> None:
            # From the end, so that the other refinements keep their index.
            for kind, key in sorted(keys, key=str, reverse=True):
                project.remove(kind, key)

        self.change("Delete " + ", ".join(str(key[1]) for key in keys), remove)

    # Files ----------------------------------------------------------------

    def load(self, project: Project, path: Path | None) -> None:
        """Replace the current project, its history and its mesh."""
        mesh = None if path is None else open_mesh(path, project)
        # A result of the old project could have the same revision number.
        self._mesher.stop()
        self._previewer.stop()
        self.document = Document(project)
        self.path = path
        self.mesh = self.scene.mesh = mesh
        self.scene.preview = None
        self.checks = None
        self._isolate(False)
        self.scene.element = None
        self._previewed = None
        self.picked = []
        self.scene.mode = "geometry"
        self.view_actions["geometry"].setChecked(True)
        self.tree.clearSelection()
        if project.mesh_type in MESH_TYPES.values():
            names = {value: name for name, value in MESH_TYPES.items()}
            self.element.setCurrentText(names[project.mesh_type])
        if mesh is not None:
            self._check_mesh()
        self._refresh()

    def open(self, path) -> None:
        """Open a project file."""
        self.load(open_project(path), Path(path))
        mesh = " with its mesh" if self.mesh is not None else ""
        self.report(f"Opened {path}{mesh}")

    def save_to(self, path) -> None:
        """Save the project, with its mesh if that is up to date."""
        self.project.mesh_type = self._mesh_type
        mesh = self.mesh if self.mesh_is_current else None
        save_project(path, self.project, mesh)
        self.path = Path(path)
        self.document.mark_saved()
        self.report(f"Saved {path}")
        self._update_state()

    def save(self) -> bool:
        """Save to the current file, or ask for one. Returns whether it worked."""
        if self.path is None:
            return self._ask_save()
        self._try(lambda: self.save_to(self.path))
        return not self.document.modified

    def _ask_save(self) -> bool:
        name = str(self.path or f"{self.project.name}.mproj")
        path, _ = QFileDialog.getSaveFileName(
            self, "Save project", name, PROJECT_FILTER
        )
        if not path:
            return False
        if not Path(path).suffix:
            path += ".mproj"
        self._try(lambda: self.save_to(path))
        return not self.document.modified

    def _ask_open(self) -> None:
        if not self._may_discard():
            return
        path, _ = QFileDialog.getOpenFileName(self, "Open project", "", PROJECT_FILTER)
        if path:
            self._try(lambda: self.open(path))

    def _ask_new_project(self) -> None:
        if self._may_discard():
            self.load(Project("Model", "mm"), None)

    def _may_discard(self) -> bool:
        """Offer to save changes. Returns whether the project may be replaced."""
        if not self.confirm_close or not self.document.modified:
            return True
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            "Unsaved changes",
            f"Save the changes to {self.project.name}?",
            buttons.Save | buttons.Discard | buttons.Cancel,
        )
        if answer == buttons.Save:
            return self.save()
        return answer == buttons.Discard

    # Picking --------------------------------------------------------------

    def clicked(self, face: int | None, add: bool) -> None:
        """Handle a click on a face or an element, or beside the model."""
        if self.scene.mode == "mesh":
            self.select()
            self.scene.element = face
            self.scene.draw()
            self._show_properties([])
            return
        if self._current_preview() is None:
            self.report("Wait until the geometry is up to date", error=True)
            return
        if self.pick_mode.currentData() == "solids":
            keys = set(self._selected_keys()) if add else set()
            if face is not None:
                keys ^= {("solid", self.scene.preview.faces[face].solid)}
            self.select(*keys)
            return
        picked = list(self.picked) if add else []
        if face is not None:
            same = self._same_rule(face)
            if face in picked:
                picked = [other for other in picked if other not in same]
            else:
                picked += same
        self.pick_faces(picked)

    def _same_rule(self, face: int) -> list[int]:
        """Return the faces that a rule for this face would also select.

        A cut can divide one original face into parts, which stay together.
        """
        faces = self.scene.preview.faces
        rule = faces[face].rule
        if rule is None:
            return [face]
        return [index for index, other in enumerate(faces) if other.rule == rule]

    def pick_faces(self, faces: list[int]) -> None:
        """Select faces by their index in the preview."""
        self.select()
        self.picked = faces
        self._selection_changed()

    def _picked_rule(self) -> Rule:
        """Return a rule that finds the picked faces again after an edit."""
        faces = self.scene.preview.faces
        rules = list(dict.fromkeys(faces[i].rule for i in self.picked))
        if not rules or None in rules:
            raise MesherError(
                "A picked face cannot be traced to the step that made it. "
                "Name the nodes on a plane instead"
            )
        rule = rules[0]
        for other in rules[1:]:
            rule = rule | other
        return rule

    def _ask_group(self, title: str, values: dict, make_rule, choices=None) -> None:
        """Ask for a name, and add a node group with the rule for the values."""

        def submit(values) -> None:
            name = values.pop("name").strip()
            rule = make_rule(values)
            self.change(
                f"Name nodes '{name}'",
                lambda project: project.add_node_group(name, rule),
            )
            self.select(("node_group", name))

        form = Form({"name": "Nodes", **values}, choices)
        FormDialog(self, title, form, submit).exec()

    def _ask_face_group(self) -> None:
        if self.picked:
            self._ask_group("Name nodes on faces", {}, lambda _: self._picked_rule())

    def _ask_surface_group(self) -> None:
        if not self.picked:
            return

        def submit(values) -> None:
            name = values["name"].strip()
            rule = self._picked_rule()
            self.change(
                f"Name surface '{name}'",
                lambda project: project.add_surface_group(name, rule),
            )
            self.select(("surface_group", name))

        FormDialog(self, "Name surface", Form({"name": "Surface"}), submit).exec()

    def _ask_plane_group(self) -> None:
        solids = self._selected_solids()
        if len(solids) == 1:
            self._ask_group(
                "Name nodes on a plane",
                {"axis": 0, "value": 0.0},
                lambda values: PlanarFaces(solids[0], values["axis"], values["value"]),
                {"axis": AXES},
            )

    def _ask_solid_group(self) -> None:
        solids = self._selected_solids()
        if len(solids) == 1:
            self._ask_group(
                "Name nodes of a solid", {}, lambda _: SolidNodes(solids[0])
            )

    def _ask_refinement(self) -> None:
        if not self.picked:
            return
        size = self.project.size or (self._suggested_controls() or (1.0,))[0]

        def submit(values) -> None:
            refinement = Refinement(self._picked_rule(), **values)
            self.change(
                "Add refinement", lambda project: project.add_refinement(refinement)
            )
            self.select(("refinement", len(self.project.refinements) - 1))

        form = _refinement_form(size / 4, None, 1.3)
        FormDialog(self, "Refine at faces", form, submit).exec()

    # Dialogs --------------------------------------------------------------

    def _ask_new(self, template) -> None:
        """Ask for the parameters of an operation, then add it."""
        cls = type(template)
        inputs = {}
        if template.inputs:
            solids = self._selected_solids()
            if len(solids) != 1:
                return
            inputs = {"solid": solids[0]}
        parameters = template.parameters()
        if not parameters:
            self._try(lambda: self.add(cls(**inputs)))
            return
        form = Form(parameters, {"axis": AXES} if cls is Partition else None)
        FormDialog(
            self, cls.__name__, form, lambda values: self.add(cls(**inputs, **values))
        ).exec()

    def _ask_boolean(self, kind: str) -> None:
        solids = self._selected_solids()
        if len(solids) < 2:
            return
        names = {self.project.label(ref): ref for ref in solids}
        first = "Subtract from" if kind == "subtract" else "Keep groups of"

        def submit(values) -> None:
            target = values[first]
            tools = tuple(ref for ref in solids if ref != target)
            if kind == "intersect" and len(tools) > 1:
                raise MesherError("Select two solids to intersect")
            self.add(Boolean(kind, target, tools))

        form = Form({first: solids[0]}, {first: names})
        FormDialog(self, kind.capitalize(), form, submit).exec()

    def _ask_element_group(self) -> None:
        solids = self._selected_solids()
        if len(solids) != 1:
            return

        def submit(values) -> None:
            name = values["name"].strip()
            self.change(
                f"Name elements '{name}'",
                lambda project: project.add_element_group(name, solids[0]),
            )

        FormDialog(self, "Name elements", Form({"name": "Solid"}), submit).exec()

    def _ask_step(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Import STEP", "", "STEP files (*.step *.stp *.STEP *.STP)"
        )
        if not path:
            return
        form = Form({"solids": 1})
        FormDialog(
            self,
            f"Import {Path(path).name}",
            form,
            lambda values: self.add(ImportStep.from_file(path, values["solids"])),
        ).exec()

    def _ask_export(self, format: str) -> None:
        title, suffix = FORMATS[format]
        path, _ = QFileDialog.getSaveFileName(
            self,
            f"Export to {title}",
            f"{self.project.name}.{suffix}",
            f"{title} files (*.{suffix})",
        )
        if path:
            self._try(lambda: self.export(path, format))

    def _ask_script(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export to Python script",
            f"{self.project.name}.py",
            "Python scripts (*.py)",
        )
        if path:
            path = path if Path(path).suffix else f"{path}.py"
            self._try(lambda: self.export_script(path))

    def export_script(self, path) -> None:
        """Write a script that builds and meshes the same model."""
        self.project.mesh_type = self._mesh_type
        self.report(f"Exported the model to {write_script(path, self.project)}")

    # Jobs -----------------------------------------------------------------

    def generate(self) -> None:
        """Generate a mesh in the background."""
        if self._mesher.busy:
            return
        self._try(self._set_missing_controls)
        self._mesher.submit(generate, self.project, *self._mesh_type)
        self._started = perf_counter()
        self.report(f"Generating a {self.element.currentText()} mesh...")
        self._update_state()

    @property
    def _mesh_type(self) -> tuple[str, bool]:
        return MESH_TYPES[self.element.currentText()]

    def cancel(self) -> None:
        """Stop a running mesh job. The previous mesh is kept."""
        if not self._mesher.busy:
            return
        self._mesher.stop()
        kept = "; the previous mesh is kept" if self.mesh is not None else ""
        self.report(f"Meshing cancelled{kept}")
        self._update_state()

    def poll(self) -> None:
        """Handle finished jobs."""
        if self._mesher.busy:
            self.elapsed.setText(f"Meshing {perf_counter() - self._started:.0f} s")
        if outcome := self._mesher.poll():
            self._mesh_done(outcome)
        if outcome := self._previewer.poll():
            self._preview_done(outcome)

    def _mesh_done(self, outcome: Outcome) -> None:
        if outcome.error is not None:
            self.report(str(outcome.error), error=True)
        elif outcome.value.revision != self.project.revision:
            self.report("The model changed during meshing: mesh discarded", error=True)
        else:
            self.mesh = self.scene.mesh = outcome.value
            self.scene.element = None
            seconds = perf_counter() - self._started
            self.report(
                f"{self.mesh.n_elements} elements, {self.mesh.n_nodes} nodes "
                f"in {seconds:.1f} s"
            )
            self._check_mesh()
            self.show_mode("mesh")
        self._selection_changed()
        self._update_state()

    def _request_preview(self) -> None:
        if self._previewer.busy or self._previewed == self.project.revision:
            return
        self._previewed = self.project.revision
        if self.project.operations:
            self._previewer.submit(tessellate, self.project)
        else:
            self.scene.preview = None
            self.scene.draw()

    def _preview_done(self, outcome: Outcome) -> None:
        if self._previewed != self.project.revision:
            # The project changed in the meantime, so this result is outdated.
            self._request_preview()
            return
        if outcome.error is not None:
            self.report(str(outcome.error), error=True)
        else:
            first = self.scene.preview is None
            self.scene.preview = outcome.value
            self.picked = []
            for key, problem in outcome.value.problems.items():
                self.report(f"{self._title(key)}: {problem}", error=True)
            self._mark_problems()
            self.scene.draw()
            if first:
                self.scene.fit()
        self._selection_changed()
        self._update_state()

    def _set_missing_controls(self) -> None:
        """Choose a size of a tenth of the model where the user gave none."""
        suggestion = self._suggested_controls()
        if suggestion is None:
            return
        size, divisions = suggestion
        element, swept = self._mesh_type
        if element == "Hex8" and not swept:
            if self.project.divisions is None:
                self.change(
                    f"Set divisions to {divisions}",
                    lambda project: project.set_divisions(divisions),
                )
            return
        if self.project.size is None:
            self.change(
                f"Set element size to {size:g}", lambda project: project.set_size(size)
            )
        if swept and self.project.layers is None:
            count = divisions[self.project.sweep_axis]
            self.change(
                f"Set layers to {count}", lambda project: project.set_layers(count)
            )

    def _suggested_controls(self) -> tuple[float, tuple[int, int, int]] | None:
        preview = self._current_preview()
        if preview is None or not preview.info:
            return None
        extents = [
            max(solid.upper[i] - solid.lower[i] for solid in preview.info.values())
            for i in range(3)
        ]
        size = float(f"{max(extents) / 10:.2g}")
        return size, tuple(max(1, math.ceil(e / size - 0.01)) for e in extents)

    def export(self, path, format: str) -> None:
        """Write the current mesh."""
        if self.mesh is None:
            raise MesherError("Generate a mesh first")
        if not self.mesh_is_current:
            raise MesherError("The model has changed: generate the mesh again")
        summary = export(path, self.mesh, format)
        self.report(
            f"Exported {summary.elements} elements, {summary.nodes} nodes, "
            f"{len(summary.element_groups)} element, "
            f"{len(summary.surface_groups)} surface and "
            f"{len(summary.node_groups)} node groups to {summary.path}"
        )

    # View -----------------------------------------------------------------

    def show_mode(self, mode: str) -> None:
        """Show the geometry or the mesh."""
        self.scene.mode = mode
        self.view_actions[mode].setChecked(True)
        self._update_state()
        self.scene.draw()

    def _toggle_wireframe(self) -> None:
        self.scene.wireframe = self.wireframe_action.isChecked()
        self.scene.draw()

    def _colour_changed(self) -> None:
        action = self.colour_actions.checkedAction()
        self.scene.colour_by = action.data() if action else None
        self.scene.draw()

    def _toggle_isolation(self) -> None:
        self._isolate(self.isolate_action.isChecked())
        self._selection_changed()
        self.scene.draw()

    def _isolate(self, on: bool) -> None:
        """Draw only the poor elements, if there are any."""
        poor = self.checks.poor if self.checks else ()
        on = on and len(poor) > 0
        self.isolate_action.setChecked(on)
        self.scene.isolated = poor if on else None

    def _check_mesh(self) -> None:
        """Check the mesh, report the problems and update the isolation."""
        self.checks = validate(self.mesh, self.limits)
        for text in self.checks.errors:
            self.report(text, error=True)
        for text in self.checks.warnings:
            self.report(f"Warning: {text}")
        self._isolate(self.isolate_action.isChecked())

    def _ask_limits(self) -> None:
        """Ask for the limits beyond which elements are poor."""

        def submit(values) -> None:
            self.limits = QualityLimits(**values)
            self.report("Set quality limits")
            if self.mesh is not None:
                self._check_mesh()
                self.scene.draw()
            self._selection_changed()
            self._update_state()

        values = asdict(self.limits)
        form = Form(values, optional=dict.fromkeys(values, float))
        FormDialog(self, "Quality limits", form, submit).exec()

    def _cut_changed(self) -> None:
        axis = self.cut_axis.currentData()
        position = self.cut_position.value() / 100
        self.scene.cut = None if axis is None else (axis, position)
        self._update_state()
        self.scene.draw()

    def _current_preview(self) -> Preview | None:
        preview = self.scene.preview
        if preview is not None and preview.revision == self.project.revision:
            return preview
        return None

    def _update_state(self) -> None:
        """Update the actions, the status bar and the warning in the viewport."""
        meshing = self._mesher.busy
        self.busy.setVisible(meshing)
        self.elapsed.setVisible(meshing)
        self.generate_action.setEnabled(bool(self.project.operations) and not meshing)
        self.cancel_action.setEnabled(meshing)
        self.view_actions["mesh"].setEnabled(self.mesh is not None)
        shows_mesh = self.scene.mode == "mesh" and self.mesh is not None
        self.colour_actions.setEnabled(shows_mesh)
        poor = self.checks is not None and len(self.checks.poor) > 0
        self.isolate_action.setEnabled(shows_mesh and poor)
        self.cut_axis.setEnabled(shows_mesh)
        self.cut_position.setEnabled(shows_mesh and self.scene.cut is not None)
        for action in self.export_actions:
            action.setEnabled(self.mesh_is_current)

        mesh = "no mesh"
        if self.mesh is not None:
            mesh = "mesh up to date" if self.mesh_is_current else "mesh out of date"
        self.state.setText(f"Revision {self.project.revision}, {mesh}")
        self.setWindowTitle(f"{self.project.name}[*] - Geometry")
        self.setWindowModified(self.document.modified)

        warning = ""
        if self.scene.mode == "mesh" and self.mesh and not self.mesh_is_current:
            warning = "Out of date: generate the mesh again"
        elif self.scene.mode == "geometry" and self.scene.preview is not None:
            if self._current_preview() is None and not self._previewer.busy:
                warning = "Out of date: see the messages"
        if warning != self.scene.warning:
            self.scene.warning = warning
            self.scene.draw()

    # Tree and properties --------------------------------------------------

    def _refresh(self) -> None:
        """Show the current project after any change."""
        selected = self._selected_keys()
        project = self.project
        self.tree.blockSignals(True)
        self.tree.clear()
        root = self._item(self.tree, f"{project.name} ({project.units})", ("project",))
        solids = self._item(root, "Solids")
        for ref in project.active_solids():
            self._item(solids, project.label(ref), ("solid", ref))
        history = self._item(root, "History")
        for index, operation in enumerate(project.operations):
            name = type(operation).__name__
            if isinstance(operation, Boolean):
                name = operation.kind.capitalize()
            used = ", ".join(f"{r.operation}.{r.output}" for r in operation.inputs)
            text = f"{index}: {name}" + (f" of {used}" if used else "")
            self._item(history, text, ("operation", index))
        for title, kind, names in (
            ("Node groups", "node_group", project.node_groups),
            ("Element groups", "element_group", project.element_groups),
            ("Surface groups", "surface_group", project.surface_groups),
            ("Refinements", "refinement", range(len(project.refinements))),
        ):
            if len(names):
                parent = self._item(root, title)
                for name in names:
                    self._item(parent, self._title((kind, name)), (kind, name))
        self._item(root, "Mesh", ("mesh",))
        self.tree.expandAll()
        self._mark_problems()
        self.tree.blockSignals(False)
        self.select(*selected)

        for action, verb, label in (
            (self.undo_action, "Undo", self.document.undo_label),
            (self.redo_action, "Redo", self.document.redo_label),
        ):
            action.setEnabled(label is not None)
            action.setToolTip(f"{verb}: {label}" if label else verb)

        self._request_preview()
        self._update_state()

    @staticmethod
    def _item(parent, text: str, key: tuple | None = None) -> QTreeWidgetItem:
        item = QTreeWidgetItem(parent, [text])
        item.setData(0, KEY, key)
        if key is None:
            item.setFlags(Qt.ItemFlag.ItemIsEnabled)
        return item

    def _title(self, key: tuple) -> str:
        kind, name = key
        if kind != "refinement":
            return name
        if name >= len(self.project.refinements):
            return f"Refinement {name}"
        return f"{name}: size {self.project.refinements[name].size:g}"

    def _mark_problems(self) -> None:
        """Show the groups and refinements that match nothing in red."""
        preview = self._current_preview()
        problems = preview.problems if preview is not None else {}
        for item in self._items():
            key = item.data(0, KEY)
            if key is not None and key[0] in REMOVABLE:
                problem = problems.get(tuple(key))
                colour = QBrush(QColor("#c92a2a")) if problem else QBrush()
                item.setForeground(0, colour)
                item.setToolTip(0, problem or "")

    def _items(self):
        waiting = [self.tree.invisibleRootItem()]
        while waiting:
            item = waiting.pop()
            waiting += [item.child(i) for i in range(item.childCount())]
            yield item

    def _selected_keys(self) -> list[tuple]:
        return [tuple(item.data(0, KEY)) for item in self.tree.selectedItems()]

    def _selected_solids(self) -> list[Ref]:
        return sorted(
            Ref(*key[1]) for key in self._selected_keys() if key[0] == "solid"
        )

    def select(self, *keys: tuple) -> None:
        """Select the tree items with these keys."""
        self.tree.blockSignals(True)
        for item in self._items():
            key = item.data(0, KEY)
            item.setSelected(key is not None and tuple(key) in keys)
        self.tree.blockSignals(False)
        if keys:
            self.picked = []
        self._selection_changed()

    def _tree_clicked(self) -> None:
        self.picked = []
        self._selection_changed()

    def _selection_changed(self) -> None:
        keys = self._selected_keys()
        solids = self._selected_solids()
        for action in self.single_actions:
            action.setEnabled(len(solids) == 1)
        for action in self.boolean_actions:
            action.setEnabled(len(solids) > 1)

        for action in self.face_actions:
            action.setEnabled(bool(self.picked) and self._current_preview() is not None)
        self.delete_action.setEnabled(any(key[0] in REMOVABLE for key in keys))

        highlighted = set(solids)
        faces = set(self.picked)
        elements = nodes = surface = None
        preview = self._current_preview()
        for kind, *value in keys:
            if kind in ("node_group", "surface_group", "refinement"):
                if preview is not None:
                    faces.update(preview.selected.get((kind, value[0]), ()))
                if kind == "node_group" and self.mesh_is_current:
                    nodes = self.mesh.node_groups[value[0]]
                if kind == "surface_group" and self.mesh_is_current:
                    surface = value[0]
            elif kind == "element_group":
                group = self.project.element_groups[value[0]]
                highlighted.update(self.project.descendants(group))
                if self.mesh_is_current:
                    elements = self.mesh.element_groups[value[0]]
            elif kind == "operation":
                active = set(self.project.active_solids())
                highlighted.update(active & set(self.project.outputs(value[0])))
        scene = self.scene
        before = scene.solids, scene.faces
        scene.solids, scene.faces = frozenset(highlighted), frozenset(faces)
        changed = before != (scene.solids, scene.faces)
        changed |= elements is not scene.elements or nodes is not scene.nodes
        changed |= surface != scene.surface
        if keys and scene.element is not None:
            scene.element, changed = None, True
        scene.elements, scene.nodes, scene.surface = elements, nodes, surface
        if changed:
            scene.draw()
        self._show_properties(keys)

    def _show_properties(self, keys: list[tuple]) -> None:
        layout = self.properties.layout()
        while layout.count():
            widget = layout.takeAt(0).widget()
            if widget is not None:
                widget.hide()
                widget.deleteLater()
        self.form: Form | None = None
        self.apply_button: QPushButton | None = None
        if len(keys) == 1:
            kind, *value = keys[0]
            getattr(self, f"_{kind}_properties")(*value)
        elif self.scene.mode == "mesh" and self.scene.element is not None:
            self._element_properties(self.scene.element)
        elif self.picked and self._current_preview() is not None:
            self._picked_properties()
        elif keys:
            layout.addWidget(QLabel(f"{len(keys)} items selected"))
        layout.addStretch()

    def _add_form(self, form: Form, label: str, change: Callable) -> None:
        """Show a form with a button. ``change`` gets the project and values."""
        self.form = form

        def submit() -> None:
            values = form.values()
            self.change(label, lambda project: change(project, values))

        self.apply_button = QPushButton("Apply")
        self.apply_button.clicked.connect(lambda: self._try(submit))
        self.properties.layout().addWidget(form)
        self.properties.layout().addWidget(self.apply_button)

    def _add_text(self, *lines: str) -> None:
        label = QLabel("\n".join(lines))
        label.setWordWrap(True)
        label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.properties.layout().addWidget(label)

    def _project_properties(self) -> None:
        form = Form(
            {"name": self.project.name, "units": self.project.units},
            {"units": {unit: unit for unit in UNITS}},
        )
        self._add_form(
            form, "Change model settings", lambda project, v: project.configure(**v)
        )
        self._add_text("Units apply to STEP import. Other numbers do not change.")

    def _operation_properties(self, index: int) -> None:
        operation = self.project.operations[index]
        name = type(operation).__name__
        parameters = operation.parameters()
        if not parameters:
            self._add_text(f"{name}: no parameters to edit")
            return
        choices = {"axis": AXES} if isinstance(operation, Partition) else None
        self._add_form(
            Form(parameters, choices),
            f"Edit {name}",
            lambda project, values: project.edit_operation(index, values),
        )

    def _solid_properties(self, ref) -> None:
        preview = self._current_preview()
        info = preview.info.get(Ref(*ref)) if preview else None
        if info is None:
            self._add_text("Not measured yet")
            return
        units = self.project.units
        size = [b - a for a, b in zip(info.lower, info.upper, strict=True)]
        self._add_text(
            f"Volume: {info.volume:.6g} {units}³",
            f"Size: {' × '.join(f'{s:.6g}' for s in size)} {units}",
            f"From: {', '.join(f'{v + 0.0:.6g}' for v in _rounded(info.lower, size))}",
            f"Faces: {info.n_faces}",
        )
        self._solid_controls(Ref(*ref))

    def _picked_properties(self) -> None:
        units = self.project.units
        lines = [f"{len(self.picked)} faces picked"]
        for index in self.picked:
            face = self.scene.preview.faces[index]
            lines.append(f"{face.kind}, area {face.area:.6g} {units}²")
        self._add_text(*lines)
        for action in self.face_actions:
            button = QPushButton(action.text().replace("&", ""))
            button.clicked.connect(action.trigger)
            self.properties.layout().addWidget(button)

    def _node_group_properties(self, name: str) -> None:
        lines = []
        preview = self._current_preview()
        if preview is not None:
            key = ("node_group", name)
            count = f"Faces: {len(preview.selected[key])}"
            lines.append(preview.problems.get(key, count))
        if self.mesh_is_current:
            lines.append(f"Nodes: {len(self.mesh.node_groups[name])}")
        self._add_text(*lines)

    def _surface_group_properties(self, name: str) -> None:
        lines = ["Exported as surface elements with outward normals"]
        preview = self._current_preview()
        if preview is not None:
            key = ("surface_group", name)
            count = f"Faces: {len(preview.selected[key])}"
            lines.append(preview.problems.get(key, count))
        if self.mesh_is_current:
            lines.append(f"Elements: {len(self.mesh.surface_groups[name])}")
        self._add_text(*lines)

    def _refinement_properties(self, index: int) -> None:
        refinement = self.project.refinements[index]
        self._add_form(
            _refinement_form(refinement.size, refinement.distance, refinement.growth),
            "Edit refinement",
            lambda project, values: project.edit_refinement(index, values),
        )
        self._add_text(REFINEMENT_HELP)

    def _element_group_properties(self, name: str) -> None:
        ref = self.project.element_groups[name]
        lines = [f"Elements of {self.project.label(ref)}"]
        if self.mesh_is_current:
            lines.append(f"Elements: {len(self.mesh.element_groups[name])}")
        self._add_text(*lines)
        if self.mesh_is_current:
            self._add_sizes(self.mesh.element_groups[name])
            self._add_quality(self.mesh.element_groups[name])

    def _mesh_properties(self) -> None:
        size, divisions = self._suggested_controls() or (1.0, (10, 10, 10))
        element, swept = self._mesh_type
        if element == "Hex8" and not swept:
            self._grid_form(self.project.grid or Grid(divisions))
        else:
            self._size_form(self.project.size or size)
        if self.mesh is None:
            return
        result = self.checks
        self._add_text(
            "" if self.mesh_is_current else "Out of date",
            f"Element type: {self.mesh.blocks[0].topology.name}",
            f"Elements: {self.mesh.n_elements}",
            f"Nodes: {self.mesh.n_nodes}",
            f"Volume: {result.volume:.6g} {self.project.units}³",
            f"Errors: {len(result.errors)}, warnings: {len(result.warnings)}",
        )
        self._add_sizes()
        self._add_quality()
        if len(result.poor):
            self._add_text(f"Poor elements: {len(result.poor)}")
            if self.isolate_action.isEnabled():
                on = self.isolate_action.isChecked()
                button = QPushButton("Show all" if on else "Isolate poor elements")
                button.clicked.connect(self.isolate_action.trigger)
                self.properties.layout().addWidget(button)

    def _grid_form(self, grid: Grid, solid: Ref | None = None) -> None:
        self._add_form(
            Form({"divisions": grid.divisions, "grading": grid.grading}),
            "Set divisions",
            lambda project, values: project.set_divisions(**values, solid=solid),
        )
        self._add_text(GRADING_HELP)

    def _solid_controls(self, solid: Ref) -> None:
        """Edit the divisions or layers of one solid."""
        project = self.project
        element, swept = self._mesh_type
        _, divisions = self._suggested_controls() or (1.0, (10, 10, 10))
        if swept:
            kind, local = "layers", project.local_layers
            layers = project.layers_of(solid) or Layers(divisions[project.sweep_axis])
            self._add_form(
                Form({"layers": layers.count, "grading": layers.grading}),
                "Set layers",
                lambda project, values: project.set_layers(
                    values["layers"], values["grading"], solid
                ),
            )
            self._add_text(GRADING_HELP)
        elif element == "Hex8":
            kind, local = "grid", project.local_grids
            self._grid_form(project.grid_of(solid) or Grid(divisions), solid)
        else:
            return
        if solid in local:
            button = QPushButton("Use the settings of the whole mesh")
            button.clicked.connect(
                lambda: self.change(
                    f"Reset {kind}", lambda project: project.remove(kind, solid)
                )
            )
            self.properties.layout().addWidget(button)

    def _size_form(self, size: float) -> None:
        """Edit the global size, the layers and the refinement of curved faces."""
        curvature = self.project.curvature
        values = {
            "element_size": size,
            "elements_per_circle": curvature and curvature.elements,
            "smallest_size": curvature and curvature.min_size,
        }
        growth = curvature.growth if curvature else 1.3
        swept = self._mesh_type[1]
        if swept:
            axis = self.project.sweep_axis
            _, divisions = self._suggested_controls() or (1.0, (10, 10, 10))
            layers = self.project.layers or Layers(divisions[axis])
            values |= {
                "layers": layers.count,
                "layer_grading": layers.grading,
                "sweep_axis": axis,
            }

        def change(project: Project, values: dict) -> None:
            count, smallest = values["elements_per_circle"], values["smallest_size"]
            if count is None and smallest is not None:
                raise MesherError("A smallest size needs the elements per circle")
            project.set_size(values["element_size"])
            project.set_curvature(
                None if count is None else Curvature(count, smallest, growth)
            )
            if swept:
                project.set_layers(values["layers"], values["layer_grading"])
                project.set_sweep_axis(values["sweep_axis"])

        optional = {"elements_per_circle": int, "smallest_size": float}
        form = Form(values, {"sweep_axis": AXES}, optional)
        self._add_form(form, "Set element size", change)
        self._add_text(
            "Elements per circle refines curved faces. Leave it empty to turn it off."
        )

    def _add_sizes(self, elements=None) -> None:
        """Show the element sizes of the mesh or of some elements."""
        sizes = summarise(self.mesh, elements)
        units = self.project.units
        self._add_text(
            f"Smallest size: {sizes.smallest:.4g} {units} "
            f"(element {sizes.smallest_element})",
            f"Median size: {sizes.median:.4g} {units}",
            f"Largest size: {sizes.largest:.4g} {units} "
            f"(element {sizes.largest_element})",
            f"Largest ratio of neighbours: {sizes.growth:.2f}",
        )

    def _add_quality(self, elements=None) -> None:
        """Show the worst quality of the mesh or of some elements."""
        self._add_text(
            *(
                f"Worst {_lower(name)}: {measure.worst:.3g} "
                f"(element {measure.worst_element})"
                for name, measure in summarise_quality(self.mesh, elements).items()
            )
        )

    def _element_properties(self, index: int) -> None:
        """Show an element that was clicked in the mesh."""
        mesh, units = self.mesh, self.project.units
        nodes = next(nodes for i, nodes in mesh.elements() if i == index)
        groups = [n for n, ids in mesh.element_groups.items() if index in ids]
        self._add_text(
            f"Element {index}",
            f"Size: {element_sizes(mesh)[index]:.4g} {units}",
            f"Volume: {element_volumes(mesh)[index]:.4g} {units}³",
            *(
                f"{FIELDS[name]}: {values[index]:.3g}"
                for name, values in element_quality(mesh).items()
            ),
            f"Nodes: {', '.join(map(str, nodes))}",
            f"Groups: {', '.join(groups) or 'none'}",
        )

    # Closing --------------------------------------------------------------

    def closeEvent(self, event) -> None:  # noqa: N802
        """Ask before losing the model, then stop the worker processes."""
        if not self._may_discard():
            event.ignore()
            return
        self._timer.stop()
        self._mesher.stop()
        self._previewer.stop()
        self.scene.plotter.close()
        super().closeEvent(event)


def _lower(name: str) -> str:
    """Return the title of a field for use inside a sentence."""
    title = FIELDS[name]
    return title if title.startswith("Jacobian") else title[0].lower() + title[1:]


def _refinement_form(size: float, distance: float | None, growth: float | None):
    return Form(
        {"size": size, "growth": growth, "distance": distance},
        optional={"growth": float, "distance": float},
    )


def _rounded(values, size) -> list[float]:
    """Remove the small margin that OpenCASCADE adds to bounding boxes."""
    scale = max(size) * 1e-6
    return [round(value / scale) * scale for value in values]
