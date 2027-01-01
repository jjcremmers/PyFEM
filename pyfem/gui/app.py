# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The PyFEM GUI (``pyfem-gui``): edit, inspect and run a .pro input file.

The window shows a :class:`~pyfem.gui.project.Project` (the input file and
its structure) and runs it with an
:class:`~pyfem.gui.runner.AnalysisRunner` (a separate ``pyfem`` process).
Its Geometry page (:mod:`pyfem.gui.geometry`) makes 3D meshes.
"""

import ast
import html
import os
import sys
from pathlib import Path

try:
    from PySide6.QtCore import Qt, QTimer
    from PySide6.QtGui import QAction, QFont, QIcon, QKeySequence, QTextCursor
    from PySide6.QtWidgets import (
        QApplication,
        QFileDialog,
        QFormLayout,
        QFrame,
        QGroupBox,
        QHBoxLayout,
        QLabel,
        QLineEdit,
        QMainWindow,
        QMessageBox,
        QPlainTextEdit,
        QPushButton,
        QScrollArea,
        QSplitter,
        QStackedWidget,
        QStatusBar,
        QStyle,
        QTabWidget,
        QTextEdit,
        QToolBar,
        QToolButton,
        QTreeWidget,
        QTreeWidgetItem,
        QVBoxLayout,
        QWidget,
    )
except ModuleNotFoundError as exc:
    raise ImportError(
        "The PyFEM GUI requires the optional 'gui' dependency. Install it with "
        "`pip install \".[gui]\"` or `pip install \".[all]\"`."
    ) from exc

from pyfem.gui.geometry import GeometryPage, prepare_graphics, write_mesh
from pyfem.gui.loop import LoopPanel
from pyfem.gui.mesh import (mesh_path, read_graphs, read_mesh, read_node_tables,
                            read_result_steps)
from pyfem.gui.project import Project, component_class
from pyfem.util.parameters import fields_of
from pyfem.gui.properties import PropertiesPanel
from pyfem.gui.runner import AnalysisRunner
from pyfem.gui.views import GraphView, MeshView

# Model-tree items keep what they show under this role: ("component", path),
# ("table", index), ("mesh",), ("category", title) or ("module", name).
BLOCK_ROLE = Qt.UserRole + 1

def _tree_key(data):
    """What a model-tree item shows, as text that Qt keeps unchanged."""
    return repr(data)


def _tree_data(key):
    """The inverse of :func:`_tree_key`."""
    return ast.literal_eval(key) if isinstance(key, str) else None


# The groups of the model tree, in order, and what their parts are.
CATEGORIES = [
    ("element", "Elements", "The element groups of the mesh, with their materials."),
    ("load", "Loads and boundary conditions",
     "Prescribed displacements and forces from the mesh file, and load elements."),
    ("solver", "Solver", "The solver that runs the analysis."),
    ("output", "Output", "The output modules, in the order they run."),
    ("model", "Models", "Models such as contact or an RVE."),
    ("other", "Other blocks", "Blocks that PyFEM does not use as one of the above."),
]


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()

        self.project = None
        # What the mesh view shows: (mesh file, its modification time, the
        # element types), so the mesh is only read again when one changes.
        self._mesh_key = None
        # The loads and boundary conditions of the mesh file.
        self.node_tables = []

        # The analysis runs as a separate process.
        self.runner = AnalysisRunner(self)
        self.runner.output.connect(self.handle_output)
        self.runner.finished.connect(self.analysis_finished)

        # Re-read the structure shortly after the user stops typing.
        self.reparse_timer = QTimer(self)
        self.reparse_timer.setSingleShot(True)
        self.reparse_timer.setInterval(400)
        self.reparse_timer.timeout.connect(self.reparse)

        self.resize(1680, 980)
        self.setMinimumSize(1280, 760)

        self.create_actions()
        self.create_menu()
        self.create_toolbar()
        self.setStatusBar(QStatusBar(self))
        self.statusBar().showMessage("Ready")

        central = QWidget()
        self.setCentralWidget(central)
        layout = QVBoxLayout(central)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(8)

        self.ribbon = self.build_ribbon()
        layout.addWidget(self.ribbon)

        # The model, or the geometry when the ribbon shows its Geometry tab.
        self.pages = QStackedWidget()
        self.pages.addWidget(self.build_workspace())
        self.geometry_page = GeometryPage()
        self.pages.addWidget(self.geometry_page)
        layout.addWidget(self.pages, 1)
        self.ribbon.currentChanged.connect(self.ribbon_changed)

        self.apply_styles()
        self.populate_default_state()

        self.update_title()

    def closeEvent(self, event):  # Qt lifecycle
        if not self.maybe_save() or not self.geometry_page.close_editor():
            event.ignore()
            return
        if self.runner.is_running():
            self.runner.abort()
            self.runner.wait(5000)
        super().closeEvent(event)

    def create_actions(self):
        self.new_action = QAction(
            self.style().standardIcon(QStyle.SP_FileIcon), "New", self
        )
        self.new_action.setShortcut(QKeySequence("Ctrl+N"))
        self.new_action.triggered.connect(self.new_model)

        self.open_action = QAction(
            self.style().standardIcon(QStyle.SP_DialogOpenButton), "Open", self
        )
        self.open_action.setShortcut(QKeySequence("Ctrl+O"))
        self.open_action.triggered.connect(self.load_file)

        self.save_action = QAction(
            self.style().standardIcon(QStyle.SP_DialogSaveButton), "Save", self
        )
        self.save_action.setShortcut(QKeySequence("Ctrl+S"))
        self.save_action.triggered.connect(self.save_file)

        self.save_as_action = QAction("Save As...", self)
        self.save_as_action.setShortcut(QKeySequence("Ctrl+Shift+S"))
        self.save_as_action.triggered.connect(self.save_file_as)

        self.run_action = QAction(
            self.style().standardIcon(QStyle.SP_MediaPlay), "Run", self
        )
        self.run_action.setShortcut(QKeySequence("Ctrl+R"))
        self.run_action.triggered.connect(self.execute_script)

        self.abort_action = QAction(
            self.style().standardIcon(QStyle.SP_BrowserStop), "Abort", self
        )
        self.abort_action.triggered.connect(self.abort_run)
        self.abort_action.setEnabled(False)

        self.file_shortcuts = {
            action: action.shortcut() for action in
            (self.new_action, self.open_action, self.save_action, self.save_as_action)}

        self.about_action = QAction("About", self)
        self.about_action.triggered.connect(self.show_about)

        self.exit_action = QAction(QIcon.fromTheme("application-exit"), "Exit", self)
        self.exit_action.triggered.connect(self.close)

    def create_menu(self):
        menu_bar = self.menuBar()

        file_menu = menu_bar.addMenu("File")
        file_menu.addAction(self.new_action)
        file_menu.addAction(self.open_action)
        file_menu.addAction(self.save_action)
        file_menu.addAction(self.save_as_action)
        file_menu.addSeparator()
        file_menu.addAction(self.exit_action)

        view_menu = menu_bar.addMenu("View")
        for label, slot in (("Graphics", self.show_dashboard),
                            ("Input File", self.show_input),
                            ("Mesh", self.show_mesh),
                            ("Results", self.show_results),
                            ("Geometry", self.show_geometry)):
            view_menu.addAction(label).triggered.connect(slot)
        view_menu.addSeparator()
        view_menu.addAction("Messages").triggered.connect(self.focus_messages)

        run_menu = menu_bar.addMenu("Run")
        run_menu.addAction(self.run_action)
        run_menu.addAction(self.abort_action)

        help_menu = menu_bar.addMenu("Help")
        help_menu.addAction(self.about_action)

    def create_toolbar(self):
        toolbar = QToolBar("Quick Access", self)
        toolbar.setMovable(False)
        toolbar.setIconSize(toolbar.iconSize())
        toolbar.addAction(self.new_action)
        toolbar.addAction(self.open_action)
        toolbar.addAction(self.save_action)
        toolbar.addSeparator()
        toolbar.addAction(self.run_action)
        toolbar.addAction(self.abort_action)
        self.addToolBar(toolbar)

    def build_ribbon(self):
        ribbon = QTabWidget()
        ribbon.setDocumentMode(True)
        ribbon.setTabPosition(QTabWidget.North)
        ribbon.setMinimumHeight(142)

        ribbon.addTab(
            self.build_ribbon_page(
                [
                    ("New", "Start a new model from a template.", self.new_model),
                    ("Open", "Open a PyFEM input file.", self.load_file),
                    ("Save", "Save the input file.", self.save_file),
                    ("Run", "Run the analysis.", self.execute_script),
                ]
            ),
            "Home",
        )
        self.geometry_ribbon = self.build_ribbon_page(
            [
                ("Generate Mesh", "Mesh the solids.", self.generate_mesh),
                ("Use in Model", "Write the mesh to the mesh file of the model, and add "
                 "its groups to the input file.", self.use_mesh_in_model),
            ]
        )
        ribbon.addTab(self.geometry_ribbon, "Geometry")
        ribbon.addTab(
            self.build_ribbon_page(
                [
                    ("Mesh", "Show the mesh of the model.", self.show_mesh),
                    ("Input File", "Edit the input file.", self.show_input),
                ]
            ),
            "Model",
        )
        ribbon.addTab(
            self.build_ribbon_page(
                [
                    ("Run", "Run the analysis.", self.execute_script),
                    ("Abort", "Stop a running analysis.", self.abort_run),
                ]
            ),
            "Study",
        )
        ribbon.addTab(
            self.build_ribbon_page(
                [
                    ("Results", "Plot the GraphWriter output.", self.show_results),
                    ("Deformed Mesh", "Show the MeshWriter output.", self.show_mesh),
                    ("Report", "Summarize the loaded model.", self.refresh_dashboard),
                    ("Messages", "Go to the messages panel.", self.focus_messages),
                ]
            ),
            "Results",
        )

        return ribbon

    def build_ribbon_page(self, actions):
        page = QWidget()
        layout = QHBoxLayout(page)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(10)

        for label, description, callback in actions:
            button = QToolButton()
            button.setText(label)
            button.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
            button.setAutoRaise(False)
            button.setMinimumWidth(110)
            button.setMinimumHeight(88)
            button.setIcon(self.style().standardIcon(QStyle.SP_FileDialogDetailedView))
            button.setToolTip(description)
            button.clicked.connect(callback)
            layout.addWidget(button)

        layout.addStretch(1)
        return page

    def build_workspace(self):
        splitter = QSplitter(Qt.Horizontal)

        left_panel = self.build_left_panel()
        center_panel = self.build_center_panel()
        right_panel = self.build_right_panel()

        splitter.addWidget(left_panel)
        splitter.addWidget(center_panel)
        splitter.addWidget(right_panel)
        splitter.setSizes([310, 930, 360])

        return splitter

    def build_left_panel(self):
        builder_frame = self.panel_frame("Model Builder")
        self.model_tree = QTreeWidget()
        self.model_tree.setHeaderHidden(True)
        self.model_tree.itemSelectionChanged.connect(self.update_selection_details)
        builder_frame.layout().addWidget(self.model_tree)
        return builder_frame

    def build_center_panel(self):
        splitter = QSplitter(Qt.Vertical)

        self.workspace_tabs = QTabWidget()
        self.workspace_tabs.setDocumentMode(True)

        graphics_page = QWidget()
        graphics_layout = QVBoxLayout(graphics_page)
        graphics_layout.setContentsMargins(0, 0, 0, 0)
        self.graphics_header = QLabel("Model Dashboard")
        self.graphics_header.setObjectName("workspaceHeader")
        graphics_layout.addWidget(self.graphics_header)

        self.graphics_view = QTextEdit()
        self.graphics_view.setReadOnly(True)
        self.graphics_view.setObjectName("graphicsView")
        graphics_layout.addWidget(self.graphics_view, 1)

        preview_page = QWidget()
        preview_layout = QVBoxLayout(preview_page)
        preview_layout.setContentsMargins(0, 0, 0, 0)
        preview_header = QLabel("Input Preview")
        preview_header.setObjectName("workspaceHeader")
        preview_layout.addWidget(preview_header)

        self.input_preview = QPlainTextEdit()
        editor_font = QFont("Courier New")
        editor_font.setStyleHint(QFont.Monospace)
        self.input_preview.setFont(editor_font)
        self.input_preview.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.input_preview.textChanged.connect(self.reparse_timer.start)
        preview_layout.addWidget(self.input_preview, 1)

        self.mesh_view = MeshView()
        self.graph_view = GraphView()

        self.workspace_tabs.addTab(graphics_page, "Graphics")
        self.workspace_tabs.addTab(preview_page, "Input File")
        self.workspace_tabs.addTab(self.mesh_view, "Mesh")
        self.workspace_tabs.addTab(self.graph_view, "Results")

        messages_frame = self.panel_frame("Messages")
        messages_layout = messages_frame.layout()
        self.output_terminal = QPlainTextEdit()
        self.output_terminal.setReadOnly(True)
        self.output_terminal.setMinimumHeight(200)
        self.output_terminal.setMaximumBlockCount(20000)
        self.output_terminal.setFont(editor_font)
        messages_layout.addWidget(self.output_terminal)

        splitter.addWidget(self.workspace_tabs)
        splitter.addWidget(messages_frame)
        splitter.setSizes([660, 220])
        return splitter

    def build_right_panel(self):
        container = self.panel_frame("Settings")
        layout = container.layout()

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)

        content = QWidget()
        content_layout = QVBoxLayout(content)
        content_layout.setContentsMargins(0, 0, 0, 0)
        content_layout.setSpacing(12)

        # The parameters of the part selected in the model tree.
        self.properties_group = QGroupBox("Properties")
        properties_layout = QVBoxLayout(self.properties_group)
        self.properties = PropertiesPanel()
        properties_layout.addWidget(self.properties)
        self.properties.value_changed.connect(self.set_parameter)
        self.properties.value_removed.connect(self.remove_parameter)
        self.properties.type_changed.connect(self.set_component_type)
        self.properties.component_requested.connect(self.select_path)

        # The solver and the output modules, as the loop PyFEM runs.
        self.loop_group = QGroupBox("Analysis Loop")
        loop_layout = QVBoxLayout(self.loop_group)
        self.loop_panel = LoopPanel()
        loop_layout.addWidget(self.loop_panel)
        loop = self.loop_panel.loop
        loop.add_requested.connect(self.add_output_module)
        loop.move_requested.connect(self.move_output_module)
        loop.remove_requested.connect(self.remove_output_module)
        loop.solver_requested.connect(self.set_solver_type)
        loop.currentRowChanged.connect(self.loop_module_selected)
        self.loop_panel.palette.chosen.connect(self.palette_module_chosen)

        self.study_group = QGroupBox("Study Settings")
        study_layout = QFormLayout(self.study_group)
        self.study_mesh = QLineEdit()
        self.study_mesh.setReadOnly(True)
        study_layout.addRow("Mesh File", self.study_mesh)

        notes_group = QGroupBox("Actions")
        notes_layout = QVBoxLayout(notes_group)
        run_button = QPushButton("Run Active Study")
        run_button.clicked.connect(self.execute_script)
        save_button = QPushButton("Save Input File")
        save_button.clicked.connect(self.save_file)
        notes_layout.addWidget(run_button)
        notes_layout.addWidget(save_button)

        content_layout.addWidget(self.properties_group)
        content_layout.addWidget(self.loop_group)
        content_layout.addWidget(self.study_group)
        content_layout.addWidget(notes_group)
        content_layout.addStretch(1)

        scroll.setWidget(content)
        layout.addWidget(scroll)
        return container

    def panel_frame(self, title):
        frame = QFrame()
        frame.setObjectName("panelFrame")
        layout = QVBoxLayout(frame)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(8)

        label = QLabel(title)
        label.setObjectName("panelTitle")
        layout.addWidget(label)
        return frame

    def apply_styles(self):
        self.setStyleSheet(
            """
            QMainWindow {
                background: #dfe5eb;
            }
            QMenuBar, QToolBar, QTabWidget::pane {
                background: #eef2f6;
            }
            QTabBar::tab {
                background: #d7dfe8;
                color: #203243;
                padding: 8px 14px;
                border: 1px solid #b6c3d1;
                border-bottom: none;
                min-width: 88px;
            }
            QTabBar::tab:selected {
                background: #f8fafc;
            }
            #panelFrame {
                background: #f8fafc;
                border: 1px solid #bcc8d4;
                border-radius: 4px;
            }
            #panelTitle {
                color: #1e3247;
                font-size: 14px;
                font-weight: 700;
                letter-spacing: 0.4px;
                padding-bottom: 2px;
            }
            #workspaceHeader {
                color: #203243;
                font-size: 16px;
                font-weight: 700;
                padding: 4px 0 2px 2px;
            }
            #graphicsView {
                background: qlineargradient(
                    x1: 0, y1: 0, x2: 1, y2: 1,
                    stop: 0 #ffffff, stop: 1 #edf3f8
                );
                border: 1px solid #bcc8d4;
                color: #223648;
                font-size: 13px;
            }
            #summaryCard {
                background: #e9f0f6;
                border: 1px solid #bcc8d4;
                border-radius: 4px;
                color: #294054;
                padding: 10px;
            }
            QTreeWidget, QPlainTextEdit, QTextEdit, QLineEdit {
                background: #ffffff;
                border: 1px solid #bcc8d4;
                color: #1f3344;
                selection-background-color: #b9cde0;
                selection-color: #13232f;
            }
            QGroupBox {
                font-weight: 700;
                color: #213547;
                border: 1px solid #c7d1db;
                border-radius: 4px;
                margin-top: 10px;
                padding-top: 10px;
                background: #ffffff;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 4px;
            }
            QPushButton, QToolButton {
                background: #e6edf4;
                border: 1px solid #b7c4d2;
                border-radius: 4px;
                padding: 6px 10px;
                color: #1d3143;
            }
            QPushButton:hover, QToolButton:hover {
                background: #d4e1ec;
            }
            QToolButton:checked {
                background: #b9cde0;
            }
            QPushButton:disabled, QToolButton:disabled {
                color: #97a5b3;
            }
            """
        )

    # -- state ----------------------------------------------------------------

    def populate_default_state(self):
        self.graphics_view.setHtml(self.build_dashboard_html())
        self.input_preview.blockSignals(True)
        self.input_preview.setPlainText(
            "# Open a .pro file to inspect and edit the PyFEM model input.\n"
        )
        self.input_preview.blockSignals(False)
        self.study_mesh.setText("Not loaded")
        self.update_loop()
        self.properties.show_nothing(
            "Open a .pro input file, or start a new model. The tree on the left "
            "shows the parts of the model; select one to set its parameters.")
        self.model_tree.clear()

    def set_project(self, project):
        """Show ``project``: its text in the editor and its structure."""
        self.project = project
        self.input_preview.blockSignals(True)
        self.input_preview.setPlainText(project.text)
        self.input_preview.blockSignals(False)
        self._mesh_key = None
        self.refresh_views()
        self.update_results()

    def reparse(self):
        """Read the structure of the text in the editor."""
        if self.project is None:
            # Typing without a model: start an unsaved one.
            self.project = Project()
        self.project.set_text(self.input_preview.toPlainText())
        self.refresh_views()

    def refresh_views(self):
        self.update_mesh()
        self.populate_model_tree()
        self.update_study_fields()
        self.update_dashboard()
        self.update_title()

    def update_mesh(self):
        """Read the mesh again if its file, or the element types, changed."""
        if self.project is None:
            self._mesh_key = None
            self.node_tables = []
            self.mesh_view.set_mesh(None, "No model loaded.")
            return
        path = mesh_path(self.project)
        try:
            mtime = path.stat().st_mtime if path is not None else None
        except OSError:
            mtime = None
        types = tuple((b.name, b.type) for b in self.project.blocks if b.type)
        key = (path, mtime, types)
        if key == self._mesh_key:
            return
        self._mesh_key = key
        try:
            self.node_tables = read_node_tables(self.project)
        except OSError:
            self.node_tables = []
        try:
            mesh = read_mesh(self.project)
        except Exception as exc:  # a missing, unreadable or unfinished file
            self.mesh_view.set_mesh(None, f"No mesh to show: {exc}")
            return
        self.mesh_view.set_mesh(mesh)

    def update_results(self):
        """Show the output files of the last analysis, if there are any."""
        if self.project is None or self.project.path is None:
            self.graph_view.set_graphs([], "Save and run the model to see results.")
            self.mesh_view.set_steps([])
            return
        try:
            graphs = read_graphs(self.project)
        except Exception as exc:
            graphs = []
            self.append_message(f"Cannot read the GraphWriter output: {exc}")
        self.graph_view.set_graphs(graphs)
        try:
            steps = read_result_steps(self.project)
        except Exception as exc:
            steps = []
            self.append_message(f"Cannot read the MeshWriter output: {exc}")
        self.mesh_view.set_steps(steps)

    def show_dashboard(self):
        self.show_model()
        self.workspace_tabs.setCurrentIndex(0)

    def show_input(self):
        self.show_model()
        self.workspace_tabs.setCurrentIndex(1)

    def show_mesh(self):
        self.show_model()
        self.workspace_tabs.setCurrentWidget(self.mesh_view)

    def show_results(self):
        self.show_model()
        self.workspace_tabs.setCurrentWidget(self.graph_view)

    # -- geometry -----------------------------------------------------------------

    @property
    def shows_geometry(self):
        return self.pages.currentWidget() is self.geometry_page

    def show_geometry(self):
        self.ribbon.setCurrentWidget(self.geometry_ribbon)

    def show_model(self):
        """Leave the Geometry page, if it is shown."""
        if self.shows_geometry:
            self.ribbon.setCurrentIndex(0)

    def ribbon_changed(self):
        geometry = self.ribbon.currentWidget() is self.geometry_ribbon
        if geometry:
            self.geometry_page.open_editor()
        self.pages.setCurrentIndex(1 if geometry else 0)
        # The geometry has its own New, Open and Save with the same shortcuts.
        # Qt would run neither when both are active.
        own = geometry and self.geometry_page.editor is not None
        for action, keys in self.file_shortcuts.items():
            action.setShortcut(QKeySequence() if own else keys)

    def generate_mesh(self):
        if self.geometry_page.editor is not None:
            self.geometry_page.editor.generate_action.trigger()

    def report_geometry(self, text, error=False):
        """Show a message on the Geometry page and with the other messages."""
        if self.geometry_page.editor is not None:
            self.geometry_page.editor.report(text, error=error)
        self.append_message(text)
        self.statusBar().showMessage(text, 5000)

    def use_mesh_in_model(self):
        """Write the mesh of the Geometry page to a mesh file, and refer to it
        and to its groups in the input file."""
        editor = self.geometry_page.editor
        if editor is None:
            return
        if not editor.mesh_is_current:
            self.report_geometry(
                "Generate the mesh first." if editor.mesh is None else
                "The geometry has changed: generate the mesh again.", error=True)
            return
        mesh = editor.mesh
        if self.project is None:
            self.set_project(Project.new())
        # The mesh file is stored relative to the input file.
        self.reparse_timer.stop()
        self.project.set_text(self.input_preview.toPlainText())
        if self.project.path is None and not self.save_file():
            self.report_geometry("Mesh not used: the input file was not saved.", error=True)
            return
        folder = self.project.path.resolve().parent
        target, _ = QFileDialog.getSaveFileName(
            self,
            caption="Write Mesh File",
            dir=str(mesh_path(self.project) or self.project.path.with_suffix(".dat")),
            filter="PyFEM Mesh Files (*.dat)",
        )
        if not target:
            return
        if not Path(target).suffix:
            target += ".dat"

        added = []

        def change(project):
            project.set_mesh_file(
                Path(os.path.relpath(Path(target).resolve(), folder)).as_posix())
            added[:] = project.add_mesh_groups(list(mesh.element_groups),
                                               list(mesh.surface_groups))

        try:
            # Try it on a copy, so that no mesh is written that cannot be used.
            change(Project(self.project.text, self.project.path))
            summary, dropped, backup = write_mesh(mesh, target)
        except Exception as exc:  # also the errors of the mesher
            self.report_geometry(f"Mesh not used: {exc}", error=True)
            return
        self.edit_project(change, f"The mesh file is now {Path(target).name}.")
        self.report_geometry(f"Wrote {summary.elements} elements and {summary.nodes} nodes "
                             f"to {target}.")
        if added:
            self.append_message(
                f"Added to the input file: {', '.join(added)}. Set their material "
                "constants and loads under Properties.")
        if dropped:
            self.append_message(
                "Left out of the mesh file, because they do not refer to a node group of "
                f"the new mesh: {' '.join(dropped)} The old file is {backup}.")
        if not self.node_tables:
            example = next(iter(mesh.node_groups), "Left")
            self.append_message(
                "The mesh file has no supports yet. Add them to it in a section "
                f"<NodeConstraints>, for example u[{example}] = 0.0;")
        self.show_mesh()

    def update_title(self):
        if self.project is None:
            self.setWindowTitle("PyFEM Workbench")
            return
        mark = "*" if self.project.modified else ""
        self.setWindowTitle(f"{self.project.name}{mark} - PyFEM Workbench")

    # -- files ------------------------------------------------------------------

    def maybe_save(self):
        """Ask whether to save unsaved changes. Returns True when the model
        may be closed: it had no changes, it was saved, or the user chose to
        discard the changes; False when the user cancelled."""
        if self.project is None:
            return True
        self.reparse_timer.stop()
        self.project.set_text(self.input_preview.toPlainText())
        if not self.project.has_unsaved_changes:
            return True
        answer = QMessageBox.question(
            self,
            "Unsaved Changes",
            f"{self.project.name} has unsaved changes. Save them?",
            QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel,
            QMessageBox.Save,
        )
        if answer == QMessageBox.Save:
            return self.save_file()
        return answer == QMessageBox.Discard

    def new_model(self):
        if not self.maybe_save():
            return
        self.set_project(Project.new())
        self.show_input()
        self.statusBar().showMessage("New model created.", 3000)
        self.append_message("Created a new model.")

    def load_file(self):
        if not self.maybe_save():
            return
        input_file, _ = QFileDialog.getOpenFileName(
            self,
            caption="Open Input File",
            dir="examples",
            filter="PyFEM Input Files (*.pro);;All Files (*.*)",
        )
        if not input_file:
            return
        try:
            project = Project.open(input_file)
        except (OSError, UnicodeDecodeError) as exc:
            QMessageBox.critical(self, "Open Failed", str(exc))
            return
        self.set_project(project)
        self.append_message(f"Loaded file: {input_file}")
        self.statusBar().showMessage(f"Loaded {project.name}", 4000)

    def save_file(self):
        """Save the project; ask for a file name if it has none. Returns
        True when the project was saved."""
        if self.project is None:
            return False
        if self.project.path is None:
            return self.save_file_as()
        return self._write(None)

    def save_file_as(self):
        if self.project is None:
            return False
        start = str(self.project.path) if self.project.path else "examples"
        target, _ = QFileDialog.getSaveFileName(
            self,
            caption="Save Input File",
            dir=start,
            filter="PyFEM Input Files (*.pro)",
        )
        if not target:
            return False
        if not target.endswith(".pro"):
            target += ".pro"
        return self._write(target)

    def _write(self, target):
        self.reparse_timer.stop()
        self.project.set_text(self.input_preview.toPlainText())
        try:
            path = self.project.save(target)
        except OSError as exc:
            QMessageBox.critical(self, "Save Failed", str(exc))
            return False
        self.refresh_views()
        self.append_message(f"Saved file: {path}")
        self.statusBar().showMessage(f"Saved {path.name}", 4000)
        return True

    # -- analysis ---------------------------------------------------------------

    def execute_script(self):
        if self.runner.is_running():
            self.append_message("An analysis is already running.")
            return
        if self.project is None:
            self.append_message("Open or create an input file before running.")
            return
        # The analysis reads the file: save unsaved changes first.
        self.reparse_timer.stop()
        self.project.set_text(self.input_preview.toPlainText())
        if self.project.path is None or self.project.modified:
            if not self.save_file():
                self.append_message("Not run: the input file was not saved.")
                return

        self.show_model()  # where the messages are
        self.runner.start(self.project.path)
        self.run_action.setEnabled(False)
        self.abort_action.setEnabled(True)
        self.append_message(f"Running analysis: {self.project.path}")
        self.statusBar().showMessage("Analysis running...")

    def abort_run(self):
        if self.runner.is_running():
            self.runner.abort()
            self.append_message("Abort requested.")
            self.statusBar().showMessage("Abort requested...", 3000)

    def analysis_finished(self, success, message):
        self.run_action.setEnabled(True)
        self.abort_action.setEnabled(False)
        self.append_message(message)
        self.statusBar().showMessage(message, 5000)
        self.update_results()
        if success and not self.shows_geometry:
            # Show the graph if there is one, otherwise the deformed mesh.
            if self.graph_view.graphs:
                self.show_results()
            elif self.mesh_view.steps:
                self.show_mesh()
            else:
                self.show_dashboard()

    def handle_output(self, text):
        """Show output of the analysis, which arrives in pieces."""
        cursor = self.output_terminal.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.insertText(text)
        self.output_terminal.setTextCursor(cursor)
        self.output_terminal.ensureCursorVisible()

    def append_message(self, text):
        """Show a message of the GUI on a line of its own."""
        self.output_terminal.appendPlainText(text)

    def focus_messages(self):
        self.show_model()
        self.output_terminal.setFocus()
        self.statusBar().showMessage("Messages panel focused.", 2000)

    def refresh_dashboard(self):
        if self.project is not None:
            self.reparse()
        self.show_dashboard()
        self.statusBar().showMessage("Dashboard refreshed.", 2000)

    # -- the analysis loop ------------------------------------------------------

    def update_loop(self):
        if self.project is None:
            self.loop_panel.set_modules([], "Open or create a model to see its analysis loop.")
        elif self.project.root is None:
            self.loop_panel.set_modules(
                [], "The input file cannot be read. Correct it to see and change the loop.")
        else:
            self.loop_panel.set_modules(self.project.loop)

    def edit_project(self, change, description):
        """Change the model: ``change(project)`` edits the text of the
        project, which then replaces the text in the editor (Ctrl+Z in the
        editor undoes it)."""
        if self.project is None:
            return
        self.reparse_timer.stop()
        self.project.set_text(self.input_preview.toPlainText())
        try:
            change(self.project)
        except ValueError as exc:
            self.statusBar().showMessage(f"Not changed: {exc}", 5000)
            return
        self.replace_editor_text(self.project.text)
        self.refresh_views()
        self.append_message(description)
        self.statusBar().showMessage(description, 4000)

    def replace_editor_text(self, text):
        """Put ``text`` in the editor as one step that can be undone, and
        change only the part that differs, so the editor keeps its place."""
        old = self.input_preview.toPlainText()
        if old == text:
            return
        prefix = 0
        limit = min(len(old), len(text))
        while prefix < limit and old[prefix] == text[prefix]:
            prefix += 1
        suffix = 0
        while (suffix < limit - prefix
               and old[len(old) - 1 - suffix] == text[len(text) - 1 - suffix]):
            suffix += 1

        def position(string, index):  # Qt counts UTF-16 code units
            return len(string[:index].encode("utf-16-le")) // 2

        cursor = QTextCursor(self.input_preview.document())
        cursor.beginEditBlock()
        cursor.setPosition(position(old, prefix))
        cursor.setPosition(position(old, len(old) - suffix), QTextCursor.KeepAnchor)
        cursor.insertText(text[prefix:len(text) - suffix])
        cursor.endEditBlock()
        # The project already holds this text.
        self.reparse_timer.stop()

    def _a_node(self):
        """A node of the mesh, for the keys of a new output module."""
        mesh = self.mesh_view.mesh
        return mesh.node_ids[-1] if mesh is not None and len(mesh.node_ids) else 1

    def add_output_module(self, module_type, index=-1):
        node = self._a_node()
        added = []

        def change(project):
            added.append(project.add_output_module(
                module_type, None if index < 0 else index, node=node))

        self.edit_project(change, f"Added output module {module_type}.")
        if added and self.project.block(added[0]) is None:
            self.append_message(
                f"PyFEM does not read the new block '{added[0]}': a part of the input "
                "file before it is not complete (a missing ';'?).")
        elif added:
            self.select_block(added[0])
            if module_type in ("GraphWriter", "ContourWriter"):
                self.append_message(
                    f"Check the nodes of '{added[0]}' in the input file: node {node} is "
                    "only a starting point.")

    def move_output_module(self, name, index):
        self.edit_project(lambda project: project.move_output_module(name, index),
                       f"Moved output module {name}.")

    def remove_output_module(self, name):
        self.edit_project(lambda project: project.remove_output_module(name),
                       f"Removed output module {name} and its block.")

    def set_solver_type(self, solver_type):
        self.edit_project(lambda project: project.set_solver_type(solver_type),
                       f"The solver is now {solver_type}.")

    def palette_module_chosen(self, payload):
        kind, _, value = payload.partition(":")
        if kind == "output":
            self.add_output_module(value)
        elif kind == "solver":
            self.set_solver_type(value)

    def loop_module_selected(self, row):
        module = self.loop_panel.loop.module_at(row)
        if module is not None:
            self.select_block(module.name)

    def select_block(self, name):
        """Select top-level block ``name`` in the model tree."""
        self.select_path((name,))

    def select_path(self, path):
        """Select the part at ``path`` in the model tree."""
        item = self._find_tree_item(("component", tuple(path)))
        if item is not None:
            self.model_tree.setCurrentItem(item)

    def _find_tree_item(self, data):
        def walk(item):
            if _tree_data(item.data(0, BLOCK_ROLE)) == data:
                return item
            for i in range(item.childCount()):
                found = walk(item.child(i))
                if found is not None:
                    return found
            return None

        root = self.model_tree.topLevelItem(0)
        return walk(root) if root is not None else None

    # -- parameters ---------------------------------------------------------------

    def set_parameter(self, path, key, value):
        self.edit_project(lambda project: project.set_value(path, key, value),
                          f"{'.'.join(path)}: {key} = {value}")

    def remove_parameter(self, path, key):
        self.edit_project(lambda project: project.remove_value(path, key),
                          f"{'.'.join(path)}: {key} now has its default value")

    def set_component_type(self, path, type_name):
        self.edit_project(lambda project: project.set_value(path, "type", f'"{type_name}"'),
                          f"{'.'.join(path)} is now a {type_name}")

    # -- model tree and panels --------------------------------------------------

    def populate_model_tree(self):
        """Show the parts of the model, grouped: elements and their
        materials, loads and boundary conditions, solver, output, ... The
        selection is kept."""
        current = self.model_tree.currentItem()
        selected = _tree_data(current.data(0, BLOCK_ROLE)) if current is not None else None
        self.model_tree.blockSignals(True)
        self.model_tree.clear()
        if self.project is not None:
            root = QTreeWidgetItem([self.project.name])
            self.model_tree.addTopLevelItem(root)
            if self.project.root is not None:
                self._fill_tree(root)
            else:
                # The text cannot be parsed (yet): show the block names only.
                for name in self.project.block_names:
                    root.addChild(QTreeWidgetItem([name]))
                warning = QTreeWidgetItem([f"Not readable: {self.project.parse_error}"])
                warning.setForeground(0, Qt.darkRed)
                root.addChild(warning)
            self.model_tree.expandAll()
            item = self._find_tree_item(selected) if selected is not None else None
            if item is not None:
                self.model_tree.setCurrentItem(item)
        self.model_tree.blockSignals(False)
        self.update_selection_details()

    def _fill_tree(self, root):
        project = self.project
        mesh = QTreeWidgetItem([f"Mesh: {project.mesh_file or 'none'}"])
        mesh.setData(0, BLOCK_ROLE, _tree_key(("mesh",)))
        root.addChild(mesh)

        parts = project.components
        for category, title, _ in CATEGORIES:
            group = QTreeWidgetItem([title])
            group.setData(0, BLOCK_ROLE, _tree_key(("category", title)))
            font = group.font(0)
            font.setBold(True)
            group.setFont(0, font)
            if category == "load":
                for index, table in enumerate(self.node_tables):
                    item = QTreeWidgetItem([f"{table.title}: {len(table.entries)}"])
                    item.setData(0, BLOCK_ROLE, _tree_key(("table", index)))
                    group.addChild(item)
            if category == "output":
                blocks = {c.name for c in parts if c.category == "output"}
                for module in project.loop[1:]:
                    if module.name not in blocks:  # an output module without a block
                        item = QTreeWidgetItem([f"{module.name} (no block)"])
                        item.setData(0, BLOCK_ROLE, _tree_key(("module", module.name)))
                        group.addChild(item)
            for part in parts:
                if part.category != category or len(part.path) > 1:
                    continue
                item = self._component_item(part)
                # Its material, or the solvers of a MultiSolver.
                for child in parts:
                    if len(child.path) == 2 and child.path[0] == part.name:
                        item.addChild(self._component_item(child))
                group.addChild(item)
            if group.childCount() or category in ("element", "solver", "output"):
                root.addChild(group)

    @staticmethod
    def _component_item(part):
        label = f"{part.name} ({part.type})" if part.type else part.name
        item = QTreeWidgetItem([label])
        item.setData(0, BLOCK_ROLE, _tree_key(("component", part.path)))
        return item

    def update_selection_details(self):
        """Show the selected part of the model in the properties panel."""
        item = self.model_tree.currentItem()
        data = _tree_data(item.data(0, BLOCK_ROLE)) if item is not None else None
        project = self.project
        if project is None or data is None:
            self.properties.show_nothing()
            return
        kind = data[0]
        if kind == "component":
            part = project.component(data[1])
            if part is None:
                self.properties.show_nothing()
                return
            failure, fields, reader = None, [], ""
            if part.category == "material":
                failure = part.block.value("failureType")
                # The keys that the element reads itself from its material block.
                element = project.component(part.path[:-1])
                if element is not None:
                    reader = element.type or ""
                    fields = fields_of(component_class("element", element.type), part.name,
                                       dict(element.block.values))
            self.properties.show_component(
                project, part, component_class(part.category, part.type),
                component_class("material", failure) if failure else None,
                fields, reader)
        elif kind == "table" and data[1] < len(self.node_tables):
            self.properties.show_table(self.node_tables[data[1]], project.mesh_file or "")
        elif kind == "mesh":
            mesh = self.mesh_view.mesh
            text = (f"{len(mesh.node_ids)} nodes, {len(mesh.elements)} elements in "
                    f"{len(mesh.groups)} element groups." if mesh is not None
                    else "The mesh file cannot be read; see the Mesh tab.")
            self.properties.show_text(f"Mesh: {project.mesh_file}", text)
        elif kind == "category":
            explanation = next((e for _, t, e in CATEGORIES if t == data[1]), "")
            self.properties.show_text(data[1], explanation)
        elif kind == "module":
            self.properties.show_text(
                data[1], f"The output module {data[1]} has no block of its own: it runs "
                "with its default parameters.")

    def update_study_fields(self):
        project = self.project
        self.study_mesh.setText((project.mesh_file if project else None) or "Not defined")
        self.update_loop()

    def update_dashboard(self):
        self.graphics_view.setHtml(self.build_dashboard_html())

    def build_dashboard_html(self):
        project = self.project
        if project is None:
            source = "No model loaded."
            solver = mesh_file = outputs = ""
            names = []
        else:
            source = str(project.path) if project.path else "Unsaved model"
            solver = project.solver_type or "No solver block detected"
            mesh_file = project.mesh_file or "No mesh/data file detected"
            outputs = ", ".join(project.output_modules) or "No output modules detected"
            names = [b.name for b in project.blocks] or project.block_names
        esc = html.escape
        section_html = "".join(
            f"<li><b>{esc(name)}</b></li>" for name in names[:20]
        ) or "<li><b>No sections detected</b></li>"
        error_html = ""
        if project is not None and project.parse_error:
            error_html = (
                '<p style="color:#9b1c1c;"><b>The input cannot be read yet:</b> '
                f"{esc(project.parse_error)}</p>"
            )

        return f"""
        <div style="font-family:Segoe UI,Arial,sans-serif; color:#223648;">
          <h2 style="margin-bottom:6px;">PyFEM Analysis Workspace</h2>
          <p style="margin-top:0;">
            Edit, review, and run a PyFEM model.
          </p>
          {error_html}
          <table style="border-collapse:collapse; width:100%; margin:14px 0 18px 0;">
            <tr>
              <td style="padding:10px; border:1px solid #c5d1dc; background:#f5f8fb;"><b>Project</b><br>{esc(source)}</td>
              <td style="padding:10px; border:1px solid #c5d1dc; background:#f5f8fb;"><b>Solver</b><br>{esc(solver)}</td>
              <td style="padding:10px; border:1px solid #c5d1dc; background:#f5f8fb;"><b>Mesh/Data</b><br>{esc(mesh_file)}</td>
              <td style="padding:10px; border:1px solid #c5d1dc; background:#f5f8fb;"><b>Outputs</b><br>{esc(outputs)}</td>
            </tr>
          </table>
          <h3 style="margin-bottom:6px;">Model Sections</h3>
          <ul style="margin-top:0;">{section_html}</ul>
        </div>
        """

    def show_about(self):
        QMessageBox.about(
            self,
            "About PyFEM Workbench",
            (
                "PyFEM Workbench\n\n"
                "Edit, inspect and run PyFEM input files. The analysis runs "
                "as a separate pyfem process."
            ),
        )


def main():
    prepare_graphics()
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
