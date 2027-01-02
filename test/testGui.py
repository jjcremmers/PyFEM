# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Tests for the PyFEM GUI window (pyfem.gui.app) and its analysis runner
(pyfem.gui.runner).

The window is created without a screen (Qt platform "offscreen"). The tests
that need PySide6 are skipped when it is not installed; install it with
``pip install ".[gui]"``. The model behind the window is tested in
testGuiProject.py.
"""

import os
import subprocess
import sys
import unittest
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from unittest import mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

try:
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import (QApplication, QFileDialog, QFormLayout, QMessageBox,
                                   QToolButton)
except ModuleNotFoundError:  # pragma: no cover - PySide6 is optional
    QApplication = None

REPO_ROOT = Path(__file__).resolve().parents[1]
# Copies of the examples the tests use, so that the tests do not depend on
# the examples in examples/, which may be edited (also with this GUI).
EXAMPLES = Path(__file__).resolve().parent / "data" / "examples"


def copy_example(folder, names, target):
    for name in names:
        copyfile(EXAMPLES / folder / name, Path(target) / name)
    return str(Path(target) / names[0])


def wait_for(runner, results, seconds=120):
    """Run the Qt event loop until the runner reported its end."""
    if results:
        return
    loop = QEventLoop()
    runner.finished.connect(loop.quit)
    QTimer.singleShot(seconds * 1000, loop.quit)
    loop.exec()


def pause(seconds):
    loop = QEventLoop()
    QTimer.singleShot(int(seconds * 1000), loop.quit)
    loop.exec()


@unittest.skipIf(QApplication is None, "PySide6 is not installed")
class TestStyle(unittest.TestCase):
    """The Windows look, in a process of its own: it changes the application."""

    def test_style_is_applied(self) -> None:
        code = (
            "from PySide6.QtWidgets import QApplication\n"
            "from pyfem.gui import style\n"
            "from pyfem.gui.app import MainWindow\n"
            "app = QApplication([])\n"
            "style.apply_style(app)\n"
            "window = MainWindow()\n"
            "window.show()\n"
            "app.processEvents()\n"
            "assert '#panelFrame' in app.styleSheet()\n"
            "assert all(not style.icon(name).isNull() for name in style._GLYPHS)\n"
            "style.ICON_FONTS = []\n"
            "assert all(not style.icon(name).isNull() for name in style._GLYPHS)\n"
            "assert len(list(style.ICONS.glob('*.svg'))) == 4\n"
            "window.close()\n"
        )
        result = subprocess.run([sys.executable, "-c", code], capture_output=True,
                                text=True, cwd=REPO_ROOT)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("parse", result.stderr)   # an error in the style sheet
        self.assertNotIn("Unknown property", result.stderr)


class TestGuiWithoutPySide6(unittest.TestCase):
    """The GUI explains how to install PySide6 when it is missing."""

    def test_import_error_names_the_gui_extra(self) -> None:
        code = (
            "import sys\n"
            "sys.modules['PySide6'] = None\n"
            "try:\n"
            "    import pyfem.gui.app\n"
            "except ImportError as exc:\n"
            "    print(exc)\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", code],
            capture_output=True, text=True, cwd=REPO_ROOT, check=True,
        )
        self.assertIn("optional 'gui' dependency", result.stdout)


@unittest.skipIf(QApplication is None, "PySide6 is not installed")
class TestAnalysisRunner(unittest.TestCase):
    """The runner runs an analysis as a separate pyfem process."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self) -> None:
        from pyfem.gui.runner import AnalysisRunner

        self.runner = AnalysisRunner()
        self.output, self.results = [], []
        self.runner.output.connect(self.output.append)
        self.runner.finished.connect(lambda ok, message: self.results.append((ok, message)))

    def test_successful_run(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch03", ["cantilever8.pro", "cantilever8.dat"], tmp)
            self.runner.start(pro)
            wait_for(self.runner, self.results)
            self.assertEqual(self.results, [(True, "Analysis completed.")])
            self.assertIn("PyFem analysis terminated successfully", "".join(self.output))
            self.assertTrue((Path(tmp) / "cantilever8.out").is_file())

    def test_failed_run_shows_the_error(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = Path(copy_example("ch03", ["cantilever8.pro"], tmp))
            self.runner.start(pro)   # without its mesh file
            wait_for(self.runner, self.results)
            ok, message = self.results[0]
            self.assertFalse(ok)
            self.assertIn("exit code 1", message)
            self.assertIn("cantilever8.dat", "".join(self.output))

    def test_abort_stops_at_once(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch13", ["PeelTest.pro", "PeelTest.dat"], tmp)
            self.runner.start(pro)
            pause(1.5)
            self.assertTrue(self.runner.is_running())
            self.runner.abort()
            wait_for(self.runner, self.results, seconds=10)
            self.assertEqual(self.results, [(False, "Analysis aborted by user.")])
            self.assertFalse(self.runner.is_running())


@unittest.skipIf(QApplication is None, "PySide6 is not installed")
class TestGuiWindow(unittest.TestCase):
    """The main window starts, shows a model and runs it."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self) -> None:
        from pyfem.gui.app import MainWindow

        self.stdout, self.stderr = sys.stdout, sys.stderr
        self.window = MainWindow()
        self.results = []
        self.window.runner.finished.connect(
            lambda ok, message: self.results.append((ok, message)))
        # A dialog asking to save changes would wait for a click forever:
        # answer it, and record that it was asked.
        self.answer = QMessageBox.Discard
        self.questions = []
        patcher = mock.patch.object(QMessageBox, "question", side_effect=self.ask)
        patcher.start()
        self.addCleanup(patcher.stop)

    def ask(self, parent, title, text, *args):
        self.questions.append(text)
        return self.answer

    def tearDown(self) -> None:
        self.answer = QMessageBox.Discard
        self.window.close()

    def open(self, path):
        with mock.patch.object(QFileDialog, "getOpenFileName", return_value=(path, "")):
            self.window.load_file()

    def tree_labels(self):
        root = self.window.model_tree.topLevelItem(0)
        return [root.child(i).text(0) for i in range(root.childCount())]

    def tree_outline(self):
        """The labels of the model tree, indented by level."""
        lines = []

        def walk(item, depth):
            lines.append("  " * depth + item.text(0))
            for i in range(item.childCount()):
                walk(item.child(i), depth + 1)

        walk(self.window.model_tree.topLevelItem(0), 0)
        return lines

    def test_window_starts(self) -> None:
        self.window.show()
        self.assertEqual(self.window.windowTitle(), "PyFEM Workbench")
        self.assertIsNotNone(self.window.statusBar())

    def test_output_is_not_redirected(self) -> None:
        self.assertIs(sys.stdout, self.stdout)
        self.assertIs(sys.stderr, self.stderr)

    def test_startup_error_reaches_the_caller(self) -> None:
        from pyfem.gui.app import MainWindow

        # A subclass, not mock.patch.object: PySide6 crashes when a method of
        # a Qt class is replaced by a mock.
        class BrokenWindow(MainWindow):
            def populate_default_state(self):
                raise RuntimeError("broken window")

        with self.assertRaisesRegex(RuntimeError, "broken window"):
            BrokenWindow()

    def test_tree_shows_the_blocks_of_an_example(self) -> None:
        self.open(str(EXAMPLES / "ch03" / "cantilever8.pro"))
        self.assertEqual(self.window.windowTitle(), "cantilever8.pro - PyFEM Workbench")
        self.assertEqual(self.tree_outline(), [
            "cantilever8.pro",
            "  Mesh: cantilever8.dat",
            "  Elements",
            "    ContElem (FiniteStrainContinuum)",
            "      material (PlaneStress)",
            "  Loads and boundary conditions",
            "    Prescribed displacements: 6",
            "    External forces: 1",
            "  Solver",
            "    solver (NonlinearSolver)",
            "  Output",
            "    GraphWriter",
            "  Other blocks",
            "    logger",
        ])
        self.window.select_path(("ContElem",))
        self.assertEqual(self.window.properties.title.text(), "ContElem")
        self.assertEqual(self.window.properties.type_box.currentText(), "FiniteStrainContinuum")
        self.assertEqual(self.window.study_mesh.text(), "cantilever8.dat")

    def test_edit_then_run_saves_first(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch03", ["cantilever8.pro", "cantilever8.dat"], tmp)
            self.open(pro)
            editor = self.window.input_preview
            editor.setPlainText(editor.toPlainText().replace("maxCycle   = 20;", "maxCycle   = 5;"))
            self.window.reparse()
            self.assertTrue(self.window.windowTitle().startswith("cantilever8.pro*"))

            self.window.execute_script()
            self.assertIn("maxCycle   = 5;", Path(pro).read_text())
            self.assertFalse(self.window.run_action.isEnabled())
            wait_for(self.window.runner, self.results)

            self.assertEqual(self.results, [(True, "Analysis completed.")])
            self.assertTrue(self.window.run_action.isEnabled())
            self.assertEqual(self.window.windowTitle(), "cantilever8.pro - PyFEM Workbench")
            self.assertIn("PyFem analysis terminated successfully",
                          self.window.output_terminal.toPlainText())

            # The GraphWriter output is plotted, and its tab is shown.
            graph_view = self.window.graph_view
            self.assertIs(self.window.workspace_tabs.currentWidget(), graph_view)
            self.assertEqual([g.columns for g in graph_view.graphs], [["disp", "load"]])
            self.assertEqual(len(graph_view.figure.axes[0].lines[0].get_xdata()), 6)

    def test_new_model_is_saved_before_it_runs(self) -> None:
        with TemporaryDirectory() as tmp:
            self.window.new_model()
            self.assertEqual(self.window.windowTitle(), "Untitled* - PyFEM Workbench")
            target = str(Path(tmp) / "model.pro")
            with mock.patch.object(QFileDialog, "getSaveFileName", return_value=(target, "")):
                self.window.execute_script()
            self.assertTrue(Path(target).is_file())
            wait_for(self.window.runner, self.results)
            # The template refers to a mesh file that does not exist.
            ok, message = self.results[0]
            self.assertFalse(ok)
            self.assertIn("mesh.dat", self.window.output_terminal.toPlainText())

    def test_run_is_cancelled_without_a_file_name(self) -> None:
        self.window.new_model()
        with mock.patch.object(QFileDialog, "getSaveFileName", return_value=("", "")):
            self.window.execute_script()
        self.assertFalse(self.window.runner.is_running())
        self.assertIn("Not run", self.window.output_terminal.toPlainText())

    def test_mesh_view_shows_the_mesh(self) -> None:
        self.open(str(EXAMPLES / "ch13" / "PeelTest.pro"))
        view = self.window.mesh_view
        self.assertEqual(len(view.mesh.elements), 196)
        self.assertEqual(view.message.text(), "246 nodes, 196 elements, 2 element groups")
        legend = [t.get_text() for t in view.figure.legends[0].get_texts()]
        self.assertEqual(legend, ["ContElem (SmallStrainContinuum)", "InterfaceElem (Interface)"])
        self.window.show_mesh()
        self.assertIs(self.window.workspace_tabs.currentWidget(), view)

    def test_mesh_view_explains_a_missing_mesh(self) -> None:
        self.window.new_model()
        view = self.window.mesh_view
        self.assertIsNone(view.mesh)
        text = view.figure.axes[0].texts[0].get_text()
        self.assertIn("mesh file not found", text)

    def test_mesh_is_read_again_only_when_it_changes(self) -> None:
        self.open(str(EXAMPLES / "ch03" / "cantilever8.pro"))
        mesh = self.window.mesh_view.mesh
        self.window.reparse()
        self.assertIs(self.window.mesh_view.mesh, mesh)
        # Another element type for the group: read again, for the legend.
        editor = self.window.input_preview
        editor.setPlainText(editor.toPlainText().replace(
            '"FiniteStrainContinuum"', '"SmallStrainContinuum"'))
        self.window.reparse()
        self.assertIsNot(self.window.mesh_view.mesh, mesh)
        self.assertEqual(self.window.mesh_view.mesh.group_types["ContElem"],
                         "SmallStrainContinuum")

    def test_results_of_mesh_writer(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch02", ["PatchTest3.pro", "PatchTest3.dat"], tmp)
            self.open(pro)
            self.assertFalse(self.window.mesh_view.result_button.isEnabled())
            self.window.execute_script()
            wait_for(self.window.runner, self.results)
            self.assertEqual(self.results, [(True, "Analysis completed.")])

            view = self.window.mesh_view
            self.assertIs(self.window.workspace_tabs.currentWidget(), view)
            self.assertTrue(view.result_button.isChecked())
            self.assertEqual([s.step for s in view.steps], [1])
            fields = [view.field_box.itemText(i) for i in range(view.field_box.count())]
            self.assertEqual(fields[:2], ["none", "|u|"])
            self.assertIn("S11", fields)
            self.assertGreater(view.scale_box.value(), 1.0)
            self.assertTrue(view.figure.axes[0].get_title().startswith("Step 1"))

            # Another field, and back to the undeformed mesh.
            view.field_box.setCurrentText("S11")
            self.assertEqual(view.figure.axes[1].get_ylabel(), "S11")
            view.mesh_button.setChecked(True)
            self.assertEqual(view.figure.axes[0].get_title(), "PatchTest3.dat")

            # The results are found again when the file is opened later.
            self.window.new_model()
            self.assertEqual(view.steps, [])
            self.open(pro)
            self.assertEqual(len(view.steps), 1)

    def test_ribbon_has_no_placeholders(self) -> None:
        from PySide6.QtCore import SIGNAL

        buttons = self.window.ribbon.findChildren(QToolButton)
        labels = [b.text() for b in buttons if b.text()]
        self.assertIn("Results", labels)
        for name in ("Geometry", "Physics", "Quality", "Materials", "Loads"):
            self.assertNotIn(name, labels)
        tabs = [self.window.ribbon.tabText(i) for i in range(self.window.ribbon.count())]
        self.assertEqual(tabs, ["Home", "Geometry", "Model", "Study", "Results"])
        for button in buttons:
            if button.text():
                self.assertGreater(button.receivers(SIGNAL("clicked(bool)")), 0, button.text())
        self.assertFalse(hasattr(self.window, "study_list"))

    def test_untouched_models_close_without_asking(self) -> None:
        self.open(str(EXAMPLES / "ch03" / "cantilever8.pro"))
        self.window.new_model()        # an opened, unchanged file
        self.window.new_model()        # the untouched template
        self.assertTrue(self.window.close())
        self.assertEqual(self.questions, [])

    def edit(self):
        editor = self.window.input_preview
        editor.setPlainText(editor.toPlainText() + "\n# changed\n")

    def test_cancel_keeps_the_changes(self) -> None:
        self.open(str(EXAMPLES / "ch03" / "cantilever8.pro"))
        self.edit()
        self.answer = QMessageBox.Cancel
        self.assertFalse(self.window.close())
        self.window.new_model()
        self.assertEqual(len(self.questions), 2)
        self.assertIn("cantilever8.pro has unsaved changes", self.questions[0])
        self.assertTrue(self.window.input_preview.toPlainText().endswith("# changed\n"))
        self.assertEqual(self.window.project.name, "cantilever8.pro")

    def test_save_before_opening_another_file(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch03", ["cantilever8.pro", "cantilever8.dat"], tmp)
            self.open(pro)
            self.edit()
            self.answer = QMessageBox.Save
            self.open(str(EXAMPLES / "ch13" / "PeelTest.pro"))
            self.assertTrue(Path(pro).read_text().endswith("# changed\n"))
            self.assertEqual(self.window.project.name, "PeelTest.pro")

    def test_discard_drops_the_changes(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch03", ["cantilever8.pro", "cantilever8.dat"], tmp)
            self.open(pro)
            self.edit()
            self.window.new_model()
            self.assertEqual(len(self.questions), 1)
            self.assertFalse(Path(pro).read_text().endswith("# changed\n"))
            self.assertEqual(self.window.project.name, "Untitled")

    def test_save_of_a_new_model_can_be_cancelled(self) -> None:
        self.window.new_model()
        self.edit()
        self.answer = QMessageBox.Save
        with mock.patch.object(QFileDialog, "getSaveFileName", return_value=("", "")):
            self.assertFalse(self.window.close())
        self.assertEqual(len(self.questions), 1)

    # -- the analysis loop ----------------------------------------------------

    def loop_cards(self):
        return [(m.name, m.type) for m in self.window.loop_panel.loop.modules]

    def drop(self, widget, payload, row=None):
        """Drop ``payload`` on ``widget``, before ``row`` of the loop."""
        from PySide6.QtCore import QMimeData, QPointF, Qt
        from PySide6.QtGui import QDropEvent
        from pyfem.gui.loop import MIME_TYPE

        if row is None:
            pos = QPointF(10, 10)
        else:
            loop = self.window.loop_panel.loop
            rect = loop.visualItemRect(loop.item(min(row, loop.count() - 1)))
            pos = QPointF(rect.center().x(), rect.top() + 2 if row < loop.count()
                          else rect.bottom() - 2)
        data = QMimeData()
        data.setData(MIME_TYPE, payload.encode())
        event = QDropEvent(pos, Qt.CopyAction | Qt.MoveAction, data,
                           Qt.LeftButton, Qt.NoModifier)
        widget.dropEvent(event)
        return event.isAccepted()

    def test_loop_shows_the_solver_and_output_modules(self) -> None:
        self.open(str(EXAMPLES / "ch13" / "PeelTest.pro"))
        self.assertEqual(self.loop_cards(), [
            ("solver", "DissipatedEnergySolver"), ("vtk", "MeshWriter"),
            ("graph", "GraphWriter")])
        # Selecting a card selects its block.
        self.window.loop_panel.loop.setCurrentRow(2)
        self.assertEqual(self.window.properties.title.text(), "graph")

    def test_drag_modules_into_the_loop(self) -> None:
        self.open(str(EXAMPLES / "ch13" / "PeelTest.pro"))
        loop = self.window.loop_panel.loop
        self.assertTrue(self.drop(loop, "output:ContourWriter", row=2))
        self.assertEqual(self.window.project.output_modules, ["vtk", "contour", "graph"])
        self.assertIn('type = "ContourWriter";', self.window.input_preview.toPlainText())
        self.assertIn("    contour (ContourWriter)", self.tree_outline())
        self.assertEqual(self.window.properties.title.text(), "contour")
        self.assertTrue(self.window.windowTitle().startswith("PeelTest.pro*"))

        # A module dropped above the solver goes after it.
        self.drop(loop, "output:DataDump", row=0)
        self.assertEqual(self.window.project.output_modules[0], "dump")

        # A solver replaces the solver.
        self.drop(loop, "solver:NonlinearSolver", row=1)
        self.assertEqual(self.loop_cards()[0], ("solver", "NonlinearSolver"))
        self.assertEqual(len(self.loop_cards()), 5)

        # Ctrl+Z in the editor undoes a change of the loop.
        self.window.input_preview.undo()
        self.window.reparse()
        self.assertEqual(self.loop_cards()[0], ("solver", "DissipatedEnergySolver"))

    def test_reorder_by_dragging(self) -> None:
        self.open(str(EXAMPLES / "ch13" / "PeelTest.pro"))
        loop = self.window.loop_panel.loop
        self.drop(loop, "move:vtk", row=loop.count())
        self.assertEqual(self.window.project.output_modules, ["graph", "vtk"])
        self.drop(loop, "move:vtk", row=1)
        self.assertEqual(self.window.project.output_modules, ["vtk", "graph"])

    def test_remove_modules(self) -> None:
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest
        from pyfem.gui.loop import _CardDelegate

        self.open(str(EXAMPLES / "solver" / "multisolver" / "multisolver_test01.pro"))
        loop = self.window.loop_panel.loop
        # Click the x of the first output module.
        close = _CardDelegate.close_rect(loop.visualItemRect(loop.item(1)))
        QTest.mouseClick(loop.viewport(), Qt.LeftButton, Qt.NoModifier, close.center())
        self.assertEqual(self.window.project.output_modules, ["output", "h5"])
        self.assertNotIn("vtk =", self.window.input_preview.toPlainText())
        # Press Delete.
        loop.setCurrentRow(2)
        QTest.keyClick(loop, Qt.Key_Delete)
        self.assertEqual(self.window.project.output_modules, ["output"])
        # Drag a module out of the loop, onto the palette.
        self.assertTrue(self.drop(self.window.loop_panel.palette, "move:output"))
        self.assertEqual(self.loop_cards(), [("solver", "MultiSolver")])
        # The solver cannot be removed.
        loop.setCurrentRow(0)
        QTest.keyClick(loop, Qt.Key_Delete)
        self.assertEqual(self.loop_cards(), [("solver", "MultiSolver")])

    def test_double_click_adds_from_the_palette(self) -> None:
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest

        self.open(str(EXAMPLES / "ch03" / "cantilever8.pro"))
        chips = {c.text(): c for c in self.window.loop_panel.palette.chips}
        QTest.mouseDClick(chips["MeshWriter"], Qt.LeftButton)
        self.assertEqual(self.window.project.output_modules, ["GraphWriter", "vtk"])
        QTest.mouseDClick(chips["LinearSolver"], Qt.LeftButton)
        self.assertEqual(self.window.project.solver_type, "LinearSolver")

    def test_new_module_runs(self) -> None:
        with TemporaryDirectory() as tmp:
            pro = copy_example("ch02", ["PatchTest3.pro", "PatchTest3.dat"], tmp)
            self.open(pro)
            self.window.palette_module_chosen("output:GraphWriter")
            self.window.execute_script()
            wait_for(self.window.runner, self.results)
            self.assertEqual(self.results, [(True, "Analysis completed.")])
            self.assertEqual([g.columns for g in self.window.graph_view.graphs],
                             [["disp", "load"]])

    def test_loop_cannot_be_changed_while_the_text_is_unreadable(self) -> None:
        self.window.new_model()
        self.window.input_preview.setPlainText('solver =\n{\n  type = "X"')
        self.window.reparse()
        panel = self.window.loop_panel
        self.assertEqual(self.loop_cards(), [])
        self.assertIn("cannot be read", panel.message.text())
        self.assertFalse(panel.palette.isEnabled())
        self.assertFalse(panel.loop.acceptDrops())

    # -- the properties panel ---------------------------------------------------

    def edit_field(self, key, text):
        editor = self.window.properties.editors[key]
        editor.setText(text)
        editor.editingFinished.emit()
        return editor

    def line(self, start):
        return [l.strip() for l in self.window.input_preview.toPlainText().splitlines()
                if l.strip().startswith(start)]

    def test_form_of_a_material(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        self.window.select_path(("ContElem", "material"))
        panel = self.window.properties
        self.assertEqual(panel.title.text(), "material")
        self.assertEqual(panel.type_box.currentText(), "PlaneStress")
        # PlaneStress's own keys, the keys of every material (BaseMaterial),
        # and rho, which the element reads from the material block.
        self.assertEqual(list(panel.editors),
                         ["E", "nu", "failureType", "numericalTangent", "rho"])
        labels = [panel.form.labelForField(panel.editors[k]).text() for k in panel.editors]
        self.assertEqual(labels, ["E *", "nu *", "failureType", "numericalTangent", "rho"])
        self.assertEqual(panel.editors["E"].text(), "1.e6")
        self.assertEqual(panel.editors["rho"].placeholderText(), "required for the mass matrix")

        # A valid value is written; the field keeps its editor (and focus).
        editor = self.edit_field("nu", "0.3")
        self.assertEqual(self.line("nu"), ["nu   = 0.3;"])
        self.assertIs(panel.editors["nu"], editor)
        self.assertFalse(panel.message.isVisible())
        # A value out of range is written, and marked.
        self.edit_field("nu", "0.7")
        self.assertEqual(self.line("nu"), ["nu   = 0.7;"])
        self.assertEqual(panel.message.text(), "nu must be <= 0.5")
        # A value of the wrong kind is not written.
        self.edit_field("E", "stiff")
        self.assertEqual(self.line("E "), ["E    = 1.e6;"])
        self.assertEqual(panel.message.text(), "E must be a number")
        # An optional parameter is added and removed; a required one stays.
        self.edit_field("rho", "7800")
        self.assertEqual(self.line("rho"), ["rho  = 7800;"])
        self.edit_field("rho", "")
        self.assertEqual(self.line("rho"), [])
        self.edit_field("E", "")
        self.assertEqual(self.line("E "), ["E    = 1.e6;"])
        self.assertEqual(panel.message.text(), "E is required")

    def test_choices_and_type(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        self.window.select_path(("output",))
        panel = self.window.properties
        on_screen = panel.editors["onScreen"]
        self.assertEqual(on_screen.currentText(), "true")
        on_screen.setCurrentIndex(0)                 # the default
        on_screen.activated.emit(0)
        self.assertEqual(self.line("onScreen"), [])

        self.window.select_path(("vtk",))
        fmt = panel.editors["format"]
        self.assertEqual([fmt.itemText(i) for i in range(fmt.count())],
                         ['default ("binary")', "binary", "ascii"])
        fmt.setCurrentIndex(2)
        fmt.activated.emit(2)
        self.assertEqual(self.line("format"), ['format = "ascii";'])
        self.edit_field("extraFields", "rx, temp")
        self.assertEqual(self.line("extraFields"), ['extraFields = ["rx", "temp"];'])

        # Another class for the part.
        self.window.select_path(("ContElem", "material"))
        panel.type_box.setCurrentText("PlaneStrain")
        panel.type_box.activated.emit(panel.type_box.currentIndex())
        self.assertEqual(self.window.project.component(("ContElem", "material")).type,
                         "PlaneStrain")
        self.assertEqual(panel.type_box.currentText(), "PlaneStrain")

    def test_block_parameter_opens_the_block(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        self.window.select_path(("ContElem",))
        button = self.window.properties.editors["material"]
        self.assertEqual(button.text(), "material (PlaneStress)")
        button.click()
        self.assertEqual(self.window.properties.title.text(), "material")

    def test_keys_of_classes_with_and_without_a_declaration(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        editor = self.window.input_preview
        editor.setPlainText(editor.toPlainText().replace(
            "nu   = 0.25;", "nu   = 0.25;\n    thick = 1.0;"))
        self.window.reparse()
        self.window.select_path(("ContElem", "material"))
        panel = self.window.properties
        self.assertIn("thick", panel.editors)
        self.assertEqual(panel.form.labelForField(panel.editors["thick"]).text(), "! thick")

        # A class that does not declare its parameters (all PyFEM classes
        # do; a stand-in here): its keys are shown as plain text fields,
        # without "!" marks.
        class Undeclared:
            pass

        self.open(str(EXAMPLES / "ch03" / "cantilever8.pro"))
        editor.setPlainText(editor.toPlainText() + '\nmodels = ["contact"];\n\n'
                            'contact =\n{\n  type = "Contact";\n  penalty = 1.e6;\n};\n')
        self.window.reparse()
        with mock.patch("pyfem.gui.app.component_class", return_value=Undeclared):
            self.window.select_path(("contact",))
        self.assertIn("penalty", panel.editors)
        self.assertEqual(panel.form.labelForField(panel.editors["penalty"]).text(),
                         "penalty")
        self.assertIn("does not declare its parameters", panel.note.text())

    def test_material_block_without_a_type(self) -> None:
        # The thermal elements read their properties from a block without a
        # type; ThermoContinuum declares them as fields of its material block.
        self.open(str(EXAMPLES / "elements" / "thermal" / "thermal_test01.pro"))
        self.assertIn("      material", self.tree_outline())
        self.window.select_path(("ContElem", "material"))
        panel = self.window.properties
        self.assertFalse(panel.type_box.isVisible())
        labels = [panel.form.labelForField(panel.editors[k]).text() for k in panel.editors]
        self.assertEqual(labels, ["heatConductivity *", "heatCapacity *"])
        self.assertEqual(panel.editors["heatCapacity"].text(), "100.0")

        editor = self.window.input_preview
        editor.setPlainText(editor.toPlainText().replace(
            "heatCapacity = 100.0;", "heatCapacity = 100.0;\n    cond = 1;"))
        self.window.reparse()
        self.window.select_path(("ContElem", "material"))
        self.assertEqual(panel.form.labelForField(panel.editors["cond"]).text(), "! cond")
        self.assertIn("not read by the ThermoContinuum element", panel.note.text())

    def test_keys_that_the_element_reads_from_a_material(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        editor = self.window.input_preview
        editor.setPlainText(editor.toPlainText()
                            .replace('"SmallStrainContinuum"', '"ThermoSmallStrainContinuum"')
                            .replace("nu   = 0.25;", "nu   = 0.25;\n    alpha = 1.e-5;"))
        self.window.reparse()
        self.window.select_path(("ContElem", "material"))
        panel = self.window.properties
        self.assertEqual(panel.type_box.currentText(), "PlaneStress")
        self.assertEqual(list(panel.editors)[-3:], ["heatConductivity", "heatCapacity", "alpha"])
        self.assertEqual(panel.form.labelForField(panel.editors["alpha"]).text(), "alpha *")
        self.assertEqual(panel.editors["alpha"].text(), "1.e-5")
        headings = [panel.form.itemAt(i, QFormLayout.SpanningRole).widget().text()
                    for i in range(panel.form.rowCount())
                    if panel.form.itemAt(i, QFormLayout.SpanningRole) is not None]
        self.assertIn("Read by the ThermoSmallStrainContinuum element", headings)

    def test_failure_criterion_of_a_material(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        self.window.select_path(("ContElem", "material"))
        panel = self.window.properties
        box = panel.editors["failureType"]
        box.setCurrentText("VonMises")
        box.activated.emit(box.currentIndex())
        self.assertIn('failureType = "VonMises";', self.window.input_preview.toPlainText())
        self.window.select_path(("ContElem", "material"))
        self.assertIn("smax", panel.editors)
        self.assertEqual(panel.form.labelForField(panel.editors["smax"]).text(), "smax *")
        self.edit_field("smax", "250.0")
        self.assertEqual(len(self.line("smax")), 1)
        self.assertTrue(self.line("smax")[0].endswith("= 250.0;"))

    def test_loads_and_boundary_conditions(self) -> None:
        self.open(str(EXAMPLES / "ch02" / "PatchTest4.pro"))
        item = self.window._find_tree_item(("table", 0))
        self.window.model_tree.setCurrentItem(item)
        table = self.window.properties.table
        self.assertEqual(self.window.properties.title.text(), "Prescribed displacements")
        self.assertEqual(table.rowCount(), 8)
        self.assertEqual([table.item(2, c).text() for c in range(3)], ["1", "u", "2.4e-4"])

    def test_unreadable_text_is_shown_in_the_tree(self) -> None:
        self.window.new_model()
        self.window.input_preview.setPlainText('solver =\n{\n  type = "X"')
        self.window.reparse()
        labels = self.tree_labels()
        self.assertEqual(labels[0], "solver")
        self.assertTrue(labels[-1].startswith("Not readable:"))


if __name__ == "__main__":
    unittest.main()
