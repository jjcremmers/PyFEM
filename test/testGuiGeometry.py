# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Tests for the Geometry page of the PyFEM GUI (pyfem.gui.geometry).

The tests that make a mesh need the packages of the ``gui`` extra and are
skipped without them. The 3D view draws off screen. The mesher itself is
tested in test/mesher.
"""

import os
import sys
import time
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pyfem.gui.mesh import keep_node_tables, read_mesh, read_node_tables
from pyfem.gui.project import Project

try:
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox, QWidget
except ModuleNotFoundError:  # pragma: no cover - PySide6 is optional
    QApplication = None

try:
    import pyvista
    import pyfem.mesher.gui.main_window  # noqa: F401
    from pyfem.mesher.core.project import Box, PlanarFaces
except (ImportError, OSError):
    pyvista = None


class TestMeshInProject(unittest.TestCase):
    """A mesh and its groups are added to the text of an input file."""

    def test_new_model(self) -> None:
        project = Project.new()
        project.set_mesh_file("meshes/beam.dat")
        self.assertEqual(project.add_mesh_groups(["Core", "Ply"], ["Top"]),
                         ["Core", "Ply", "Top"])
        self.assertIsNone(project.parse_error)
        self.assertEqual(project.mesh_file, "meshes/beam.dat")
        self.assertEqual([(c.category, c.path, c.type) for c in project.components][:5], [
            ("element", ("Core",), "SmallStrainContinuum"),
            ("material", ("Core", "material"), "Isotropic"),
            ("element", ("Ply",), "SmallStrainContinuum"),
            ("material", ("Ply", "material"), "Isotropic"),
            ("load", ("Top",), "DistributedLoad")])
        # Again, for an updated mesh: nothing changes.
        text = project.text
        project.set_mesh_file("meshes/beam.dat")
        self.assertEqual(project.add_mesh_groups(["Core", "Ply"], ["Top"]), [])
        self.assertEqual(project.text, text)

    def test_without_an_input_statement(self) -> None:
        project = Project('solver =\n{\n  type = "LinearSolver";\n};\n')
        project.set_mesh_file("a.dat")
        project.add_mesh_groups(["Solid"], [])
        self.assertEqual(project.mesh_file, "a.dat")
        self.assertEqual(project.solver_type, "LinearSolver")
        self.assertIsNotNone(project.component(("Solid", "material")))

    def test_names_that_cannot_be_used(self) -> None:
        project = Project.new()
        for name in ("solver", "input", "MeshWriter"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                project.add_mesh_groups([name], [])
        with self.assertRaises(ValueError):
            project.set_mesh_file("my mesh.dat")


class TestKeepNodeTables(unittest.TestCase):

    def test_only_entries_on_known_groups_stay(self) -> None:
        text = ("<NodeConstraints>\n  u[Left] = 0.0;\n  v[3] = 1.0;\n"
                "  u[Right] = u[Left];\n  v[Right] = v[7];\n  w[Old] = 0.0;\n"
                "</NodeConstraints>\n<ExternalForces>\n  u[4] = 1.0;\n</ExternalForces>\n")
        kept, dropped = keep_node_tables(text, {"Left", "Right"})
        self.assertEqual(kept, "<NodeConstraints>\n  u[Left] = 0.0;\n"
                               "  u[Right] = u[Left];\n</NodeConstraints>\n")
        self.assertEqual(dropped, ["v[3] = 1.0;", "v[Right] = v[7];", "w[Old] = 0.0;",
                                   "u[4] = 1.0;"])


class TestWedge(unittest.TestCase):

    def test_edges_follow_the_node_order_of_prism6(self) -> None:
        with TemporaryDirectory() as tmp:
            # Pairs of a bottom and a top node, as in getShapePrism6.
            (Path(tmp) / "mesh.dat").write_text(
                "<Nodes>\n0 0. 0. 0. ;\n1 0. 0. 1. ;\n2 1. 0. 0. ;\n3 1. 0. 1. ;\n"
                "4 0. 1. 0. ;\n5 0. 1. 1. ;\n</Nodes>\n"
                "<Elements>\n0 'Solid' 0 1 2 3 4 5 ;\n</Elements>\n")
            mesh = read_mesh(Project('input = "mesh.dat";\n', Path(tmp) / "a.pro"))
        edges = mesh.polylines(mesh.elements[0])
        vertical = [e for e in edges if mesh.coords[e[0]][2] != mesh.coords[e[1]][2]]
        self.assertEqual(len(edges), 9)
        self.assertEqual(vertical, [[0, 1], [2, 3], [4, 5]])


class GeometryCase(unittest.TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self) -> None:
        from pyfem.gui.app import MainWindow

        self.window = MainWindow()
        self.addCleanup(self.window.close)
        self.answer = QMessageBox.Discard
        patcher = mock.patch.object(QMessageBox, "question",
                                    side_effect=lambda *args: self.answer)
        patcher.start()
        self.addCleanup(patcher.stop)
        # Runs first: the window may not close with the patch already removed.
        self.addCleanup(self.close)

    def close(self) -> None:
        self.answer = QMessageBox.Discard
        self.window.close()


@unittest.skipIf(QApplication is None, "PySide6 is not installed")
class TestWithoutGmsh(GeometryCase):

    def test_page_explains_how_to_install_it(self) -> None:
        with mock.patch.dict(sys.modules, {"pyfem.mesher.gui.main_window": None}):
            self.window.show_geometry()
        self.assertTrue(self.window.shows_geometry)
        self.assertIn(".[gui]", self.window.geometry_page.message.text())
        self.window.generate_mesh()
        self.window.use_mesh_in_model()
        # The shortcuts still belong to the model.
        self.assertEqual(self.window.save_action.shortcut().toString(), "Ctrl+S")
        self.window.show_mesh()
        self.assertFalse(self.window.shows_geometry)


@unittest.skipIf(QApplication is None or pyvista is None, "the gui extra is not installed")
class TestGeometryPage(GeometryCase):

    def setUp(self) -> None:
        super().setUp()
        self.folder = TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        plotter = pyvista.Plotter(off_screen=True, window_size=(200, 150))
        self.window.geometry_page.viewport = lambda parent: (plotter, QWidget(parent))
        self.window.show()
        self.window.show_geometry()
        self.editor = self.window.geometry_page.editor

    def messages(self) -> str:
        return self.window.output_terminal.toPlainText()

    def make_mesh(self, element="Hex8", size=(4, 1, 1)):
        ref, = self.editor.add(Box((0, 0, 0), size))

        def name(project):
            project.add_element_group("Solid", ref)
            project.add_node_group("Left", PlanarFaces(ref, 0, 0.0))
            project.add_node_group("Right", PlanarFaces(ref, 0, float(size[0])))
            project.add_surface_group("Top", PlanarFaces(ref, 2, float(size[2])))

        self.editor.change("Name groups", name)
        self.editor.element.setCurrentText(element)
        self.generate()

    def generate(self):
        # The default element size comes from the measured geometry.
        self.wait(lambda: self.editor._current_preview() is not None)
        self.window.generate_mesh()
        self.wait(lambda: self.editor.mesh_is_current)

    def wait(self, condition):
        end = time.monotonic() + 20
        while not condition():
            self.assertLess(time.monotonic(), end, self.editor.messages.toPlainText())
            QTest.qWait(20)

    def use(self, name="beam.dat", pro="beam.pro"):
        names = [(str(Path(self.folder.name) / n), "") for n in
                 ([pro] if self.window.project is None else []) + [name]]
        with mock.patch.object(QFileDialog, "getSaveFileName", side_effect=names):
            self.window.use_mesh_in_model()

    def test_mesh_to_results(self) -> None:
        self.make_mesh()
        self.use()
        window = self.window
        self.assertFalse(window.shows_geometry, self.messages())
        self.assertEqual(window.project.mesh_file, "beam.dat")
        self.assertEqual(len(window.mesh_view.mesh.elements),
                         self.editor.mesh.n_elements + len(
                             self.editor.mesh.surface_groups["Top"]))
        self.assertIn("no supports yet", self.messages())

        # Fill in what the mesh does not know, and run.
        window.set_parameter(("Solid", "material"), "E", "1000.")
        window.set_parameter(("Solid", "material"), "nu", "0.")
        window.set_parameter(("Top",), "trac", "[0.,0.,0.]")
        data = Path(self.folder.name) / "beam.dat"
        with open(data, "a") as file:
            file.write("<NodeConstraints>\n  u[Left] = 0.;\n  v[Left] = 0.;\n  w[Left] = 0.;\n"
                       "  u[Right] = 0.4;\n  w[3] = 0.;\n</NodeConstraints>\n")
        results = []
        window.runner.finished.connect(lambda ok, message: results.append(ok))
        window.execute_script()
        end = time.monotonic() + 60
        while not results and time.monotonic() < end:
            QTest.qWait(20)
        self.assertEqual(results, [True], self.messages())
        self.assertTrue(window.mesh_view.steps)

        # A new mesh keeps the supports on groups, and the settings.
        text = window.project.text
        window.show_geometry()
        self.editor.change("Set divisions", lambda p: p.set_divisions((2, 1, 1)))
        self.generate()
        self.use()
        self.assertEqual(window.project.text, text)
        tables = read_node_tables(window.project)
        self.assertEqual([e[:2] for e in tables[0].entries],
                         [("u", "Left"), ("v", "Left"), ("w", "Left"), ("u", "Right")])
        self.assertIn("w[3] = 0.;", self.messages())
        self.assertIn("w[3]", (Path(self.folder.name) / "beam.dat.bak").read_text())
        self.assertFalse(list(Path(self.folder.name).glob(".*")))

    def test_a_mesh_that_cannot_be_used_changes_nothing(self) -> None:
        self.window.use_mesh_in_model()
        self.assertIn("Generate the mesh first", self.messages())
        self.make_mesh("Tet4")   # PyFEM has no loads on 3-node faces
        self.use()
        self.assertIn("Mesh not used", self.messages())
        self.assertEqual(self.window.project.mesh_file, "mesh.dat")
        self.assertFalse((Path(self.folder.name) / "beam.dat").exists())
        self.assertTrue(self.window.shows_geometry)

    def test_shortcuts_go_to_the_visible_page(self) -> None:
        window, editor = self.window, self.editor
        saved = []
        window.project = Project.new()
        window.activateWindow()
        QTest.qWait(50)
        with mock.patch.object(QFileDialog, "getSaveFileName",
                               side_effect=lambda *args, **options: saved.append(
                                   options.get("caption") or args[1]) or ("", "")):
            editor.tree.setFocus()
            QTest.keyClick(editor.tree, Qt.Key_S, Qt.ControlModifier)
            self.assertEqual(len(saved), 1)
            self.assertEqual(saved[0], "Save project")
            window.show_input()
            window.input_preview.setFocus()
            QTest.keyClick(window.input_preview, Qt.Key_S, Qt.ControlModifier)
            self.assertEqual(saved[1], "Save Input File")
            # A single letter is a shortcut of the geometry, not of the model.
            QTest.keyClick(window.model_tree, Qt.Key_W)
            self.assertFalse(editor.wireframe_action.isChecked())

    def test_close_asks_about_the_geometry(self) -> None:
        self.editor.add(Box((0, 0, 0), (1, 1, 1)))
        self.assertTrue(self.window.geometry_page.title.text().endswith("*"))
        self.answer = QMessageBox.Cancel
        self.assertFalse(self.window.close())
        self.assertIsNotNone(self.window.geometry_page.editor)
        self.answer = QMessageBox.Discard
        self.assertTrue(self.window.close())
        self.assertIsNone(self.window.geometry_page.editor)
        self.assertIsNone(self.editor._previewer._process)


if __name__ == "__main__":
    unittest.main()
