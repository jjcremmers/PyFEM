# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Tests for the model of the PyFEM GUI (pyfem.gui.project), including the
editing of its analysis loop, and for the readers of its mesh and results
views (pyfem.gui.mesh).

These tests do not need Qt.
"""

import glob
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pyfem.gui.mesh import (displacement_scale, mesh_path, read_graphs, read_mesh,
                            read_node_tables, read_result_steps, triangles)
from pyfem.gui.project import (Project, available_output_modules, available_solvers,
                               component_class, top_level_blocks)
from pyfem.util.fileParser import fileParser, parseText

REPO_ROOT = Path(__file__).resolve().parents[1]
# Copies of the examples whose contents the tests check, so that the tests
# do not depend on the examples in examples/, which may be edited (also with
# the GUI). The tests that read every example use examples/ itself.
EXAMPLES = Path(__file__).resolve().parent / "data" / "examples"
ALL_EXAMPLES = REPO_ROOT / "examples"
CANTILEVER = EXAMPLES / "ch03" / "cantilever8.pro"


class TestParseText(unittest.TestCase):
    """parseText reads text exactly as fileParser reads the file."""

    def test_same_result_as_file_parser(self) -> None:
        from_file = fileParser(str(CANTILEVER))
        from_text = parseText(CANTILEVER.read_text(encoding="utf-8"))
        self.assertEqual(from_file.ContElem.material.E, from_text.ContElem.material.E)
        self.assertEqual(from_file.solver.type, from_text.solver.type)
        self.assertEqual(from_file.outputModules, from_text.outputModules)


class TestProject(unittest.TestCase):
    """A Project holds an input file and its structure."""

    def test_structure_of_an_example(self) -> None:
        project = Project.open(CANTILEVER)
        self.assertEqual(project.name, "cantilever8.pro")
        self.assertFalse(project.modified)
        self.assertIsNone(project.parse_error)
        self.assertEqual([b.name for b in project.blocks],
                         ["logger", "ContElem", "solver", "GraphWriter"])
        self.assertEqual(project.mesh_file, "cantilever8.dat")
        self.assertEqual(project.solver_type, "NonlinearSolver")
        self.assertEqual(project.output_modules, ["GraphWriter"])

        elements = project.block("ContElem")
        self.assertEqual(elements.type, "FiniteStrainContinuum")
        material = elements.blocks[0]
        self.assertEqual(material.name, "material")
        self.assertEqual(material.values,
                         [("type", "PlaneStress"), ("E", 100.0), ("nu", 0.3)])

    def test_every_example_can_be_read(self) -> None:
        files = glob.glob(str(ALL_EXAMPLES / "**" / "*.pro"), recursive=True)
        self.assertGreater(len(files), 50)
        for name in files:
            with self.subTest(file=name):
                project = Project.open(name)
                self.assertIsNone(project.parse_error)
                self.assertTrue(project.block_names)

    def test_editing_updates_the_structure(self) -> None:
        project = Project.open(CANTILEVER)
        project.set_text(project.text.replace("maxCycle   = 20;", "maxCycle   = 30;"))
        self.assertTrue(project.modified)
        self.assertEqual(project.block("solver").value("maxCycle"), 30)

    def test_incomplete_text_keeps_the_block_names(self) -> None:
        project = Project('logger = { level = "info"; };\nsolver =\n{\n  type = "X"')
        self.assertIsNone(project.root)
        self.assertIsNotNone(project.parse_error)
        self.assertEqual(project.block_names, ["logger", "solver"])
        self.assertEqual(project.blocks, [])
        self.assertIsNone(project.solver_type)

    def test_new_save_and_open(self) -> None:
        project = Project.new()
        self.assertIsNone(project.path)
        self.assertTrue(project.modified)
        self.assertEqual(project.name, "Untitled")
        self.assertEqual(project.solver_type, "NonlinearSolver")
        with self.assertRaises(ValueError):
            project.save()

        with TemporaryDirectory() as tmp:
            path = project.save(Path(tmp) / "model.pro")
            self.assertFalse(project.modified)
            again = Project.open(path)
            self.assertEqual(again.text, project.text)
            self.assertEqual(again.name, "model.pro")


    def test_unsaved_changes(self) -> None:
        project = Project.new()
        self.assertTrue(project.modified)
        self.assertFalse(project.has_unsaved_changes)   # the untouched template
        project.set_text(project.text + "\n# changed\n")
        self.assertTrue(project.has_unsaved_changes)
        opened = Project.open(CANTILEVER)
        self.assertFalse(opened.has_unsaved_changes)
        opened.set_text(opened.text + " ")
        self.assertTrue(opened.has_unsaved_changes)
        with TemporaryDirectory() as tmp:
            opened.save(Path(tmp) / "model.pro")
            self.assertFalse(opened.has_unsaved_changes)

class TestTopLevelBlocks(unittest.TestCase):
    """The scanner that finds the blocks of text the parser cannot read."""

    def test_brace_on_the_next_line(self) -> None:
        self.assertEqual(top_level_blocks("solver =\n{\n  type = \"X\";\n};"), ["solver"])

    def test_nested_blocks_comments_and_strings(self) -> None:
        text = (
            "a = { b = { c = 1; }; s = \"x { y\"; };\n"
            "# d = {\n"
            "// e = {\n"
            "f =\n{\n  g = 2;\n};\n"
        )
        self.assertEqual(top_level_blocks(text), ["a", "f"])

    def test_unfinished_text_does_not_fail(self) -> None:
        self.assertEqual(top_level_blocks("a = {\n  b = 1;\nc = {"), ["a"])


class TestReadMesh(unittest.TestCase):
    """The mesh view reads the mesh files of the examples."""

    def test_cantilever(self) -> None:
        mesh = read_mesh(Project.open(CANTILEVER))
        self.assertEqual((len(mesh.node_ids), len(mesh.elements), mesh.dim), (43, 8, 2))
        self.assertEqual(mesh.groups, ["ContElem"])
        self.assertEqual(mesh.group_types["ContElem"], "FiniteStrainContinuum")
        element = mesh.elements[0]
        self.assertEqual(mesh.kind(element), "face")
        # An 8-node element: its outline runs through all 8 nodes and closes.
        line = mesh.polylines(element)[0]
        self.assertEqual(len(line), 9)
        self.assertEqual(line[0], line[-1])

    def test_continuum_and_interface_elements(self) -> None:
        mesh = read_mesh(Project.open(EXAMPLES / "ch13" / "PeelTest.pro"))
        self.assertEqual(mesh.groups, ["ContElem", "InterfaceElem"])
        kinds = {mesh.kind(e) for e in mesh.elements if e.group == "InterfaceElem"}
        self.assertEqual(kinds, {"interface"})

    def test_gmsh_file(self) -> None:
        mesh = read_mesh(Project.open(EXAMPLES / "gmsh" / "twist.pro"))
        self.assertEqual(mesh.dim, 3)
        self.assertIn("Body", mesh.groups)
        self.assertFalse([g for g in mesh.groups if g.startswith("gmsh:")])

    def test_every_example_mesh_can_be_read(self) -> None:
        for name in sorted(glob.glob(str(ALL_EXAMPLES / "**" / "*.pro"), recursive=True)):
            project = Project.open(name)
            path = mesh_path(project)
            if path is None or not path.is_file():
                continue
            with self.subTest(example=Path(name).relative_to(ALL_EXAMPLES)):
                mesh = read_mesh(project)
                self.assertGreater(len(mesh.node_ids), 0)
                for element in mesh.elements:
                    for line in mesh.polylines(element):
                        self.assertTrue(all(0 <= n < len(mesh.coords) for n in line))

    def test_missing_mesh_file(self) -> None:
        project = Project.new()
        with TemporaryDirectory() as tmp:
            project.save(Path(tmp) / "model.pro")
            with self.assertRaisesRegex(FileNotFoundError, "mesh.dat"):
                read_mesh(project)
        project.set_text("solver = { type = \"LinearSolver\"; };")
        with self.assertRaisesRegex(ValueError, "no mesh file"):
            read_mesh(project)


class TestReadResults(unittest.TestCase):
    """The results views read what GraphWriter and MeshWriter wrote."""

    def test_graph_columns_come_from_the_input_file(self) -> None:
        with TemporaryDirectory() as tmp:
            project = Project.open(CANTILEVER)
            project.save(Path(tmp) / "cantilever8.pro")
            self.assertEqual(read_graphs(project), [])
            np.savetxt(Path(tmp) / "cantilever8.out", [[0.0, 0.0], [1.0, 0.5], [2.0, 0.8]])
            [graph] = read_graphs(project)
            self.assertEqual(graph.module, "GraphWriter")
            self.assertEqual(graph.columns, ["disp", "load"])
            self.assertEqual(graph.data.shape, (3, 2))

    def test_result_steps_of_a_run(self) -> None:
        with TemporaryDirectory() as tmp:
            for name in ("PatchTest3.pro", "PatchTest3.dat"):
                (Path(tmp) / name).write_bytes((EXAMPLES / "ch02" / name).read_bytes())
            subprocess.run([sys.executable, "-m", "pyfem.core.cli", "PatchTest3.pro"],
                           cwd=tmp, check=True, capture_output=True, timeout=120)
            project = Project.open(Path(tmp) / "PatchTest3.pro")
            [step] = read_result_steps(project)
            self.assertEqual((step.step, step.path.name), (1, "PatchTest3_t1.vtu"))
            data = step.read()
            self.assertIn("displacements", data.point_data)
            tris, outlines = triangles(data.cells)
            self.assertEqual(tris.shape[1], 3)
            self.assertEqual(len(outlines), sum(len(block.data) for block in data.cells))

    def test_displacement_scale(self) -> None:
        points = np.array([[0.0, 0.0], [10.0, 0.0], [10.0, 2.0]])
        small = np.array([[0.0, 0.0], [0.01, 0.0], [0.01, 0.0]])
        self.assertAlmostEqual(displacement_scale(points, small) * 0.01, 1.0, delta=0.5)
        self.assertEqual(displacement_scale(points, 2.0 * np.ones_like(points)), 1.0)
        self.assertEqual(displacement_scale(points, np.zeros_like(points)), 1.0)


PEEL = EXAMPLES / "ch13" / "PeelTest.pro"
MULTI = EXAMPLES / "solver" / "multisolver" / "multisolver_test01.pro"


class TestAnalysisLoop(unittest.TestCase):
    """The loop of solver and output modules, and changing it in the text."""

    def loop(self, project):
        return [(m.name, m.type, m.role) for m in project.loop]

    def test_loop_of_an_example(self) -> None:
        self.assertEqual(self.loop(Project.open(PEEL)), [
            ("solver", "DissipatedEnergySolver", "solver"),
            ("vtk", "MeshWriter", "output"),
            ("graph", "GraphWriter", "output"),
        ])

    def test_multisolver_lists_its_solvers(self) -> None:
        solver = Project.open(MULTI).loop[0]
        self.assertEqual(solver.type, "MultiSolver")
        self.assertEqual(solver.details,
                         "linear (LinearSolver) \u2192 also (LinearSolver)")

    def test_module_named_after_its_type(self) -> None:
        loop = Project.new().loop
        self.assertEqual([(m.name, m.type, m.has_block) for m in loop[1:]],
                         [("MeshWriter", "MeshWriter", False),
                          ("OutputWriter", "OutputWriter", False)])

    def test_available_modules(self) -> None:
        outputs, solvers = available_output_modules(), available_solvers()
        self.assertIn("GraphWriter", outputs)
        self.assertNotIn("InputReader", outputs)
        self.assertNotIn("OutputManager", outputs)
        self.assertIn("NonlinearSolver", solvers)
        for name in ("Solver", "MultiSolver", "ModalSolver"):
            self.assertNotIn(name, solvers)

    def test_add_and_remove_leave_the_file_as_it_was(self) -> None:
        for path in (PEEL, CANTILEVER, MULTI):
            original = path.read_text(encoding="utf-8")
            for module_type in available_output_modules():
                with self.subTest(example=path.name, module=module_type):
                    project = Project.open(path)
                    name = project.add_output_module(module_type, 0, node=7)
                    self.assertIsNone(project.parse_error)
                    self.assertEqual(project.output_modules[0], name)
                    self.assertEqual(project.block(name).type, module_type)
                    project.remove_output_module(name)
                    self.assertEqual(project.text, original)

    def test_add_at_a_position_with_a_free_name(self) -> None:
        project = Project.open(PEEL)
        self.assertEqual(project.add_output_module("GraphWriter", 1, node=12), "graph2")
        self.assertEqual(project.add_output_module("GraphWriter"), "graph3")
        self.assertEqual(project.output_modules, ["vtk", "graph2", "graph", "graph3"])
        columns = project.block("graph2").blocks
        self.assertEqual([(b.name, b.value("node")) for b in columns],
                         [("disp", 12), ("load", 12)])
        # The style of the list in the file is kept.
        self.assertIn('outputModules = ["vtk","graph2","graph","graph3"];', project.text)

    def test_move(self) -> None:
        project = Project.open(MULTI)
        project.move_output_module("h5", 0)
        self.assertEqual(project.output_modules, ["h5", "vtk", "output"])
        project.move_output_module("h5", 9)
        self.assertEqual(project.output_modules, ["vtk", "output", "h5"])

    def test_remove_the_last_module(self) -> None:
        project = Project.open(CANTILEVER)
        project.remove_output_module("GraphWriter")
        self.assertEqual(project.output_modules, [])
        self.assertNotIn("outputModules", project.text)
        self.assertNotIn("GraphWriter", project.text)
        self.assertEqual(project.add_output_module("MeshWriter"), "vtk")
        self.assertIn('outputModules = [ "vtk" ];', project.text)

    def test_set_solver_type(self) -> None:
        project = Project.open(MULTI)
        project.set_solver_type("NonlinearSolver")
        self.assertEqual(project.solver_type, "NonlinearSolver")
        # The solvers inside the block keep their type.
        solver = project.block("solver")
        self.assertEqual([b.type for b in solver.blocks], ["LinearSolver", "LinearSolver"])
        old = MULTI.read_text(encoding="utf-8").splitlines()
        changed = [(a, b) for a, b in zip(old, project.text.splitlines()) if a != b]
        self.assertEqual(len(changed), 1)
        self.assertEqual(changed[0][1].strip(), 'type = "NonlinearSolver";')

    def test_set_solver_type_without_a_solver(self) -> None:
        project = Project('input = "mesh.dat";\n')
        project.set_solver_type("LinearSolver")
        self.assertEqual(project.solver_type, "LinearSolver")
        self.assertEqual(project.mesh_file, "mesh.dat")

    def test_unreadable_text_is_not_changed(self) -> None:
        project = Project('solver = { type = "X"')
        for change in (lambda: project.add_output_module("MeshWriter"),
                       lambda: project.set_solver_type("LinearSolver"),
                       lambda: project.remove_output_module("vtk")):
            with self.assertRaisesRegex(ValueError, "cannot be read"):
                change()
        self.assertEqual(project.text, 'solver = { type = "X"')


PATCH4 = EXAMPLES / "ch02" / "PatchTest4.pro"


class TestComponents(unittest.TestCase):
    """The parts of a model, and setting their parameters in the text."""

    def test_parts_of_patch_test_4(self) -> None:
        parts = Project.open(PATCH4).components
        self.assertEqual([(c.category, c.path, c.type) for c in parts], [
            ("element", ("ContElem",), "SmallStrainContinuum"),
            ("material", ("ContElem", "material"), "PlaneStress"),
            ("solver", ("solver",), "LinearSolver"),
            ("output", ("vtk",), "MeshWriter"),
            ("output", ("output",), "OutputWriter"),
            ("output", ("h5",), "HDF5Writer"),
        ])
        for part in parts:
            with self.subTest(part=part.path):
                self.assertEqual(component_class(part.category, part.type).__name__, part.type)

    def test_other_categories(self) -> None:
        thermal = Project.open(EXAMPLES / "elements" / "thermal" / "thermal_test01.pro")
        self.assertIn(("load", ("BoundElem",)),
                      [(c.category, c.path) for c in thermal.components])
        # Its material block has no type; the element declares its keys.
        self.assertIn(("material", ("ContElem", "material"), None),
                      [(c.category, c.path, c.type) for c in thermal.components])
        multi = Project.open(MULTI).components
        self.assertIn(("solver", ("solver", "linear")), [(c.category, c.path) for c in multi])
        self.assertIsNone(component_class("element", "NoSuchElement"))
        self.assertIsNone(component_class("other", "PlaneStress"))

    def test_set_and_remove_values(self) -> None:
        project = Project.open(PATCH4)
        original = project.text
        material = ("ContElem", "material")
        self.assertEqual(project.value_text(material, "E"), "1.e6")
        project.set_value(material, "nu", "0.3")
        project.set_value(material, "rho", "7800.0")
        project.set_value(("vtk",), "interval", "2")
        project.set_value(("output",), "onScreen", "false")
        self.assertIsNone(project.parse_error)
        self.assertIn("    nu   = 0.3;\n    rho  = 7800.0;\n  };", project.text)
        self.assertEqual(project.block("ContElem").blocks[0].value("rho"), 7800.0)
        self.assertEqual(project.block("vtk").value("interval"), 2)
        self.assertIs(project.block("output").value("onScreen"), False)

        project.remove_value(material, "rho")
        project.remove_value(("vtk",), "interval")
        project.set_value(material, "nu", "0.25")
        project.set_value(("output",), "onScreen", "true")
        self.assertEqual(project.text, original)

    def test_set_value_in_a_block_on_one_line(self) -> None:
        project = Project('a = { type = "X"; };\nb =\n{\n};\n')
        project.set_value(("a",), "k", "1")
        project.set_value(("b",), "k", "2")
        self.assertEqual(project.text, 'a = { type = "X"; k = 1; };\nb =\n{\n  k = 2;\n};\n')

    def test_only_the_key_of_the_block_changes(self) -> None:
        # GraphWriter of PeelTest has nested blocks with a "type" of their own.
        project = Project.open(PEEL)
        project.set_value(("graph",), "type", '"GraphWriter"')
        self.assertEqual(project.text, PEEL.read_text(encoding="utf-8"))
        project.set_value(("graph", "disp"), "node", "12")
        self.assertEqual(project.block("graph").blocks[0].value("node"), 12)
        self.assertEqual(project.block("graph").blocks[1].value("node"), 246)

    def test_missing_block(self) -> None:
        with self.assertRaisesRegex(ValueError, "no block ContElem.nothing"):
            Project.open(PATCH4).set_value(("ContElem", "nothing"), "a", "1")


class TestNodeTables(unittest.TestCase):

    def test_patch_test_4(self) -> None:
        tables = read_node_tables(Project.open(PATCH4))
        self.assertEqual([(t.title, len(t.entries)) for t in tables],
                         [("Prescribed displacements", 8), ("External forces", 0)])
        self.assertEqual(tables[0].entries[2], ("u", "1", "2.4e-4"))

    def test_named_sections_and_no_mesh(self) -> None:
        tables = read_node_tables(Project.open(
            EXAMPLES / "elements" / "phasefield" / "dogbone" / "Dogbone9new.pro"))
        self.assertTrue(any(t.name for t in tables))
        self.assertEqual(read_node_tables(Project.new()), [])


if __name__ == "__main__":
    unittest.main()
