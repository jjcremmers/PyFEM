# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Tests for the parameter declarations of PyFEM classes
(pyfem.util.parameters).

A declaration must say what the class really does: the declared default of
a parameter is the value the object has when the key is missing.
"""

import importlib
import os
import pkgutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from pyfem.elements.SmallStrainContinuum import SmallStrainContinuum
from pyfem.io.HDF5Writer import HDF5Writer
from pyfem.io.MeshWriter import MeshWriter
from pyfem.io.OutputWriter import OutputWriter
from pyfem.materials.PlaneStress import PlaneStress
from pyfem.solvers.LinearSolver import LinearSolver
from pyfem.util.fileParser import parseText
from pyfem.util.parameters import (REQUIRED, Parameter, declares_parameters, fields_of,
                                   format_value, parameters_of)

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

# Modules of pyfem.elements and pyfem.materials that hold helpers, not
# element or material types.
HELPERS = {"BeamUtil", "Composite", "CondensationManager", "Element", "SLSgeomdata",
           "SLSkinematic", "SLSutils", "BaseFailure", "BaseMaterial", "MatUtils",
           "MaterialManager"}

# A module whose class has another name.
CLASS_NAMES = {"SOVS": "SkorohodOlevsky"}

# Keys that examples give but that the class does not use, so they are not
# declared: KirchhoffBeam ignores G, Plate ignores stack, Crystal sets
# nlgeom but never reads it, onscreen is a misspelling of GraphWriter's
# onScreen, MeshWriter sets beam but never reads it, Contact never reads
# object (it tests its type for "sphere" instead), BuckEigSolver always
# computes five modes, NonlinearSolver has no fixedStep, lam or tmax (its
# load function is loadFunc), and RiksSolver stops after 1000 cycles.
UNUSED_KEYS = {("KirchhoffBeam", "G"), ("Plate", "stack"), ("Crystal", "nlgeom"),
               ("GraphWriter", "onscreen"), ("MeshWriter", "beam"), ("Contact", "object"),
               ("BuckEigSolver", "eigenCount"), ("NonlinearSolver", "fixedStep"),
               ("NonlinearSolver", "lam"), ("NonlinearSolver", "tmax"),
               ("RiksSolver", "maxCycle")}

# Examples that PyFEM cannot read as intended: a comment after a value glues
# its text to the next key (see "Comments" in doc/io/InputReader.md).
UNREADABLE = {"materials/crystal/oriented_shear.pro", "materials/crystal/simple_tension.pro"}


def element_and_material_classes():
    """The element and material (and failure criterion) types: the class of
    each module of pyfem.elements and pyfem.materials, without the helpers."""
    found = []
    for package in ("pyfem.elements", "pyfem.materials"):
        for info in pkgutil.iter_modules(importlib.import_module(package).__path__):
            if info.name in HELPERS:
                continue
            module = importlib.import_module(f"{package}.{info.name}")
            found.append(getattr(module, CLASS_NAMES.get(info.name, info.name)))
    return found


def solver_and_output_classes():
    """The solvers (with MultiSolver), the output modules that the GUI
    offers, and the models."""
    from pyfem.gui.project import available_output_modules, available_solvers, component_class

    return ([component_class("solver", name) for name in available_solvers() + ["MultiSolver"]]
            + [component_class("output", name) for name in available_output_modules()]
            + [component_class("model", name) for name in ("Contact", "RVE")])


class TestParameter(unittest.TestCase):

    def test_check(self) -> None:
        nu = Parameter("nu", "float", minimum=-1.0, maximum=0.5, open_minimum=True)
        self.assertIsNone(nu.check(0.3))
        self.assertIsNone(nu.check(0.5))
        self.assertEqual(nu.check(-1.0), "nu must be > -1")
        self.assertEqual(nu.check(0.6), "nu must be <= 0.5")
        self.assertEqual(nu.check("a"), "nu must be a number")
        interval = Parameter("interval", "int", default=1, minimum=1)
        self.assertEqual(interval.check(1.5), "interval must be a whole number")
        fmt = Parameter("format", "str", default="binary", choices=("binary", "ascii"))
        self.assertEqual(fmt.check("xml"), 'format must be one of "binary", "ascii"')
        self.assertEqual(Parameter("onScreen", "bool", default=False).check(1),
                         "onScreen must be true or false")

    def test_defaults_and_formatting(self) -> None:
        self.assertTrue(Parameter("E", "float").required)
        self.assertIs(Parameter("E", "float").default, REQUIRED)
        self.assertEqual(Parameter("rho", "float", default=None).describe_default(),
                         "not used unless given")
        self.assertEqual(format_value(True), "true")
        self.assertEqual(format_value(["u", "v"]), '["u", "v"]')
        self.assertEqual(format_value(1.0e6), "1000000.0")
        with self.assertRaises(ValueError):
            Parameter("x", "complex")

    def test_parameters_of_collects_base_classes(self) -> None:
        class Base:
            parameters = (Parameter("a", "int", default=1), Parameter("b", "int", default=2))

        class Child(Base):
            parameters = (Parameter("b", "int", default=3), Parameter("c", "int", default=4))

        self.assertEqual([(p.name, p.default) for p in parameters_of(Child)],
                         [("b", 3), ("c", 4), ("a", 1)])


class TestDeclarationsMatchTheCode(unittest.TestCase):
    """The classes of examples/ch02/PatchTest4.pro."""

    def module_props(self, block_text):
        props = parseText("module = { " + block_text + " };")
        props.currentModule = "module"
        return props

    def check_defaults(self, cls, make):
        """``make(props)`` creates an object from a block with only a type."""
        obj = make(self.module_props(f'type = "{cls.__name__}";'))
        for parameter in parameters_of(cls):
            if parameter.required or parameter.default is None:
                continue
            with self.subTest(cls=cls.__name__, parameter=parameter.name):
                self.assertEqual(getattr(obj, parameter.name), parameter.default)

    def test_output_modules(self) -> None:
        with TemporaryDirectory() as tmp:
            globdat = SimpleNamespace(prefix=os.path.join(tmp, "model"))
            for cls in (MeshWriter, OutputWriter, HDF5Writer):
                self.check_defaults(cls, lambda props: cls(props, globdat))

    def test_every_parameter_is_valid_for_its_default(self) -> None:
        for cls in element_and_material_classes() + solver_and_output_classes():
            for parameter in parameters_of(cls):
                for one in (parameter,) + parameter.fields:
                    if one.required or one.default is None:
                        continue
                    with self.subTest(cls=cls.__name__, parameter=one.name):
                        self.assertIsNone(one.check(one.default))

    def test_plane_stress_needs_e_and_nu(self) -> None:
        required = [p.name for p in parameters_of(PlaneStress) if p.required]
        self.assertEqual(required, ["E", "nu"])
        props = parseText("m = { E = 1.e6; nu = 0.25; };").m
        props.solverStat = None
        material = PlaneStress(props)
        self.assertAlmostEqual(material.H[2, 2], 1.0e6 / 2.5)
        for missing in required:
            props = parseText("m = { E = 1.e6; nu = 0.25; };").m
            delattr(props, missing)
            props.solverStat = None
            with self.subTest(missing=missing), self.assertRaises(AttributeError):
                PlaneStress(props)

    def test_keys_of_every_material(self) -> None:
        names = [p.name for p in parameters_of(PlaneStress)]
        self.assertEqual(names[-2:], ["failureType", "numericalTangent"])
        props = parseText("m = { E = 1.e6; nu = 0.25; };").m
        props.solverStat = None
        self.assertIs(PlaneStress(props).numericalTangent,
                      parameters_of(PlaneStress)[-1].default)

    def test_element_and_solver(self) -> None:
        self.assertEqual([p.name for p in parameters_of(SmallStrainContinuum)], ["material"])
        self.assertEqual(parameters_of(SmallStrainContinuum)[0].kind, "block")
        self.assertEqual(parameters_of(LinearSolver), [])


class TestEveryClass(unittest.TestCase):
    """Every element, material, failure criterion, solver, output module and
    model declares its parameters, and the examples use only declared keys."""

    def test_every_class_declares_its_parameters(self) -> None:
        classes = element_and_material_classes() + solver_and_output_classes()
        self.assertGreater(len(classes), 60)
        self.assertNotIn(None, classes)
        for cls in classes:
            with self.subTest(cls=cls.__name__):
                self.assertTrue(declares_parameters(cls))
                self.assertTrue(cls.__dict__.get("summary"), "no summary")

    def test_fields_of_a_block(self) -> None:
        from pyfem.elements.ThermoContinuum import ThermoContinuum
        from pyfem.elements.ThermoSmallStrainContinuum import ThermoSmallStrainContinuum
        self.assertEqual([p.name for p in fields_of(ThermoContinuum, "material")],
                         ["heatConductivity", "heatCapacity"])
        self.assertEqual([p.name for p in fields_of(ThermoSmallStrainContinuum, "material")],
                         ["heatConductivity", "heatCapacity", "alpha"])
        self.assertEqual([p.name for p in fields_of(SmallStrainContinuum, "material")],
                         ["rho"])
        self.assertEqual(fields_of(None, "material"), [])
        # Plate reads the keys of the blocks named in its materials list.
        from pyfem.elements.Plate import Plate
        self.assertIn("E1", [p.name for p in fields_of(Plate, "carb", {"materials": ["carb"]})])
        self.assertEqual(fields_of(Plate, "carb", {"materials": ["other"]}), [])
        self.assertEqual(fields_of(Plate, "carb"), [])
        with self.assertRaises(ValueError):
            Parameter("E", "float", fields=(Parameter("x", "float"),))

    def test_keys_in_the_examples_are_declared(self) -> None:
        from pyfem.gui.project import Project, component_class

        checked = 0
        for path in sorted(EXAMPLES.rglob("*.pro")):
            name = path.relative_to(EXAMPLES).as_posix()
            if name in UNREADABLE:
                continue
            project = Project.open(path)
            if project.parse_error is not None:
                continue
            for part in project.components:
                if part.category not in ("element", "material", "load", "solver", "output",
                                         "model"):
                    continue
                if part.category == "material":
                    element = project.component(part.path[:-1])
                    cls = component_class("material", part.type)
                    declared = fields_of(component_class("element", element.type), part.name,
                                         dict(element.block.values))
                    failure = component_class("material", part.block.value("failureType"))
                    for one in (cls, failure):
                        declared += parameters_of(one) if one is not None else []
                    owner = part.type or element.type
                else:
                    cls = component_class(part.category, part.type)
                    if cls is None and part.category in ("solver", "output", "model"):
                        continue  # a type that cannot be imported (ModalSolver)
                    self.assertIsNotNone(cls, f"{name}: no class {part.type}")
                    declared = parameters_of(cls)
                    owner = part.type
                names = {p.name for p in declared}
                for key, _ in part.block.values:
                    if key == "type" or (owner, key) in UNUSED_KEYS:
                        continue
                    checked += 1
                    with self.subTest(example=name, block=".".join(part.path)):
                        self.assertIn(key, names)
        self.assertGreater(checked, 300)


if __name__ == "__main__":
    unittest.main()
