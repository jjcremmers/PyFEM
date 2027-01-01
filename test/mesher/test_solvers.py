# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Run exported meshes in Dawn and PyFEM."""

from dataclasses import replace

import numpy as np
import pytest

from solver_runs import POISSON, YOUNG, run_dawn, run_pyfem
from pyfem.mesher import Model
from pyfem.mesher.io.export import WRITERS
from pyfem.mesher.mesh.quality import validate

pytestmark = pytest.mark.solver

# A displacement gradient without symmetry, so that swapped axes are noticed.
GRADIENT = 1e-3 * np.array([[1.0, 0.4, -0.3], [0.2, -0.7, 0.5], [0.6, -0.1, 0.9]])
SIZE = np.array([2.0, 1.5, 1.0])


# Swept meshes are made of a cross-section that is divided in layers.
ELEMENTS = {
    "Tet4": ("Tet4", False),
    "Hex8": ("Hex8", False),
    "Hex8 swept": ("Hex8", True),
    "Wedge6": ("Wedge6", True),
}

SUPPORTED = [(solver, name) for solver in ("dawn", "pyfem") for name in ELEMENTS]


def test_every_export_combination_has_a_patch_test():
    for solver in ("dawn", "pyfem"):
        tested = {ELEMENTS[name][0] for s, name in SUPPORTED if s == solver}
        assert tested == WRITERS[solver][1]


def patch(element):
    model = Model("Patch")
    box = model.box((0, 0, 0), SIZE)
    model.element_group("Solid", box)
    model.mesh.set_size(0.35)
    model.mesh.set_divisions(4, 3, 2)
    model.mesh.set_layers(3)
    mesh = model.mesh.generate(*ELEMENTS[element])

    boundary = ((mesh.nodes < 1e-9) | (mesh.nodes > SIZE - 1e-9)).any(axis=1)
    assert (~boundary).sum() >= 3
    # Move the interior nodes, so that the elements are distorted.
    noise = np.random.default_rng(1).uniform(-0.03, 0.03, mesh.nodes.shape)
    noise[boundary] = 0
    mesh = replace(mesh, nodes=mesh.nodes + noise)
    assert validate(mesh).volume == pytest.approx(SIZE.prod())
    return mesh, np.flatnonzero(boundary)


def plate():
    model = Model("Plate")
    block = model.box((0, 0, 0), (100, 50, 10))
    solid = model.subtract(block, model.cylinder((50, 25, -1), (0, 0, 12), 10))
    model.element_group("Solid", solid)
    model.node_group("Left", solid.faces.at(x=0))
    model.node_group("Right", solid.faces.at(x=100))
    model.mesh.set_size(12)
    return model.mesh.generate("Tet4")


@pytest.fixture
def solve(request, tmp_path, monkeypatch):
    """Return a function that solves a mesh with a named solver."""

    def run(solver, mesh, constraints, materials=None, loads=None):
        folder = tmp_path / solver
        folder.mkdir()
        fixture = request.getfixturevalue(
            "dawn_executable" if solver == "dawn" else "pyfem"
        )
        if solver == "dawn":
            return run_dawn(fixture, folder, mesh, constraints, materials, loads)
        return run_pyfem(folder, mesh, constraints, monkeypatch, materials, loads)

    return run


@pytest.mark.parametrize("solver, element", SUPPORTED)
def test_linear_elastic_patch(solve, solver, element):
    mesh, boundary = patch(element)
    exact = mesh.nodes @ GRADIENT.T
    constraints = [(i, n, exact[n, i]) for n in boundary for i in range(3)]

    displacement, stress = solve(solver, mesh, constraints)

    strain = (GRADIENT + GRADIENT.T) / 2
    shear = YOUNG / (2 * (1 + POISSON))
    lame = YOUNG * POISSON / ((1 + POISSON) * (1 - 2 * POISSON))
    sigma = 2 * shear * strain + lame * np.trace(strain) * np.eye(3)
    expected = sigma[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]
    np.testing.assert_allclose(displacement, exact, atol=1e-10)
    np.testing.assert_allclose(stress, np.tile(expected, (len(stress), 1)), atol=1e-7)


def test_plate_gives_equal_results_in_both_solvers(solve):
    """Pull the plate through its named end faces."""
    mesh = plate()
    constraints = [(i, "Left", 0) for i in range(3)]
    constraints += [(0, "Right", 0.1), (1, "Right", 0), (2, "Right", 0)]

    dawn, _ = solve("dawn", mesh, constraints)
    pyfem, _ = solve("pyfem", mesh, constraints)

    np.testing.assert_allclose(dawn[mesh.node_groups["Left"]], 0, atol=1e-14)
    np.testing.assert_allclose(dawn[mesh.node_groups["Right"], 0], 0.1)
    np.testing.assert_allclose(dawn, pyfem, atol=1e-9)


@pytest.mark.parametrize("solver, element", SUPPORTED)
def test_bar_of_two_materials(solve, solver, element):
    """The strain in each region is inversely proportional to its stiffness."""
    model = Model("Bar")
    soft, stiff = model.partition(model.box((0, 0, 0), (4, 1, 1)), x=1)
    model.element_group("Soft", soft)
    model.element_group("Stiff", stiff)
    model.node_group("Left", soft.faces.at(x=0))
    model.node_group("Right", stiff.faces.at(x=4))
    model.mesh.set_size(0.6)
    model.mesh.set_divisions(2, 2, 2)
    model.mesh.set_layers(2)
    mesh = model.mesh.generate(*ELEMENTS[element])

    # Without lateral contraction the solution is one-dimensional and exact.
    stress = 1.0
    x = mesh.nodes[:, 0]
    exact = np.where(x < 1, stress * x / 100, stress * (1 / 100 + (x - 1) / 300))
    constraints = [(i, "Left", 0) for i in range(3)]
    constraints += [(0, "Right", exact.max()), (1, "Right", 0), (2, "Right", 0)]
    materials = {"Soft": (100.0, 0.0), "Stiff": (300.0, 0.0)}

    displacement, stresses = solve(solver, mesh, constraints, materials)

    np.testing.assert_allclose(displacement[:, 0], exact, atol=1e-10)
    np.testing.assert_allclose(displacement[:, 1:], 0, atol=1e-10)
    np.testing.assert_allclose(stresses[:, 0], stress, atol=1e-7)


def pressed_block(element, loaded="xyz"):
    """Return a block with symmetry on three sides and surfaces on others."""
    model = Model("Block")
    box = model.box((0, 0, 0), SIZE)
    model.element_group("Solid", box)
    for axis, size in zip("xyz", SIZE, strict=True):
        model.node_group(f"Symmetry{axis}", box.faces.at(**{axis: 0}))
        if axis in loaded:
            model.surface_group(f"Load{axis}", box.faces.at(**{axis: size}))
    model.mesh.set_size(0.5)
    model.mesh.set_divisions(3, 2, 2)
    model.mesh.set_layers(2)
    constraints = [(i, f"Symmetry{axis}", 0) for i, axis in enumerate("xyz")]
    return model.mesh.generate(*ELEMENTS[element]), constraints


CASES = [
    ("dawn", "Tet4"),
    ("dawn", "Hex8"),
    ("dawn", "Hex8 swept"),
    ("dawn", "Wedge6"),
    ("pyfem", "Hex8"),
    ("pyfem", "Hex8 swept"),
]


@pytest.mark.parametrize("solver, element", CASES)
def test_pressure_on_surface_groups(solve, solver, element):
    """A positive pressure pushes in Dawn, but pulls in PyFEM."""
    mesh, constraints = pressed_block(element)
    case = '; loadCase = "mainLoad"' if solver == "dawn" else ""
    loads = {f"Load{axis}": f"pressure = 2.0{case}" for axis in "xyz"}

    displacement, stress = solve(solver, mesh, constraints, loads=loads)

    sigma = -2.0 if solver == "dawn" else 2.0
    exact = sigma * (1 - 2 * POISSON) / YOUNG * mesh.nodes
    np.testing.assert_allclose(displacement, exact, atol=1e-10)
    np.testing.assert_allclose(stress[:, :3], sigma, atol=1e-7)
    np.testing.assert_allclose(stress[:, 3:], 0, atol=1e-7)


@pytest.mark.parametrize("solver, element", [*CASES, ("pyfem", "Wedge6")])
def test_traction_on_a_surface_group(solve, solver, element):
    # PyFEM cannot load the triangles at the ends of swept wedges.
    loaded = "xy" if (solver, element) == ("pyfem", "Wedge6") else "xyz"
    mesh, constraints = pressed_block(element, loaded)
    key = "traction" if solver == "dawn" else "trac"
    case = '; loadCase = "mainLoad"' if solver == "dawn" else ""
    loads = {f"Load{axis}": f"{key} = [0.0, 0.0, 0.0]{case}" for axis in loaded[1:]}
    loads["Loadx"] = f"{key} = [2.0, 0.0, 0.0]{case}"

    displacement, stress = solve(solver, mesh, constraints, loads=loads)

    exact = 2.0 / YOUNG * mesh.nodes * [1, -POISSON, -POISSON]
    np.testing.assert_allclose(displacement, exact, atol=1e-10)
    np.testing.assert_allclose(stress[:, 0], 2.0, atol=1e-7)


@pytest.mark.parametrize("element", ["Hex8", "Wedge6"])
@pytest.mark.parametrize("solver", ["dawn", "pyfem"])
def test_layered_beam(solve, solver, element):
    """Stretch plies of different stiffness through the thickness."""
    model = Model("Beam")
    lower, rest = model.partition(model.box((0, 0, 0), (3, 1, 1)), z=0.25)
    middle, upper = model.partition(rest, z=0.5)
    plies = {"Lower": (lower, 100.0), "Middle": (middle, 400.0), "Upper": (upper, 200)}
    for layers, (name, (solid, _)) in enumerate(plies.items(), start=1):
        model.element_group(name, solid)
        model.mesh.set_layers(layers, grading=2, solid=solid)
    model.node_group("Bottom", lower.faces.at(z=0))
    model.node_group("Top", upper.faces.at(z=1))
    model.mesh.set_size(0.5)
    mesh = model.mesh.generate(element, swept=True)

    # Without lateral contraction every ply has the same stress.
    z = mesh.nodes[:, 2]
    exact = np.interp(z, [0, 0.25, 0.5, 1], np.cumsum([0, 0.0025, 0.000625, 0.0025]))
    constraints = [(i, "Bottom", 0) for i in range(3)]
    constraints += [(2, "Top", exact.max()), (0, "Top", 0), (1, "Top", 0)]
    materials = {name: (float(young), 0.0) for name, (_, young) in plies.items()}

    displacement, stress = solve(solver, mesh, constraints, materials)

    np.testing.assert_allclose(displacement[:, 2], exact, atol=1e-10)
    np.testing.assert_allclose(displacement[:, :2], 0, atol=1e-10)
    np.testing.assert_allclose(stress[:, 2], 1.0, atol=1e-7)
