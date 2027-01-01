# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test the workflow from geometry to mesh."""

import math

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import (
    GeometryError,
    MeshingError,
    SelectionError,
    MesherError,
)


def plate(radius=10.0, bore_size=2.0):
    model = Model("Plate")
    block = model.box((0, 0, 0), (100, 50, 10))
    tool = model.cylinder((50, 25, -1), (0, 0, 12), radius)
    solid = model.subtract(block, tool)
    bore = solid.faces.cylindrical(axis=(0, 0, 1), radius=radius)
    model.element_group("Solid", solid)
    model.node_group("Left", solid.faces.at(x=0))
    model.node_group("Right", solid.faces.at(x=100))
    model.node_group("Bore", bore)
    model.mesh.set_size(8)
    model.mesh.refine(bore, size=bore_size, distance=10)
    return model


def unit_cube():
    model = Model("Cube")
    cube = model.box((0, 0, 0), (1, 1, 1))
    model.node_group("Left", cube.faces.at(x=0))
    model.node_group("Right", cube.faces.at(x=1))
    model.element_group("Solid", cube)
    model.mesh.set_divisions(4, 3, 2)
    return model


def test_structured_cube():
    model = unit_cube()
    mesh = model.mesh.generate("Hex8")
    report = model.mesh.validate(raise_on_error=True)

    assert (mesh.n_elements, mesh.n_nodes) == (24, 60)
    assert len(mesh.node_groups["Left"]) == len(mesh.node_groups["Right"]) == 12
    assert len(mesh.element_groups["Solid"]) == 24
    assert report.volume == pytest.approx(1)
    assert not report.warnings


@pytest.mark.parametrize("radius", [10.0, 15.0])
def test_plate_groups_follow_the_radius(radius):
    mesh = plate(radius).mesh.generate()
    x, y, _ = mesh.nodes.T
    distance = np.hypot(x - 50, y - 25)

    for name, expected in {
        "Left": np.abs(x) < 1e-9,
        "Right": np.abs(x - 100) < 1e-9,
        "Bore": np.abs(distance - radius) < 1e-6,
    }.items():
        np.testing.assert_array_equal(
            mesh.node_groups[name], np.flatnonzero(expected), err_msg=name
        )


def test_plate_volume_converges_under_bore_refinement():
    exact = 10 * (5000 - math.pi * 10**2)
    errors = []
    for size in (4, 2, 1):
        model = plate(bore_size=size)
        model.mesh.generate()
        report = model.mesh.validate(raise_on_error=True)
        errors.append(abs(report.volume - exact) / exact)
    # The facets of the bore give an error that is quadratic in their size.
    assert errors[1] < errors[0] / 2.5 and errors[2] < errors[1] / 2.5
    assert errors[2] < 2e-4


def test_generation_is_reproducible():
    first, second = plate().mesh.generate(), plate().mesh.generate()
    np.testing.assert_array_equal(first.nodes, second.nodes)
    np.testing.assert_array_equal(
        first.blocks[0].connectivity, second.blocks[0].connectivity
    )


def test_two_solids_get_their_own_elements():
    model = Model("Two")
    first = model.box((0, 0, 0), (1, 1, 1))
    second = model.box((2, 0, 0), (2, 1, 1))
    model.element_group("First", first)
    model.element_group("Second", second)
    model.mesh.set_divisions(2, 2, 2)
    mesh = model.mesh.generate("Hex8")
    centres = mesh.nodes[mesh.blocks[0].connectivity].mean(axis=1)[:, 0]
    assert (centres[mesh.element_groups["First"]] < 1).all()
    assert (centres[mesh.element_groups["Second"]] > 2).all()
    assert mesh.n_elements == 16


def test_change_makes_the_mesh_stale(tmp_path):
    model = unit_cube()
    model.mesh.generate("Hex8")
    model.mesh.set_size(0.5)
    with pytest.raises(MeshingError, match="has changed"):
        model.export(tmp_path / "cube.vtu")
    assert not list(tmp_path.iterdir())


def test_failed_generation_keeps_the_previous_mesh():
    model = unit_cube()
    mesh = model.mesh.generate("Hex8")
    with pytest.raises(MeshingError, match="element size"):
        model.mesh.generate("Tet4")
    assert model.mesh.data is mesh
    assert model.mesh.generate("Hex8").n_nodes == 60


def test_unresolved_selections_are_reported():
    model = Model("Cube")
    cube = model.box((0, 0, 0), (1, 1, 1))
    model.mesh.set_size(1)
    model.node_group("Nowhere", cube.faces.at(x=5))
    with pytest.raises(SelectionError, match="No face"):
        model.mesh.generate()


def test_ambiguous_bore_is_reported():
    model = Model("TwoHoles")
    solid = model.box((0, 0, 0), (40, 20, 5))
    for x in (10, 30):
        tool = model.cylinder((x, 10, -1), (0, 0, 7), 4)
        solid = model.subtract(solid, tool)
    model.mesh.set_size(5)
    model.node_group("Bores", solid.faces.cylindrical((0, 0, 1), 4, count=None))
    assert len(model.mesh.generate().node_groups["Bores"])

    model.node_group("Bore", solid.faces.cylindrical((0, 0, 1), 4))
    with pytest.raises(SelectionError, match="Expected 1 faces but found 2"):
        model.mesh.generate()


def test_structured_mesh_rejects_a_plate_with_hole():
    model = Model("Plate")
    block = model.box((0, 0, 0), (100, 50, 10))
    model.subtract(block, model.cylinder((50, 25, -1), (0, 0, 12), 10))
    model.mesh.set_divisions(4, 4, 1)
    with pytest.raises(MeshingError, match="boxes"):
        model.mesh.generate("Hex8")


def test_invalid_input():
    model = Model("Cube")
    cube = model.box((0, 0, 0), (2, 2, 2))
    with pytest.raises(GeometryError):
        model.box((0, 0, 0), (1, 0, 1))
    with pytest.raises(GeometryError):
        Model("Other").subtract(cube, cube)
    with pytest.raises(SelectionError):
        cube.faces.at(x=0, y=0)
    for name in ("all", "two words", "1st"):
        with pytest.raises(MesherError):
            model.element_group(name, cube)
    with pytest.raises(MeshingError):
        model.mesh.set_divisions(1.5, 1, 1)

    tool = model.box((0, 0, 0), (1, 1, 1))
    model.subtract(cube, tool)
    with pytest.raises(GeometryError, match="later operation"):
        model.element_group("Solid", cube)
