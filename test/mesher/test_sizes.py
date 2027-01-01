# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test graded refinement and the element sizes that it gives."""

import math

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import MeshingError, MesherError
from pyfem.mesher.core.project import Curvature
from pyfem.mesher.io.export import export
from pyfem.mesher.mesh.sizes import element_sizes, summarise


def plate(radius=10.0):
    model = Model("Plate")
    tool = model.cylinder((50, 25, -1), (0, 0, 12), radius)
    solid = model.subtract(model.box((0, 0, 0), (100, 50, 10)), tool)
    model.element_group("Solid", solid)
    model.mesh.set_size(8)
    return model, solid.faces.inherited_from(tool)


def ratios(mesh, radius, target):
    """Return the median of size / target in bands around the bore."""
    centres = np.vstack(
        [mesh.nodes[block.connectivity].mean(axis=1) for block in mesh.blocks]
    )
    distance = np.hypot(centres[:, 0] - 50, centres[:, 1] - 25) - radius
    ratio = element_sizes(mesh) / target(distance)
    bands = ((0, 1), (1, 3), (3, 8), (8, 15), (15, 40))
    found = []
    for low, high in bands:
        inside = (distance >= low) & (distance < high)
        assert inside.sum() > 20
        found.append(np.median(ratio[inside]))
    return np.array(found)


def test_sizes_of_a_structured_box():
    model = Model("Box")
    left, right = model.partition(model.box((0, 0, 0), (4, 1, 1)), x=2)
    model.element_group("Left", left)
    model.mesh.set_divisions(1, 1, 1)
    mesh = model.mesh.generate("Hex8")
    np.testing.assert_allclose(element_sizes(mesh), 4 / 3)
    sizes = model.mesh.sizes()
    assert (sizes.count, sizes.growth) == (2, 1)
    assert model.mesh.sizes("Left").count == 1
    with pytest.raises(MeshingError):
        model.mesh.sizes("Right")
    with pytest.raises(ValueError):
        summarise(mesh, [])


def test_summary_finds_the_extremes_and_the_growth():
    model, bore = plate()
    model.mesh.refine(bore, size=2, growth=1.3)
    mesh = model.mesh.generate("Tet4")
    values = element_sizes(mesh)
    sizes = model.mesh.sizes()
    assert values[sizes.smallest_element] == values.min() == sizes.smallest
    assert values[sizes.largest_element] == values.max() == sizes.largest
    # Compare with a direct search over all pairs that share a face.
    owner, growth = {}, 1.0
    for index, nodes in mesh.elements():
        for skipped in range(4):
            face = frozenset(nodes[:skipped] + nodes[skipped + 1 :])
            if face in owner:
                pair = sorted((values[index], values[owner[face]]))
                growth = max(growth, pair[1] / pair[0])
            owner[face] = index
    assert sizes.growth == pytest.approx(growth)


@pytest.mark.parametrize("growth", [1.2, 1.5])
def test_growth_rate_sets_the_sizes(growth):
    model, bore = plate()
    model.mesh.refine(bore, size=1, growth=growth)
    mesh = model.mesh.generate("Tet4")
    found = ratios(mesh, 10, lambda d: np.minimum(8, 1 + (growth - 1) * d))
    # Gmsh makes the edges a bit longer than requested, everywhere alike.
    assert (found > 0.9).all() and (found < 1.4).all()


def test_distance_reaches_the_global_size():
    model, bore = plate()
    model.mesh.refine(bore, size=1, distance=10)
    mesh = model.mesh.generate("Tet4")
    found = ratios(mesh, 10, lambda d: np.minimum(8, 1 + 0.7 * d))
    assert (found > 0.8).all() and (found < 1.4).all()


@pytest.mark.parametrize("radius", [5, 10])
def test_curvature_gives_elements_per_circle(radius):
    model, bore = plate(radius)
    model.mesh.refine_curvature(24, min_size=0.5)
    model.node_group("Bore", bore)
    model.mesh.generate("Tet4")
    mesh = model.mesh.data
    x, y, z = mesh.nodes[mesh.node_groups["Bore"]].T
    # Both rims are circles, so the elements along them can be counted.
    for level in (0, 10):
        assert (np.abs(z - level) < 1e-9).sum() == pytest.approx(24, abs=1)

    model.mesh.refine_curvature(None)
    coarse = model.mesh.generate("Tet4")
    assert coarse.n_elements < mesh.n_elements / 2


def test_curvature_respects_the_smallest_size():
    model, _ = plate(radius=1)
    model.mesh.refine_curvature(100)
    model.mesh.generate("Tet4")
    assert model.mesh.sizes().smallest > 0.8 / 2
    model.mesh.refine_curvature(24, min_size=9)
    with pytest.raises(MeshingError, match="smallest size"):
        model.mesh.generate("Tet4")


def test_smallest_control_wins():
    model, bore = plate()
    model.mesh.refine_curvature(24)
    model.mesh.refine(bore, size=1, growth=1.3)
    model.mesh.generate("Tet4")
    fine = model.mesh.sizes().smallest
    assert fine < 0.6 * 2 * math.pi * 10 / 24


def test_controls_are_checked():
    model, bore = plate()
    for options in ({}, {"distance": 5, "growth": 1.3}, {"growth": 1}):
        with pytest.raises(MeshingError):
            model.mesh.refine(bore, size=1, **options)
    for options in ({"distance": -5}, {"distance": math.nan}):
        with pytest.raises(MesherError):
            model.mesh.refine(bore, size=1, **options)
    for arguments in ((2,), (24.5,), (24, -1), (24, 1, 0.9)):
        with pytest.raises(MesherError):
            Curvature(*arguments)
    assert model.project.refinements == [] and model.project.curvature is None


def test_controls_survive_saving(tmp_path):
    model, bore = plate()
    model.mesh.refine(bore, size=1, growth=1.4)
    model.mesh.refine(bore, size=2, distance=5)
    model.mesh.refine_curvature(24, min_size=0.5, growth=1.2)
    model.save(tmp_path / "plate.mproj")
    project = Model.open(tmp_path / "plate.mproj").project
    assert project.refinements == model.project.refinements
    assert project.curvature == model.project.curvature


def test_vtu_has_the_sizes(tmp_path):
    pv = pytest.importorskip("pyvista")
    model, bore = plate()
    model.surface_group("Bore", bore)
    mesh = model.mesh.generate("Tet4")
    export(tmp_path / "plate.vtu", mesh, "vtu")
    sizes = pv.read(tmp_path / "plate.vtu").cell_data["size"]
    np.testing.assert_allclose(sizes[: mesh.n_elements], element_sizes(mesh))
    assert (sizes[mesh.n_elements :] == 0).all()
