# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test the quality measures, their limits and their summaries."""

from dataclasses import replace

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import MeshingError, MesherError
from pyfem.mesher.io.export import export
from pyfem.mesher.mesh.data import ElementBlock, Mesh
from pyfem.mesher.mesh.quality import (
    QualityLimits,
    element_quality,
    summarise_quality,
    validate,
)
from pyfem.mesher.mesh.topology import HEX8, TET4, TOPOLOGIES, WEDGE6

HEIGHT = np.sqrt(3) / 2
IDEAL = {
    "Tet4": [[1, 1, 1], [-1, 1, -1], [1, -1, -1], [-1, -1, 1]],
    "Hex8": HEX8.reference,
    "Wedge6": [[x, y, z] for z in (0, 1) for x, y in ((0, 0), (1, 0), (0.5, HEIGHT))],
}


def single(topology, nodes):
    connectivity = [list(range(topology.n_nodes))]
    return Mesh(np.array(nodes, dtype=float), (ElementBlock(topology, connectivity),))


def quality(topology, nodes):
    values = element_quality(single(topology, nodes))
    return [values[k][0] for k in ("scaled_jacobian", "jacobian_ratio", "aspect_ratio")]


@pytest.mark.parametrize("name", TOPOLOGIES)
def test_ideal_elements(name):
    np.testing.assert_allclose(quality(TOPOLOGIES[name], IDEAL[name]), [1, 1, 1])


@pytest.mark.parametrize("name", TOPOLOGIES)
def test_measures_do_not_depend_on_size_and_position(name):
    nodes = np.array(IDEAL[name]) + np.random.default_rng(0).uniform(
        -0.1, 0.1, np.shape(IDEAL[name])
    )
    turn, _ = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))
    turn *= np.linalg.det(turn)
    before = quality(TOPOLOGIES[name], nodes)
    after = quality(TOPOLOGIES[name], 1e-3 * nodes @ turn.T + 7)
    np.testing.assert_allclose(after, before, rtol=1e-9)
    assert before[0] < 1 and before[2] > 1


@pytest.mark.parametrize("name", TOPOLOGIES)
def test_mirrored_elements_are_not_positive(name):
    scaled, ratio, _ = quality(TOPOLOGIES[name], np.array(IDEAL[name]) * [1, 1, -1])
    np.testing.assert_allclose([scaled, ratio], [-1, -1])


def test_known_values():
    # A sheared cube: the sine of 45 degrees. Its Jacobian is constant.
    sheared = HEX8.reference @ np.array([[1, 0, 0], [1, 1, 0], [0, 0, 1.0]])
    np.testing.assert_allclose(
        quality(HEX8, sheared), [np.sqrt(0.5), 1, np.sqrt(2)], rtol=1e-12
    )
    np.testing.assert_allclose(quality(HEX8, HEX8.reference * [5, 1, 1]), [1, 1, 5])
    # Halving one side of a cube halves the Jacobian there.
    tapered = HEX8.reference.copy()
    tapered[tapered[:, 2] > 0, 0] *= 0.5
    assert quality(HEX8, tapered)[1] == pytest.approx(0.5)
    # The corner of a cube has three right angles, but is no regular Tet4.
    assert quality(TET4, TET4.reference)[2] == pytest.approx(np.sqrt(2))
    # A flat Tet4 has good edges and no volume.
    flat = [[0, 0, 0], [1, 1, 0], [1, 0, 0], [0, 1, 0]]
    assert quality(TET4, flat)[0] == pytest.approx(0)


def test_coincident_nodes_in_an_element():
    nodes = np.array(IDEAL["Wedge6"])
    nodes[1] = nodes[0]
    mesh = single(WEDGE6, nodes)
    scaled, ratio, aspect = quality(WEDGE6, nodes)
    assert scaled <= 0 and ratio <= 0 and np.isinf(aspect)
    assert not validate(mesh).ok


def cubes():
    model = Model("Cubes")
    box = model.box((0, 0, 0), (4, 1, 1))
    model.element_group("Solid", box)
    model.mesh.set_divisions(4, 1, 1)
    model.mesh.generate("Hex8")
    return model


def moved(mesh, node, vector):
    nodes = mesh.nodes.copy()
    [index] = np.flatnonzero((np.abs(nodes - node) < 1e-9).all(axis=1))
    nodes[index] += vector
    return replace(mesh, nodes=nodes)


def elements_at(mesh, x):
    centres = mesh.nodes[mesh.blocks[0].connectivity].mean(axis=1)
    return np.flatnonzero(np.abs(centres[:, 0] - x) < 0.3)


def test_validation_lists_invalid_and_poor_elements():
    mesh = cubes().mesh.data
    report = validate(mesh)
    assert report.ok and not report.warnings and len(report.poor) == 0

    # Push a corner at the end through its own element.
    wrong = moved(mesh, [4, 1, 1], [-2.5, 0, 0])
    report = validate(wrong, QualityLimits(aspect_ratio=None))
    assert "Non-positive Jacobian in 1 Hex8" in report.errors[0]
    assert report.warnings == []
    centres = mesh.nodes[mesh.blocks[0].connectivity].mean(axis=1)
    np.testing.assert_array_equal(report.poor, [centres[:, 0].argmax()])

    # A smaller move is valid, but beyond a strict limit.
    skewed = moved(mesh, [4, 1, 1], [0.5, 0, 0])
    assert validate(skewed).warnings == []
    report = validate(skewed, QualityLimits(scaled_jacobian=0.95))
    assert (
        report.ok and "Scaled Jacobian below 0.95 in 1 elements" in report.warnings[0]
    )
    np.testing.assert_array_equal(report.poor, [centres[:, 0].argmax()])


def test_poor_elements_are_sorted_from_the_worst():
    mesh = cubes().mesh.data
    mesh = moved(moved(mesh, [4, 1, 1], [0.6, 0, 0]), [0, 1, 1], [-0.3, 0, 0])
    [warning] = validate(mesh, QualityLimits(scaled_jacobian=0.97)).warnings
    [first], [last] = elements_at(mesh, 0.5), elements_at(mesh, 3.5)
    assert warning.endswith(f"worst first: {last}, {first}")


def test_limits_can_be_switched_off_and_are_checked():
    long = single(HEX8, HEX8.reference * [50, 1, 1])
    assert "Aspect ratio above 20" in validate(long).warnings[0]
    assert validate(long, QualityLimits(aspect_ratio=None)).warnings == []
    for wrong in ({"scaled_jacobian": 2}, {"jacobian_ratio": -1}, {"aspect_ratio": 0}):
        with pytest.raises(MesherError, match="limit"):
            QualityLimits(**wrong)


def test_summaries_through_the_model():
    model = cubes()
    summary = model.mesh.quality("Solid")
    assert summary["scaled_jacobian"].worst == pytest.approx(1)
    with pytest.raises(MeshingError, match="no element group"):
        model.mesh.quality("Other")
    skewed = moved(model.mesh.data, [4, 1, 1], [0.5, 0, 0])
    worst = summarise_quality(skewed)["scaled_jacobian"]
    assert [worst.worst_element] == elements_at(skewed, 3.5).tolist()
    assert worst.worst < worst.median == pytest.approx(1)


def test_vtu_has_the_quality(tmp_path):
    pv = pytest.importorskip("pyvista")
    mesh = moved(cubes().mesh.data, [4, 1, 1], [0.5, 0, 0])
    export(tmp_path / "a.vtu", mesh, "vtu")
    cells = pv.read(tmp_path / "a.vtu").cell_data
    for name, values in element_quality(mesh).items():
        np.testing.assert_allclose(cells[name], values)
