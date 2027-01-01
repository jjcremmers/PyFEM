# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test the geometry history: Booleans, partitions, bonds, STEP and editing."""

import math
from pathlib import Path

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import (
    GeometryError,
    MeshingError,
    SelectionError,
    MesherError,
)
from pyfem.mesher.mesh.quality import element_volumes

BRACKET = Path(__file__).parent / "data" / "bracket.step"


def volume(model, solid):
    return model.inspect()[solid].volume


def interface(mesh, first, second):
    """Return the number of faces that two element groups share."""
    owners, groups, counts = mesh.face_owners()
    touched = [
        set(groups[np.isin(owners, mesh.element_groups[name])])
        for name in (first, second)
    ]
    assert counts.max() <= 2
    return len(touched[0] & touched[1])


def nodes_at(mesh, x):
    return int((np.abs(mesh.nodes[:, 0] - x) < 1e-9).sum())


def test_booleans():
    def pair():
        model = Model("Pair")
        return model, model.box((0, 0, 0), (2, 1, 1)), model.box((1, 0, 0), (2, 1, 1))

    for name, expected in {"subtract": 1, "union": 3, "intersect": 1}.items():
        model, first, second = pair()
        result = getattr(model, name)(first, second)
        assert volume(model, result) == pytest.approx(expected), name
        assert list(model.inspect()) == [result]


def test_transformations():
    model = Model("Move")
    box = model.box((0, 0, 0), (4, 2, 1))
    twin = model.copy(box)
    turned = model.rotate(twin, origin=(0, 0, 0), axis=(0, 0, 1), angle=90)
    moved = model.translate(turned, (10, 0, 0))

    info = model.inspect()
    assert set(info) == {box, moved}
    np.testing.assert_allclose(info[moved].lower, (8, 0, 0), atol=1e-6)
    np.testing.assert_allclose(info[moved].upper, (10, 4, 1), atol=1e-6)


def test_drill_several_copies_of_a_tool():
    model = Model("Pattern")
    block = model.box((0, 0, 0), (40, 20, 5))
    tool = model.cylinder((10, 10, -1), (0, 0, 7), 3)
    second = model.translate(model.copy(tool), (20, 0, 0))
    drilled = model.subtract(block, tool, second)
    model.edit(tool, radius=4)
    exact = 5 * (800 - 2 * math.pi * 16)
    assert volume(model, drilled) == pytest.approx(exact)


def two_regions(x=50.0):
    """A plate with a hole that the partition plane cuts through."""
    model = Model("Regions")
    block = model.box((0, 0, 0), (100, 50, 10))
    tool = model.cylinder((50, 25, -1), (0, 0, 12), 10)
    solid = model.subtract(block, tool)
    model.node_group("Ends", solid.faces.at(x=0))
    model.node_group("Bore", solid.faces.inherited_from(tool))
    left, right = model.partition(solid, x=x)
    model.element_group("LeftHalf", left)
    model.element_group("RightHalf", right)
    model.node_group("Interface", left.faces.at(x=x))
    model.mesh.set_size(6)
    return model, tool, (left, right)


def test_partition_gives_a_conforming_interface():
    model, _, (left, right) = two_regions()
    info = model.inspect()
    exact = 5 * (5000 - math.pi * 100)
    assert info[left].volume == pytest.approx(exact)
    assert info[right].volume == pytest.approx(exact)

    mesh = model.mesh.generate()
    assert not model.mesh.validate(raise_on_error=True).warnings
    assert interface(mesh, "LeftHalf", "RightHalf") > 10
    np.testing.assert_array_equal(
        mesh.node_groups["Interface"],
        np.flatnonzero(np.abs(mesh.nodes[:, 0] - 50) < 1e-9),
    )
    groups = mesh.element_groups
    assert len(groups["LeftHalf"]) + len(groups["RightHalf"]) == mesh.n_elements
    centres = mesh.nodes[mesh.blocks[0].connectivity].mean(axis=1)[:, 0]
    assert (centres[groups["LeftHalf"]] < 50).all()
    assert (centres[groups["RightHalf"]] > 50).all()


def test_edit_of_a_cut_updates_the_whole_model():
    model, tool, (left, _) = two_regions()
    model.mesh.generate()
    model.edit(tool, radius=15)
    with pytest.raises(MeshingError, match="has changed"):
        _ = model.mesh.data

    assert volume(model, left) == pytest.approx(5 * (5000 - math.pi * 225))
    mesh = model.mesh.generate()
    distance = np.hypot(mesh.nodes[:, 0] - 50, mesh.nodes[:, 1] - 25)
    np.testing.assert_array_equal(
        mesh.node_groups["Bore"], np.flatnonzero(np.abs(distance - 15) < 1e-6)
    )
    assert interface(mesh, "LeftHalf", "RightHalf") > 5


def test_partition_can_be_moved_and_cut_afterwards():
    model = Model("Bar")
    bar = model.box((0, 0, 0), (10, 2, 2))
    left, right = model.partition(bar, x=5)
    # The cut reaches the interface on one side only.
    notch = model.box((4, 0, 1), (1, 2, 1))
    notched = model.subtract(left, notch)
    model.element_group("A", notched)
    model.element_group("B", right)
    model.mesh.set_size(0.7)
    mesh = model.mesh.generate()
    volumes = element_volumes(mesh)
    assert volumes[mesh.element_groups["A"]].sum() == pytest.approx(18)
    assert volumes[mesh.element_groups["B"]].sum() == pytest.approx(20)
    assert interface(mesh, "A", "B") > 0
    assert not model.mesh.validate().warnings

    model.edit(right, x=6)
    assert volume(model, right) == pytest.approx(16)


def test_nested_partitions_stay_connected():
    model = Model("Bar")
    first, rest = model.partition(model.box((0, 0, 0), (3, 1, 1)), x=1)
    second, third = model.partition(rest, x=2)
    for name, solid in zip("ABC", (first, second, third), strict=True):
        model.element_group(name, solid)
    model.mesh.set_divisions(2, 2, 2)
    mesh = model.mesh.generate("Hex8")
    assert (mesh.n_elements, mesh.n_nodes) == (24, 63)
    assert interface(mesh, "A", "B") == interface(mesh, "B", "C") == 4
    assert interface(mesh, "A", "C") == 0


@pytest.mark.parametrize("bonded", [True, False])
def test_touching_solids_only_share_nodes_when_bonded(bonded):
    model = Model("Blocks")
    first = model.box((0, 0, 0), (1, 1, 1))
    second = model.box((1, 0, 0), (1, 1, 1))
    model.element_group("A", first)
    model.element_group("B", second)
    if bonded:
        model.bond(first, second)
    model.mesh.set_divisions(2, 2, 2)
    mesh = model.mesh.generate("Hex8")
    assert nodes_at(mesh, 1) == (9 if bonded else 18)
    assert interface(mesh, "A", "B") == (4 if bonded else 0)
    assert bool(model.mesh.validate().warnings) is not bonded


@pytest.mark.parametrize(("x", "message"), [(2, "do not share"), (0.5, "overlap")])
def test_invalid_bonds(x, message):
    model = Model("Blocks")
    first = model.box((0, 0, 0), (1, 1, 1))
    model.bond(first, model.box((x, 0, 0), (1, 1, 1)))
    with pytest.raises(GeometryError, match=message):
        model.inspect()


def test_inherited_faces_ignore_flush_faces():
    """The caps of the tool lie in the planes of the plate's own faces."""
    model = Model("Flush")
    block = model.box((0, 0, 0), (20, 20, 4))
    tool = model.cylinder((10, 10, 0), (0, 0, 4), 3)
    solid = model.subtract(block, tool)
    model.node_group("Bore", solid.faces.inherited_from(tool))
    model.mesh.set_size(3)
    mesh = model.mesh.generate()
    nodes = mesh.nodes[mesh.node_groups["Bore"]]
    np.testing.assert_allclose(np.hypot(*(nodes[:, :2] - 10).T), 3, atol=1e-6)


def test_inherited_faces_include_the_floor_of_a_blind_hole():
    model = Model("Blind")
    block = model.box((0, 0, 0), (20, 20, 6))
    tool = model.box((5, 5, 2), (4, 4, 10))
    solid = model.subtract(block, tool)
    model.node_group("Pocket", solid.faces.inherited_from(tool))
    model.mesh.set_size(2)
    mesh = model.mesh.generate()
    x, y, z = mesh.nodes[mesh.node_groups["Pocket"]].T
    assert z.min() == pytest.approx(2) and z.max() == pytest.approx(6)
    assert ((np.abs(x - 7) < 2) & (np.abs(y - 7) < 2) & (z < 2.01)).any()


@pytest.mark.parametrize(
    ("units", "scale"),
    [("mm", 1), ("cm", 0.1), ("m", 1e-3), ("um", 1e3), ("in", 1 / 25.4)],
)
def test_step_import_converts_units(units, scale):
    model = Model("Bracket", units=units)
    plate, _ = model.import_step(BRACKET, solids=2)
    info = model.inspect()[plate]
    exact = 5 * (1200 - math.pi * 16)
    assert info.volume == pytest.approx(exact * scale**3)
    np.testing.assert_allclose(info.upper, np.array([40, 30, 5]) * scale, rtol=1e-3)


def test_imported_solid_can_be_cut_named_and_meshed():
    model = Model("Bracket")
    plate, block = model.import_step(BRACKET, solids=2)
    drill = model.cylinder((30, 15, -1), (0, 0, 7), 3)
    plate = model.subtract(plate, drill)
    model.element_group("Plate", plate)
    model.element_group("Block", block)
    model.node_group("Mounting", plate.faces.cylindrical((0, 0, 1), 4))
    new = plate.faces.inherited_from(drill)
    model.node_group("Drilled", new)
    model.mesh.set_size(4)
    model.mesh.refine(new, size=1, distance=5)
    mesh = model.mesh.generate()
    exact = 5 * (1200 - math.pi * 25)
    volumes = element_volumes(mesh)
    assert volumes[mesh.element_groups["Plate"]].sum() == pytest.approx(exact, rel=5e-3)
    assert len(mesh.node_groups["Drilled"]) > len(mesh.node_groups["Mounting"])


def test_step_errors(tmp_path):
    model = Model("Bracket")
    model.import_step(BRACKET)
    with pytest.raises(GeometryError, match="contains 2 closed solids"):
        model.inspect()
    with pytest.raises(GeometryError, match="not found"):
        Model("Missing").import_step(tmp_path / "missing.step")

    broken = tmp_path / "broken.step"
    broken.write_text("not a STEP file")
    model = Model("Broken")
    model.import_step(broken)
    with pytest.raises(GeometryError):
        model.inspect()


def test_groups_on_a_used_tool_are_reported():
    def drilled():
        model = Model("Plate")
        block = model.box((0, 0, 0), (10, 10, 2))
        tool = model.cylinder((5, 5, -1), (0, 0, 4), 2)
        model.mesh.set_size(3)
        return model, block, tool

    model, block, tool = drilled()
    model.element_group("Tool", tool)
    model.subtract(block, tool)
    with pytest.raises(MeshingError, match="used as a tool"):
        model.mesh.generate()

    model, block, tool = drilled()
    model.node_group("Tool", tool.faces.at(z=-1))
    model.subtract(block, tool)
    with pytest.raises(GeometryError, match="used as a tool"):
        model.mesh.generate()


def test_invalid_edits_leave_the_model_unchanged():
    model, tool, (left, _) = two_regions()
    revision = model.project.revision
    for solid, change in (
        (tool, {"radius": -1}),
        (tool, {"size": 1}),
        (tool, {}),
        (left, {"x": math.nan}),
    ):
        with pytest.raises(MesherError):
            model.edit(solid, **change)
    assert model.project.revision == revision
    assert volume(model, left) > 0


def test_impossible_geometry():
    model = Model("Outside")
    box = model.box((0, 0, 0), (1, 1, 1))
    low, _ = model.partition(box, x=0.5)
    model.edit(low, x=3)
    with pytest.raises(GeometryError, match="does not cut"):
        model.inspect()

    model = Model("Nothing")
    model.subtract(model.box((0, 0, 0), (1, 1, 1)), model.box((-1, -1, -1), (3, 3, 3)))
    with pytest.raises(GeometryError, match="is empty"):
        model.inspect()

    with pytest.raises(MesherError, match="units"):
        Model("Units", units="furlong")

    model = Model("Unresolved")
    first = model.box((0, 0, 0), (1, 1, 1))
    far = model.box((5, 0, 0), (1, 1, 1))
    model.node_group("Wrong", first.faces.inherited_from(far))
    with pytest.raises(SelectionError, match="No face"):
        model.inspect()
