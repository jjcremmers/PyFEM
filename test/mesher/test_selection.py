# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test selection rules, picked faces and project files."""

import json
import math
import zipfile
from pathlib import Path

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import (
    GeometryError,
    ProjectFileError,
    SelectionError,
    MesherError,
)
from pyfem.mesher.core.project import Ref
from pyfem.mesher.geometry.tessellate import tessellate

BRACKET = Path(__file__).parent / "data" / "bracket.step"


def drilled(radius=10):
    model = Model("Plate")
    block = model.box((0, 0, 0), (100, 50, 10))
    tool = model.cylinder((50, 25, -1), (0, 0, 12), radius)
    solid = model.subtract(block, tool)
    model.element_group("Solid", solid)
    model.mesh.set_size(8)
    return model, block, tool, solid


def pick(model, test):
    """Return the lasting rules of the faces whose triangles all pass a test."""
    preview = tessellate(model.project)
    rules = []
    for ref, triangles in preview.triangles.items():
        for index in np.unique(preview.face_ids[ref]):
            nodes = triangles[preview.face_ids[ref] == index]
            if test(*preview.points[np.unique(nodes)].T).all():
                rules.append(preview.faces[index].rule)
    return rules


def bore(x, y, z):
    return np.hypot(x - 50, y - 25) < 20


def test_picked_faces_follow_an_edit():
    """The exit criterion of phase 4: pick, name, edit the bore and remesh."""
    model, block, tool, _ = drilled()
    [hole] = pick(model, bore)
    [end] = pick(model, lambda x, y, z: x > 99.9)
    assert (hole.source, end.source) == (tool.ref, block.ref)
    model.node_group("Bore", hole)
    model.node_group("End", end)
    model.mesh.refine(hole, size=2, distance=10)

    for radius, length in ((10, 100), (15, 120)):
        model.edit(tool, radius=radius)
        model.edit(block, size=(length, 50, 10))
        mesh = model.mesh.generate()
        x, y, _ = mesh.nodes.T
        distance = np.hypot(x - 50, y - 25)
        for name, expected in (
            ("Bore", np.abs(distance - radius) < 1e-6),
            ("End", np.abs(x - length) < 1e-9),
        ):
            np.testing.assert_array_equal(
                mesh.node_groups[name], np.flatnonzero(expected)
            )


def test_every_face_can_be_traced():
    model, _, _, solid = drilled()
    left, right = model.partition(solid, x=50)
    moved = model.rotate(model.copy(left), (0, 0, 0), (1, 1, 0), 30)
    [plate, _] = model.import_step(BRACKET, solids=2)
    preview = tessellate(model.project)
    assert {face.solid for face in preview.faces} >= {
        left.ref,
        right.ref,
        moved.ref,
        plate.ref,
    }
    assert all(face.rule is not None for face in preview.faces)

    # A rule selects its own face, and other parts of the same original face.
    for index, face in enumerate(preview.faces):
        model.project.node_groups[f"Face{index}"] = face.rule
    selected = tessellate(model.project).selected
    for index in range(len(preview.faces)):
        rule = preview.faces[index].rule
        same = [i for i, face in enumerate(preview.faces) if face.rule == rule]
        assert selected["node_group", f"Face{index}"] == same
        # The seam of the cylinder divides one half of the hole.
        assert len(same) == 1 or preview.faces[index].kind == "Cylinder"


def test_two_holes_from_copies_are_distinguished():
    model = Model("Pattern")
    block = model.box((0, 0, 0), (40, 20, 5))
    tool = model.cylinder((10, 10, -1), (0, 0, 7), 3)
    second = model.translate(model.copy(tool), (20, 0, 0))
    model.subtract(block, tool, second)
    [first_hole] = pick(model, lambda x, y, z: np.hypot(x - 10, y - 10) < 5)
    [second_hole] = pick(model, lambda x, y, z: np.hypot(x - 30, y - 10) < 5)
    assert (first_hole.source, second_hole.source) == (tool.ref, second.ref)


def test_picked_face_is_refused_when_the_topology_changes(tmp_path):
    model = Model("Bracket")
    plate, block = model.import_step(BRACKET, solids=2)
    [face] = pick(model, lambda x, y, z: np.hypot(x - 10, y - 15) < 5)
    model.node_group("Hole", face)
    model.mesh.set_size(5)
    model.mesh.generate()

    # Give the first solid other faces than when the hole was picked.
    model.project.operations[0] = type(model.project.operations[0]).from_file(
        BRACKET, 2
    )
    rule = model.project.node_groups["Hole"]
    model.project.node_groups["Hole"] = type(rule)(
        rule.solid, rule.source, rule.index, rule.n_faces + 1
    )
    with pytest.raises(SelectionError, match="Pick it again"):
        model.mesh.generate()
    preview = tessellate(model.project)
    assert "Pick it again" in preview.problems["node_group", "Hole"]
    assert preview.selected["node_group", "Hole"] == []


def test_display_continues_with_unresolved_rules():
    model, _, _, solid = drilled()
    model.node_group("Left", solid.faces.at(x=0))
    model.node_group("Nowhere", solid.faces.at(x=5))
    preview = tessellate(model.project)
    assert list(preview.problems) == [("node_group", "Nowhere")]
    assert len(preview.selected["node_group", "Left"]) == 1


def test_combined_rules_select_edges_corners_and_solids():
    model = Model("Cube")
    cube = model.box((0, 0, 0), (1, 1, 1))
    x, y, z = (cube.faces.at(**{axis: 0}) for axis in "xyz")
    model.node_group("Edge", x & y)
    model.node_group("Corner", x & y & z)
    model.node_group("Sides", x | y)
    model.node_group("Open", x - y)
    model.node_group("Skin", cube.faces.all())
    model.node_group("Everything", cube)
    model.node_group("Inside", (cube.faces.all() | x) & y)
    model.mesh.set_divisions(3, 3, 3)
    mesh = model.mesh.generate("Hex8")
    sizes = {name: len(nodes) for name, nodes in mesh.node_groups.items()}
    assert sizes == {
        "Edge": 4,
        "Corner": 1,
        "Sides": 28,
        "Open": 12,
        "Skin": 56,
        "Everything": 64,
        "Inside": 16,
    }


def test_exterior_faces_leave_out_the_interface():
    model = Model("Bar")
    left, _ = model.partition(model.box((0, 0, 0), (2, 1, 1)), x=1)
    model.node_group("All", left.faces.all())
    model.node_group("Exterior", left.faces.exterior())
    model.node_group("Interface", left.faces.all() - left.faces.exterior())
    model.mesh.set_divisions(3, 3, 3)
    mesh = model.mesh.generate("Hex8")
    assert len(mesh.node_groups["All"]) == 56
    # The edge of the interface also belongs to the outer faces.
    assert len(mesh.node_groups["Exterior"]) == 52
    np.testing.assert_allclose(mesh.nodes[mesh.node_groups["Interface"], 0], 1)


def test_invalid_selections():
    model = Model("Cube")
    cube = model.box((0, 0, 0), (1, 1, 1))
    x = cube.faces.at(x=0)
    with pytest.raises(SelectionError, match="unions"):
        model.mesh.refine(x & cube.faces.at(y=0), size=0.1, distance=1)
    model.node_group("Empty", x & cube.faces.at(x=1))
    model.mesh.set_size(0.5)
    with pytest.raises(SelectionError, match="'Empty' is empty"):
        model.mesh.generate()


def full_model():
    """Use every kind of operation, rule and control."""
    model, _, tool, solid = drilled()
    left, right = model.partition(solid, x=50)
    spare = model.translate(model.copy(right), (0, 0, 50))
    spare = model.rotate(spare, (0, 0, 50), (0, 0, 1), 15)
    plate, block = model.import_step(BRACKET, solids=2)
    plate = model.translate(plate, (0, 0, 100))
    block = model.translate(block, (-80, 0, 105))
    model.bond(plate, block)
    model.element_group("Right", right)
    model.node_group("Bore", left.faces.inherited_from(tool))
    model.node_group("Edge", left.faces.at(x=0) & left.faces.at(z=0))
    model.node_group("Mount", plate.faces.cylindrical((0, 0, 1), 4))
    model.node_group("Outer", right.faces.exterior())
    model.node_group("Spare", spare)
    model.mesh.refine(right.faces.inherited_from(tool), size=3, distance=12)
    model.mesh.set_divisions(1, 2, 3)
    return model, tool


def test_project_file_restores_the_model(tmp_path):
    model, tool = full_model()
    path = tmp_path / "model.mproj"
    model.save(path)
    opened = Model.open(path)

    for name in (
        "name units tolerance operations bonds node_groups element_groups size "
        "refinements divisions"
    ).split():
        assert getattr(opened.project, name) == getattr(model.project, name), name
    first, second = model.mesh.generate(), opened.mesh.generate()
    np.testing.assert_array_equal(first.nodes, second.nodes)
    for name, nodes in first.node_groups.items():
        np.testing.assert_array_equal(nodes, second.node_groups[name])

    # The history can still be edited.
    solids = opened.solids
    before = opened.inspect()[solids[0]].volume
    opened.project.edit_operation(tool.ref.operation, {"radius": 15})
    change = 5 * math.pi * (15**2 - 10**2)
    assert opened.inspect()[solids[0]].volume == pytest.approx(before - change)


def test_project_file_does_not_need_the_step_file(tmp_path):
    copy = tmp_path / "part.step"
    copy.write_bytes(BRACKET.read_bytes())
    model = Model("Bracket")
    model.import_step(copy, solids=2)
    model.save(tmp_path / "model.mproj")
    copy.unlink()
    assert len(Model.open(tmp_path / "model.mproj").inspect()) == 2


def test_step_file_can_be_replaced(tmp_path):
    model = Model("Bracket")
    plate, _ = model.import_step(BRACKET, solids=2)
    revision = model.project.revision
    model.edit(plate, path=BRACKET)
    assert model.project.revision == revision + 1 and len(model.inspect()) == 2
    with pytest.raises(GeometryError, match="not found"):
        model.edit(plate, path=tmp_path / "missing.step")


def test_damaged_project_files_are_refused(tmp_path):
    good = tmp_path / "good.mproj"
    model, _, _, solid = drilled()
    model.node_group("Left", solid.faces.at(x=0))
    model.save(good)
    with zipfile.ZipFile(good) as archive:
        data = json.loads(archive.read("project.json"))

    def changed(change) -> Path:
        content = json.loads(json.dumps(data))
        change(content)
        path = tmp_path / "bad.mproj"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("project.json", json.dumps(content))
        return path

    text = tmp_path / "text.mproj"
    text.write_text("not a project")
    cases = {
        "not a valid": [
            text,
            changed(lambda d: d.pop("operations")),
        ],
    }
    for message, paths in cases.items():
        for path in paths:
            with pytest.raises(ProjectFileError, match=message):
                Model.open(path)

    for message, change in (
        ("newer version", lambda d: d.update(format=99)),
        ("must be positive", lambda d: d["operations"][1].update(radius=-1)),
        ("not a valid", lambda d: d["operations"][0].update(type="Unknown")),
        ("not a valid", lambda d: d["node_groups"].update(Left={"type": "Box"})),
        ("does not exist", lambda d: d["element_groups"].update(Solid={"ref": [9, 0]})),
        ("later operation", lambda d: d["operations"].append(d["operations"][2])),
        (
            "Invalid group",
            lambda d: d["element_groups"].update({"a b": {"ref": [0, 0]}}),
        ),
    ):
        with pytest.raises(ProjectFileError, match=message):
            Model.open(changed(change))

    with pytest.raises(OSError):
        Model.open(tmp_path / "missing.mproj")


def test_failed_save_keeps_the_existing_file(tmp_path, monkeypatch):
    model, *_ = drilled()
    path = tmp_path / "model.mproj"
    model.save(path)
    content = path.read_bytes()
    model.project.size = math.nan
    with pytest.raises(ValueError):
        model.save(path)
    assert path.read_bytes() == content
    assert [p.name for p in tmp_path.iterdir()] == ["model.mproj"]


def test_groups_can_be_removed():
    model, _, _, solid = drilled()
    model.node_group("Left", solid.faces.at(x=0))
    model.project.remove("node_group", "Left")
    model.node_group("Left", solid.faces.at(x=100))
    with pytest.raises(MesherError, match="already exists"):
        model.node_group("Left", solid.faces.at(x=0))
    assert model.solids[0].ref == Ref(2)
