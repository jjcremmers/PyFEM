# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test that generated scripts build the same model."""

import io
import runpy
import subprocess
import sys
import zipfile
from dataclasses import fields
from pathlib import Path

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import SelectionError
from pyfem.mesher.core.project import Combined, ImportStep, PlanarFaces

STEP = Path(__file__).parent / "data" / "bracket.step"
EXAMPLES = Path(__file__).parents[2] / "examples" / "mesher"


def state(model):
    """Everything in a project that a script must reproduce."""
    names = {f.name for f in fields(model.project)} - {"revision"}
    return {name: getattr(model.project, name) for name in names}


def replay(model, path):
    written = model.save_script(path)
    text = written.read_text()
    assert max(map(len, text.splitlines())) <= 88
    return runpy.run_path(str(written))["model"], text


def assert_same_mesh(a, b):
    np.testing.assert_array_equal(a.nodes, b.nodes)
    for x, y in zip(a.blocks, b.blocks, strict=True):
        assert x.topology is y.topology
        np.testing.assert_array_equal(x.connectivity, y.connectivity)
    for kind in ("node_groups", "element_groups", "surface_groups"):
        old, new = getattr(a, kind), getattr(b, kind)
        assert list(old) == list(new)
        for name in old:
            np.testing.assert_array_equal(old[name], new[name])


def busy_model():
    """Use every operation, selection and mesh setting at least once."""
    model = Model('The "busy" one', units="cm", tolerance=1e-5)
    block = model.box((0, 0, 0), (40, 10.5, 3))
    model.node_group("Early", block.faces.at(x=0) & block.faces.at(z=0))
    model.element_group("All", block)
    tool = model.cylinder((8, 5, -1), (0, 0, 5), 1 / 3)
    drilled = model.subtract(block, tool)
    bore = drilled.faces.inherited_from(tool)
    model.surface_group("Bore", bore)
    model.mesh.refine(bore, size=0.3, growth=1.4)
    below, above = model.partition(drilled, x=20)
    sides = [below.faces.at(y=0), below.faces.at(y=10.5), below.faces.exterior()]
    model.node_group("Sides", sides[0] | sides[1] | sides[2] | below.faces.at(z=3))
    model.node_group("Rest", (above.nodes - above.faces.all()) | sides[0])
    model.mesh.set_layers(5, grading=2, solid=below)
    model.mesh.set_divisions(3, 2, 1, grading=(2, 1, 0.5), solid=above)
    turned = model.rotate(above, (0, 0, 0), (0, 0, 1), 0)
    moved = model.translate(model.copy(turned), (100, 0, -0.0))
    model.node_group("Picked", moved.faces.at(x=120))
    hole = below.faces.cylindrical((0, 0, 1), 1 / 3, count=None)
    model.mesh.refine(hole, size=0.2, distance=4)
    model.bond(below, turned)
    a = model.box((0, 50, 0), (4, 4, 4))
    b = model.box((2, 50, 0), (4, 4, 4))
    c = model.box((1, 50, 0), (4, 4, 4))
    d = model.box((1, 50, 0), (9, 4, 4))
    model.union(model.intersect(a, b, c), d)
    model.mesh.set_size(2.5)
    model.mesh.refine_curvature(12, min_size=0.1)
    model.mesh.set_divisions(4, 5, 6)
    model.mesh.set_layers(3)
    model.mesh.set_sweep_axis("y")
    return model


def test_script_restores_every_step_and_setting(tmp_path):
    model = busy_model()
    again, text = replay(model, tmp_path / "busy.py")
    assert state(again) == state(model)
    assert "generate(" not in text

    # The groups on the first box come before it is drilled.
    lines = text.splitlines()
    [early] = [i for i, line in enumerate(lines) if '"Early"' in line]
    [drill] = [i for i, line in enumerate(lines) if "model.subtract" in line]
    assert early < drill


def test_script_uses_edited_parameters(tmp_path):
    model = busy_model()
    model.project.edit_operation(1, {"radius": 0.7})
    again, _ = replay(model, tmp_path / "edited.py")
    assert again.project.operations[1].radius == 0.7
    assert state(again) == state(model)


@pytest.mark.parametrize("name", ["plate_with_hole", "layered_beam"])
def test_examples_give_the_same_mesh_from_a_script(tmp_path, name):
    model = runpy.run_path(str(EXAMPLES / f"{name}.py"))["build"]()
    again, _ = replay(model, tmp_path / "model.py")
    assert_same_mesh(again.mesh.data, model.mesh.data)
    assert state(again) == state(model)


def test_scripts_run_on_their_own(tmp_path):
    """The STEP file moves along with the script, and no display is needed."""
    model = Model("Bracket")
    first, second = model.import_step(STEP, solids=2)
    model.element_group("First", first)
    model.element_group("Second", second)
    model.mesh.set_size(20)
    model.mesh.generate("Tet4")
    model.save_script(tmp_path / "bracket.py")
    copied = tmp_path / "bracket_files" / "bracket.step"
    assert copied.read_bytes() == STEP.read_bytes()

    moved = tmp_path / "moved"
    moved.mkdir()
    for item in ("bracket.py", "bracket_files"):
        (tmp_path / item).rename(moved / item)
    with open(moved / "bracket.py", "a") as file:
        file.write("print(model.mesh.data.n_elements)\n")
    result = subprocess.run(
        [sys.executable, "moved/bracket.py"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=True,
    )
    assert int(result.stdout) == model.mesh.data.n_elements


def test_step_names_cannot_leave_the_folder(tmp_path):
    model = Model("Names")
    content = STEP.read_bytes()
    for name in ("../../evil.step", "/etc/a b.step", "evil.step", "..", "EVIL.step"):
        model.project.add_operation(ImportStep(name, content))
    work = tmp_path / "a" / "b"
    work.mkdir(parents=True)
    again, _ = replay(model, work / "names.py")
    assert len(again.project.operations) == 5
    everything = {p.relative_to(work) for p in tmp_path.rglob("*") if p.is_file()}
    assert len(everything) == 6
    assert {p.parts[0] for p in everything} == {"names.py", "names_files"}


def test_names_cannot_add_code(tmp_path):
    name = 'x"); raise SystemExit("\\'
    again, _ = replay(Model(name), tmp_path / "name.py")
    assert again.project.name == name


def test_missing_settings_leave_out_the_mesh(tmp_path):
    model = Model("Box")
    model.box((0, 0, 0), (1, 1, 1))
    for mesh_type in (("Tet4", False), ("Hex8", False), ("Wedge6", True)):
        model.project.mesh_type = mesh_type
        _, text = replay(model, tmp_path / "box.py")
        assert "# Set the size" in text and "generate(" not in text


def test_chains_of_selections_stay_flat():
    box = Model("Box").box((0, 0, 0), (1, 1, 1))
    a, b, c = (box.faces.at(x=x) for x in (0, 1, 2))
    assert a | b | c == Combined("union", (a, b, c))
    assert a - b - c == Combined("difference", (a, b, c))
    assert a - (b - c) == Combined("difference", (a, b - c))
    assert (a | b) & c == Combined("intersection", (a | b, c))
    assert isinstance(a, PlanarFaces)


def test_one_inherited_face_needs_the_number_of_faces():
    model = Model("Box")
    box = model.box((0, 0, 0), (1, 1, 1))
    with pytest.raises(SelectionError, match="number of faces"):
        box.faces.inherited_from(box, face=1)


@pytest.mark.parametrize("path", sorted(EXAMPLES.glob("*.py")), ids=lambda p: p.stem)
def test_example_runs(tmp_path, path):
    subprocess.run([sys.executable, path], cwd=tmp_path, check=True, timeout=60)
    assert list(tmp_path.glob("*.vtu"))


def test_saved_mesh_keeps_its_numbers(tmp_path):
    model = runpy.run_path(str(EXAMPLES / "layered_beam.py"))["build"]()
    model.save(tmp_path / "beam.mproj")
    again = Model.open(tmp_path / "beam.mproj")
    assert_same_mesh(again.mesh.data, model.mesh.data)
    assert again.project.mesh_type == ("Hex8", True)
    again.mesh.set_size(3)
    again.save(tmp_path / "stale.mproj")
    assert Model.open(tmp_path / "stale.mproj").mesh._mesh is None


def test_damaged_or_foreign_meshes_are_ignored(tmp_path):
    model = Model("Box")
    box = model.box((0, 0, 0), (1, 1, 1))
    model.element_group("Solid", box)
    model.mesh.set_divisions(2, 1, 1)
    model.mesh.generate("Hex8")
    model.save(tmp_path / "box.mproj")
    with zipfile.ZipFile(tmp_path / "box.mproj") as archive:
        project = archive.read("project.json")
        good = archive.read("mesh.npz")
    with np.load(io.BytesIO(good)) as arrays:
        data = dict(arrays)

    def opened(content):
        with zipfile.ZipFile(tmp_path / "new.mproj", "w") as archive:
            archive.writestr("project.json", project)
            archive.writestr("mesh.npz", content)
        return Model.open(tmp_path / "new.mproj").mesh._mesh

    def packed(**changes):
        file = io.BytesIO()
        np.savez(file, **{k: v for k, v in (data | changes).items() if v is not None})
        return file.getvalue()

    assert opened(good) is not None and opened(packed()) is not None
    half = bytearray(good)
    half[len(half) // 2] ^= 255
    for content in (
        b"nothing",
        b"",
        good[: len(good) // 2],
        bytes(half),
        packed(nodes=None),
        packed(nodes=np.array([{"a": 1}], dtype=object)),
        packed(topologies=np.array(["Hex9"])),
        packed(**{"block.0": data["block.0"] + 100}),
        packed(**{"element_groups.Solid": None}),
        packed(**{"node_groups.Other": np.array([0])}),
    ):
        assert opened(content) is None
