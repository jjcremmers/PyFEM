# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test surface groups from the selection to the exported files."""

import json
import zipfile

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import ExportError, GeometryError, SelectionError, MesherError
from pyfem.mesher.io.export import export
from pyfem.mesher.mesh.data import Mesh
from pyfem.mesher.mesh.quality import validate


def area_vector(mesh, name):
    """Return the sum of the outward area vectors of a surface group."""
    total = np.zeros(3)
    for nodes in mesh.surface_faces(name):
        points = mesh.nodes[nodes]
        for i in range(1, len(nodes) - 1):
            total += np.cross(points[i] - points[0], points[i + 1] - points[0]) / 2
    return total


def cube():
    model = Model("Cube")
    box = model.box((0, 0, 0), (4, 3, 2))
    model.element_group("Solid", box)
    model.mesh.set_divisions(4, 3, 2)
    model.mesh.set_size(1)
    return model, box


@pytest.mark.parametrize("element, corners", [("Hex8", 4), ("Tet4", 3)])
def test_normals_point_out_on_every_side(element, corners):
    model, box = cube()
    for axis, size in zip("xyz", (4, 3, 2), strict=True):
        model.surface_group(f"{axis}0", box.faces.at(**{axis: 0}))
        model.surface_group(f"{axis}1", box.faces.at(**{axis: size}))
    mesh = model.mesh.generate(element)

    assert validate(mesh).errors == []
    for i, area in enumerate((6, 8, 12)):
        for side, sign in ((0, -1), (1, 1)):
            name = f"{'xyz'[i]}{side}"
            expected = np.zeros(3)
            expected[i] = sign * area
            np.testing.assert_allclose(area_vector(mesh, name), expected, atol=1e-9)
            assert {len(f) for f in mesh.surface_faces(name)} == {corners}


def test_curved_surface_and_union():
    model = Model("Plate")
    tool = model.cylinder((50, 25, -1), (0, 0, 12), 10)
    solid = model.subtract(model.box((0, 0, 0), (100, 50, 10)), tool)
    bore = solid.faces.inherited_from(tool)
    model.surface_group("Bore", bore)
    model.surface_group("Ends", solid.faces.at(x=0) | solid.faces.at(x=100))
    model.node_group("Bore", bore)
    model.mesh.set_size(6)
    mesh = model.mesh.generate("Tet4")

    used = np.unique(mesh.surface_faces("Bore"))
    np.testing.assert_array_equal(used, mesh.node_groups["Bore"])
    centres = np.array([mesh.nodes[f].mean(axis=0) for f in mesh.surface_faces("Bore")])
    np.testing.assert_allclose(np.hypot(*(centres[:, :2] - [50, 25]).T), 10, atol=1)
    np.testing.assert_allclose(area_vector(mesh, "Ends"), 0, atol=1e-9)
    assert len(mesh.surface_faces("Ends")) > 10


@pytest.mark.parametrize("element", ["Hex8", "Tet4"])
def test_interface_normal_follows_the_selected_solid(element):
    model = Model("Bar")
    left, right = model.partition(model.box((0, 0, 0), (2, 1, 1)), x=1)
    model.surface_group("FromLeft", left.faces.at(x=1))
    model.surface_group("FromRight", right.faces.at(x=1))
    model.mesh.set_size(0.5)
    model.mesh.set_divisions(2, 2, 2)
    mesh = model.mesh.generate(element)

    np.testing.assert_allclose(area_vector(mesh, "FromLeft"), [1, 0, 0], atol=1e-12)
    np.testing.assert_allclose(area_vector(mesh, "FromRight"), [-1, 0, 0], atol=1e-12)


def elements_of(path):
    lines = path.read_text().split("<Elements>")[1].split("</Elements>")[0]
    return [line.split() for line in lines.strip().splitlines()]


def test_exported_as_elements(tmp_path):
    model, box = cube()
    model.surface_group("Top", box.faces.at(z=2))
    model.surface_group("Again", box.faces.at(z=2))
    mesh = model.mesh.generate("Hex8")
    faces = mesh.surface_faces("Top")

    summary = export(tmp_path / "a.dat", mesh, "dawn")
    assert (summary.elements, summary.surface_groups) == (24, {"Top": 12, "Again": 12})
    rows = elements_of(tmp_path / "a.dat")
    assert [int(row[0]) for row in rows] == list(range(48))
    assert [list(map(int, row[1:-1])) for row in rows[24:36]] == faces
    text = (tmp_path / "a.dat").read_text()
    group = text.split('<ElementGroup name = "Again">')[1].split("}")[0]
    assert [int(i) for i in group.split("{")[1].split()] == list(range(36, 48))

    export(tmp_path / "b.dat", mesh, "pyfem")
    rows = elements_of(tmp_path / "b.dat")
    assert [row[1] for row in rows] == ["'Solid'"] * 24 + ["'Top'"] * 12 + [
        "'Again'"
    ] * 12
    assert [list(map(int, row[2:-1])) for row in rows[24:36]] == faces


def test_vtu_has_surface_cells(tmp_path):
    pv = pytest.importorskip("pyvista")
    model, box = cube()
    model.surface_group("Top", box.faces.at(z=2))
    export(tmp_path / "a.vtu", model.mesh.generate("Hex8"), "vtu")
    grid = pv.read(tmp_path / "a.vtu")
    names = [name for name in grid.cell_data if "Top" in name]
    assert grid.n_cells == 36 and len(names) == 1
    cells = grid.extract_cells(np.flatnonzero(grid.cell_data[names[0]]))
    assert cells.n_cells == 12 and cells.bounds[4] == cells.bounds[5] == 2


def test_pyfem_refuses_triangles(tmp_path):
    model, box = cube()
    model.surface_group("Top", box.faces.at(z=2))
    mesh = model.mesh.generate("Tet4")
    with pytest.raises(ExportError, match="3-node"):
        export(tmp_path / "a.dat", mesh, "pyfem")
    assert not (tmp_path / "a.dat").exists()


def test_dawn_needs_a_group_for_the_volume(tmp_path):
    model = Model("Cube")
    box = model.box((0, 0, 0), (1, 1, 1))
    model.surface_group("Top", box.faces.at(z=1))
    model.mesh.set_divisions(1, 1, 1)
    with pytest.raises(ExportError, match="have none"):
        export(tmp_path / "a.dat", model.mesh.generate("Hex8"), "dawn")


def test_names_and_selections_are_checked():
    model, box = cube()
    with pytest.raises(MesherError):
        model.surface_group("Solid", box.faces.at(z=2))
    model.surface_group("Top", box.faces.at(z=2))
    with pytest.raises(MesherError):
        model.element_group("Top", box)
    with pytest.raises(MesherError):
        model.surface_group("Edge", box.faces.at(z=2) & box.faces.at(x=0))
    model.surface_group("Gone", box.faces.at(z=9))
    with pytest.raises((SelectionError, GeometryError)):
        model.mesh.generate("Hex8")


def test_wrong_surfaces_are_reported():
    model, box = cube()
    mesh = model.mesh.generate("Hex8")
    for rows, text in (([[24, 0]], "elements"), ([[0, 6]], "faces"), ([], "empty")):
        wrong = Mesh(
            mesh.nodes,
            mesh.blocks,
            {},
            {},
            surface_groups={"Top": np.array(rows, dtype=int)},
        )
        assert any(text in error for error in validate(wrong).errors)


def test_save_open_and_older_files(tmp_path):
    model, box = cube()
    model.surface_group("Top", box.faces.at(z=2))
    path = tmp_path / "cube.mproj"
    model.save(path)
    assert Model.open(path).project.surface_groups == model.project.surface_groups

    with zipfile.ZipFile(path) as file:
        data = json.loads(file.read("project.json"))
    del data["surface_groups"]
    data["format"] = 1
    with zipfile.ZipFile(path, "w") as file:
        file.writestr("project.json", json.dumps(data))
    assert Model.open(path).project.surface_groups == {}
