# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test structured and swept meshes, and what happens when they do not fit."""

import json
import math
import zipfile

import numpy as np
import pytest

from pyfem.mesher import Model
from pyfem.mesher.core.errors import ExportError, MeshingError
from pyfem.mesher.io.export import export
from pyfem.mesher.mesh.quality import element_volumes, validate
from pyfem.mesher.mesh.sizes import element_sizes
from pyfem.mesher.mesh.topology import TOPOLOGIES

SWEPT = ["Hex8", "Wedge6"]


def levels(mesh, nodes=slice(None), axis=2):
    return np.unique(mesh.nodes[nodes][:, axis].round(9))


def plate(radius=10.0):
    model = Model("Plate")
    tool = model.cylinder((50, 25, -1), (0, 0, 12), radius)
    solid = model.subtract(model.box((0, 0, 0), (100, 50, 10)), tool)
    model.element_group("Solid", solid)
    model.mesh.set_size(8)
    return model, solid, tool


def test_wedge_reference_element():
    wedge = TOPOLOGIES["Wedge6"]
    # The gradients of a linear field through the nodes are exact.
    field = wedge.reference @ [2.0, -3.0, 5.0] + 1
    for xi in wedge.points:
        np.testing.assert_allclose(field @ wedge.gradients(xi), [2, -3, 5])
        np.testing.assert_allclose(wedge.gradients(xi).sum(axis=0), 0, atol=1e-15)
    assert wedge.weights.sum() == pytest.approx(1)
    centre = wedge.reference.mean(axis=0)
    for face in wedge.faces:
        a, b, c = wedge.reference[list(face[:3])]
        assert np.cross(b - a, c - a) @ (a - centre) > 0


@pytest.mark.parametrize("element", SWEPT)
def test_layered_beam(element):
    """Layer counts, thicknesses, regions and shared interfaces."""
    model = Model("Beam")
    beam = model.box((0, 0, 0), (20, 4, 3))
    lower, rest = model.partition(beam, z=0.5)
    middle, upper = model.partition(rest, z=2)
    plies = {"Lower": (lower, 0, 0.5, 2), "Middle": (middle, 0.5, 2, 3)}
    plies["Upper"] = (upper, 2, 3, 1)
    for name, (solid, _, _, count) in plies.items():
        model.element_group(name, solid)
        model.mesh.set_layers(count, solid=solid)
    model.surface_group("Up", lower.faces.at(z=0.5))
    model.surface_group("Down", middle.faces.at(z=0.5))
    model.node_group("Interface", lower.faces.at(z=0.5))
    model.mesh.set_size(1)
    mesh = model.mesh.generate(element, swept=True)

    report = validate(mesh)
    assert report.errors == [] and report.warnings == []
    assert report.volume == pytest.approx(240)
    volumes = element_volumes(mesh)
    per_layer = mesh.n_elements // 6
    for name, (_, low, high, count) in plies.items():
        ids = mesh.element_groups[name]
        assert len(ids) == count * per_layer
        assert volumes[ids].sum() == pytest.approx(80 * (high - low))
        nodes = np.unique(mesh.blocks[0].connectivity[ids])
        np.testing.assert_allclose(
            levels(mesh, nodes), np.linspace(low, high, count + 1)
        )
    # The plies share all nodes, and no face inside belongs to one element only.
    assert mesh.n_nodes % 7 == 0
    assert len(mesh.node_groups["Interface"]) == mesh.n_nodes // 7
    assert {frozenset(f) for f in mesh.surface_faces("Up")} == {
        frozenset(f) for f in mesh.surface_faces("Down")
    }
    for name, sign in (("Up", 1), ("Down", -1)):
        for a, b, c, *_ in mesh.surface_faces(name):
            x = mesh.nodes
            assert sign * np.cross(x[b] - x[a], x[c] - x[a])[2] > 0


@pytest.mark.parametrize("element", SWEPT)
def test_plate_with_hole(element):
    model, solid, tool = plate()
    model.mesh.refine(solid.faces.inherited_from(tool), size=1.5, growth=1.3)
    model.mesh.set_layers(4, grading=3)
    model.node_group("Bore", solid.faces.inherited_from(tool))
    model.node_group("Left", solid.faces.at(x=0))
    model.surface_group("Bore", solid.faces.inherited_from(tool))
    mesh = model.mesh.generate(element, swept=True)

    assert validate(mesh).errors == []
    assert validate(mesh).volume == pytest.approx(50000 - 1000 * math.pi, rel=2e-3)
    heights = np.diff(levels(mesh))
    assert len(heights) == 4 and heights[-1] / heights[0] == pytest.approx(3)
    x, y, _ = mesh.nodes.T
    on_bore = np.abs(np.hypot(x - 50, y - 25) - 10) < 1e-6
    np.testing.assert_array_equal(mesh.node_groups["Bore"], np.flatnonzero(on_bore))
    np.testing.assert_array_equal(mesh.node_groups["Left"], np.flatnonzero(x < 1e-9))
    faces = mesh.surface_faces("Bore")
    assert {len(face) for face in faces} == {4}
    np.testing.assert_array_equal(np.unique(faces), mesh.node_groups["Bore"])
    for a, b, c, _ in faces:
        normal = np.cross(mesh.nodes[b] - mesh.nodes[a], mesh.nodes[c] - mesh.nodes[a])
        # Out of the solid is towards the axis of the hole.
        assert normal[:2] @ (mesh.nodes[a][:2] - [50, 25]) < 0

    centres = mesh.nodes[mesh.blocks[0].connectivity].mean(axis=1)
    distance = np.hypot(centres[:, 0] - 50, centres[:, 1] - 25) - 10
    sizes = element_sizes(mesh)
    assert np.median(sizes[distance < 2]) < 0.5 * np.median(sizes[distance > 20])


def test_curvature_refines_a_swept_mesh():
    model, solid, tool = plate()
    model.mesh.refine_curvature(24, min_size=0.5)
    model.mesh.set_layers(1)
    model.node_group("Bore", solid.faces.inherited_from(tool))
    mesh = model.mesh.generate("Wedge6")
    assert len(mesh.node_groups["Bore"]) / 2 == pytest.approx(24, abs=1)


@pytest.mark.parametrize("axis", ["x", "y", "z"])
@pytest.mark.parametrize("element", SWEPT)
def test_sweep_along_every_axis(element, axis):
    index = "xyz".index(axis)
    direction = np.eye(3)[index]
    model = Model("Tube")
    outer = model.cylinder((0, 0, 0), 5 * direction, 3)
    tube = model.subtract(outer, model.cylinder(-direction, 7 * direction, 2))
    model.node_group("Start", tube.faces.at(**{axis: 0}))
    model.mesh.set_size(0.5)
    model.mesh.set_layers(3, grading=0.5)
    model.mesh.set_sweep_axis(axis)
    mesh = model.mesh.generate(element, swept=True)
    assert validate(mesh).errors == []
    assert validate(mesh).volume == pytest.approx(25 * math.pi, rel=2e-2)
    heights = np.diff(levels(mesh, axis=index))
    assert heights[-1] / heights[0] == pytest.approx(0.5)
    assert len(mesh.node_groups["Start"]) == mesh.n_nodes // 4


def test_regions_side_by_side_and_a_smaller_block_on_top():
    model, solid, tool = plate()
    left, right = model.partition(solid, x=50)
    top = model.box((20, 5, 10), (60, 30, 5))
    model.bond(left, right, top)
    model.element_group("Top", top)
    model.node_group("Under", top.faces.at(z=10))
    model.mesh.set_layers(2)
    model.mesh.set_layers(3, solid=top)
    for element in SWEPT:
        mesh = model.mesh.generate(element, swept=True)
        report = validate(mesh)
        assert report.errors == []
        # Irregular hexahedra can be poor, but no nodes are left unjoined.
        assert not any("share coordinates" in text for text in report.warnings)
        assert report.volume == pytest.approx(59000 - 1000 * math.pi, rel=1e-2)
        under = mesh.nodes[mesh.node_groups["Under"]]
        assert (under[:, 2] == 10).all()
        # Faces between two elements exist everywhere below the block.
        owners, groups, counts = mesh.face_owners()
        in_top = np.isin(owners, mesh.element_groups["Top"])
        shared = counts[groups] == 2
        joint = np.intersect1d(groups[in_top & shared], groups[~in_top & shared])
        assert len(joint) > 20


@pytest.mark.parametrize("size", [3, 5, 8, 12])
def test_swept_hexahedra_never_leave_wedges(size):
    """Narrow regions are hard to divide into quadrilaterals only."""
    model, solid, tool = plate()
    left, right = model.partition(solid, x=47)
    top = model.box((20, 5, 10), (60, 30, 5))
    model.bond(left, right, top)
    model.mesh.set_size(size)
    model.mesh.set_layers(1)
    mesh = model.mesh.generate("Hex8", swept=True)
    assert validate(mesh).errors == []
    # The chords of a coarse bore add to the volume.
    assert validate(mesh).volume == pytest.approx(59000 - 1000 * math.pi, rel=1e-2)


def test_solids_that_are_not_bonded_stay_separate():
    model = Model("Stack")
    for z in (0, 1):
        model.box((0, 0, z), (4, 4, 1))
    model.mesh.set_size(1)
    model.mesh.set_layers(2)
    mesh = model.mesh.generate("Hex8", swept=True)
    report = validate(mesh)
    assert report.errors == [] and "share coordinates" in report.warnings[0]


def test_neighbours_need_matching_layers():
    model = Model("Bar")
    left, right = model.partition(model.box((0, 0, 0), (4, 1, 1)), x=2)
    model.mesh.set_size(0.5)
    with pytest.raises(MeshingError, match="number of layers"):
        model.mesh.generate("Wedge6")
    model.mesh.set_layers(3)
    model.mesh.set_layers(5, solid=right)
    with pytest.raises(MeshingError, match="have 3 and 5 layers"):
        model.mesh.generate("Wedge6")
    model.mesh.set_layers(3, grading=2, solid=right)
    with pytest.raises(MeshingError, match="different height"):
        model.mesh.generate("Wedge6")
    model.mesh.set_layers(3, grading=2, solid=left)
    assert validate(model.mesh.generate("Wedge6")).errors == []


def test_layers_must_meet_where_a_neighbour_ends():
    model = Model("Step")
    tall = model.box((0, 0, 0), (2, 1, 2))
    low = model.box((2, 0, 0), (2, 1, 1))
    model.bond(tall, low)
    model.mesh.set_size(0.5)
    model.mesh.set_layers(3)
    with pytest.raises(MeshingError, match="layer boundary at 0 and 1"):
        model.mesh.generate("Hex8", swept=True)
    model.mesh.set_layers(4)
    model.mesh.set_layers(2, solid=low)
    mesh = model.mesh.generate("Hex8", swept=True)
    assert validate(mesh).errors == [] and validate(mesh).warnings == []


def test_solids_that_cannot_be_swept():
    def attempt(make, reason):
        model = Model("Solid")
        make(model)
        model.mesh.set_size(1)
        model.mesh.set_layers(2)
        with pytest.raises(MeshingError, match=reason):
            model.mesh.generate("Wedge6")

    def step(model):
        box = model.box((0, 0, 0), (4, 4, 4))
        model.subtract(box, model.box((2, 0, 2), (4, 4, 4)))

    def lying(model):
        model.cylinder((0, 0, 0), (5, 0, 0), 2)

    def cavity(model):
        box = model.box((0, 0, 0), (4, 4, 4))
        model.subtract(box, model.cylinder((-1, 2, 2), (6, 0, 0), 1))

    def tilted(model):
        model.rotate(model.box((0, 0, 0), (4, 4, 4)), (0, 0, 0), (1, 0, 0), 20)

    attempt(step, "z = 2. Partition")
    attempt(lying, "no flat ends")
    attempt(cavity, "not constant")
    attempt(tilted, "no flat ends")


def test_a_step_can_be_swept_after_partitioning():
    model = Model("Step")
    box = model.box((0, 0, 0), (4, 4, 4))
    solid = model.subtract(box, model.box((2, 0, 2), (4, 4, 4)))
    model.partition(solid, z=2)
    model.mesh.set_size(1)
    model.mesh.set_layers(2)
    mesh = model.mesh.generate("Hex8", swept=True)
    assert validate(mesh).errors == []
    assert validate(mesh).volume == pytest.approx(48)


def test_structured_divisions_per_solid():
    model = Model("Bar")
    left, right = model.partition(model.box((0, 0, 0), (4, 1, 1)), x=1)
    model.element_group("Left", left)
    model.element_group("Right", right)
    model.mesh.set_divisions(2, 3, 2)
    model.mesh.set_divisions(5, 3, 2, grading=(4, 1, 1), solid=right)
    mesh = model.mesh.generate("Hex8")
    assert validate(mesh).errors == [] and validate(mesh).warnings == []
    assert len(mesh.element_groups["Left"]) == 12
    assert len(mesh.element_groups["Right"]) == 30
    lengths = np.diff(levels(mesh, axis=0))
    np.testing.assert_allclose(lengths[:2], 0.5)
    np.testing.assert_allclose(lengths[3:] / lengths[2:-1], 4 ** (1 / 4))

    model.mesh.set_divisions(5, 4, 2, solid=right)
    with pytest.raises(MeshingError, match="along y but have .* divisions"):
        model.mesh.generate("Hex8")
    model.mesh.set_divisions(5, 3, 2, grading=(1, 2, 1), solid=right)
    with pytest.raises(MeshingError, match="along y but have a grading"):
        model.mesh.generate("Hex8")


def test_structured_grading_follows_the_positive_axes():
    model = Model("Box")
    model.box((0, 0, 0), (1, 1, 1))
    model.mesh.set_divisions(4, 3, 2, grading=(3, 1 / 3, 2))
    mesh = model.mesh.generate("Hex8")
    assert mesh.n_elements == 24 and mesh.n_nodes == 60
    for axis, ratio in enumerate((3, 1 / 3, 2)):
        lengths = np.diff(levels(mesh, axis=axis))
        assert lengths[-1] / lengths[0] == pytest.approx(ratio)


def test_boxes_must_share_whole_faces():
    model = Model("Boxes")
    model.bond(model.box((0, 0, 0), (2, 1, 1)), model.box((2, 0, 0), (1, 1, 2)))
    model.mesh.set_divisions(2, 2, 2)
    with pytest.raises(MeshingError, match="share whole faces"):
        model.mesh.generate("Hex8")


def test_settings_follow_a_solid_through_later_steps():
    model = Model("Bar")
    bar = model.box((0, 0, 0), (4, 1, 1))
    model.mesh.set_layers(1)
    model.mesh.set_layers(3, solid=bar)
    left, right = model.partition(bar, z=0.5)
    model.mesh.set_layers(2, solid=right)
    project = model.project
    assert project.layers_of(left.ref).count == 3
    assert project.layers_of(right.ref).count == 2
    project.remove("layers", bar.ref)
    assert project.layers_of(left.ref).count == 1


def test_wrong_settings_are_refused():
    model = Model("Box")
    model.box((0, 0, 0), (1, 1, 1))
    for call in (
        lambda: model.mesh.set_layers(0),
        lambda: model.mesh.set_layers(1.5),
        lambda: model.mesh.set_layers(2, grading=0),
        lambda: model.mesh.set_sweep_axis("w"),
        lambda: model.mesh.set_divisions(2, 2, 2, grading=(1, 1, -1)),
        lambda: model.mesh.generate("Tet4", swept=True),
    ):
        with pytest.raises(MeshingError):
            call()


def test_settings_survive_saving(tmp_path):
    model = Model("Bar")
    left, right = model.partition(model.box((0, 0, 0), (4, 1, 1)), x=1)
    model.mesh.set_divisions(2, 3, 2, grading=(1, 2, 1))
    model.mesh.set_divisions(4, 3, 2, solid=right)
    model.mesh.set_layers(3)
    model.mesh.set_layers(4, grading=2, solid=left)
    model.mesh.set_sweep_axis("x")
    path = tmp_path / "bar.mproj"
    model.save(path)
    opened = Model.open(path).project
    for name in ("grid", "layers", "sweep_axis", "local_grids", "local_layers"):
        assert getattr(opened, name) == getattr(model.project, name), name

    # Before format 4 there were only divisions.
    with zipfile.ZipFile(path) as file:
        data = json.loads(file.read("project.json"))
    for name in ("grid", "layers", "sweep_axis", "local_grids", "local_layers"):
        del data[name]
    data.update(format=3, divisions=[4, 3, 2])
    with zipfile.ZipFile(path, "w") as file:
        file.writestr("project.json", json.dumps(data))
    assert Model.open(path).project.divisions == (4, 3, 2)


def wedges():
    model = Model("Box")
    box = model.box((0, 0, 0), (1, 1, 1))
    model.element_group("Solid", box)
    model.mesh.set_size(0.5)
    model.mesh.set_layers(2)
    return model, box


def test_wedges_in_pyfem_files_are_numbered_in_pairs(tmp_path):
    model, _ = wedges()
    mesh = model.mesh.generate("Wedge6")
    export(tmp_path / "box.dat", mesh, "pyfem")
    text = (tmp_path / "box.dat").read_text()
    line = text.split("<Elements>\n")[1].split("\n")[0]
    nodes = list(map(int, line.split()[2:-1]))
    assert nodes == mesh.blocks[0].connectivity[0][[0, 3, 1, 4, 2, 5]].tolist()


def test_dawn_refuses_a_surface_of_mixed_shapes(tmp_path):
    model, box = wedges()
    model.surface_group("Mixed", box.faces.at(z=1) | box.faces.at(x=1))
    mesh = model.mesh.generate("Wedge6")
    with pytest.raises(ExportError, match="mixes"):
        export(tmp_path / "box.dat", mesh, "dawn")


def test_vtu_wedges_have_outward_faces(tmp_path):
    pv = pytest.importorskip("pyvista")
    model, _ = wedges()
    mesh = model.mesh.generate("Wedge6")
    export(tmp_path / "box.vtu", mesh, "vtu")
    cell = pv.read(tmp_path / "box.vtu").get_cell(0)
    for face in cell.faces:
        a, b, c = face.points[:3]
        assert np.cross(b - a, c - a) @ (a - np.array(cell.center)) > 0
