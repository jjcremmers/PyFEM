# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Drive the main window without a display."""

import os
import runpy
import time
from dataclasses import replace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from unittest.mock import patch

import numpy as np
import pytest

pytest.importorskip("PySide6")
pv = pytest.importorskip("pyvista")

from PySide6.QtGui import QAction  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QApplication,
    QFileDialog,
    QLabel,
    QMessageBox,
    QPushButton,
    QWidget,
)

from pyfem.mesher.core.errors import MesherError  # noqa: E402
from pyfem.mesher.core.project import (  # noqa: E402
    Boolean,
    Box,
    Cylinder,
    Grid,
    Layers,
    Partition,
    Ref,
)
from pyfem.mesher.gui.forms import Form, FormDialog  # noqa: E402
from pyfem.mesher.gui.main_window import MainWindow  # noqa: E402
from pyfem.mesher.gui.scene import to_grid  # noqa: E402
from pyfem.mesher.mesh.quality import QualityLimits  # noqa: E402
from pyfem.mesher.mesh.sizes import element_sizes  # noqa: E402

pytestmark = pytest.mark.gui

BOX = Box((0, 0, 0), (40, 20, 10))


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def window(app):
    # Qt cannot render 3D without a display, so VTK draws in its own buffer.
    plotter = pv.Plotter(off_screen=True, window_size=(400, 300))
    window = MainWindow(viewport=lambda parent: (plotter, QWidget(parent)))
    window.confirm_close = False
    window._timer.stop()
    yield window
    window.close()


def wait(window, timeout=40):
    """Process jobs until both workers are idle."""
    end = time.monotonic() + timeout
    while window._mesher.busy or window._previewer.busy:
        assert time.monotonic() < end, "the jobs did not end in time"
        window.poll()
        time.sleep(0.01)


def messages(window):
    return window.messages.toPlainText()


def fill(form, name, *texts):
    for edit, text in zip(form.inputs[name], texts, strict=True):
        edit.setText(text)


def test_create_mesh_rotate_and_inspect_a_box(window):
    [solid] = window.add(BOX)
    wait(window)
    text = window.properties.layout().itemAt(0).widget().text()
    assert "8000 mm³" in text and "40 × 20 × 10" in text and "Faces: 6" in text

    before = window.scene.plotter.screenshot()
    window.scene.plotter.camera.azimuth = 60
    window.scene.plotter.render()
    after = window.scene.plotter.screenshot()
    assert np.abs(before.astype(int) - after).mean() > 1

    window.generate()
    assert window.cancel_action.isEnabled() and not window.generate_action.isEnabled()
    wait(window)
    assert window.project.size == 4
    assert window.mesh_is_current and window.scene.mode == "mesh"
    assert window.mesh.n_elements > 500
    window.select(("mesh",))
    texts = [w.text() for w in window.properties.findChildren(type(window.state))]
    assert any(f"Elements: {window.mesh.n_elements}" in text for text in texts)
    assert any("Volume: 8000" in text for text in texts)


def test_structured_mesh_uses_the_suggested_divisions(window):
    window.add(BOX)
    wait(window)
    window.element.setCurrentText("Hex8")
    window.generate()
    wait(window)
    assert window.project.divisions == (10, 5, 3)
    assert window.mesh.n_elements == 150


def test_cancel_keeps_the_previous_mesh(window):
    window.add(BOX)
    window.change("Size", lambda project: project.set_size(5))
    wait(window)
    window.generate()
    wait(window)
    mesh = window.mesh

    window.change("Tiny size", lambda project: project.set_size(0.1))
    wait(window)
    window.generate()
    process = window._mesher._process
    time.sleep(1)
    window.poll()
    assert window._mesher.busy, "the job was too short for this test"
    window.cancel()

    assert not process.is_alive()
    assert window.mesh is mesh and not window.mesh_is_current
    assert "out of date" in window.state.text()
    assert "Out of date" in window.scene.warning
    assert not any(action.isEnabled() for action in window.export_actions)
    assert "previous mesh is kept" in messages(window)

    # Undoing the change makes the mesh current again.
    window.undo()
    assert window.mesh_is_current and not window.scene.warning
    window.generate()
    wait(window)
    assert window.mesh is not mesh and window.mesh_is_current


def test_result_is_discarded_when_the_model_changes(window):
    [_] = window.add(BOX)
    window.change("Size", lambda project: project.set_size(5))
    wait(window)
    window.generate()
    window.change("Edit", lambda p: p.edit_operation(0, {"size": (40, 20, 5)}))
    wait(window)
    assert window.mesh is None
    assert "discarded" in messages(window)


def test_properties_edit_the_history(window):
    window.add(BOX)
    window.select(("operation", 0))
    fill(window.form, "size", "50", "20", "10")
    window.apply_button.click()
    wait(window)
    assert window.project.operations[0].size == (50, 20, 10)
    assert window.scene.preview.info[Ref(0)].volume == pytest.approx(10000)

    revision = window.project.revision
    fill(window.form, "size", "abc", "20", "10")
    window.apply_button.click()
    assert "not a number" in messages(window)
    fill(window.form, "size", "-1", "20", "10")
    window.apply_button.click()
    assert "must be positive" in messages(window)
    assert window.project.revision == revision


def test_undo_and_redo_update_tree_and_viewport(window):
    assert not window.undo_action.isEnabled()
    window.add(BOX)
    window.add(Cylinder((20, 10, -1), (0, 0, 12), 5))
    wait(window)
    assert len(window.scene.preview.triangles) == 2
    window.undo()
    wait(window)
    assert len(window.scene.preview.triangles) == 1
    window.undo()
    wait(window)
    assert window.scene.preview is None and not window.generate_action.isEnabled()
    window.redo()
    window.redo()
    wait(window)
    assert len(window.scene.preview.triangles) == 2


def test_two_regions_and_export(window, tmp_path):
    [block] = window.add(BOX)
    [tool] = window.add(Cylinder((20, 10, -1), (0, 0, 12), 5))
    [solid] = window.add(Boolean("subtract", block, (tool,)))
    left, right = window.add(Partition(solid, 0, 20))
    assert window._selected_solids() == [left, right]
    for name, ref in (("Steel", left), ("Aluminium", right)):
        window.change(name, lambda p, n=name, r=ref: p.add_element_group(n, r))
    wait(window)
    window.generate()
    wait(window)

    window.select(("element_group", "Steel"))
    np.testing.assert_array_equal(
        window.scene.elements, window.mesh.element_groups["Steel"]
    )
    for format in ("dawn", "pyfem", "vtu"):
        window.export(tmp_path / format, format)
        assert (tmp_path / format).stat().st_size > 1000

    window.change("Size", lambda project: project.set_size(3))
    with pytest.raises(MesherError, match="has changed"):
        window.export(tmp_path / "stale", "dawn")


def test_impossible_geometry_is_reported(window):
    [solid] = window.add(BOX)
    wait(window)
    window.add(Partition(solid, 0, 99))
    wait(window)
    assert "does not cut" in messages(window)
    assert "Out of date" in window.scene.warning
    window.undo()
    wait(window)
    assert not window.scene.warning


def test_dialog_stays_open_until_the_input_is_valid(app):
    accepted = []
    form = Form(Cylinder((0, 0, 0), (0, 0, 10), 5).parameters())
    dialog = FormDialog(
        None, "Cylinder", form, lambda values: accepted.append(Cylinder(**values))
    )
    fill(form, "radius", "-2")
    dialog.accept()
    assert not accepted and "radius must be positive" in dialog.error.text()
    fill(form, "radius", "2.5")
    dialog.accept()
    assert accepted[0].radius == 2.5 and dialog.result()


def test_form_keeps_every_digit(app):
    values = {"length": 0.1 + 0.2, "point": (1e-9, 2.0, 1e22), "count": 3}
    assert Form(values).values() == values


def test_grid_keeps_the_numbering(window):
    window.add(BOX)
    wait(window)
    window.generate()
    wait(window)
    grid = to_grid(window.mesh)
    np.testing.assert_array_equal(grid.points, window.mesh.nodes)
    cells = grid.cells_dict[10]
    np.testing.assert_array_equal(cells, window.mesh.blocks[0].connectivity)
    assert grid.volume == pytest.approx(8000)


def drill(window):
    """Add a plate with a hole, and look at it from above and in front."""
    [block] = window.add(BOX)
    [tool] = window.add(Cylinder((20, 10, -1), (0, 0, 12), 6))
    [solid] = window.add(Boolean("subtract", block, (tool,)))
    window.change("Size", lambda project: project.set_size(4))
    window.select()
    wait(window)
    return tool, solid


def click(window, point, drag=0, control=False):
    """Send mouse events to VTK at the position of a point in the model."""
    renderer = window.scene.plotter.renderer
    renderer.SetWorldPoint(*point, 1)
    renderer.WorldToDisplay()
    x, y, _ = map(round, renderer.GetDisplayPoint())
    interactor = window.scene.plotter.iren.interactor
    interactor.SetEventInformation(x, y, int(control), 0)
    interactor.InvokeEvent("LeftButtonPressEvent")
    interactor.SetEventInformation(x + drag, y, int(control), 0)
    interactor.InvokeEvent("LeftButtonReleaseEvent")


def accept(**texts):
    """Fill in the next dialogs instead of showing them."""

    def run(dialog):
        for name, text in texts.items():
            fill(dialog.form, name, text)
        dialog.accept()
        assert dialog.result(), dialog.error.text()

    return patch.object(FormDialog, "exec", run)


def test_pick_faces_name_them_and_change_the_bore(window):
    """The exit criterion of phase 4."""
    drill(window)
    # The camera is at positive x, y and z, so it sees the far wall of the hole.
    click(window, (20 - 6 / 2**0.5, 10 - 6 / 2**0.5, 9))
    [hole] = window.picked
    assert window.scene.preview.faces[hole].kind == "Cylinder"
    with accept(name="Bore"):
        window.face_actions[0].trigger()
    wait(window)
    click(window, (40, 10, 5))
    with accept(name="End"):
        window.face_actions[0].trigger()
    wait(window)
    assert list(window.project.node_groups) == ["Bore", "End"]

    window.change("Radius", lambda p: p.edit_operation(1, {"radius": 8}))
    window.change("Length", lambda p: p.edit_operation(0, {"size": (50, 20, 10)}))
    wait(window)
    window.generate()
    wait(window)
    x, y, _ = window.mesh.nodes.T
    groups = window.mesh.node_groups
    on_bore = np.abs(np.hypot(x - 20, y - 10) - 8) < 1e-6
    np.testing.assert_array_equal(groups["Bore"], np.flatnonzero(on_bore))
    np.testing.assert_array_equal(groups["End"], np.flatnonzero(np.abs(x - 50) < 1e-9))
    window.select(("node_group", "Bore"))
    np.testing.assert_array_equal(window.scene.nodes, groups["Bore"])
    assert len(window.scene.faces) == 1


def test_name_a_picked_surface(window):
    drill(window)
    click(window, (40, 10, 5))
    [action] = [a for a in window.face_actions if "surface" in a.text()]
    with accept(name="Load"):
        action.trigger()
    wait(window)
    window.generate()
    wait(window)
    faces = window.mesh.surface_faces("Load")
    np.testing.assert_allclose(window.mesh.nodes[np.unique(faces), 0], 40)
    window.select(("surface_group", "Load"))
    assert window.scene.surface == "Load"
    assert len(window.scene.faces) == 1

    window.change("Radius", lambda p: p.edit_operation(1, {"radius": 7}))
    wait(window)
    assert window.scene.surface is None
    window.generate()
    wait(window)
    assert window.scene.surface == "Load"
    window.delete_action.trigger()
    assert window.project.surface_groups == {}
    assert window.scene.surface is None


def test_clicks_add_remove_and_clear(window):
    drill(window)
    top, front, side = (5, 5, 10), (40, 10, 5), (20, 20, 5)
    click(window, top)
    assert len(window.picked) == 1
    click(window, front, control=True)
    click(window, side, control=True)
    assert len(window.picked) == 3
    click(window, front, control=True)
    assert len(window.picked) == 2
    click(window, front, drag=30)
    assert len(window.picked) == 2, "a drag must only rotate the view"
    click(window, (500, -500, 0))
    assert window.picked == []

    window.pick_mode.setCurrentIndex(1)
    click(window, top)
    assert window._selected_solids() == [Ref(2)]
    window.wireframe_action.trigger()
    window.pick_mode.setCurrentIndex(0)
    click(window, top)
    assert window.picked == []


def test_click_selects_all_parts_of_an_original_face(window):
    _, solid = drill(window)
    window.add(Partition(solid, 0, 20))
    wait(window)
    preview = window.scene.preview
    parts = [
        i
        for i, face in enumerate(preview.faces)
        if face.kind == "Cylinder" and face.solid == Ref(3, 1)
    ]
    assert len(parts) == 2, "the seam should divide this half of the hole"
    window.clicked(parts[0], False)
    assert window.picked == parts
    window.clicked(parts[1], True)
    assert window.picked == []


def test_picked_faces_can_be_refined(window):
    drill(window)
    click(window, (40, 10, 5))
    with accept(size="1", growth="", distance="5"):
        window.face_actions[2].trigger()
    wait(window)
    assert len(window.scene.faces) == 1
    window.generate()
    wait(window)
    fine = window.mesh.n_nodes
    window.select(("refinement", 0))
    fill(window.form, "size", "3")
    window.apply_button.click()
    window.generate()
    wait(window)
    assert window.mesh.n_nodes < fine / 2
    window.select(("refinement", 0))
    window.delete_action.trigger()
    assert not window.project.refinements


def test_refinement_needs_one_kind_of_grading(window):
    drill(window)
    click(window, (40, 10, 5))
    with accept(size="1", growth="1.2"):
        window.face_actions[2].trigger()
    [refinement] = window.project.refinements
    assert (refinement.growth, refinement.distance) == (1.2, None)

    window.select(("refinement", 0))
    fill(window.form, "distance", "8")
    window.apply_button.click()
    assert "either" in messages(window)
    fill(window.form, "growth", "")
    window.apply_button.click()
    [refinement] = window.project.refinements
    assert (refinement.growth, refinement.distance) == (None, 8)


def test_refine_curved_faces_from_the_mesh_properties(window):
    drill(window)
    window.select(("mesh",))
    fill(window.form, "smallest_size", "1")
    window.apply_button.click()
    assert window.project.curvature is None
    fill(window.form, "elements_per_circle", "24")
    window.apply_button.click()
    assert window.project.curvature.elements == 24
    wait(window)
    window.select(("mesh",))
    fill(window.form, "elements_per_circle", "")
    fill(window.form, "smallest_size", "")
    window.apply_button.click()
    assert window.project.curvature is None


def properties(window):
    labels = window.properties.findChildren(QLabel)
    # Labels of an earlier selection are hidden until Qt deletes them.
    return "\n".join(label.text() for label in labels if not label.isHidden())


def test_inspect_sizes_with_colours_a_cut_and_clicks(window):
    drill(window)
    assert not window.size_action.isEnabled()
    window.generate()
    wait(window)
    scene = window.scene
    sizes = element_sizes(window.mesh)

    window.size_action.trigger()
    bar = scene.plotter.scalar_bars
    assert list(bar.keys()) == ["Element size"]
    mapper = scene.plotter.actors["mesh"].mapper
    np.testing.assert_allclose(mapper.scalar_range, (sizes.min(), sizes.max()))

    # The cut at y = 10 exposes elements inside the plate.
    whole = scene._visible(window.mesh)
    window.cut_axis.setCurrentIndex(2)
    part = scene._visible(window.mesh)
    assert whole.all() and 0 < part.sum() < len(part)
    scene.look_along("y")
    scene.plotter.camera.position = (3, 200, 5)
    scene.plotter.camera.focal_point = (3, 0, 5)
    scene.plotter.renderer.ResetCameraClippingRange()
    click(window, (3, 10, 5))
    element = scene.element
    nodes = dict(window.mesh.elements())[element]
    corners = window.mesh.nodes[nodes]
    assert part[element]
    assert (corners.min(axis=0) - 1e-6 <= [3, 20, 5]).all()
    assert corners[:, 0].min() <= 3 <= corners[:, 0].max()
    assert corners[:, 1].max() > 5
    assert f"Element {element}" in properties(window)
    assert f"{sizes[element]:.4g}" in properties(window)

    window.select(("mesh",))
    assert scene.element is None
    assert f"{sizes.min():.4g}" in properties(window)

    window.cut_axis.setCurrentIndex(0)
    window.size_action.trigger()
    assert scene._visible(window.mesh).all()
    assert len(scene.plotter.scalar_bars) == 0


def buttons(window):
    found = window.properties.findChildren(QPushButton)
    return {b.text(): b for b in found if not b.isHidden()}


def test_isolate_invalid_and_poor_elements(window):
    window.add(BOX)
    wait(window)
    window.element.setCurrentText("Hex8")
    window.generate()
    wait(window)
    scene = window.scene
    assert len(window.checks.poor) == 0 and not window.isolate_action.isEnabled()

    # The mesher does not make invalid meshes itself, so break one.
    nodes = window.mesh.nodes.copy()
    [corner] = np.flatnonzero((np.abs(nodes - [40, 20, 10]) < 1e-9).all(axis=1))
    nodes[corner] -= [12, 0, 0]
    window.mesh = scene.mesh = replace(window.mesh, nodes=nodes)
    window._check_mesh()
    window._update_state()
    connectivity = window.mesh.blocks[0].connectivity
    [bad] = np.flatnonzero((connectivity == corner).any(axis=1))
    assert window.checks.poor.tolist() == [bad]
    assert "Non-positive Jacobian" in messages(window)

    window.select(("mesh",))
    assert "Poor elements: 1" in properties(window)
    buttons(window)["Isolate poor elements"].click()
    assert np.flatnonzero(scene._visible(window.mesh)).tolist() == [bad]
    assert scene.plotter.actors["mesh"].mapper.dataset.n_cells == 1
    assert "outline" in scene.plotter.actors
    scene.plotter.screenshot()
    click(window, nodes[connectivity[bad]].mean(axis=0))
    assert scene.element == bad
    assert "Scaled Jacobian: -" in properties(window)

    window.select(("mesh",))
    buttons(window)["Show all"].click()
    assert scene.isolated is None and scene._visible(window.mesh).all()
    assert "outline" not in scene.plotter.actors

    # A new mesh without poor elements ends the isolation.
    window.isolate_action.trigger()
    window.generate()
    wait(window)
    assert scene.isolated is None and not window.isolate_action.isChecked()


def test_quality_limits_and_colours(window):
    window.add(BOX)
    wait(window)
    window.element.setCurrentText("Hex8")
    window.generate()
    wait(window)
    scene = window.scene
    [limits] = [a for a in window.findChildren(QAction) if "limits" in a.text()]
    with accept(aspect_ratio="1.1", jacobian_ratio=""):
        limits.trigger()
    assert window.limits == QualityLimits(0.1, None, 1.1)
    assert len(window.checks.poor) == window.mesh.n_elements
    assert "Aspect ratio above 1.1" in messages(window)
    assert window.isolate_action.isEnabled()

    size, scaled, _, aspect = window.colour_actions.actions()
    size.trigger()
    aspect.trigger()
    assert not size.isChecked()
    assert list(scene.plotter.scalar_bars.keys()) == ["Aspect ratio"]
    aspect.trigger()
    assert scene.colour_by is None and len(scene.plotter.scalar_bars) == 0
    scaled.trigger()
    assert scene.colour_by == "scaled_jacobian"


def test_sweep_with_layers_per_solid(window):
    [box] = window.add(BOX)
    lower, upper = window.add(Partition(box, 2, 4))
    wait(window)
    window.element.setCurrentText("Wedge6 swept")
    window.select(("mesh",))
    fill(window.form, "layers", "2")
    fill(window.form, "element_size", "5")
    window.apply_button.click()
    wait(window)
    window.select(("solid", upper))
    fill(window.form, "layers", "3")
    fill(window.form, "grading", "2")
    window.apply_button.click()
    assert window.project.layers_of(lower).count == 2
    assert window.project.layers_of(upper) == Layers(3, 2)
    wait(window)
    window.generate()
    wait(window)
    assert window.mesh.blocks[0].topology.name == "Wedge6"
    assert len(np.unique(window.mesh.nodes[:, 2].round(9))) == 6

    [reset] = [
        b
        for b in window.properties.findChildren(QPushButton)
        if b.text().startswith("Use the settings") and not b.isHidden()
    ]
    reset.click()
    assert window.project.local_layers == {}


def test_structured_divisions_of_one_solid(window):
    [box] = window.add(BOX)
    left, right = window.add(Partition(box, 0, 10))
    window.element.setCurrentText("Hex8")
    wait(window)
    window.select(("solid", right))
    assert window.form.values()["divisions"] == window._suggested_controls()[1]
    fill(window.form, "divisions", "7", "2", "2")
    fill(window.form, "grading", "3", "1", "1")
    window.apply_button.click()
    assert window.project.grid_of(right) == Grid((7, 2, 2), (3, 1, 1))
    wait(window)
    window.generate()
    wait(window)
    assert window.mesh is None
    assert "share an edge along" in messages(window)


def test_swept_mesh_uses_suggested_layers(window):
    window.add(BOX)
    window.element.setCurrentText("Hex8 swept")
    wait(window)
    window.generate()
    wait(window)
    assert window.project.layers.count == window._suggested_controls()[1][2]
    assert window.mesh.blocks[0].topology.name == "Hex8"


def test_unresolved_group_is_marked_and_blocks_meshing(window):
    _, solid = drill(window)
    window.select(("solid", solid))
    with accept(name="Nowhere", value="7"):
        window.single_actions[4].trigger()
    wait(window)
    assert "Nowhere: No face matches" in messages(window)
    [item] = [i for i in window._items() if i.text(0) == "Nowhere"]
    assert item.toolTip(0)
    assert window._current_preview() is not None
    window.generate()
    wait(window)
    assert window.mesh is None


def test_save_open_and_modified_state(window, tmp_path):
    assert not window.isWindowModified()
    drill(window)
    assert window.isWindowModified()
    path = tmp_path / "plate"
    with patch.object(QFileDialog, "getSaveFileName", return_value=(str(path), "")):
        assert window.save()
    assert window.path == tmp_path / "plate.mproj" and window.path.is_file()
    assert not window.isWindowModified()
    window.undo()
    assert window.isWindowModified()
    window.redo()
    assert not window.isWindowModified()
    window.generate()
    wait(window)
    project = window.project

    window.load(type(project)("Other", "mm"), None)
    wait(window)
    assert window.mesh is None and window.scene.preview is None
    window.open(tmp_path / "plate.mproj")
    wait(window)
    assert window.project.operations == project.operations
    assert not window.isWindowModified() and not window.undo_action.isEnabled()
    assert len(window.scene.preview.faces) == 7


def test_open_a_project_with_its_mesh(window, tmp_path):
    window.add(BOX)
    wait(window)
    window.element.setCurrentText("Hex8 swept")
    window.generate()
    wait(window)
    nodes = window.mesh.nodes
    window.save_to(tmp_path / "box.mproj")
    window._ask_new_project()
    assert window.mesh is None
    window.element.setCurrentText("Tet4")

    window.open(tmp_path / "box.mproj")
    assert window.element.currentText() == "Hex8 swept"
    assert window.mesh_is_current and window.export_actions[0].isEnabled()
    np.testing.assert_array_equal(window.mesh.nodes, nodes)
    assert "with its mesh" in messages(window)
    wait(window)
    window.show_mode("mesh")
    assert window.checks.ok and "mesh" in window.scene.plotter.actors


def test_export_picked_faces_to_a_script(window, tmp_path):
    drill(window)
    window.pick_faces([0, 1])
    with accept(name="Picked"):
        window.face_actions[0].trigger()
    wait(window)
    window.generate()
    wait(window)
    target = str(tmp_path / "plate")
    with patch.object(QFileDialog, "getSaveFileName", return_value=(target, "")):
        window.script_action.trigger()
    model = runpy.run_path(f"{target}.py")["model"]
    assert model.project.operations == window.project.operations
    assert model.project.node_groups == window.project.node_groups
    np.testing.assert_array_equal(model.mesh.data.nodes, window.mesh.nodes)
    np.testing.assert_array_equal(
        model.mesh.data.node_groups["Picked"], window.mesh.node_groups["Picked"]
    )


def test_opening_during_a_job_ignores_its_result(window, tmp_path):
    drill(window)
    window.save_to(tmp_path / "plate.mproj")
    window.generate()
    window.open(tmp_path / "plate.mproj")
    wait(window)
    assert window.mesh is None and not window._mesher.busy


@pytest.mark.parametrize(
    ("answer", "closes"), [("Save", True), ("Discard", True), ("Cancel", False)]
)
def test_closing_asks_about_changes(window, tmp_path, answer, closes):
    window.add(BOX)
    window.path = tmp_path / "box.mproj"
    window.confirm_close = True
    button = getattr(QMessageBox.StandardButton, answer)
    with patch.object(QMessageBox, "question", return_value=button):
        assert window._may_discard() is closes
    assert window.path.exists() is (answer == "Save")
    window.confirm_close = False
