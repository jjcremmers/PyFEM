# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test undo, redo and the worker process."""

import os
import pickle
import time

import numpy as np
import pytest

from pyfem.mesher.core.document import Document
from pyfem.mesher.core.errors import GeometryError, MesherError
from pyfem.mesher.core.project import Box, Project
from pyfem.mesher.geometry.tessellate import tessellate
from pyfem.mesher.mesh.topology import HEX8
from pyfem.mesher.meshing.gmsh_adapter import generate
from pyfem.mesher.meshing.worker import Worker


def cube(size=1.0):
    project = Project("Cube", "mm")
    [solid] = project.add_operation(Box((0, 0, 0), (1, 1, 1)))
    project.add_element_group("Solid", solid)
    project.set_divisions((2, 2, 2))
    project.set_size(size)
    return project


@pytest.fixture
def worker():
    worker = Worker()
    yield worker
    worker.stop()


def finish(worker):
    outcome = worker.poll(timeout=30)
    assert outcome is not None, "the job did not end in time"
    return outcome


def test_undo_restores_the_revision_but_never_reuses_one():
    document = Document(Project("Model", "mm"))
    document.apply("Box", lambda p: p.add_operation(Box((0, 0, 0), (1, 1, 1))))
    first = document.project.revision
    document.apply("Size", lambda p: p.set_size(1))
    second = document.project.revision

    document.undo()
    assert document.project.revision == first and document.project.size is None
    assert document.redo_label == "Size"
    document.redo()
    assert document.project.revision == second and document.project.size == 1

    document.undo()
    document.apply("Other size", lambda p: p.set_size(2))
    assert document.project.revision not in (first, second)
    assert document.redo_label is None


def test_failed_change_has_no_effect():
    document = Document(cube())
    before = document.project

    def change(project):
        project.set_size(5)
        project.edit_operation(0, {"size": (0, 0, 0)})

    with pytest.raises(GeometryError):
        document.apply("Bad", change)
    assert document.project is before and before.size == 1
    assert document.undo_label is None


def test_worker_returns_the_same_mesh(worker):
    project = cube()
    worker.submit(generate, project, "Hex8")
    mesh = finish(worker).value
    direct = generate(project, "Hex8")
    np.testing.assert_array_equal(mesh.nodes, direct.nodes)
    assert mesh.blocks[0].topology is HEX8
    assert mesh.revision == project.revision
    assert len(mesh.element_groups["Solid"]) == 8


def test_unpickled_mesh_is_still_immutable():
    mesh = pickle.loads(pickle.dumps(generate(cube(), "Hex8")))
    for array in (mesh.nodes, mesh.blocks[0].connectivity):
        with pytest.raises(ValueError):
            array[0] = 0


def test_worker_reports_errors_and_continues(worker):
    worker.submit(generate, Project("Empty", "mm"), "Tet4")
    assert "no geometry" in str(finish(worker).error)
    worker.submit(os.path.join, 1)
    assert "TypeError" in str(finish(worker).error)
    worker.submit(max, 1, 2)
    assert finish(worker).value == 2


def test_worker_survives_a_crash(worker):
    worker.submit(os._exit, 1)
    assert isinstance(finish(worker).error, MesherError)
    worker.submit(max, 1, 2)
    assert finish(worker).value == 2


def test_stop_ends_a_running_gmsh_job(worker):
    worker.submit(generate, cube(size=0.004), "Tet4")
    assert worker.poll(timeout=2) is None, "the job was too short for this test"
    process = worker._process
    start = time.perf_counter()
    worker.stop()
    assert time.perf_counter() - start < 1
    assert not process.is_alive() and not worker.busy
    worker.submit(generate, cube(), "Hex8")
    assert finish(worker).value.n_elements == 8


def test_tessellation_is_closed():
    preview = tessellate(cube())
    [triangles] = preview.triangles.values()
    corners = preview.points[triangles]
    # The divergence theorem gives the volume only for a closed surface. The
    # triangles of a solid need not all point outward, so orient them first.
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    centres = corners.mean(axis=1) - 0.5
    flux = np.abs(np.einsum("ij,ij->i", normals, centres)).sum() / 6
    assert flux == pytest.approx(1)
