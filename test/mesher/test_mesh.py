# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Test topologies, validation and writers on small hand-made meshes."""

import re
import xml.etree.ElementTree as ET
from dataclasses import replace

import numpy as np
import pytest

from pyfem.mesher.core.errors import ExportError, ValidationError
from pyfem.mesher.io.export import export
from pyfem.mesher.mesh.data import ElementBlock, Mesh
from pyfem.mesher.mesh.quality import validate
from pyfem.mesher.mesh.topology import HEX8, TET4, TOPOLOGIES


def single(topology, **options):
    options.setdefault("element_groups", {"Solid": [0]})
    connectivity = [list(range(topology.n_nodes))]
    return Mesh(topology.reference, (ElementBlock(topology, connectivity),), **options)


@pytest.mark.parametrize("topology", TOPOLOGIES.values(), ids=lambda t: t.name)
def test_topology_matches_gmsh(gmsh_session, topology):
    _, _, _, n_nodes, coordinates, _ = gmsh_session.model.mesh.getElementProperties(
        topology.gmsh_type
    )
    np.testing.assert_allclose(
        np.reshape(coordinates, (n_nodes, 3)), topology.reference
    )


@pytest.mark.parametrize("topology", TOPOLOGIES.values(), ids=lambda t: t.name)
def test_face_normals_point_outward(topology):
    centre = topology.reference.mean(axis=0)
    for face in topology.faces:
        corners = topology.reference[list(face)]
        normal = np.cross(corners[1] - corners[0], corners[2] - corners[0])
        assert normal @ (corners.mean(axis=0) - centre) > 0


def test_face_shared_by_three_elements_is_an_error():
    nodes = np.vstack([TET4.reference, [[1, 1, 1], [2, 1, 1]]])
    blocks = (ElementBlock(TET4, [[0, 1, 2, 3], [1, 2, 3, 4], [1, 2, 3, 5]]),)
    assert "more than two" in " ".join(validate(Mesh(nodes, blocks)).errors)


@pytest.mark.parametrize(("topology", "volume"), [(TET4, 1 / 6), (HEX8, 8)])
def test_volume_and_inverted_element(topology, volume):
    mesh = single(topology)
    assert validate(mesh).volume == pytest.approx(volume)

    mirrored = replace(mesh, nodes=mesh.nodes * [1, 1, -1])
    assert "Non-positive Jacobian" in validate(mirrored).errors[0]


def test_invalid_meshes():
    mesh = single(TET4)
    nan = mesh.nodes.copy()
    nan[0, 0] = np.nan
    cases = {
        "Non-finite": replace(mesh, nodes=nan),
        "do not exist": replace(mesh, nodes=mesh.nodes[:3]),
        "without elements": replace(mesh, nodes=np.vstack([mesh.nodes, [9, 9, 9]])),
        "is empty": replace(mesh, node_groups={"Empty": []}),
        "out of range": replace(mesh, node_groups={"Bad": [4]}),
        "no elements": replace(mesh, blocks=(), element_groups={}),
    }
    for message, case in cases.items():
        assert message in " ".join(validate(case).errors)


def test_coincident_nodes_are_a_warning():
    nodes = np.vstack([TET4.reference, TET4.reference])
    blocks = (ElementBlock(TET4, [[0, 1, 2, 3], [4, 5, 6, 7]]),)
    report = validate(Mesh(nodes, blocks))
    assert report.ok and "4 nodes" in report.warnings[0]


def test_mesh_is_immutable():
    with pytest.raises(ValueError):
        single(TET4).nodes[0, 0] = 1


@pytest.mark.parametrize("format", ["dawn", "pyfem"])
def test_dat_round_trip(tmp_path, format):
    nodes = HEX8.reference * [1 / 3, 1e-7, 1e5]
    mesh = replace(single(HEX8, node_groups={"Left": [7, 0, 3, 4]}), nodes=nodes)
    summary = export(tmp_path / "hex.dat", mesh, format)
    text = summary.path.read_text()

    def block(name):
        return re.search(rf"<{name}.*?>\n(.*?)</", text, re.DOTALL)[1]

    rows = [line.split()[1:4] for line in block("Nodes").splitlines()]
    np.testing.assert_array_equal(np.array(rows, dtype=float), nodes)
    model = "'Solid' " if format == "pyfem" else ""
    assert block("Elements").strip() == f"0 {model}0 1 2 3 4 5 6 7 ;"
    assert block("NodeGroup").split() == ["{", "0", "3", "4", "7", "}"]
    assert ("<ElementGroup" in text) == (format == "dawn")
    assert summary.node_groups == {"Left": 4}
    assert [path.name for path in tmp_path.iterdir()] == ["hex.dat"]


def test_vtu_contents(tmp_path):
    export(tmp_path / "hex.vtu", single(HEX8, node_groups={"Left": [0, 3]}))
    arrays = {
        a.get("Name"): a.text.split()
        for a in ET.parse(tmp_path / "hex.vtu").iter("DataArray")
    }
    assert arrays["types"] == ["12"] and arrays["offsets"] == ["8"]
    assert arrays["node_group:Left"] == list("10010000")
    assert float(arrays["volume"][0]) == pytest.approx(8)


def test_pyfem_needs_one_group_per_element(tmp_path):
    target = tmp_path / "mesh.dat"
    target.write_text("previous")
    for groups, message in (
        ({}, "every element"),
        ({"A": [0], "B": [0]}, "overlapping"),
    ):
        mesh = single(TET4, element_groups=groups)
        with pytest.raises(ExportError, match=message):
            export(target, mesh, "pyfem")
    assert target.read_text() == "previous"


def test_export_refuses_bad_requests(tmp_path):
    mesh = single(TET4)
    with pytest.raises(ExportError, match="format"):
        export(tmp_path / "mesh.dat", mesh)
    with pytest.raises(ValidationError):
        export(tmp_path / "a.vtu", replace(mesh, nodes=mesh.nodes * [1, 1, -1]))
    assert not list(tmp_path.iterdir())
