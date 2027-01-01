# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Check the Gmsh behaviour that the meshing package will rely on."""

import math

import pytest

TET4, HEX8 = 4, 5


def test_perforated_plate_volume(gmsh_session):
    occ = gmsh_session.model.occ
    plate = occ.addBox(0, 0, 0, 100, 50, 10)
    tool = occ.addCylinder(50, 25, -1, 0, 0, 12, 10)
    [(dim, tag)], _ = occ.cut([(3, plate)], [(3, tool)])
    occ.synchronize()

    assert occ.getMass(dim, tag) == pytest.approx(10 * (5000 - math.pi * 10**2))

    gmsh_session.option.setNumber("Mesh.MeshSizeMax", 10)
    gmsh_session.model.mesh.generate(3)
    types, _, _ = gmsh_session.model.mesh.getElements(3)
    assert list(types) == [TET4]


def test_structured_cube_counts(gmsh_session):
    """4 x 3 x 2 divisions need 5 x 4 x 3 transfinite points."""
    model = gmsh_session.model
    model.occ.addBox(0, 0, 0, 1, 1, 1)
    model.occ.synchronize()

    divisions = (4, 3, 2)
    for _, curve in model.getEntities(1):
        box = model.getBoundingBox(1, curve)
        lengths = [box[i + 3] - box[i] for i in range(3)]
        axis = lengths.index(max(lengths))
        model.mesh.setTransfiniteCurve(curve, divisions[axis] + 1)
    for _, surface in model.getEntities(2):
        model.mesh.setTransfiniteSurface(surface)
        model.mesh.setRecombine(2, surface)
    for _, volume in model.getEntities(3):
        model.mesh.setTransfiniteVolume(volume)
    model.mesh.generate(3)

    types, elements, _ = model.mesh.getElements(3)
    assert list(types) == [HEX8]
    assert len(elements[0]) == 24
    assert len(model.mesh.getNodes()[0]) == 60
