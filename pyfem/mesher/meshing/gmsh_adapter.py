# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Generate a mesh with Gmsh and convert it to a Mesh."""

from functools import reduce

import numpy as np

from pyfem.mesher.core.errors import MeshingError, SelectionError
from pyfem.mesher.core.project import Combined, Project, Rule, SolidNodes, face_rules
from pyfem.mesher.geometry import occ
from pyfem.mesher.geometry.session import gmsh_session
from pyfem.mesher.mesh.data import ElementBlock, Mesh
from pyfem.mesher.mesh.topology import TOPOLOGIES, Topology
from pyfem.mesher.meshing.entities import EntityMesh
from pyfem.mesher.meshing.fields import apply_sizes
from pyfem.mesher.meshing.structured import constrain
from pyfem.mesher.meshing.sweep import sweep


def generate(project: Project, element: str, swept: bool = False) -> Mesh:
    """Build the geometry of a project and mesh all its active solids.

    Wedges are always swept, and tetrahedra never.
    """
    if element not in TOPOLOGIES:
        raise MeshingError(f"Unknown element {element!r}: use {', '.join(TOPOLOGIES)}")
    if swept and element == "Tet4":
        raise MeshingError("Swept meshes have Hex8 or Wedge6 elements")
    if not project.operations:
        raise MeshingError("The model has no geometry")

    topology = TOPOLOGIES[element]
    with gmsh_session(MeshingError) as gmsh:
        geometry = occ.build(gmsh, project)
        if swept or element == "Wedge6":
            mesh = sweep(gmsh, project, geometry, topology)
        else:
            if element == "Hex8":
                constrain(gmsh, project, geometry)
            else:
                faces = [
                    [
                        (2, t)
                        for rule in face_rules(r.faces)
                        for t in geometry.faces[rule]
                    ]
                    for r in project.refinements
                ]
                apply_sizes(gmsh, project, faces, dim=2)
            gmsh.model.mesh.generate(3)
            mesh = _extract(gmsh, geometry, topology)
        return _assemble(project, geometry, topology, mesh)


def _extract(gmsh, geometry: occ.Geometry, topology: Topology) -> EntityMesh:
    """Convert the sparse tags of a Gmsh mesh to consecutive indices."""
    mesh = gmsh.model.mesh
    volumes = {}
    for volume in sorted(tag for tags in geometry.solids.values() for tag in tags):
        types, _, node_tags = mesh.getElements(3, volume)
        if list(types) != [topology.gmsh_type]:
            names = [mesh.getElementProperties(t)[0] for t in types]
            raise MeshingError(
                f"Expected only {topology.name} elements but Gmsh generated "
                f"{', '.join(names) or 'none'}"
            )
        tags = np.asarray(node_tags[0], dtype=np.int64)
        volumes[volume] = tags.reshape(-1, topology.n_nodes)

    surfaces = {}
    for surface in {tag for tags in geometry.faces.values() for tag in tags}:
        types, _, node_tags = mesh.getElements(2, surface)
        surfaces[surface] = [
            np.asarray(tags, dtype=np.int64).reshape(
                -1, mesh.getElementProperties(kind)[3]
            )
            for kind, tags in zip(types, node_tags, strict=True)
        ]

    used = np.unique(np.concatenate([part.ravel() for part in volumes.values()]))
    all_tags, coordinates, _ = mesh.getNodes()
    order = np.argsort(all_tags)
    rows = order[np.searchsorted(all_tags, used, sorter=order)]
    return EntityMesh(
        nodes=np.reshape(coordinates, (-1, 3))[rows],
        volumes={tag: np.searchsorted(used, part) for tag, part in volumes.items()},
        surfaces={
            tag: [np.searchsorted(used, faces) for faces in parts]
            for tag, parts in surfaces.items()
        },
    )


def _assemble(
    project: Project, geometry: occ.Geometry, topology: Topology, mesh: EntityMesh
) -> Mesh:
    """Number the elements and resolve all groups."""
    ranges: dict[int, np.ndarray] = {}
    count = 0
    for volume in sorted(mesh.volumes):
        ranges[volume] = np.arange(count, count + len(mesh.volumes[volume]))
        count += len(mesh.volumes[volume])
    connectivity = np.vstack([mesh.volumes[volume] for volume in sorted(mesh.volumes)])

    node_groups = {}
    for name, rule in project.node_groups.items():
        node_groups[name] = _nodes(project, geometry, mesh, rule)
        if not len(node_groups[name]):
            raise SelectionError(f"Node group {name!r} is empty")

    element_groups = {
        name: np.concatenate(
            [
                ranges[volume]
                for ref in _continuing(project, name)
                for volume in geometry.solids[ref]
            ]
        )
        for name in project.element_groups
    }
    surface_groups = {
        name: np.vstack(
            [
                _surface(project, geometry, mesh, leaf, topology, ranges, connectivity)
                for leaf in face_rules(rule)
            ]
        )
        for name, rule in project.surface_groups.items()
    }
    return Mesh(
        nodes=mesh.nodes,
        blocks=(ElementBlock(topology, connectivity),),
        node_groups=node_groups,
        element_groups=element_groups,
        revision=project.revision,
        surface_groups=surface_groups,
    )


def _continuing(project: Project, group: str):
    """Return the active solids of an element group."""
    solid = project.element_groups[group]
    found = project.descendants(solid)
    if not found:
        raise MeshingError(
            f"Element group {group!r} is on {project.label(solid)}, which no longer "
            "exists: it was used as a tool"
        )
    return found


def _volumes(project: Project, geometry: occ.Geometry, rule: Rule) -> list[int]:
    """Return the volumes of the solid that a rule refers to."""
    solids = project.descendants(rule.solid)
    return [volume for ref in solids for volume in geometry.solids[ref]]


def _nodes(
    project: Project, geometry: occ.Geometry, mesh: EntityMesh, rule: Rule
) -> np.ndarray:
    """Return the sorted nodes that satisfy a rule."""
    if isinstance(rule, Combined):
        combine = {
            "union": np.union1d,
            "intersection": np.intersect1d,
            "difference": np.setdiff1d,
        }[rule.kind]
        parts = (_nodes(project, geometry, mesh, part) for part in rule.rules)
        return reduce(combine, parts)

    if isinstance(rule, SolidNodes):
        found = [mesh.volumes[v].ravel() for v in _volumes(project, geometry, rule)]
    else:
        found = [mesh.surface_nodes(tag) for tag in geometry.faces[rule]]
    return np.unique(np.concatenate(found))


def _surface(
    project, geometry, mesh: EntityMesh, rule: Rule, topology, ranges, connectivity
) -> np.ndarray:
    """Return the element and local face for all mesh faces of a simple rule.

    The elements belong to the solid of the rule. On an interface this decides
    the side, and with it the direction of the normal.
    """
    wanted: dict[int, list[np.ndarray]] = {}
    for tag in geometry.faces[rule]:
        for faces in mesh.surfaces[tag]:
            wanted.setdefault(faces.shape[1], []).append(np.sort(faces, axis=1))

    volumes = _volumes(project, geometry, rule)
    elements = np.concatenate([ranges[volume] for volume in volumes])
    rows = [np.empty((0, 2), dtype=np.int64)]
    for index, face in enumerate(topology.faces):
        if len(face) not in wanted:
            continue
        searched = np.vstack(wanted[len(face)])
        nodes = np.sort(connectivity[elements][:, face], axis=1)
        _, inverse = np.unique(
            np.vstack([searched, nodes]), axis=0, return_inverse=True
        )
        inverse = inverse.ravel()
        match = np.isin(inverse[len(searched) :], inverse[: len(searched)])
        found = elements[match]
        rows.append(np.column_stack([found, np.full(len(found), index)]))
    result = np.vstack(rows)
    expected = sum(len(faces) for parts in wanted.values() for faces in parts)
    if len(result) != expected:
        raise MeshingError(
            f"Found owner elements for {len(result)} of {expected} surface faces"
        )
    return result
