# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Triangulate the geometry for display."""

from dataclasses import dataclass

import numpy as np

from pyfem.mesher.core.errors import GeometryError
from pyfem.mesher.core.project import InheritedFaces, Project, Ref, SolidNodes
from pyfem.mesher.geometry import occ
from pyfem.mesher.geometry.inspect import SolidInfo, measure
from pyfem.mesher.geometry.session import gmsh_session


@dataclass(frozen=True)
class Face:
    """A face that can be picked. ``rule`` finds it again after an edit."""

    solid: Ref
    rule: InheritedFaces | None
    kind: str
    area: float


@dataclass(frozen=True, eq=False)
class Preview:
    """Triangulated surfaces and measurements of the active solids.

    ``face_ids`` gives the index in ``faces`` for every triangle. ``selected``
    gives the faces of each group and refinement, and ``problems`` the
    reason if one cannot be resolved. Both use keys such as
    ``("node_group", name)`` and ``("refinement", index)``.
    """

    points: np.ndarray
    triangles: dict[Ref, np.ndarray]
    face_ids: dict[Ref, np.ndarray]
    faces: list[Face]
    selected: dict[tuple, list[int]]
    problems: dict[tuple, str]
    info: dict[Ref, SolidInfo]
    revision: int


def tessellate(project: Project) -> Preview:
    """Build the geometry and triangulate the boundary of every active solid."""
    with gmsh_session(GeometryError) as gmsh:
        geometry = occ.build(gmsh, project, for_display=True)
        solids = dict(sorted(geometry.solids.items()))
        info = {ref: measure(gmsh, tags) for ref, tags in solids.items()}

        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 32)
        gmsh.model.mesh.generate(2)
        tags, coordinates, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(tags)

        faces: list[Face] = []
        face_tags: list[int] = []
        triangles, face_ids = {}, {}
        for ref, volumes in solids.items():
            parts, ids = [], []
            for tag in occ.boundary(gmsh, volumes):
                nodes = gmsh.model.mesh.getElementsByType(2, tag)[1]
                parts.append(nodes)
                ids.append(np.full(len(nodes) // 3, len(faces)))
                face_tags.append(tag)
                faces.append(
                    Face(
                        ref,
                        geometry.origins[ref, tag],
                        gmsh.model.getType(2, tag),
                        gmsh.model.occ.getMass(2, tag),
                    )
                )
            nodes = np.concatenate(parts).astype(np.int64).reshape(-1, 3)
            triangles[ref] = np.searchsorted(tags, nodes, sorter=order)
            face_ids[ref] = np.concatenate(ids)

        selections = {
            **{("node_group", n): rule for n, rule in project.node_groups.items()},
            **{("surface_group", n): r for n, r in project.surface_groups.items()},
            **{("refinement", i): r.faces for i, r in enumerate(project.refinements)},
        }
        selected, problems = {}, {}
        for key, selection in selections.items():
            chosen = set()
            for leaf in selection.leaves():
                if leaf in geometry.problems:
                    problems[key] = geometry.problems[leaf]
                parents = project.descendants(leaf.solid)
                chosen.update(
                    index
                    for index, (face, tag) in enumerate(
                        zip(faces, face_tags, strict=True)
                    )
                    if face.solid in parents
                    and (isinstance(leaf, SolidNodes) or tag in geometry.faces[leaf])
                )
            selected[key] = sorted(chosen)

        points = np.reshape(coordinates, (-1, 3))[order]
        return Preview(
            points,
            triangles,
            face_ids,
            faces,
            selected,
            problems,
            info,
            project.revision,
        )
