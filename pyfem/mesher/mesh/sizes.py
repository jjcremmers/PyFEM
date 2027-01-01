# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Element sizes, to check what the mesh controls achieved."""

from dataclasses import dataclass

import numpy as np

from pyfem.mesher.mesh.data import Mesh


@dataclass(frozen=True)
class SizeSummary:
    """Element sizes in the units of the model.

    ``growth`` is the largest size ratio between two elements that share a
    face. It is 1 when no two elements share one.
    """

    count: int
    smallest: float
    median: float
    largest: float
    growth: float
    smallest_element: int
    largest_element: int


def element_sizes(mesh: Mesh) -> np.ndarray:
    """Return the mean edge length of every element."""
    sizes = []
    for block in mesh.blocks:
        start, end = np.array(block.topology.edges).T
        corners = mesh.nodes[block.connectivity]
        edges = corners[:, end] - corners[:, start]
        sizes.append(np.linalg.norm(edges, axis=2).mean(axis=1))
    return np.concatenate(sizes) if sizes else np.empty(0)


def summarise(mesh: Mesh, elements=None) -> SizeSummary:
    """Summarise the sizes of all elements, or of those with the given indices."""
    sizes = element_sizes(mesh)
    ids = np.arange(len(sizes)) if elements is None else np.asarray(elements)
    if len(ids) == 0:
        raise ValueError("There are no elements to summarise")
    chosen = sizes[ids]

    owners, groups, counts = mesh.face_owners()
    inside = np.isin(owners, ids) & (counts[groups] == 2)
    owners, groups = owners[inside], groups[inside]
    order = np.argsort(groups, kind="stable")
    owners, groups = owners[order], groups[order]
    first = np.flatnonzero(groups[1:] == groups[:-1])
    pairs = np.sort(sizes[np.column_stack([owners[first], owners[first + 1]])], axis=1)
    return SizeSummary(
        count=len(ids),
        smallest=float(chosen.min()),
        median=float(np.median(chosen)),
        largest=float(chosen.max()),
        growth=float((pairs[:, 1] / pairs[:, 0]).max()) if len(pairs) else 1.0,
        smallest_element=int(ids[chosen.argmin()]),
        largest_element=int(ids[chosen.argmax()]),
    )
