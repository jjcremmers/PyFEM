# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Immutable mesh snapshot shared by validation, writers and the viewport."""

from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

from pyfem.mesher.mesh.topology import Topology


def _frozen(values, dtype) -> np.ndarray:
    array = np.array(values, dtype=dtype)
    array.flags.writeable = False
    return array


def _frozen_groups(groups) -> Mapping[str, np.ndarray]:
    return MappingProxyType(
        {name: _frozen(np.unique(ids), np.int64) for name, ids in groups.items()}
    )


@dataclass(frozen=True, eq=False)
class ElementBlock:
    """Elements of one topology; connectivity holds zero-based node indices."""

    topology: Topology
    connectivity: np.ndarray

    def __post_init__(self):
        array = _frozen(self.connectivity, np.int64)
        if array.ndim != 2 or array.shape[1] != self.topology.n_nodes:
            raise ValueError(f"Wrong connectivity shape for {self.topology.name}")
        object.__setattr__(self, "connectivity", array)

    def __reduce__(self):
        # Arrays lose their read-only flag when pickled, so rebuild the block.
        return ElementBlock, (self.topology, self.connectivity)


@dataclass(frozen=True, eq=False)
class Mesh:
    """Nodes, element blocks and groups.

    Elements are numbered consecutively over the blocks. Node and element
    groups hold sorted, unique indices. Surface groups hold rows with an
    element and the index of a face in its topology.
    """

    nodes: np.ndarray
    blocks: tuple[ElementBlock, ...]
    node_groups: Mapping[str, np.ndarray] = field(default_factory=dict)
    element_groups: Mapping[str, np.ndarray] = field(default_factory=dict)
    revision: int = 0
    surface_groups: Mapping[str, np.ndarray] = field(default_factory=dict)

    def __post_init__(self):
        nodes = _frozen(self.nodes, np.float64)
        if nodes.ndim != 2 or nodes.shape[1] != 3:
            raise ValueError("Nodes must have shape (n, 3)")
        object.__setattr__(self, "nodes", nodes)
        object.__setattr__(self, "blocks", tuple(self.blocks))
        object.__setattr__(self, "node_groups", _frozen_groups(self.node_groups))
        object.__setattr__(self, "element_groups", _frozen_groups(self.element_groups))
        surfaces = {
            name: _frozen(np.unique(np.reshape(rows, (-1, 2)), axis=0), np.int64)
            for name, rows in self.surface_groups.items()
        }
        object.__setattr__(self, "surface_groups", MappingProxyType(surfaces))

    def __reduce__(self):
        # Mapping proxies cannot be pickled.
        groups = dict(self.node_groups), dict(self.element_groups)
        surfaces = dict(self.surface_groups)
        return Mesh, (self.nodes, self.blocks, *groups, self.revision, surfaces)

    @property
    def n_nodes(self) -> int:
        """Number of nodes."""
        return len(self.nodes)

    @property
    def n_elements(self) -> int:
        """Number of elements in all blocks."""
        return sum(len(block.connectivity) for block in self.blocks)

    def face_owners(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Group equal element faces by their nodes.

        Returns the element of every face, the index of its group of equal
        faces, and the size of each group. A boundary face has a group of size
        one and an internal face shared by two elements a group of size two.
        """
        keys, owners = [], []
        offset = 0
        for block in self.blocks:
            elements = np.arange(offset, offset + len(block.connectivity))
            for face in block.topology.faces:
                nodes = np.sort(block.connectivity[:, face], axis=1)
                padding = ((0, 0), (0, 4 - len(face)))
                keys.append(np.pad(nodes, padding, constant_values=-1))
                owners.append(elements)
            offset += len(block.connectivity)
        _, groups, counts = np.unique(
            np.vstack(keys), axis=0, return_inverse=True, return_counts=True
        )
        return np.concatenate(owners), groups.ravel(), counts

    def surface_faces(self, name: str) -> list[list[int]]:
        """Return the nodes of each face in a surface group.

        They are ordered so that the normal points out of the owner element.
        """
        rows = self.surface_groups[name]
        result: list[list[int]] = [[] for _ in rows]
        offset = 0
        for block in self.blocks:
            local = rows[:, 0] - offset
            inside = (local >= 0) & (local < len(block.connectivity))
            for index, face in enumerate(block.topology.faces):
                chosen = np.flatnonzero(inside & (rows[:, 1] == index))
                nodes = block.connectivity[local[chosen]][:, face]
                for row, face_nodes in zip(chosen, nodes.tolist(), strict=True):
                    result[row] = face_nodes
            offset += len(block.connectivity)
        return result

    def elements(self):
        """Iterate over (element index, node indices) in element order."""
        rows = (row for block in self.blocks for row in block.connectivity.tolist())
        return enumerate(rows)
