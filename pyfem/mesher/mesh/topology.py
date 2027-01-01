# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Element topologies in the node ordering of Gmsh, which this package uses."""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True, eq=False)
class Topology:
    """Reference element with its quadrature and Jacobian check points.

    The nodes of each face are ordered so that its normal points outward.
    """

    name: str
    gmsh_type: int
    vtk_type: int
    reference: np.ndarray
    faces: tuple[tuple[int, ...], ...]
    gradients: Callable[[np.ndarray], np.ndarray]
    points: np.ndarray
    weights: np.ndarray

    @property
    def n_nodes(self) -> int:
        """Number of nodes per element."""
        return len(self.reference)

    @property
    def edges(self) -> list[tuple[int, int]]:
        """The local node pairs of all edges."""
        pairs = {
            tuple(sorted(pair))
            for face in self.faces
            for pair in zip(face, face[1:] + face[:1], strict=True)
        }
        return sorted(pairs)

    @property
    def corners(self) -> np.ndarray:
        """Each node with its three neighbours, in rows of four local nodes.

        The edges to the neighbours are right-handed in a valid element.
        """
        rows = []
        for node, origin in enumerate(self.reference):
            a, b, c = (sum(edge) - node for edge in self.edges if node in edge)
            if np.linalg.det(self.reference[[a, b, c]] - origin) < 0:
                b, c = c, b
            rows.append([node, a, b, c])
        return np.array(rows)

    def __reduce__(self):
        # Another process must get its own registered topology, not a copy.
        return _topology, (self.name,)


def _tet4_gradients(xi: np.ndarray) -> np.ndarray:
    return np.array([[-1.0, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]])


_CUBE = np.array(
    [
        [-1.0, -1, -1],
        [1, -1, -1],
        [1, 1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
        [1, -1, 1],
        [1, 1, 1],
        [-1, 1, 1],
    ]
)


def _hex8_gradients(xi: np.ndarray) -> np.ndarray:
    a, b, c = (1 + _CUBE * xi).T
    return _CUBE * np.column_stack([b * c, a * c, a * b]) / 8


TET4 = Topology(
    name="Tet4",
    gmsh_type=4,
    vtk_type=10,
    reference=np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    faces=((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)),
    gradients=_tet4_gradients,
    points=np.full((1, 3), 0.25),
    weights=np.array([1 / 6]),
)

HEX8 = Topology(
    name="Hex8",
    gmsh_type=5,
    vtk_type=12,
    reference=_CUBE,
    faces=(
        (0, 3, 2, 1),
        (4, 5, 6, 7),
        (0, 1, 5, 4),
        (1, 2, 6, 5),
        (2, 3, 7, 6),
        (3, 0, 4, 7),
    ),
    gradients=_hex8_gradients,
    points=_CUBE / np.sqrt(3),
    weights=np.ones(8),
)

_WEDGE = np.array(
    [[0.0, 0, -1], [1, 0, -1], [0, 1, -1], [0, 0, 1], [1, 0, 1], [0, 1, 1]]
)


def _wedge6_gradients(xi: np.ndarray) -> np.ndarray:
    r, s, t = xi
    triangle = np.array([1 - r - s, r, s])
    slopes = np.array([[-1.0, -1], [1, 0], [0, 1]])
    low, high = (1 - t) / 2, (1 + t) / 2
    return np.vstack(
        [
            np.column_stack([slopes * low, -triangle / 2]),
            np.column_stack([slopes * high, triangle / 2]),
        ]
    )


WEDGE6 = Topology(
    name="Wedge6",
    gmsh_type=6,
    vtk_type=13,
    reference=_WEDGE,
    faces=((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    gradients=_wedge6_gradients,
    points=np.array(
        [
            [r, s, t]
            for t in (-1 / np.sqrt(3), 1 / np.sqrt(3))
            for r, s in ((1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3))
        ]
    ),
    weights=np.full(6, 1 / 6),
)

TOPOLOGIES = {topology.name: topology for topology in (TET4, HEX8, WEDGE6)}


def _topology(name: str) -> Topology:
    return TOPOLOGIES[name]
