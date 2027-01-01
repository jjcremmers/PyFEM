# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""A mesh that is still sorted by the volumes and surfaces of the geometry."""

from dataclasses import dataclass

import numpy as np


@dataclass
class EntityMesh:
    """Nodes with the elements of each volume and the faces of each surface.

    ``volumes`` and ``surfaces`` use the tags of the geometry. All arrays refer
    to rows of ``nodes``. A surface has one array for each number of nodes.
    """

    nodes: np.ndarray
    volumes: dict[int, np.ndarray]
    surfaces: dict[int, list[np.ndarray]]

    def surface_nodes(self, tag: int) -> np.ndarray:
        """Return the sorted nodes on a surface, including its edges."""
        return np.unique(np.concatenate([f.ravel() for f in self.surfaces[tag]]))
