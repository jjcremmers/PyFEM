# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Write bracket.step: a 40 x 30 x 5 mm plate with a 4 mm hole, and a cube.

Run this in a fresh process. OpenCASCADE keeps the length unit of an earlier
STEP import, and uses it when writing.
"""

from pathlib import Path

import gmsh

gmsh.initialize(readConfigFiles=False)
occ = gmsh.model.occ
plate = occ.addBox(0, 0, 0, 40, 30, 5)
occ.cut([(3, plate)], [(3, occ.addCylinder(10, 15, 0, 0, 0, 5, 4))])
occ.addBox(100, 0, 0, 10, 10, 10)
occ.synchronize()
gmsh.write(str(Path(__file__).with_name("bracket.step")))
gmsh.finalize()
