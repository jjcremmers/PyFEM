# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Make 3D geometry and mesh it with Gmsh, for PyFEM and Dawn.

The Geometry page of the GUI uses this package, and scripts can use it through
:class:`Model`. It was developed as a separate program called Stanley. It
needs the packages of the ``gui`` extra: Gmsh for the geometry and the meshes,
and PySide6, PyVista and pyvistaqt for :mod:`pyfem.mesher.gui`.
"""

import sys

if sys.version_info < (3, 10):
    raise ImportError("pyfem.mesher needs Python 3.10 or newer")

from pyfem.mesher.scripting.model import Model  # noqa: E402

__all__ = ["Model"]
