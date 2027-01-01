# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Keep GUI and kernel libraries out of the packages that must not need them."""

import subprocess
import sys

import pytest

GUI = {"PySide6", "pyvista", "pyvistaqt", "vtkmodules"}

FORBIDDEN = {
    "pyfem.mesher": GUI,
    "pyfem.mesher.core": GUI | {"gmsh"},
    "pyfem.mesher.mesh": GUI | {"gmsh"},
    "pyfem.mesher.io": GUI | {"gmsh"},
    "pyfem.mesher.geometry": GUI,
    "pyfem.mesher.meshing": GUI,
    "pyfem.mesher.scripting": GUI,
}


@pytest.mark.parametrize("package", FORBIDDEN)
def test_import_does_not_load_forbidden_libraries(package):
    # A fresh interpreter, because other tests may have loaded these already.
    code = f"import sys, {package}; print(*{{m.split('.')[0] for m in sys.modules}})"
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert not FORBIDDEN[package] & set(result.stdout.split())
