# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""A Gmsh session that is always closed."""

from contextlib import contextmanager

from pyfem.mesher.core.errors import MesherError


@contextmanager
def gmsh_session(error: type[MesherError]):
    """Start Gmsh and report its own failures as ``error``."""
    # Imported here so that the rest of pyfem.mesher loads without Gmsh.
    import gmsh

    if gmsh.isInitialized():
        raise error("Close the running Gmsh session first")
    gmsh.initialize(readConfigFiles=False, interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        yield gmsh
    except Exception as failure:
        # Gmsh raises plain Exception objects.
        if type(failure) is Exception:
            raise error(f"Gmsh failed: {failure}") from failure
        raise
    finally:
        gmsh.finalize()
