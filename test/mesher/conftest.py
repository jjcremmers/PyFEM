# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Shared fixtures."""

import importlib
import importlib.util
import os
import sys
from pathlib import Path

import pytest

# The mesher is optional: without it, its tests are not collected.
collect_ignore_glob = []
if sys.version_info < (3, 10) or importlib.util.find_spec("gmsh") is None:
    collect_ignore_glob = ["test_*.py"]


@pytest.fixture
def gmsh_session():
    """Provide a quiet Gmsh session that is always finalised."""
    from pyfem.mesher.geometry.session import gmsh_session as session

    with session(RuntimeError) as gmsh:
        yield gmsh


@pytest.fixture(scope="session")
def dawn_executable() -> Path:
    """Return the Dawn executable; skip the test when it is not given."""
    path = os.environ.get("PYFEM_TEST_DAWN")
    if not path:
        pytest.skip("set PYFEM_TEST_DAWN to the dawn executable to run this test")
    return Path(path).expanduser()


@pytest.fixture(scope="session")
def pyfem():
    """Import PyFEM."""
    return importlib.import_module("pyfem")
