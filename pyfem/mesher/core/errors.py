# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Exceptions raised by pyfem.mesher."""


class MesherError(Exception):
    """Base class for all errors that a user can correct."""


class GeometryError(MesherError):
    """The geometry is invalid or could not be built."""


class SelectionError(MesherError):
    """A selection matches nothing, or not the expected number of entities."""


class MeshingError(MesherError):
    """Mesh generation failed or gave an unexpected result."""


class ValidationError(MesherError):
    """The mesh is not valid for analysis."""


class ExportError(MesherError):
    """The mesh cannot be represented in the requested format."""


class ProjectFileError(MesherError):
    """A project file cannot be read."""
