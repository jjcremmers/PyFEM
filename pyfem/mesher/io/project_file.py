# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Save and open ``.mproj`` files.

A project file is a ZIP archive with ``project.json`` and the imported STEP
files under ``assets``. ``mesh.npz`` holds the mesh, if there was a current one.
All of this is plain data, so opening a project runs no code.
"""

import io
import json
import os
import zipfile
import zlib
from dataclasses import fields
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np

from pyfem.mesher.core import project as core
from pyfem.mesher.core.errors import ProjectFileError, MesherError
from pyfem.mesher.core.project import ImportStep, Project, Ref
from pyfem.mesher.mesh.data import ElementBlock, Mesh
from pyfem.mesher.mesh.quality import validate
from pyfem.mesher.mesh.topology import TOPOLOGIES

# Format 2 added surface groups, format 3 growth rates and curvature, and
# format 4 layers, grading and settings per solid.
FORMAT = 4
_ENTRY = "project.json"
# Earlier versions ignore this entry, so it does not need a new format.
_MESH = "mesh.npz"
_GROUPS = ("node_groups", "element_groups", "surface_groups")
_TYPES = {
    cls.__name__: cls
    for cls in (
        core.Box,
        core.Cylinder,
        core.ImportStep,
        core.Copy,
        core.Translate,
        core.Rotate,
        core.Partition,
        core.Boolean,
        core.PlanarFaces,
        core.CylindricalFaces,
        core.InheritedFaces,
        core.BoundaryFaces,
        core.SolidNodes,
        core.Combined,
        core.Refinement,
        core.Curvature,
        core.Grid,
        core.Layers,
    )
}


def _versions() -> dict[str, str]:
    found = {}
    for package in ("pyfem", "gmsh", "numpy"):
        try:
            found[package] = version(package)
        except PackageNotFoundError:
            found[package] = "unknown"
    return found


def _encode(value, assets: list[bytes]):
    if isinstance(value, bytes):
        if value not in assets:
            assets.append(value)
        return {"asset": assets.index(value)}
    if isinstance(value, Ref):
        return {"ref": list(value)}
    if isinstance(value, tuple):
        return [_encode(item, assets) for item in value]
    if type(value).__name__ in _TYPES:
        content = {
            f.name: _encode(getattr(value, f.name), assets) for f in fields(value)
        }
        return {"type": type(value).__name__, **content}
    return value


def _decode(value, assets: dict[int, bytes]):
    if isinstance(value, list):
        return tuple(_decode(item, assets) for item in value)
    if not isinstance(value, dict):
        return value
    if "asset" in value:
        return assets[value["asset"]]
    if "ref" in value:
        operation, output = value["ref"]
        return Ref(int(operation), int(output))
    content = {k: _decode(v, assets) for k, v in value.items() if k != "type"}
    return _TYPES[value["type"]](**content)


def _pairs(controls: dict, assets: list[bytes]) -> list:
    return [[_encode(ref, assets), _encode(c, assets)] for ref, c in controls.items()]


def save_project(path, project: Project, mesh: Mesh | None = None) -> None:
    """Write a project to a temporary file, then replace the destination.

    The mesh must belong to the current state of the project.
    """
    assets: list[bytes] = []
    data = {
        "format": FORMAT,
        "versions": _versions(),
        "name": project.name,
        "units": project.units,
        "tolerance": project.tolerance,
        "operations": [_encode(op, assets) for op in project.operations],
        "bonds": [_encode(bond, assets) for bond in project.bonds],
        "node_groups": {
            name: _encode(rule, assets) for name, rule in project.node_groups.items()
        },
        "element_groups": {
            name: _encode(ref, assets) for name, ref in project.element_groups.items()
        },
        "surface_groups": {
            name: _encode(rule, assets) for name, rule in project.surface_groups.items()
        },
        "size": project.size,
        "grid": _encode(project.grid, assets),
        "layers": _encode(project.layers, assets),
        "sweep_axis": project.sweep_axis,
        "local_grids": _pairs(project.local_grids, assets),
        "local_layers": _pairs(project.local_layers, assets),
        "refinements": [_encode(r, assets) for r in project.refinements],
        "curvature": _encode(project.curvature, assets),
        "mesh_type": project.mesh_type,
    }
    path = Path(path)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with zipfile.ZipFile(temporary, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr(_ENTRY, json.dumps(data, indent=2, allow_nan=False))
            for index, content in enumerate(assets):
                archive.writestr(f"assets/{index}.step", content)
            if mesh is not None:
                # The arrays are compressed already.
                archive.writestr(_MESH, _pack(mesh), zipfile.ZIP_STORED)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _pack(mesh: Mesh) -> bytes:
    arrays = {"nodes": mesh.nodes}
    arrays["topologies"] = np.array([block.topology.name for block in mesh.blocks])
    for index, block in enumerate(mesh.blocks):
        arrays[f"block.{index}"] = block.connectivity
    for kind in _GROUPS:
        for name, rows in getattr(mesh, kind).items():
            arrays[f"{kind}.{name}"] = rows
    file = io.BytesIO()
    np.savez_compressed(file, **arrays)
    return file.getvalue()


def open_mesh(path, project: Project) -> Mesh | None:
    """Read the mesh of a project that was just opened.

    Returns None if there is no mesh, or none that is valid for the project.
    The mesh can then be generated again.
    """
    try:
        with zipfile.ZipFile(path) as archive:
            if _MESH not in archive.namelist():
                return None
            content = io.BytesIO(archive.read(_MESH))
        with np.load(content, allow_pickle=False) as arrays:
            groups: dict[str, dict] = {kind: {} for kind in _GROUPS}
            for key in arrays.files:
                kind, _, name = key.partition(".")
                if kind in groups:
                    groups[kind][name] = arrays[key]
            blocks = tuple(
                ElementBlock(TOPOLOGIES[str(name)], arrays[f"block.{index}"])
                for index, name in enumerate(arrays["topologies"])
            )
            mesh = Mesh(arrays["nodes"], blocks, revision=project.revision, **groups)
    except (zipfile.BadZipFile, zlib.error, KeyError, ValueError, EOFError):
        return None
    same_groups = all(groups[k].keys() == getattr(project, k).keys() for k in _GROUPS)
    return mesh if same_groups and validate(mesh).ok else None


def open_project(path) -> Project:
    """Read a project. Every step passes the same checks as in the API."""
    try:
        with zipfile.ZipFile(path) as archive:
            data = json.loads(archive.read(_ENTRY))
            if data["format"] > FORMAT:
                raise ProjectFileError(
                    f"{path} was made with a newer version of PyFEM"
                )
            count = sum(op["type"] == ImportStep.__name__ for op in data["operations"])
            names = {f"assets/{i}.step": i for i in range(count)}
            stored = names.keys() & set(archive.namelist())
            assets = {names[name]: archive.read(name) for name in stored}
        return _restore(data, assets)
    except ProjectFileError:
        raise
    except MesherError as error:
        raise ProjectFileError(f"{path} is not valid: {error}") from error
    except (
        zipfile.BadZipFile,
        KeyError,
        IndexError,
        TypeError,
        ValueError,
        AttributeError,
    ) as error:
        raise ProjectFileError(f"{path} is not a valid geometry file") from error


def _restore(data: dict, assets: dict[int, bytes]) -> Project:
    project = Project(data["name"], data["units"], data["tolerance"])
    for item in data["operations"]:
        project.add_operation(_decode(item, assets))

    known = {ref for i in range(len(project.operations)) for ref in project.outputs(i)}

    def check(*refs: Ref) -> None:
        # These may be used by a later operation, so they need not be active.
        if not known.issuperset(refs):
            raise ProjectFileError("The project refers to a solid that does not exist")

    def check_rule(rule: core.Rule) -> None:
        for leaf in rule.leaves():
            check(leaf.solid, getattr(leaf, "source", leaf.solid))

    for item in data["bonds"]:
        bond = _decode(item, assets)
        check(*bond)
        project.bonds.append(bond)
    for name, item in data["node_groups"].items():
        rule = _decode(item, assets)
        check_rule(rule)
        project.check_name(name, project.node_groups)
        project.node_groups[name] = rule
    for name, item in data["element_groups"].items():
        ref = _decode(item, assets)
        check(ref)
        project.check_name(name, project.element_groups)
        project.element_groups[name] = ref
    for name, item in data.get("surface_groups", {}).items():
        rule = _decode(item, assets)
        check_rule(rule)
        core.face_rules(rule)
        used = project.element_groups | project.surface_groups
        project.check_name(name, used)
        project.surface_groups[name] = rule
    for item in data["refinements"]:
        refinement = _decode(item, assets)
        check_rule(refinement.faces)
        project.refinements.append(refinement)
    if data["size"] is not None:
        project.set_size(data["size"])
    if data.get("divisions") is not None:  # up to format 3
        project.set_divisions(data["divisions"])
    if data.get("grid") is not None:
        project.grid = _decode(data["grid"], assets)
    if data.get("layers") is not None:
        project.layers = _decode(data["layers"], assets)
    project.set_sweep_axis(data.get("sweep_axis", 2))
    for name in ("local_grids", "local_layers"):
        for ref, item in data.get(name, []):
            solid = _decode(ref, assets)
            check(solid)
            getattr(project, name)[solid] = _decode(item, assets)
    if data.get("curvature") is not None:
        project.set_curvature(_decode(data["curvature"], assets))
    if data.get("mesh_type") is not None:
        element, swept = data["mesh_type"]
        if element not in TOPOLOGIES or not isinstance(swept, bool):
            raise ProjectFileError(f"Unknown mesh type {element!r}")
        project.mesh_type = (element, swept)
    return project
