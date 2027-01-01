# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Data for the views of the PyFEM GUI: the mesh of a model and the results
of its analysis. This module does not use Qt.

* :func:`read_mesh` reads the nodes and elements of the mesh file of a
  :class:`~pyfem.gui.project.Project` (the ``input`` file, in PyFEM's own
  format or referring to a Gmsh file).
* :func:`read_graphs` reads the columns that the GraphWriter modules of the
  project wrote.
* :func:`read_result_steps` reads the steps that MeshWriter wrote (VTU
  files): the mesh, the displacements and the nodal fields of each step.

Paths in an input file are relative to the folder of that file, as when the
analysis runs (:mod:`pyfem.gui.runner` runs it in that folder).
"""

import contextlib
import io
import logging
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from pyfem.gui.project import Project

# Element types whose nodes lie on one line (drawn as a polyline), and those
# with two faces of equal size (drawn as two polylines, one per face).
LINE_ELEMENTS = {
    "Truss", "Spring", "BeamLin", "BeamNL", "KirchhoffBeam", "TimoshenkoBeam",
    "Beam3D", "DistributedLoad", "ThermalBC",
}
INTERFACE_ELEMENTS = {"Interface"}

# Outline of a 2D element (or a shell face) as node positions in the element,
# by number of nodes; the node order of pyfem.util.shapeFunctions.
OUTLINES = {
    3: [0, 1, 2],                       # Tria3
    4: [0, 1, 2, 3],                    # Quad4
    6: [0, 3, 1, 4, 2, 5],              # Tria6: corners, then midside nodes
    8: [0, 1, 2, 3, 4, 5, 6, 7],        # Quad8: around the boundary
    9: [0, 1, 2, 3, 4, 5, 6, 7],        # Quad9: the boundary; 8 is the centre
}

# Edges of a 3D element, by number of nodes.
EDGES_3D = {
    4: [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],                     # Tetra4
    5: [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)],      # Pyramid5
    # Prism6: pairs of a bottom and a top node.
    6: [(0, 2), (2, 4), (4, 0), (1, 3), (3, 5), (5, 1), (0, 1), (2, 3), (4, 5)],
    8: [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
        (0, 4), (1, 5), (2, 6), (3, 7)],                                       # Hexa8
}


@dataclass
class Element:
    """An element: its ID, its element group and the indices of its nodes
    (rows of :attr:`Mesh.coords`)."""

    id: int
    group: str
    nodes: List[int]


@dataclass
class Mesh:
    """Nodes and elements of a mesh.

    ``coords`` holds one row per node (2 or 3 coordinates); ``node_ids`` the
    PyFEM ID of each row. ``group_types`` maps an element group to the
    ``type`` of its block in the input file, when there is one.
    """

    coords: np.ndarray
    node_ids: List[int]
    elements: List[Element] = field(default_factory=list)
    group_types: Dict[str, str] = field(default_factory=dict)
    source: Optional[Path] = None

    @property
    def dim(self) -> int:
        """2 for a plane mesh (also with a constant third coordinate), else 3."""
        if self.coords.shape[1] < 3:
            return 2
        z = self.coords[:, 2]
        return 2 if np.ptp(z) == 0.0 else 3

    @property
    def groups(self) -> List[str]:
        """The element groups, in order of appearance."""
        return list(dict.fromkeys(e.group for e in self.elements))

    def kind(self, element: Element) -> str:
        """How an element is drawn: "line", "interface", "face" or "solid"."""
        etype = self.group_types.get(element.group, "")
        n = len(element.nodes)
        if etype in LINE_ELEMENTS or n == 2:
            return "line"
        if etype in INTERFACE_ELEMENTS and n % 2 == 0:
            return "interface"
        if self.dim == 2 or etype in ("ReissnerMindlinShell", "Plate"):
            return "face" if n in OUTLINES else "line"
        return "solid" if n in EDGES_3D else "line"

    def polylines(self, element: Element) -> List[List[int]]:
        """Node indices of the lines that draw an element; the outline of a
        face is closed (its first node is repeated at the end)."""
        nodes = element.nodes
        kind = self.kind(element)
        if kind == "line":
            if len(nodes) == 3:
                # Three-node beams: the middle node is the last one.
                return [[nodes[0], nodes[2], nodes[1]]] if self._middle_last(nodes) else [nodes]
            return [nodes]
        if kind == "interface":
            half = len(nodes) // 2
            return [nodes[:half], nodes[half:]]
        if kind == "face":
            outline = [nodes[i] for i in OUTLINES[len(nodes)]]
            return [outline + outline[:1]]
        return [[nodes[a], nodes[b]] for a, b in EDGES_3D[len(nodes)]]

    def _middle_last(self, nodes: List[int]) -> bool:
        a, b, c = (self.coords[i] for i in nodes)
        return bool(np.linalg.norm(c - (a + b) / 2) < np.linalg.norm(b - (a + c) / 2))


@contextlib.contextmanager
def _in_folder(folder: Path):
    """Work in ``folder`` without PyFEM's log messages reaching the terminal."""
    old = os.getcwd()
    os.chdir(folder)
    logging.disable(logging.CRITICAL)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            yield
    finally:
        logging.disable(logging.NOTSET)
        os.chdir(old)


def mesh_path(project: Project) -> Optional[Path]:
    """The mesh file of a project (``input``), or None."""
    if project.mesh_file is None:
        return None
    folder = project.path.parent if project.path is not None else Path.cwd()
    return (folder / project.mesh_file).resolve()


def read_mesh(project: Project) -> Mesh:
    """Read the mesh file of ``project``.

    Raises FileNotFoundError when the file does not exist, ValueError when
    the project names no mesh file or the file holds no nodes.
    """
    path = mesh_path(project)
    if path is None:
        raise ValueError("the input file names no mesh file (input = ...)")
    if not path.is_file():
        raise FileNotFoundError(f"mesh file not found: {path}")

    group_types = {b.name: b.type for b in project.blocks if b.type}
    text = path.read_text(encoding="utf-8", errors="replace")
    gmsh = re.search(r'^\s*gmsh\s*=\s*"([^"]+)"', text, re.MULTILINE)
    with _in_folder(path.parent):
        if gmsh:
            mesh = _read_gmsh(Path(gmsh.group(1)).resolve())
        else:
            mesh = _read_pyfem_mesh(path, text)
    mesh.group_types = group_types
    mesh.source = path
    if len(mesh.node_ids) == 0:
        raise ValueError(f"no nodes in {path.name}")
    return mesh


def _read_pyfem_mesh(path: Path, text: str) -> Mesh:
    from pyfem.fem.NodeSet import NodeSet

    nodes = NodeSet()
    nodes.readFromFile(str(path))
    ids = list(nodes.keys())
    width = max((len(nodes[i]) for i in ids), default=2)
    coords = np.zeros((len(ids), width))
    for row, nid in enumerate(ids):
        c = np.asarray(nodes[nid], dtype=float)
        coords[row, :len(c)] = c
    index = {nid: row for row, nid in enumerate(ids)}

    elements = []
    # The syntax of ElementSet.readFromFile: "ID group node node ...;".
    for block in re.findall(r"<Elements>(.*?)</Elements>", text, re.DOTALL):
        for line in block.splitlines():
            line = line.split("//")[0].split("#")[0]
            for entry in line.split(";"):
                parts = entry.split()
                if len(parts) < 3 or not parts[0].lstrip("-").isdigit():
                    continue
                group = parts[1].strip("\"'")
                try:
                    rows = [index[int(n)] for n in parts[2:]]
                except (KeyError, ValueError):
                    continue
                elements.append(Element(int(parts[0]), group, rows))
    return Mesh(coords, ids, elements)


def _read_gmsh(path: Path) -> Mesh:
    import meshio

    mesh = meshio.read(str(path), file_format="gmsh")
    coords = np.asarray(mesh.points, dtype=float)
    elements = []
    next_id = 0
    if mesh.cell_sets_dict:
        for group, cells in mesh.cell_sets_dict.items():
            if group.startswith("gmsh:"):  # meshio's bookkeeping, not a group
                continue
            for cell_type, indices in cells.items():
                if cell_type == "vertex":
                    continue
                for idx in indices:
                    nodes = [int(n) for n in mesh.cells_dict[cell_type][idx]]
                    if cell_type == "wedge":  # Gmsh: the bottom, then the top
                        nodes = [nodes[i] for i in (0, 3, 1, 4, 2, 5)]
                    elements.append(Element(next_id, group, nodes))
                    next_id += 1
    else:
        for block in mesh.cells:
            for nodes in block.data:
                elements.append(Element(next_id, block.type, [int(n) for n in nodes]))
                next_id += 1
    return Mesh(coords, list(range(len(coords))), elements)



# -- loads and boundary conditions ---------------------------------------------

# The sections of a mesh file with loads and boundary conditions.
NODE_TABLES = {
    "NodeConstraints": "Prescribed displacements",
    "ExternalForces": "External forces",
}
_TABLE_START = re.compile(r"^\s*<(\w+)\s*(?:name\s*=\s*[\"']?([^\"'>]*)[\"']?)?\s*>", re.MULTILINE)
_NODE_DOF = re.compile(r"^\s*(\w+)\s*\[\s*([^\]]+?)\s*\]\s*=\s*([^;]+?)\s*;", re.MULTILINE)


@dataclass
class NodeTable:
    """A section of the mesh file with values for degrees of freedom of
    nodes, such as ``<NodeConstraints>``: ``entries`` are ``(dof, node,
    value)`` as they are written, where node can be a node group."""

    section: str
    name: str
    entries: List[Tuple[str, str, str]]

    @property
    def title(self) -> str:
        title = NODE_TABLES.get(self.section, self.section)
        return f"{title} ({self.name})" if self.name else title


def read_node_tables(project: Project) -> List[NodeTable]:
    """The loads and boundary conditions in the mesh file of ``project``;
    an empty list when there is no mesh file."""
    path = mesh_path(project)
    if path is None or not path.is_file():
        return []
    return parse_node_tables(path.read_text(encoding="utf-8", errors="replace"))


def parse_node_tables(text: str) -> List[NodeTable]:
    """The loads and boundary conditions in the text of a mesh file."""
    tables = []
    for match in _TABLE_START.finditer(text):
        section = match.group(1)
        if section not in NODE_TABLES:
            continue
        end = text.find(f"</{section}", match.end())
        body = text[match.end(): end if end >= 0 else len(text)]
        body = "\n".join(line for line in body.splitlines()
                         if not line.lstrip().startswith(("//", "#")))
        entries = [m.groups() for m in _NODE_DOF.finditer(body)]
        tables.append(NodeTable(section, (match.group(2) or "").strip(), entries))
    return tables


def keep_node_tables(text: str, groups: set) -> Tuple[str, List[str]]:
    """The loads and boundary conditions in ``text`` that also hold for a new
    mesh with the node groups ``groups``: those that only refer to these
    groups. Returns them as the text of a mesh file, and a list of the entries
    that are left out because they refer to node numbers or other groups."""
    kept, dropped = [], []
    for table in parse_node_tables(text):
        lines = []
        for dof, node, value in table.entries:
            used = {node, *re.findall(r"\[\s*([^\]]+?)\s*\]", value)}
            entry = f"{dof}[{node}] = {value};"
            if {name.strip("\"'") for name in used} <= groups:
                lines.append(f"  {entry}\n")
            else:
                dropped.append(entry)
        if lines:
            name = f' name = "{table.name}"' if table.name else ""
            kept.append(f"<{table.section}{name}>\n{''.join(lines)}</{table.section}>\n")
    return "\n".join(kept), dropped


# -- results ---------------------------------------------------------------


@dataclass
class Graph:
    """The columns a GraphWriter module wrote: one row per step."""

    module: str
    path: Path
    columns: List[str]
    data: np.ndarray


def _output_folder(project: Project) -> Optional[Path]:
    return project.path.parent if project.path is not None else None


def _module_blocks(project: Project, module_type: str):
    """The (name, block) of each output module of the given type."""
    for name in project.output_modules:
        block = project.block(name)
        mtype = (block.type if block is not None else None) or name
        if mtype == module_type:
            yield name, block


def read_graphs(project: Project) -> List[Graph]:
    """The GraphWriter output of ``project``, for the files that exist."""
    folder = _output_folder(project)
    if folder is None:
        return []
    graphs = []
    for name, block in _module_blocks(project, "GraphWriter"):
        filename = block.value("filename") if block is not None else None
        path = folder / (filename or project.path.stem + ".out")
        if not path.is_file():
            continue
        try:
            data = np.loadtxt(path, ndmin=2)
        except ValueError:
            continue
        if data.size == 0:
            continue
        columns = [str(c) for c in (block.value("columns", []) if block is not None else [])]
        columns += [f"column {i + 1}" for i in range(len(columns), data.shape[1])]
        graphs.append(Graph(name, path, columns[:data.shape[1]], data))
    return graphs


@dataclass
class ResultStep:
    """One step that MeshWriter wrote."""

    step: int
    path: Path

    def read(self):
        """The meshio mesh of this step (points, cells and point data)."""
        import meshio

        return meshio.read(str(self.path))


def read_result_steps(project: Project) -> List[ResultStep]:
    """The steps MeshWriter wrote for ``project``, in order, for the files
    that exist."""
    folder = _output_folder(project)
    if folder is None:
        return []
    steps = []
    for name, block in _module_blocks(project, "MeshWriter"):
        prefix = (block.value("prefix") if block is not None else None) or project.path.stem
        pvd = folder / f"{prefix}.pvd"
        if pvd.is_file():
            entries = re.findall(r"file='([^']+)'[^>]*timestep='(\d+)'",
                                 pvd.read_text(encoding="utf-8", errors="replace"))
            entries = [(int(t), folder / f) for f, t in entries]
        else:
            entries = []
            for f in folder.glob(f"{prefix}_t*.vtu"):
                match = re.fullmatch(re.escape(prefix) + r"_t(\d+)\.vtu", f.name)
                if match:
                    entries.append((int(match.group(1)), f))
        steps = [ResultStep(t, f) for t, f in sorted(entries) if f.is_file()]
        if steps:
            break
    return steps


def displacement_scale(points: np.ndarray, displacements: np.ndarray) -> float:
    """A scale that makes the largest displacement about a tenth of the size
    of the model; 1.0 when the displacements are already that large."""
    size = float(np.max(np.ptp(points, axis=0))) if len(points) else 0.0
    largest = float(np.max(np.linalg.norm(displacements, axis=1))) if len(displacements) else 0.0
    if size == 0.0 or largest == 0.0 or largest >= 0.05 * size:
        return 1.0
    scale = 0.1 * size / largest
    magnitude = 10 ** np.floor(np.log10(scale))
    return float(np.round(scale / magnitude) * magnitude)


def triangles(cells) -> Tuple[np.ndarray, List[np.ndarray]]:
    """Split the 2D cells of a meshio mesh into triangles (for contour
    plots) and return them with the outlines of the cells."""
    tris, outlines = [], []
    corner_count = {"triangle": 3, "triangle6": 3, "triangle7": 3,
                    "quad": 4, "quad8": 4, "quad9": 4}
    for block in cells:
        n = corner_count.get(block.type)
        if n is None:
            continue
        for cell in block.data:
            c = list(cell[:n])
            outlines.append(np.array(c + c[:1]))
            tris.append(c[:3])
            if n == 4:
                tris.append([c[0], c[2], c[3]])
    return np.array(tris, dtype=int).reshape(-1, 3), outlines
