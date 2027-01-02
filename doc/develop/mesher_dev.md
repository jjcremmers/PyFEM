# The mesher and the Geometry page

The package `pyfem.mesher` makes 3D geometry and meshes. The
[Geometry page](#gui-geometry) of the GUI and [Python scripts](#meshing-with-python)
use the same code.

## Structure

| Path in `pyfem/mesher/` | Contents |
|---|---|
| `core/` | The project: operations, groups, selection rules, undo |
| `geometry/` | Builds the solids with the OpenCASCADE kernel of Gmsh |
| `meshing/` | Size fields, the Gmsh adapter, structured and swept meshes, the worker process |
| `mesh/` | The mesh as arrays, with its topology, sizes and quality |
| `io/` | Writers for PyFEM, Dawn and VTU, and the `.mproj` files |
| `gui/` | The window with the tree, the 3D view and the forms |
| `scripting/` | The class `Model`, and the writer of Python scripts |

`core`, `mesh` and `io` must not import Gmsh, and only `gui` may import Qt or VTK.
`test/mesher/test_architecture.py` checks this. All geometry and meshing of the GUI
runs in separate processes, so that the window stays responsive and a job can be
stopped.

`pyfem/gui/geometry.py` connects this package to the PyFEM window. It imports the
mesher when the Geometry tab is opened for the first time. `write_mesh` writes the
mesh file and keeps the supports on node groups. `Project.set_mesh_file` and
`Project.add_mesh_groups` in `pyfem/gui/project.py` change the input file.

## What the PyFEM writer must respect

- The model name on an element line is its element group, so every element needs
  exactly one group.
- Node numbers in a `<NodeGroup>` are separated by spaces. `NodeSet` ignores numbers
  that are separated by commas, without an error.
- Surface groups are written as extra elements after the volume elements, with
  normals that point out of the solid. `DistributedLoad` fails on 3-node faces, so the
  writer refuses them.
- `Tetra4` and `Hexa8` have the node order of Gmsh. `Prism6` is different: PyFEM
  numbers a wedge in pairs of a bottom and a top node, so the writer uses the Gmsh
  nodes `0 3 1 4 2 5`.

A new element type needs an entry in `mesh/topology.py`, an entry in `TOPOLOGIES` of
the writer, and a patch test in `test/mesher/test_solvers.py`. A test fails when a
writer accepts a type without a patch test.

## Tests

```bash
python -m pytest test/mesher test/testGuiGeometry.py
```

The tests need the `gui` extra and no screen. The solver tests run exported meshes in
PyFEM and compare them with exact solutions. To run them in Dawn as well, set
`PYFEM_TEST_DAWN` to the Dawn executable.
