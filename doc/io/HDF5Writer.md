# HDF5Writer

`HDF5Writer` writes the mesh and the results of an analysis to one
[HDF5](https://www.hdfgroup.org/solutions/hdf5/) file, `<prefix>.h5`. After
every step of the solver it adds a group `cycle<N>` with the nodes, the
elements, the node and element groups, the displacements, other degrees of
freedom and the nodal output of the elements. After an eigenvalue analysis
it writes the eigenmodes and eigenvalues instead. The file is meant for
post-processing in Python (for example with `h5py`) or other tools that
read HDF5; for visualisation in ParaView use [MeshWriter](MeshWriter.md),
and for a single curve [GraphWriter](GraphWriter.md).

How output modules are activated, when they run and which data they can
use is described in
[Output modules in an analysis](#outputwriter-output-modules) on the
[OutputWriter](OutputWriter.md) page. The PyFEM finite element library, of
which the output modules are part, is introduced in Section 1.6
(pp. 25–29) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition,
2012).

## Implementation

### Algorithm

When the module is created, it creates the file `<prefix>.h5`, which
replaces an existing file, with the attribute `cycleCount = 0`. Each time
the module runs:

1. **After an eigenvalue analysis** (when `globdat.eigenvecs` exists, set by
   [DynEigSolver](../solvers/DynEigSolver.md) and
   [BuckEigSolver](../solvers/BuckEigSolver.md)), it creates the file again
   and writes the mesh, the eigenmodes and the eigenvalues in the root of
   the file; see [Eigenmodes](#hdf5writer-modes).
2. **Otherwise** it opens the file, increases the attribute `cycleCount`
   by one to $N$, creates the group `cycle<N>` and writes the mesh and the
   results of the step in it.

$N$ counts the outputs, starting at 1. Because the module runs once after
every step of the solver, $N$ is the cycle number of the solver for the
usual solvers. The file contains the complete mesh in every group.

(hdf5writer-output)=
### Output

The file `<prefix>.h5` has the attribute `cycleCount` (the number of
groups) and one group per output. The structure of a group, for
[Example 1](#hdf5writer-example-1) (8 nodes, 5 four-node elements, 2D):

| Data set | Type, shape | Content |
| --- | --- | --- |
| `cycle1/elements/connectivity` | int32, (20,) | Nodes of all elements, one element after another, as positions (from 0) in `nodes/nodeIDs`. |
| `cycle1/elements/offsets` | int32, (5,) | For every element, the end of its nodes in `connectivity`: element $i$ has the entries `offsets[i-1]` to `offsets[i] - 1` (from 0 for the first element). |
| `cycle1/elements/elementIDs` | int32, (5,) | Element IDs of the mesh file. |
| `cycle1/elements/familyIDs` | int32, (5,) | Element family: 0 `CONTINUUM`, 1 `INTERFACE`, 2 `SURFACE`, 3 `BEAM`, 4 `SHELL`. |
| `cycle1/elementGroups/<group>` | int32 | Positions (from 0) of the elements of every element group, for example `ContElem`. |
| `cycle1/nodes/coordinates` | float32, (8, 2) | Coordinates of the undeformed mesh, one row per node. |
| `cycle1/nodes/nodeIDs` | int32, (8,) | Node IDs of the mesh file, in the order of the rows. |
| `cycle1/nodeGroups/<group>` | int32 | Positions (from 0) of the nodes of every node group of the mesh file. |
| `cycle1/nodeData/displacements` | float32, (8, 2) | `u`, `v` (and `w` in 3D) per node; 0 for a missing DOF. |
| `cycle1/nodeData/<dof>` | float32, (8,) | One data set per DOF of `extraFields` that the mesh has, for example `temp` or `phase`. |
| `cycle1/nodeData/<label>` | float32, (8,) | One data set per nodal output label, for example `S11`, `S22`, `S12`: the average over the integration points of the elements connected to the node. |
| `cycle1/elemData/<label>` | float32 | Element output, one value per element; only when an element writes element output, which no element in PyFEM does at the moment. |

All elements are written, not only one group. The data are stored in single
precision (float32, about seven significant digits).

(hdf5writer-modes)=
### Eigenmodes

After an eigenvalue analysis the root of the file contains `elements`,
`elementGroups`, `nodes`, `nodeGroups`, the data set `eigenvals` and the
data set `nodeData/modes`, but no attribute `cycleCount` and no groups
`cycle<N>`. `eigenvals` are the values computed by the solver: the
angular frequencies of [DynEigSolver](../solvers/DynEigSolver.md), or the
buckling load factors of [BuckEigSolver](../solvers/BuckEigSolver.md).

```{warning}
`nodeData/modes` does not contain the eigenmodes correctly. For $m$ modes
and $n$ nodes in 2D its shape is $(m, n, 2, m)$ instead of $(m, n, 2)$:
every mode contains, per node and DOF, the values of all modes, so all $m$
entries along the first axis are equal. The mode $j$ is
`modes[0, :, :, j]`. [MeshWriter](MeshWriter.md) writes the modes
correctly.
```

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"HDF5Writer"` (or the block name). |
| `extraFields` | DOF types written as separate data sets in `nodeData`, when the mesh has them. | Array | Optional; default `["rx","ry","rz","temp","pres","phase"]`. A single string is read as a list of characters. |
| `prefix` | Name of the file without extension. | String | Optional; default the input file name without `.pro`. Relative to the working directory. |
| `extension` | Extension of the file. | String | Optional; default `".h5"`. |

```{note}
The module has no working `interval` key. The constructor sets
`interval = 1` unless the input file has a key `interval` at the top level
(outside all blocks), so an `interval` in the module block is overwritten
and the module writes after every step. The key `singleFile = false`
(one file per output) stops the analysis at the first output with
`AttributeError: 'HDF5Writer' object has no attribute 'cycle'`.
```

## Examples

(hdf5writer-example-1)=
### Example 1: patch test

From the patch test of Section 2.6 (pp. 53–62) of the book,
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro):

```text
outputModules = ["vtk","output","h5"];

...

h5 =
{
  type = "HDF5Writer";
};
```

`PatchTest4.h5` has `cycleCount = 1` and one group `cycle1`. The node IDs
of this mesh are not consecutive (`nodes/nodeIDs` is `[0, 1, 22, 3, 14, 5,
6, 99]`); `connectivity` refers to the rows, so the first element, with the
nodes 0, 1, 5 and 14, has the entries `[0, 1, 5, 4]`.

This is an illustration, not a file of the repository, of how the results
can be read with `h5py`:

```python
import h5py

with h5py.File( "PatchTest4.h5" , "r" ) as f:
    nCycles = f.attrs["cycleCount"]
    last    = f[f"cycle{nCycles}"]
    ids     = last["nodes/nodeIDs"][:]
    disp    = last["nodeData/displacements"][:]
    s11     = last["nodeData/S11"][:]
```

### Example 2: history of a non-linear analysis

From [`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro),
a peel test with [Interface](../elements/interface.md) elements and
[DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md):

```text
outputModules = ["vtk","graph","contour","h5"];

...

h5 =
{
  type = "HDF5Writer"
}
```

The analysis takes 28 steps; `PeelTest60.h5` has the groups `cycle1` to
`cycle28`, each with the element groups `ContElem` and `InterfaceElem`,
the nodal data `displacements`, `S11`, `S22`, `S12` and the interface
tractions `Tn` and `Ts`. The family of the interface elements is 1.

### Example 3: eigenmodes

From
[`examples/solver/dynEigSolver/beamDyn.pro`](../../examples/solver/dynEigSolver/beamDyn.pro),
with [DynEigSolver](../solvers/DynEigSolver.md) and five modes:

```text
outputModules = ["vtk","h5"];

...

h5     =
{
  type = "HDF5Writer";
};
```

`beamDyn.h5` contains `eigenvals` with the five angular frequencies and
`nodeData/modes` with the shape (5, 11, 2, 5) of the warning in
[Eigenmodes](#hdf5writer-modes).

### Additional examples

- Buckling analysis:
  [`examples/solver/buckEigSolver/eulerBuck.pro`](../../examples/solver/buckEigSolver/eulerBuck.pro),
  [`examples/elements/beam/verticalColumn.pro`](../../examples/elements/beam/verticalColumn.pro).
- Several solvers in one analysis:
  [`examples/solver/multisolver/multisolver_test01.pro`](../../examples/solver/multisolver/multisolver_test01.pro).

(hdf5writer-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/io/HDF5Writer.py`, class
  {py:class}`pyfem.io.HDF5Writer.HDF5Writer`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- The module needs the Python package `h5py`.
- `writeCycle( cdat , globdat , method )` writes into an HDF5 file or
  group `cdat`; `method` is `"all"` (results) or `"modes"`.
  [MicroModel](../materials/micromodel.md) creates an `HDF5Writer` and calls
  `writeCycle` directly to export the micro models.

### globdat attributes

The module reads `globdat.prefix` (constructor),
`globdat.solverStatus.cycle`, `globdat.elements` (iteration, `groups`,
`getIndices`, `getFamilyIDs`), `globdat.nodes`, `globdat.dofs`,
`globdat.state`, `globdat.outputNames` with `globdat.getData`, and, when
they exist, `globdat.elementData`, `globdat.eigenvecs` and
`globdat.eigenvals`. It writes nothing to `globdat`.

### Pitfalls

- `if not hasattr( props , "interval" )` tests the global properties
  instead of the module (`self`), so the `interval` of the module block is
  overwritten with 1; with a global `interval` key and none in the block,
  `self.interval` does not exist.
- With `singleFile = False`, `run` uses `self.cycle` before it is set.
- In the `"modes"` branch, `globdat.eigenvecs[ dofIndex ]` takes a row of
  the matrix of all eigenvectors instead of an entry of the loop variable
  `eigenvecs`, which gives the extra axis of `modes`.
- The files opened in `run` are not closed explicitly; they are closed when
  the `h5py.File` object is deleted at the end of `run`.
- `dofs = self.dispDofs[:coordinates.shape[1]]` makes the displacement
  columns follow the number of coordinates; `dispDofs` can be overwritten
  from the input file, like `extraFields`.
- The data sets use the HDF5 types `'f'` (float32) and `'i'` (int32).

### Extending

New data sets are added in `writeCycle`. Use `dtype=float` or `'f8'` for
double precision. See [developing I/O modules](../develop/io_dev.md).

## See also

- [Output modules in an analysis](#outputwriter-output-modules).
- [MeshWriter](MeshWriter.md): the same data as VTK files for ParaView.
- [ROMSnapshotWriter](ROMSnapshotWriter.md): an HDF5 file with state
  snapshots for reduced-order models.
- [OutputWriter](OutputWriter.md), [GraphWriter](GraphWriter.md),
  [ContourWriter](ContourWriter.md).
- [Modules](../modules.md).
- [Developing I/O modules](../develop/io_dev.md).

### Textbook

- Section 1.6, pp. 25–29: the PyFEM finite element library.
- Section 2.6, pp. 53–62: the patch test of Example 1.
