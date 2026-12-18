# ROMSnapshotWriter

`ROMSnapshotWriter` is an output module that collects snapshots for a
reduced-order model: after every step of the solver, it appends the
complete state vector to an HDF5 file. On the first write it also stores the
mesh (nodal coordinates, element connectivity) and a map from the nodes to
their displacement degrees of freedom. It is the first, offline stage of the
reduced-order workflow of PyFEM: the snapshots are turned into a basis by
[`ROMBasisBuilder`](../solvers/ROMBasisBuilder.md) and used by
[`ReducedOrderSolver`](../solvers/ReducedOrderSolver.md) (see
[Reduced-order workflow](#romsnapshotwriter-workflow)).

The module works with any solver; in the examples it runs next to
[`NonlinearSolver`](../solvers/NonlinearSolver.md). To write results for
post-processing, use [`HDF5Writer`](HDF5Writer.md) or
[`MeshWriter`](MeshWriter.md) instead.

## Implementation

(romsnapshotwriter-workflow)=
### Reduced-order workflow

A reduced-order analysis in PyFEM consists of three separate runs, which
exchange one HDF5 file (`clamped.h5` in the examples in `examples/rom/`):

| Stage | Module | Example input files | Reads from the HDF5 file | Writes to the HDF5 file |
| --- | --- | --- | --- | --- |
| 1. Collect snapshots | [`ROMSnapshotWriter`](ROMSnapshotWriter.md): output module, next to a full-order solver such as `NonlinearSolver` | `clamped_beam_training1.pro`, `clamped_beam_training2.pro`, `clamped_beam_training3.pro` | – | `state` (one row per step), `elements`, `nodes`, `dofs` |
| 2. Build the basis | [`ROMBasisBuilder`](../solvers/ROMBasisBuilder.md): solver | `clamped_beam_prepare.pro` | `state` | `modes`, `eigenvals` |
| 3. Reduced solve | [`ReducedOrderSolver`](../solvers/ReducedOrderSolver.md): solver | `clamped_beam_ROM.pro`, `clamped_beam_online.pro` | `modes` | – |

The file is given by the key `filename` in stages 1 and 2 and by `modes` in
stage 3. All runs must use the same mesh and degree-of-freedom types, so
that the rows of `state` and `modes` refer to the same degrees of freedom;
only the loads may differ. The datasets are described in
[HDF5 file](#romsnapshotwriter-file). The snapshot writer appends to an
existing file: delete the file before collecting a new set of snapshots.

### Algorithm

- **Construction**: the file is opened in append mode (`"a"`): an existing
  file is kept, a missing one is created. It stays open until the end of
  the run.
- **Every call** (after every step of the solver):
  - when the file has no dataset `state` yet, the module creates it with
    the current state vector as its first row, and writes the mesh datasets
    (`elements`, `nodes`, `dofs`);
  - otherwise it adds the current state vector as a new row of `state`.

A snapshot is the state at the end of a step, `globdat.state`: the values of
*all* degrees of freedom, in the global numbering, including prescribed
ones and degrees of freedom of other types than displacements. A run with
`NonlinearSolver` and its default of five steps adds five snapshots.
Because the file is appended to, snapshots of several runs (for example
several load cases) accumulate in one file, as in the examples. Running a
training file twice stores its snapshots twice.

(romsnapshotwriter-file)=
### HDF5 file

The datasets of the file, with $m$ the number of snapshots, $n$ the number
of degrees of freedom, $n_{\mathrm{node}}$ the number of nodes and $d$ the
number of coordinates per node:

| Dataset | Shape | Type | Written by | Contents |
| --- | --- | --- | --- | --- |
| `state` | $m \times n$ | float32 | `ROMSnapshotWriter`, every call | One snapshot per row. |
| `nodes/coordinates` | $n_{\mathrm{node}} \times d$ | float32 | `ROMSnapshotWriter`, first call | Nodal coordinates, in the order of the nodes in the mesh. |
| `elements/connectivity` | total number of element nodes | int32 | `ROMSnapshotWriter`, first call | Nodes of all elements, one element after the other, as zero-based positions in `nodes/coordinates` (not node IDs). |
| `elements/offsets` | number of elements | int32 | `ROMSnapshotWriter`, first call | End of each element in `connectivity` (cumulative number of nodes, as in VTK). |
| `dofs` | $n_{\mathrm{node}} \times d$ | int32 | `ROMSnapshotWriter`, first call | Global index of the degrees of freedom `u`, `v` (and `w`) of each node, that is the column of `state`; −1 when the type does not exist. |
| `modes` | $n \times n$ | float32 | [`ROMBasisBuilder`](../solvers/ROMBasisBuilder.md) | Basis vectors, one per column. |
| `eigenvals` | $\min(m, n)$ | float32 | [`ROMBasisBuilder`](../solvers/ROMBasisBuilder.md) | Singular values of the snapshot matrix. |

The mesh datasets and `dofs` are not used by the PyFEM modules; they allow
other programs to plot snapshots and modes on the mesh.

### Output

The module writes only the HDF5 file; it writes nothing to the log.

## Parameters

The module is activated by a name in `outputModules`, with a block of that
name:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"ROMSnapshotWriter"`. |
| `filename` | Name of the HDF5 file, including the extension. | String | Optional; default: the name of the input file with the extension `.h5` (for example `clamped_beam_training1.h5`). Relative to the working directory. |

To collect the snapshots of several runs in one file, give all of them the
same `filename`.

## Examples

### Example 1: training run of the clamped beam

From
[`examples/rom/clamped_beam_training1.pro`](../../examples/rom/clamped_beam_training1.pro),
a full-order run of a clamped beam with a vertical force at its free end
(mesh file `clamped_beam1.dat`; its horizontal force is not read, see
the examples of
[`ReducedOrderSolver`](#reducedordersolver-examples)):

```text
solver =
{
  type = "NonlinearSolver";
};

outputModules = ["vtk","rom"];

rom =
{
  type = "ROMSnapshotWriter";

  filename = "clamped.h5";
};

vtk =
{
  type = "MeshWriter";
};
```

The name `rom` in `outputModules` refers to the block `rom`. The solver
makes five steps, so the run adds five rows to `state` in `clamped.h5`.

### Additional examples

- [`examples/rom/clamped_beam_training2.pro`](../../examples/rom/clamped_beam_training2.pro)
  and
  [`examples/rom/clamped_beam_training3.pro`](../../examples/rom/clamped_beam_training3.pro):
  the same model with other forces, writing to the same file. After the
  three training runs, `state` has 15 rows of 366 degrees of freedom. See
  [`ReducedOrderSolver`](../solvers/ReducedOrderSolver.md) for the whole
  workflow.

## Developer notes

### Source and classes

- Source: `pyfem/io/ROMSnapshotWriter.py`, class
  {py:class}`pyfem.io.ROMSnapshotWriter.ROMSnapshotWriter`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Helper: `h5py`. The module is created by `OutputManager`
  (`pyfem/io/OutputManager.py`) and its `run` is called after every call of
  the solver.
- Private methods: `_write_mesh_data` (creates the groups `elements` and
  `nodes`), `_write_element_data`, `_write_node_data` and
  `_build_dof_map`.

### globdat

| Attribute | Use |
| --- | --- |
| `globdat.prefix` | Default file name. |
| `globdat.state` | The snapshot. |
| `globdat.elements` | Iterated for the connectivity (all element groups). |
| `globdat.nodes` | `keys()`, `getNodeCoords` and `getIndices`, for coordinates and zero-based node positions. |
| `globdat.dofs` | `dofTypes` and `getForType`, for the map `dofs`. |

The module does not change `globdat`.

### Pitfalls

- The state is stored in single precision (`dtype="f"`), so a snapshot
  keeps about seven significant digits.
- The mesh datasets are written only when `state` does not exist. A file
  that has `elements` or `nodes` but no `state` makes `create_group` fail.
- Appending a snapshot of another length (a run with another mesh) stops
  with a `TypeError` (`Can't broadcast`), after `state` has been resized:
  the file is left with an extra row of zeros.
- `HDF5Writer` uses the same default file name (`<input file>.h5`) and
  opens it in write mode; give one of the two modules another file name
  when both are used.
- The `dofs` map covers only `u`, `v` and `w`; the columns of other
  degree-of-freedom types (for example `phase` or `temp`) can be found with
  `globdat.dofs.getForType`.

See [developing I/O modules](../develop/io_dev.md) for the general
procedure.

## See also

- [`ROMBasisBuilder`](../solvers/ROMBasisBuilder.md): computes the basis
  from the snapshots (stage 2).
- [`ReducedOrderSolver`](../solvers/ReducedOrderSolver.md): the reduced
  solve (stage 3).
- [`HDF5Writer`](HDF5Writer.md): HDF5 output for post-processing.
- [Modules](../modules.md).
- [Developing I/O modules](../develop/io_dev.md).
