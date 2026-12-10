# MeshWriter

`MeshWriter` writes the mesh and the results of an analysis to VTK files
for visualisation in [ParaView](https://www.paraview.org) or another VTK
viewer. In every output step it writes one VTK XML unstructured grid file
(`.vtu`) with the nodes, the elements, the displacements and other nodal
fields, the nodal output of the elements (for example the stresses) and the
eigenmodes of an eigenvalue analysis. A ParaView collection file (`.pvd`)
lists all `.vtu` files with their cycle number, so that ParaView can show
the results as an animation. `MeshWriter` is the standard module for
contour plots of a model; for curves use [GraphWriter](GraphWriter.md), for
numbers along a line of nodes [ContourWriter](ContourWriter.md), and for
all results in one file [HDF5Writer](HDF5Writer.md).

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

When the module runs in a cycle that is a multiple of `interval`, it:

1. writes the file `<prefix>_t<cycle>.vtu`:
   - the coordinates of all nodes, in the order of the mesh file (2D
     coordinates get $z = 0$);
   - the elements of `elementGroup` as VTK cells (see
     [Cells](#meshwriter-cells));
   - the nodal fields of [Output](#meshwriter-output);
2. rewrites the file `<prefix>.pvd` with all `.vtu` files written so far.

In other cycles the module does nothing. The node IDs and element IDs of
the mesh file are not written: VTK numbers the points and cells from 0 in
the order of the mesh file.

(meshwriter-output)=
### Output

**Files.** With the default prefix, the input file `PatchTest4.pro` gives:

| File | Content |
| --- | --- |
| `PatchTest4_t1.vtu` | VTK XML unstructured grid of cycle 1. |
| `PatchTest4.pvd` | ParaView collection with one `DataSet` entry per `.vtu` file, with `timestep` the cycle number. |

Open the `.pvd` file in ParaView to see all steps. For example, for
`NewtonRaphson.pro` with `interval = 5` and 20 steps:

```text
<VTKFile byte_order='LittleEndian' type='Collection' version='0.1'>
<Collection>
<DataSet file='NewtonRaphson_t5.vtu' groups='' part='0' timestep='5'/>
<DataSet file='NewtonRaphson_t10.vtu' groups='' part='0' timestep='10'/>
<DataSet file='NewtonRaphson_t15.vtu' groups='' part='0' timestep='15'/>
<DataSet file='NewtonRaphson_t20.vtu' groups='' part='0' timestep='20'/>
</Collection>
</VTKFile>
```

The `timestep` is the cycle number, not the time of a dynamic analysis.
The eigenvalue solvers do not increase the cycle number, so their output is
`<prefix>_t0.vtu`.

**Point data** (one value or vector per node):

| Array | Components | When |
| --- | --- | --- |
| `displacements` | 3: `u`, `v`, `w` (`w` = 0 in 2D) | The mesh has the DOF `u`. |
| `temperature` | 1 | The mesh has the DOF `temp`. |
| `phase` | 1 | The mesh has the DOF `phase`; the values are always zero, see the warning below. |
| `mode0`, `mode1`, ... | 3: `u`, `v`, `w` | `globdat.eigenvecs` exists (after [DynEigSolver](../solvers/DynEigSolver.md) or [BuckEigSolver](../solvers/BuckEigSolver.md)). |
| one array per nodal output label, for example `S11`, `S22`, `S12`, `Tn` | 1 | The elements write nodal output; the value is the average over the integration points of the elements connected to the node. |

Other DOFs, such as the rotations `rx`, `ry`, `rz` of beams and shells or
the pressure `pres`, are not written. The degrees of freedom are those of
the current state `globdat.state`; the coordinates are those of the
undeformed mesh (use the ParaView filter *Warp By Vector* with
`displacements` to show the deformed shape).

**Cell data**: one array per label of the element output
(`globdat.elementData`). No element in PyFEM writes element output at the
moment.

```{warning}
The `phase` array is always zero. `storeDofField` in
`pyfem/util/vtkUtils.py` replaces every single DOF type by `"temp"`, so for
a phase-field model it looks for the DOF `temp`, does not find it and
writes zeros. The phase field is correct in the table of
[OutputWriter](OutputWriter.md) and in the `phase` data set of
[HDF5Writer](HDF5Writer.md).
```

**Format.** With `format = "binary"` (default) the data arrays are
compressed with zlib and written as base64 text inside the XML file; any
other value gives ASCII arrays (`format="ascii"`), which are larger but
readable.

(meshwriter-cells)=
### Cells

The VTK cell type follows from the element family (`element.family`,
`"CONTINUUM"` unless the element sets another value), the dimension of the
mesh and the number of nodes. Higher-order elements are written as linear
cells through their corner nodes. The node numbers in the table count
from 1 in the order of the element line in the mesh file.

| Family | Mesh | Nodes | VTK cell |
| --- | --- | --- | --- |
| `CONTINUUM` | 2D | 2 | line |
| | | 3, 4 | triangle, quadrilateral |
| | | 6 | triangle through nodes 1, 3, 5 |
| | | 8, 9 | quadrilateral through nodes 1, 3, 5, 7 |
| | 3D | 4, 5, 6, 8 | tetrahedron, pyramid, wedge, hexahedron |
| | | 16 | hexahedron through nodes 1, 3, 5, 7, 9, 11, 13, 15 |
| `INTERFACE` | 2D | 4 | two lines: nodes 1–2 and 3–4 |
| | 3D | 8 | two quadrilaterals: nodes 1–4 and 5–8 |
| `SURFACE` | 2D | 2 | line |
| | 3D | 3, 4 | triangle, quadrilateral |
| `BEAM` | any | 2 | line |
| | | 3 | line from node 1 to node 3 |
| `SHELL` | any | 3, 4 | triangle, quadrilateral |

The elements with another family than `CONTINUUM` are
[Interface](../elements/interface.md) (`INTERFACE`),
[ThermalBC](../elements/thermalbc.md) (`SURFACE`), the beam and truss
elements, for example [KirchhoffBeam](../elements/kirchhoffbeam.md) and
[Truss](../elements/truss.md) (`BEAM`), and the plate and shell elements
`Plate` and `ReissnerMindlinShell` (`SHELL`). All other elements, also
[DistributedLoad](../elements/distributedload.md) and
[ThermoSurface](../elements/thermosurface.md), are written as continuum
cells: a 2-node edge becomes a line, but a 4-node face in a 3D mesh becomes
a tetrahedron and a 3-node face in a 3D mesh stops the analysis.

Other combinations stop the analysis with a `NotImplementedError` (for
example `Only 4, 5, 6, 8 and 16 node continuum elements in 3D.`). A 6-node
interface element in 3D stops with an `AttributeError` (`vtkTria`), and a
mesh with one coordinate per node cannot be written.

```{note}
For a 6-node triangle, nodes 1, 3 and 5 are the corner nodes only when the
nodes of the element alternate between corner and mid-side node, as in the
8-node quadrilateral. The 6-node triangle of `pyfem/util/shapeFunctions.py`
has the corner nodes first (nodes 1, 2, 3), so the VTK triangle of such an
element uses one mid-side node. Check the plot of a mesh with 6-node
triangles.
```

To leave out load, boundary or interface elements, write only the
continuum group with `elementGroup` (see
[Example 3](#meshwriter-example-3)).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"MeshWriter"` (or the block name). |
| `interval` | Write the files in every cycle that is a multiple of `interval`. | Integer | Optional; default 1. |
| `elementGroup` | Element group or groups to write. | String or Array | Optional; default `"All"` (all elements). A list of group names is accepted. |
| `format` | Data format of the `.vtu` files. | String | Optional; default `"binary"`; any other value gives ASCII. |
| `prefix` | First part of the file names. | String | Optional; default the input file name without `.pro`. Relative to the working directory; see [Example 2](#meshwriter-example-2). |

The keys `extraFields`, `beam` and `interface`, which appear in some
example files, are accepted but have no effect: the fields and cells
written follow from the DOFs and the element families.

## Examples

### Example 1: patch test

The minimal block, from the patch test of Section 2.6 (pp. 53–62) of the
book,
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro):

```text
outputModules = ["vtk","output","h5"];

vtk =
{
  type = "MeshWriter";
};
```

`PatchTest4_t1.vtu` contains 8 points and 5 quadrilaterals, with the point
data `displacements`, `S11`, `S22` and `S12`.

(meshwriter-example-2)=
### Example 2: output interval and prefix

From
[`examples/ch03/NewtonRaphson.pro`](../../examples/ch03/NewtonRaphson.pro),
a cantilever with [NonlinearSolver](../solvers/NonlinearSolver.md) and 20
load steps:

```text
outputModules = ["mesh" , "graph" ];

mesh =
{
  type     = "MeshWriter";
  prefix   = "NewtonRaphson";
  interval = 5;
};
```

The module writes `NewtonRaphson_t5.vtu`, `NewtonRaphson_t10.vtu`,
`NewtonRaphson_t15.vtu`, `NewtonRaphson_t20.vtu` and `NewtonRaphson.pvd`.
Because of the `prefix` key these files are written in the working
directory, while the file of the `GraphWriter` is written next to the input
file: `pyfem ch03/NewtonRaphson.pro` gives `NewtonRaphson.pvd` and
`ch03/NewtonRaphson.out`.

(meshwriter-example-3)=
### Example 3: continuum elements only

In a peel test with [Interface](../elements/interface.md) elements, only
the continuum elements are written. From
[`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro):

```text
outputModules = ["vtk","graph","contour","h5"];

vtk =
{
  type = "MeshWriter";

  elementGroup = "ContElem";
};
```

The group name `ContElem` is the name of the element group in the input
file and in the `<Elements>` block of the mesh file. The interface
tractions `Tn` and `Ts` are still written as point data, because the nodal
output of all elements is written.

### Example 4: beam elements

[KirchhoffBeam](../elements/kirchhoffbeam.md) elements are written as
lines. From the beam example of Section 9.2 (pp. 317–321) of the book,
[`examples/ch09/KirchhoffEuler.pro`](../../examples/ch09/KirchhoffEuler.pro):

```text
mesh =
{
  type = "MeshWriter";
  beam = true;
};
```

The key `beam` has no effect: the elements are lines because the element
sets its family to `"BEAM"`. The rotations of the beam are not written.

### Example 5: eigenmodes

After an eigenvalue analysis the eigenvectors are written as the point data
`mode0`, `mode1`, .... From
[`examples/solver/dynEigSolver/beamDyn.pro`](../../examples/solver/dynEigSolver/beamDyn.pro),
with [DynEigSolver](../solvers/DynEigSolver.md) and five modes:

```text
outputModules = ["vtk","h5"];

vtk =
{
  type = "MeshWriter";

  interval = 1;
};
```

This gives `beamDyn_t0.vtu` with the arrays `displacements` (zero) and
`mode0` to `mode4`, and `beamDyn.pvd`.

### Additional examples

- Explicit dynamics, Section 5.3 (pp. 149–152) of the book:
  [`examples/ch05/StressWave_20x20.pro`](../../examples/ch05/StressWave_20x20.pro)
  (`interval = 10`).
- 3D continuum:
  [`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro),
  [`examples/contact/contact_test3D_01.pro`](../../examples/contact/contact_test3D_01.pro).
- Damage and delamination:
  [`examples/ch06/ContDamExample.pro`](../../examples/ch06/ContDamExample.pro),
  [`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro).
- Plates and shells:
  [`examples/plate/plate_test_01.pro`](../../examples/plate/plate_test_01.pro),
  [`examples/elements/reissnermindlin/nonlinear/pinched_hemisphere.pro`](../../examples/elements/reissnermindlin/nonlinear/pinched_hemisphere.pro).
- Phase field (with the ineffective `extraFields = "phase"`):
  [`examples/elements/phasefield/PhaseFieldPatch4.pro`](../../examples/elements/phasefield/PhaseFieldPatch4.pro).
- Representative volume elements:
  [`examples/models/rve/rve_test01.pro`](../../examples/models/rve/rve_test01.pro).

(meshwriter-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/io/MeshWriter.py`, class
  {py:class}`pyfem.io.MeshWriter.MeshWriter`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- VTK helpers in `pyfem/util/vtkUtils.py` (module
  {py:mod}`pyfem.util.vtkUtils`): `storeNodes`, `storeElements` and
  `insertElement` (with one `insert...` function per family and dimension),
  `storeDofFields`, `storeDofField`, `storeNodeField`, `storeElementField`.
- The module needs the Python package `vtk`; without it, importing the
  module raises an `ImportError`.
- [MicroModel](../materials/micromodel.md) uses `MeshWriter.writeCycle` and
  `writePvd` directly to export the micro models.

### Methods

- `run( props , globdat )` checks the interval and calls
  `writeCycle( globdat.state , props , globdat )` and `writePvd()`. When
  `globdat.state` is a 2D array, `writeCycle` is called for every column,
  with the same file name, so only the last column is kept, and the `.pvd`
  file lists that file several times. No solver in PyFEM stores a 2D
  state.
- `writeCycle` builds a `vtkUnstructuredGrid` and writes it with
  `vtkXMLUnstructuredGridWriter`. It appends the file name and the cycle to
  `self.vtufiles` and `self.cycles`.
- `writePvd` rewrites the whole `.pvd` file from these lists.

### globdat attributes

The module reads `globdat.prefix` (constructor), `globdat.solverStatus.cycle`,
`globdat.state`, `globdat.nodes` (coordinates, order, `rank`),
`globdat.elements` (`iterElementGroup`, `family`), `globdat.dofs`,
`globdat.outputNames` with `globdat.getData`, and, when they exist,
`globdat.eigenvecs` and `globdat.elementData`. It writes nothing to
`globdat`.

### Pitfalls

- The `.pvd` file contains the file names with the prefix, which includes
  the directory of the input file. ParaView reads these names relative to
  the `.pvd` file. When `pyfem` is started from another directory (for
  example `pyfem ch13/PeelTest60.pro`), `ch13/PeelTest60.pvd` refers to
  `ch13/PeelTest60_t1.vtu`, which ParaView looks for in `ch13/ch13/`. Start
  `pyfem` in the directory of the input file, or open the `.vtu` files
  directly.
- `storeDofField` replaces a single DOF type by `["temp"]` (see the warning
  in [Output](#meshwriter-output)); the `phase` field is therefore zero.
- Element output is stored per element of the whole mesh
  (`len(globdat.elements)` values), while the grid contains only the cells
  of `elementGroup` and two cells per interface element. With a restricted
  group or with interface elements, the number of cell values does not
  match the number of cells. The element output is also not divided by its
  weights, and `globdat.elementData` is never reset.
- `insert3Dinterface` uses `vtk.vtkTria`, which does not exist.
- The family is set by `Element.__init__` to `"CONTINUUM"`. An element
  that sets `self.family` *before* calling `Element.__init__` (as
  `DistributedLoad` does) keeps `"CONTINUUM"`; set it after the call.
- The attributes `extraFields`, `beam` and `interface` are set in the
  constructor but not used.

### Extending

A new cell type is added in `insertElement` in `pyfem/util/vtkUtils.py`,
for example a new family or node count. A new nodal field is added in
`storeDofFields` (DOF fields) or with `storeNodeField` in `writeCycle`. See
[developing I/O modules](../develop/io_dev.md).

## See also

- [Output modules in an analysis](#outputwriter-output-modules).
- [HDF5Writer](HDF5Writer.md): the same data in one HDF5 file.
- [OutputWriter](OutputWriter.md), [GraphWriter](GraphWriter.md),
  [ContourWriter](ContourWriter.md).
- [Elements overview](../elements/overview.md).
- [Modules](../modules.md).
- [Developing I/O modules](../develop/io_dev.md).

### Textbook

- Section 1.6, pp. 25–29: the PyFEM finite element library.
- Section 2.6, pp. 53–62: the patch test of Example 1.
- Section 9.2, pp. 317–321: the Kirchhoff beam of Example 4.
- Section 5.3, pp. 149–152: the stress wave example.
