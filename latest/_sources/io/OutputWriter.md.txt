# OutputWriter

`OutputWriter` writes a table with the state of all nodes to a text file:
for every node the values of all degrees of freedom, the internal force
for every degree of freedom, and the nodal output of the elements (for
example the stresses `S11`, `S22`, `S12`). The file is rewritten after every
step of the solver, so at the end of the analysis it contains the final
state. The same table can also be printed on the screen. Use it for small
models, for example to check a patch test; for larger models and for the
history of an analysis use
[MeshWriter](MeshWriter.md) (VTK files for ParaView),
[GraphWriter](GraphWriter.md) (load-displacement curves),
[ContourWriter](ContourWriter.md) (results along a line of nodes) or
[HDF5Writer](HDF5Writer.md) (all results in one HDF5 file).

This page also describes how output modules in general are activated, when
they run and which data they can use; see
[Output modules in an analysis](#outputwriter-output-modules). The PyFEM
finite element library, of which the output modules are part, is
introduced in Section 1.6 (pp. 25–29) of *Non-Linear Finite Element
Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012).

(outputwriter-output-modules)=
## Output modules in an analysis

(outputwriter-activation)=
### Activation

Output modules are listed in the key `outputModules` of the input file. For
every name in the list, a block with that name gives the `type` of the
module and its parameters:

```text
outputModules = ["vtk","output"];

vtk =
{
  type = "MeshWriter";
};

output =
{
  type = "OutputWriter";

  onScreen = true;
};
```

The names (`vtk`, `output`) are free. The `type` is the name of the class
and of its file in `pyfem/io/`: `type = "X"` loads class `X` from
`pyfem/io/X.py`. When a block has no `type`, its name is used as the type,
so a block called `GraphWriter` without a `type` key is a `GraphWriter`:

```text
outputModules = [ "GraphWriter" ];

GraphWriter =
{
  columns = [ "disp" , "load" ];
  ...
};
```

Every name in `outputModules` must have a block, also when the module has no
parameters:

```{warning}
A name in `outputModules` without a block of that name is not loaded. When
it is the first name in the list, the analysis stops with
`UnboundLocalError: cannot access local variable 'outputClass'`; otherwise a
second module of the previous type is created, without parameters (for
example `outputModules = ["graph","MeshWriter"];` without a `MeshWriter`
block creates a second `GraphWriter`, which stops with
`AttributeError: ... no attribute 'columns'`). Always write at least
`MeshWriter = { type = "MeshWriter"; };`.
```

All keys of the block are copied to the module, also misspelled ones; a
misspelled key (for example `onscreen` instead of `onScreen`) is silently
ignored. When no `outputModules` key is given, no output files are written.

(outputwriter-when)=
### When output modules run

The program `pyfem` runs the analysis in this loop:

```python
solver = Solver( props , globdat )
output = OutputManager( props , globdat )

while globdat.active:
    solver.run( props , globdat )
    output.run( props , globdat )
```

The output modules are created after the solver, in the order of
`outputModules`, and each `output.run` calls the `run` method of every
module in that order. One call of `solver.run` is one step (cycle) of the
solver: one load step of [NonlinearSolver](../solvers/NonlinearSolver.md)
or [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md), one time
step of [ExplicitSolver](../solvers/ExplicitSolver.md), or the complete
analysis of [LinearSolver](../solvers/LinearSolver.md) and the eigenvalue
solvers. The output modules therefore run once after every step, including
the last step, in which the solver sets `globdat.active = False`. The cycle
number
`globdat.solverStatus.cycle` is 1 in the first step; the eigenvalue solvers
do not increase it, so their output has cycle 0.

Modules with an `interval` key ([MeshWriter](MeshWriter.md),
[ContourWriter](ContourWriter.md)) write only in the cycles that are a
multiple of `interval`. [GraphWriter](GraphWriter.md) also writes one line
when it is created, before the first step.

(outputwriter-data)=
### Data available to output modules

Every module receives `globdat`, the global data of the analysis. The
modules use:

| Data | Where | Remarks |
| --- | --- | --- |
| Nodal degrees of freedom | `globdat.state`, `globdat.Dstate` | Indexed with `globdat.dofs.getForType( nodeID , dofType )`; the DOF types are `globdat.dofs.dofTypes`, for example `u`, `v`, `w`, `temp`, `phase`. |
| Nodal force vectors | `globdat.fint`, `globdat.fhat` | Internal force and external force, same indexing. |
| Velocity, acceleration | `globdat.velo`, `globdat.acce` | Dynamic analyses. |
| Nodal output | `globdat.outputNames`, `globdat.getData( name , nodes )` | Element results added to the nodes with `appendNodalOutput`, for example `S11`; see below. |
| Element output | `globdat.elementData` | Results per element added with `appendElementOutput`; only present when an element calls this method. |
| Solver status | `globdat.solverStatus` | `cycle`, `iiter` (number of iterations), `time`, `dtime`, `lam`. |
| Solver results | for example `globdat.lam`, `globdat.eigenvals`, `globdat.eigenvecs` | Attributes set by the solver or by a model, for example `equivStress` and `equivStrain` of the [RVE model](../models/rve.md). |
| Analysis data | `globdat.prefix`, `globdat.active`, `globdat.nodes`, `globdat.elements` | `prefix` is the name of the input file without the extension `.pro`. |

**Nodal output.** Elements add results at their integration points to the
nodes with `appendNodalOutput( labels , data )`; the labels usually come
from the material (`S11`, `S22`, ... for most materials, `Tn` and `Ts` for
cohesive laws). For every label, `globdat` has an array with the sum of the
contributions per node and an array with the weights; `globdat.getData`
returns the average over all integration points of all elements connected
to the node. The arrays are cleared at the start of every assembly, so an
output module sees the results of the last assembly of the step, normally
the converged state.

**Element output.** `appendElementOutput( labels , data )` adds one value
per element to `globdat.elementData`. No element in PyFEM calls this method
at the moment, so `MeshWriter` and `HDF5Writer`, the only modules that write
element output, write none.

The table below shows what each module writes.

| Module | Files | DOFs | `fint` | Nodal output | Element output | Other |
| --- | --- | --- | --- | --- | --- | --- |
| `OutputWriter` | `<prefix>_glob.out`, rewritten every step | all | yes | yes | no | |
| [MeshWriter](MeshWriter.md) | `<prefix>_t<cycle>.vtu`, `<prefix>.pvd` | `u`, `v`, `w`, `temp` | no | yes | yes | eigenmodes |
| [GraphWriter](GraphWriter.md) | `<prefix>.out`, `<prefix>.png` | selected | selected | selected | no | any `globdat` or `solverStatus` attribute |
| [ContourWriter](ContourWriter.md) | `<prefix>-contour-<k>.out` | all, selected nodes | no | yes | no | |
| [HDF5Writer](HDF5Writer.md) | `<prefix>.h5` | `u`, `v`, `w` and extra fields | no | yes | yes | eigenmodes and eigenvalues |

All file names start with `globdat.prefix`, the path of the input file as
given on the command line without `.pro`. The files are therefore written
in the directory of the input file, also when `pyfem` is started from
another directory. A `prefix` key in the module block replaces this prefix;
this path is relative to the working directory.

## Implementation

### Algorithm

Each time the module runs:

1. It logs a header with the module name (only at log level `debug`).
2. With `onScreen = true`, it prints the table to the standard output.
3. It opens the output file for writing, which removes the previous
   content, writes the table and closes the file.

The module has no `interval` key: it runs after every step.

(outputwriter-output)=
### Output

The file is `<prefix>_glob.out`, for example `PatchTest4_glob.out` for the
input file `PatchTest4.pro`. It contains one header line, a line of dashes
and one line per node, in the order of the nodes in the mesh file:

- the node ID;
- the value of every degree of freedom of the node, in the order of
  `globdat.dofs.dofTypes` (columns `u`, `v`, ...);
- the internal force for every degree of freedom (columns `fint-u`,
  `fint-v`, ...);
- the nodal output, averaged over the elements connected to the node, in
  the order of `globdat.outputNames` (for example `S11`, `S22`, `S12`).

All values are written in the format `10.3e`. The internal force at a
node with a prescribed displacement is the reaction force. For
[Example 1](#outputwriter-example-1) the file is:

```text
     Node |    u            v           fint-u       fint-v       S11          S22          S12
    ---------------------------------------------------------------------------------
       0  |    0.000e+00    0.000e+00   -1.280e+02   -1.840e+02    1.333e+03    1.333e+03    4.000e+02
       1  |    2.400e-04    1.200e-04    3.200e+01   -1.360e+02    1.333e+03    1.333e+03    4.000e+02
      22  |    3.000e-04    2.400e-04    1.280e+02    1.840e+02    1.333e+03    1.333e+03    4.000e+02
       3  |    6.000e-05    1.200e-04   -3.200e+01    1.360e+02    1.333e+03    1.333e+03    4.000e+02
      14  |    5.000e-05    4.000e-05   -2.842e-14   -9.948e-14    1.333e+03    1.333e+03    4.000e+02
       5  |    1.950e-04    1.200e-04   -3.375e-14    9.948e-14    1.333e+03    1.333e+03    4.000e+02
       6  |    2.000e-04    1.600e-04    2.132e-14    8.527e-14    1.333e+03    1.333e+03    4.000e+02
      99  |    1.200e-04    1.200e-04   -8.882e-15    8.527e-14    1.333e+03    1.333e+03    4.000e+02
```

The file does not contain the cycle number. The table on the screen is the
same; it is printed after every step, so an analysis with many steps
prints many tables.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"OutputWriter"` (or the block name). |
| `onScreen` | Also print the table to the standard output. | Boolean | Optional; default `false`. |
| `filename` | Name of the output file. | String | Optional; default `<prefix>_glob.out`. |
| `prefix` | Name of the output file without extension. | String | Optional; default the input file name without `.pro`, followed by `_glob`. Used only when `filename` is not given. |
| `extension` | Extension of the output file. | String | Optional; default `".out"`. Used only when `filename` is not given. |

## Examples

(outputwriter-example-1)=
### Example 1: patch test

The patch test of Section 2.6 (pp. 53–62) of the book writes the nodal
table to a file and to the screen. From
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro):

```text
outputModules = ["vtk","output","h5"];

vtk =
{
  type = "MeshWriter";
};

output =
{
  type = "OutputWriter";

  onScreen = true;
};

h5 =
{
  type = "HDF5Writer";
};
```

Running `pyfem PatchTest4.pro` writes `PatchTest4_glob.out` (shown in
[Output](#outputwriter-output)), `PatchTest4_t1.vtu` and `PatchTest4.pvd`
([MeshWriter](MeshWriter.md)) and `PatchTest4.h5`
([HDF5Writer](HDF5Writer.md)). The nodes with the IDs 14, 5, 6 and 99 are
free, so their internal force is zero up to round-off; the stresses are
constant, as a patch test requires.

### Example 2: shallow truss with an arc-length solver

From
[`examples/ch04/ShallowtrussRiks.pro`](../../examples/ch04/ShallowtrussRiks.pro),
together with a [GraphWriter](GraphWriter.md) for the load-displacement
curve:

```text
outputModules = ["output","graph"];

graph =
{
  type = "GraphWriter";
  ...
};

output =
{
  type = "OutputWriter";

  onScreen = true;
};
```

`ShallowtrussRiks_glob.out` contains the state of the last step only; the
history of the analysis is in the file of the `GraphWriter`.

### Additional examples

- The other patch tests:
  [`examples/ch02/PatchTest3.pro`](../../examples/ch02/PatchTest3.pro),
  [`examples/ch02/PatchTest8.pro`](../../examples/ch02/PatchTest8.pro),
  [`examples/ch02/PatchTest9.pro`](../../examples/ch02/PatchTest9.pro),
  [`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro).
- Phase-field fracture, with the DOF `phase` in the table:
  [`examples/elements/phasefield/PhaseFieldPatch4.pro`](../../examples/elements/phasefield/PhaseFieldPatch4.pro).
- Plates, shells and beams, with rotational DOFs:
  [`examples/plate/plate_test_01.pro`](../../examples/plate/plate_test_01.pro),
  [`examples/elements/reissnermindlin/linear/clamped_bending.pro`](../../examples/elements/reissnermindlin/linear/clamped_bending.pro),
  [`examples/elements/beam/beam3D/cantilever_bending.pro`](../../examples/elements/beam/beam3D/cantilever_bending.pro).
- Several solvers in one analysis:
  [`examples/solver/multisolver/multisolver_test01.pro`](../../examples/solver/multisolver/multisolver_test01.pro).

(outputwriter-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/io/OutputWriter.py`, class
  {py:class}`pyfem.io.OutputWriter.OutputWriter`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- The table is written by
  {py:meth}`pyfem.util.dataStructures.GlobalData.printNodes`, which writes
  to the standard output when no file name is given.
- The modules are created and run by
  {py:class}`pyfem.io.OutputManager.OutputManager` (`pyfem/io/OutputManager.py`).

### OutputManager

The constructor of `OutputManager` loops over `props.outputModules`. For
every name it sets `props.currentModule = name`, takes the type from
`props.<name>.type` (default: the name), loads the class with
`import_module(f"pyfem.io.{outputType}")` and creates it with
`outputClass( props , globdat )`. `BaseModule.__init__` uses
`props.currentModule` to find the block of the module and copies all its
keys to attributes. Defaults are therefore set *before* the call to
`BaseModule.__init__`, as in `OutputWriter`:

```python
self.prefix    = globdat.prefix + "_glob"
self.extension = ".out"
self.onScreen  = False

BaseModule.__init__( self , props )

if not hasattr( self , "filename" ):
    self.filename = self.prefix + self.extension
```

`OutputManager.run` calls `run( props , globdat )` of all modules in the
order of the list. It does not catch exceptions, has no `interval` of its
own and does not call a method at the end of the analysis: a module that
must close a file does so in `run`, for example when `globdat.active` is
`False`. The class is also used by `pyfem/core/api.py` and by the GUI
(`pyfem/gui/app.py`).

The import, and the assignment of `outputClass`, are inside the branch
`if hasattr( props , name )`. For a name without a block, `outputClass` is
not assigned in that pass, which gives the error or the duplicate module of
the warning in [Activation](#outputwriter-activation).

### globdat attributes

`OutputWriter` reads `globdat.prefix` (constructor), and
`globdat.solverStatus.cycle`, `globdat.state`, `globdat.fint`,
`globdat.dofs`, `globdat.nodes` and the nodal output (through
`printNodes`) in `run`. It writes nothing to `globdat`.

### Pitfalls

- The file is opened with mode `"w"` in every call, so only the last step
  is kept. A module that should keep the history must append or use one
  file per step.
- `writeHeader( cycle )` logs only at level `debug`, and only the module
  name: `BaseModule.writeHeader` adds the cycle number only for solvers.
- `printNodes` gets the nodal output with `getData( name , nodeID )` for a
  single node ID, which converts the ID to the position in the node list;
  this works for any node numbering.

### Writing a new output module

Derive from `BaseModule`, set the defaults before `BaseModule.__init__`,
and implement `run( props , globdat )`. A new file `pyfem/io/X.py` with a
class `X` is found by `OutputManager` without any registration. See
[developing I/O modules](../develop/io_dev.md) for the general procedure.

## See also

- [MeshWriter](MeshWriter.md), [GraphWriter](GraphWriter.md),
  [ContourWriter](ContourWriter.md), [HDF5Writer](HDF5Writer.md): the other
  output modules.
- [LinearSolver](../solvers/LinearSolver.md),
  [NonlinearSolver](../solvers/NonlinearSolver.md): solvers that produce
  the results.
- [Modules](../modules.md).
- [Developing I/O modules](../develop/io_dev.md).

### Textbook

- Section 1.6, pp. 25–29: the PyFEM finite element library.
- Section 2.6, pp. 53–62: the patch test of Example 1.
