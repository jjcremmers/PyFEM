# GraphWriter

`GraphWriter` writes one line of numbers per step of the solver to a text
file, for example the displacement and the force at a node, the load factor
and the cycle number. The columns are chosen in the input file. The file is
the basis for a load-displacement curve or a time history; with
`onScreen = true` the module also plots the first two columns and saves
the plot as a PNG file after every step. For the results at all nodes use
[OutputWriter](OutputWriter.md) or [MeshWriter](MeshWriter.md), for the
results along a line of nodes [ContourWriter](ContourWriter.md).

How output modules are activated, when they run and which data they can
use is described in
[Output modules in an analysis](#outputwriter-output-modules) on the
[OutputWriter](OutputWriter.md) page. The PyFEM finite element library, of
which the output modules are part, is introduced in Section 1.6
(pp. 25–29) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition,
2012).

## Implementation

(graphwriter-columns)=
### Columns

The key `columns` lists the names of the columns. For every name, an
optional block with the same name describes the quantity; without a block,
the name itself is the quantity (`columns = [ "disp" , "load" , "cycle" ,
"lam" ];` with blocks for `disp` and `load` only). The `type` in the block
is the name of the quantity, the other keys select a value. For each column
the module looks for the quantity in this order:

| Quantity (`type`) | Keys | Value |
| --- | --- | --- |
| A nodal output label, for example `S11`, `S22`, `Tn` | `node` | The nodal output at node `node`: the average over the integration points of the elements connected to the node. |
| A vector of `globdat`, for example `state`, `fint`, `fhat`, `Dstate`, `velo`, `acce` | `node`, `dof` | The value of DOF `dof` (for example `"v"`, `"rx"`, `"temp"`) at node `node`. When `node` is a list of node IDs or the name of a node group, the sum over these nodes. |
| A vector of `globdat` | `comp` | Component `comp` (counted from 0) of the vector, for example of `equivStress` of the [RVE model](../models/rve.md). |
| Another attribute of `globdat`, for example `lam` | | The value of the attribute. |
| An attribute of `globdat.solverStatus`: `cycle`, `iiter`, `time`, `dtime`, `lam` | | The value; `iiter` is the number of iterations of the step. |
| Anything else | | 0.0, without a warning. |

Every value is multiplied by `factor` (default 1.0), for example
`factor = -1.0` to plot a downward displacement as positive. `state` is the
displacement (or other DOF), and `fint` the internal force; at a node with
a prescribed displacement `fint` is the reaction force, which is the usual
choice for the load in a displacement-controlled analysis.

`lam` is the load factor `globdat.lam` of the solvers that set it
([NonlinearSolver](../solvers/NonlinearSolver.md),
[RiksSolver](../solvers/RiksSolver.md),
[DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md),
[ReducedOrderSolver](../solvers/ReducedOrderSolver.md)); with other solvers
it is `globdat.solverStatus.lam`, which is 1.0.

```{warning}
- A nodal output label needs `node` with a single node ID; a list or a
  node group stops the analysis with a `TypeError`, and a column without
  `node` with an `AttributeError`.
- A vector of `globdat` without `node` or `comp` gives no new value: the
  column repeats the value of the previous column, or the analysis stops
  when it is the first column.
- A misspelled quantity gives a column of zeros.
```

### Algorithm

The module writes a line:

1. once when it is created, before the first step of the solver, with the
   initial values (usually zeros; nodal output labels are 0.0 because no
   nodal output exists yet);
2. after every step of the solver, including the last one.

There is no `interval` key. For each line the module computes the value of
every column as described in [Columns](#graphwriter-columns), writes the
values separated by spaces and flushes the file, so that it can be read
during the analysis. With `onScreen = true` it then plots the second column
against the first one in a matplotlib figure (red line with circles, axes
labelled with the column names), updates the window and saves the figure.

(graphwriter-output)=
### Output

| File | Content |
| --- | --- |
| `<prefix>.out`, or `filename` | One line per step plus the initial line. The values are written with full precision (Python `str`), separated by a space; there is no header line. |
| `<prefix>.png` | With `onScreen = true` only: the plot of the second column against the first, rewritten after every step. The name does not change with `filename`. |

`<prefix>` is the name of the input file without `.pro`. For
[Example 2](#graphwriter-example-2), `NewtonRaphson.out` starts with:

```text
0.0 0.0
6.264172429025498 1.0
7.4964076213365605 2.0
7.9901441660134696 3.0
8.275385211759987 4.0
```

The file can be read with `numpy.loadtxt`. Two `GraphWriter` modules in one
analysis need different `filename` keys, otherwise they write to the same
file.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"GraphWriter"` (or the block name). |
| `columns` | Names of the columns. | Array | Required; a missing key gives an `AttributeError` when the module is created. |
| `onScreen` | Plot the first two columns and save the plot as `<prefix>.png`. | Boolean | Optional; default `false`. Needs at least two columns. |
| `filename` | Name of the output file. | String | Optional; default `<prefix>.out`. |
| `prefix` | First part of the file names. | String | Optional; default the input file name without `.pro`. Relative to the working directory. |
| `extension` | Extension of the output file. | String | Optional; default `".out"`. Used only when `filename` is not given. |
| *column name* | Description of one column. | Block | Optional; see [Column block](#graphwriter-column-block). |

(graphwriter-column-block)=
### Column block

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Quantity; see [Columns](#graphwriter-columns). | String | Optional; default the column name. |
| `node` | Node ID, list of node IDs, or name of a node group. | Integer, Array or String | Required for nodal output labels (a single ID) and for DOF values of a `globdat` vector. |
| `dof` | DOF type, for example `"u"`, `"v"`, `"w"`, `"rx"`, `"temp"`. | String | Required with `node` for a `globdat` vector. |
| `comp` | Component of a `globdat` vector, counted from 0. | Integer | Optional; used when `node` is not given. |
| `factor` | Scale factor. | Float | Optional; default 1.0. |

## Examples

### Example 1: load-displacement curve

The cantilever beam of Section 3.6 (pp. 103–105) of the book records the
displacement and the reaction force at node 48. The block is called
`GraphWriter` and has no `type` key, so its name is the type. From
[`examples/ch03/cantilever8.pro`](../../examples/ch03/cantilever8.pro):

```text
outputModules = [ "GraphWriter" ];

GraphWriter =
{
  columns = [ "disp" , "load" ];

  disp =
  {
    type = "state";
    node = 48;
    dof  = 'v';
  };

  load =
  {
    type = "fint";
    node = 48;
    dof  = 'v';
  };
};
```

The file is `cantilever8.out`.

(graphwriter-example-2)=
### Example 2: displacement and load factor

From
[`examples/ch03/NewtonRaphson.pro`](../../examples/ch03/NewtonRaphson.pro),
with [NonlinearSolver](../solvers/NonlinearSolver.md) and 20 load steps:

```text
graph =
{
  type = "GraphWriter";

  columns = [ "disp" , "load" ];

  disp =
  {
    type = "state";
    node = 21;
    dof  = "v";
  };

  load =
  {
    type = "lam";
  };
};
```

`NewtonRaphson.out` has 21 lines: the initial line and one line per load
step (see [Output](#graphwriter-output)).

### Example 3: columns without a block, scale factor

From
[`examples/ch04/ShallowtrussRiks.pro`](../../examples/ch04/ShallowtrussRiks.pro),
a shallow truss with [RiksSolver](../solvers/RiksSolver.md); `cycle` and
`lam` need no block:

```text
graph =
{
  type = "GraphWriter";

  columns = [ "disp" , "load" , "cycle" , "lam" ];

  disp =
  {
    type = "state";
    node = 4;
    dof  = 'v';
    factor = -1.0;
  };

  load =
  {
    type = "fint";
    node = 4;
    dof  = 'v';
    factor = -1.0;
  };
};
```

### Example 4: nodal stress, solver status

From [`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro), a peel
test with [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md):

```text
graph =
{
  type = "GraphWriter";

  onScreen = False;

  columns = ["disp","load","stress","lam","cycle","iiter"];

  disp =
  {
    type = "state";
    node = 246;
    dof  = "v";
  };

  load =
  {
    type = "fint";
    node = 246;
    dof  = "v";
  };

  stress =
  {
    type = "S22";
    node = 159;
  }
};
```

The column `stress` is the nodal stress $\sigma_{yy}$ at node 159, `iiter`
the number of iterations of the step. The first lines of `PeelTest.out`
are:

```text
0.0 0.0 0.0 1.0 0.0 0.0
0.008582516849402418 0.009919461364320814 0.027254118355334 0.9919461364320802 1.0 1.0
0.025696361008890074 0.029252121655406978 0.08167745957105538 2.9252121655407 2.0 1.0
```

### Example 5: components of a vector

The [RVE model](../models/rve.md) stores the homogenised stress and strain
in `globdat.equivStress` and `globdat.equivStrain`; `comp` selects a
component. From
[`examples/models/rve/rve_test_periodic.pro`](../../examples/models/rve/rve_test_periodic.pro):

```text
graph =
{
  type = "GraphWriter";

  columns = [ "sxx" , "exx" ];

  sxx =
  {
    type = "equivStress";
    comp = 0;
  };

  exx =
  {
    type = "equivStrain";
    comp = 0;
  };
};
```

### Additional examples

- Explicit dynamics, Section 5.3 (pp. 149–152) of the book:
  [`examples/ch05/StressWave_20x20.pro`](../../examples/ch05/StressWave_20x20.pro),
  with the nodal stress `S22` and the time `time`. The file has
  `onscreen = true`, which is ignored (the key is `onScreen`).
- Beams, Section 9.2 (pp. 317–321) of the book:
  [`examples/ch09/KirchhoffEuler.pro`](../../examples/ch09/KirchhoffEuler.pro);
  frames:
  [`examples/ch09/Frame.pro`](../../examples/ch09/Frame.pro).
- Rotational DOFs:
  [`examples/elements/beam/beam3D/cantilever_torsion.pro`](../../examples/elements/beam/beam3D/cantilever_torsion.pro).
- Peel tests and delamination:
  [`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro),
  [`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro).
- Crystal plasticity with the time as a column:
  [`examples/materials/crystal/simple_tension.pro`](../../examples/materials/crystal/simple_tension.pro).
  [`examples/materials/crystal/oriented_shear.pro`](../../examples/materials/crystal/oriented_shear.pro)
  also has a column of type `"material"` with the keys `label`, `elem` and
  `point`; this is not supported and gives zeros.

(graphwriter-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/io/GraphWriter.py`, class
  {py:class}`pyfem.io.GraphWriter.GraphWriter`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Plotting with `matplotlib.pyplot`.

### Constructor and run

- The constructor sets the defaults `prefix`, `extension` and `onScreen`
  before `BaseModule.__init__`, then builds `self.columndata`: one
  `Properties` object per column, from the block of that name or empty,
  with defaults for `type` (the column name) and `factor` (1.0). A string
  `node` is replaced by the list of node IDs of that node group.
- It opens the output file (twice; the first handle is not closed), creates
  the figure when `onScreen` is set, and calls `run` once, which writes the
  initial line.
- `run` evaluates the columns in the order of the table in
  [Columns](#graphwriter-columns), writes the line and flushes the file.

### globdat attributes

The module reads `globdat.prefix`, `globdat.nodes.groups` (constructor),
`globdat.outputNames` with `globdat.getData`, any attribute named by a
column, `globdat.dofs`, `globdat.solverStatus` and `globdat.active`. With
`onScreen` it sets `globdat.onScreen = True`, which no other code reads.

### Pitfalls

- The test `col.type in globdat.outputNames` is done twice; the second
  branch can never be reached.
- For a nodal output label, `getData( col.type , col.node )` works for a
  single node ID. For a list, `getData` treats the entries as positions in
  the node list, not as node IDs, and returns a list, which cannot be
  multiplied by `factor`.
- A vector without `node` and `comp` leaves the local variable `data`
  unchanged.
- At the end of the analysis `self.outfile.close` is referenced without
  parentheses, so the file is not closed explicitly; it is flushed after
  every line.
- With `onScreen`, `plt.pause` opens a window when the matplotlib backend is
  interactive. Set `MPLBACKEND=Agg` to only write the PNG file, for example
  on a server.

### Extending

A new kind of column is a new branch in `run`; the keys of the column block
are available as attributes of `col`. See
[developing I/O modules](../develop/io_dev.md).

## See also

- [Output modules in an analysis](#outputwriter-output-modules).
- [OutputWriter](OutputWriter.md), [MeshWriter](MeshWriter.md),
  [ContourWriter](ContourWriter.md), [HDF5Writer](HDF5Writer.md).
- [NonlinearSolver](../solvers/NonlinearSolver.md),
  [RiksSolver](../solvers/RiksSolver.md): solvers whose load factor `lam`
  is usually plotted.
- [Modules](../modules.md).
- [Developing I/O modules](../develop/io_dev.md).

### Textbook

- Section 1.6, pp. 25–29: the PyFEM finite element library.
- Section 3.6, pp. 103–105: the cantilever beam of Example 1.
- Section 5.3, pp. 149–152: the stress wave example.
- Section 9.2, pp. 317–321: the Kirchhoff beam examples.
