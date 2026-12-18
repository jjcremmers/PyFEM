# ContourWriter

`ContourWriter` writes the results at a list of nodes, for example the
nodes along an interface or a line through the model, to a text file. In
every output step it writes a new file with one line per node: the node ID,
its coordinates, the values of all degrees of freedom and the nodal output
of the elements (for example stresses or interface tractions). Plotting a
column against a coordinate gives the distribution of that quantity along
the line, and the series of files shows how it develops during the
analysis. For a quantity at one node as a function of the load use
[GraphWriter](GraphWriter.md); for all nodes
[OutputWriter](OutputWriter.md) or [MeshWriter](MeshWriter.md).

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

In every cycle that is a multiple of `interval` the module:

1. opens a new file `<prefix>-contour-<k>.out`, where `k` counts the files
   written so far (0 for the first file);
2. writes a header line with the column names;
3. writes one line for every node in `nodes`, in the order of the list;
4. closes the file and increases `k`.

`k` is not the cycle number: with `interval = 5` the files
`-contour-0.out`, `-contour-1.out`, ... belong to the cycles 5, 10, ....
The eigenvalue solvers do not increase the cycle number (cycle 0), so the
module writes one file for them.

(contourwriter-output)=
### Output

Each file has one header line, which starts with `#`, and one line per
node with the columns:

| Column | Header | Format |
| --- | --- | --- |
| Node ID | `#Node` | integer, width 4 |
| Coordinates of the undeformed mesh | `x-coor`, `y-coor` (and `z-coor` in 3D) | `10.3e` |
| Value of every DOF type of the mesh, in the order of `globdat.dofs.dofTypes` | the DOF type, for example `u`, `v` | `10.3e` |
| Every nodal output label, in the order of `globdat.outputNames` | the label, for example `S11`, `Tn` | `10.3e` |

The header can be skipped with `numpy.loadtxt` (`#` is its default comment
character). For [Example 1](#contourwriter-example-1), the beginning of
`PeelTest60-contour-27.out` is:

```text
#Node  x-coor     y-coor    u          v          S11        S22        S12        Tn         Ts
 123  0.000e+00  0.000e+00  0.000e+00  0.000e+00  9.238e+01  8.330e+00 -1.668e+00  1.788e-01  8.248e-13
 124  1.667e-01  0.000e+00  2.625e-01 -1.441e-01  8.960e+01 -9.185e-01 -1.698e+00  8.121e-03  6.381e-14
 125  3.333e-01  0.000e+00  5.388e-01 -4.122e-01  8.819e+01  1.083e-01 -1.693e+00  4.652e-06  1.021e-17
```

The nodal output is the average over the integration points of all
elements connected to the node. At a node shared by continuum and interface
elements, the stresses are averaged over the continuum elements and the
tractions `Tn` and `Ts` over the interface elements, because each element
writes only its own labels.

```{warning}
The nodal output columns are correct only when the nodes of the mesh are
numbered 0, 1, 2, ... in the order of the mesh file. The module uses the
node ID as the position in the list of nodes. The DOF values and
coordinates are always correct.

In a mesh numbered from 1, as in the examples below, the nodal output in
the line of node $n$ is that of node $n+1$: in the file above, the line of
node 123 contains the stress and the traction of node 124. When a listed
node ID is larger than or equal to the number of nodes, the analysis stops
with `IndexError: list index out of range`. Check the output columns, for
example against [HDF5Writer](HDF5Writer.md) or
[OutputWriter](OutputWriter.md), before using them.
```

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"ContourWriter"` (or the block name). |
| `nodes` | IDs of the nodes to write, in the order of the lines. | Array | Required; a missing key gives an `AttributeError` at the first output. A node group name is not accepted. |
| `interval` | Write a file in every cycle that is a multiple of `interval`. | Integer | Optional; default 1. |
| `prefix` | First part of the file names. | String | Optional; default the input file name without `.pro`. Relative to the working directory. |

## Examples

(contourwriter-example-1)=
### Example 1: tractions along an interface

In a peel test, two layers of continuum elements are connected by
[Interface](../elements/interface.md) elements. The `ContourWriter` writes
the results at 55 nodes on one side of the interface. From
[`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro):

```text
outputModules = ["vtk","graph","contour","h5"];

...

contour =
{
  type = "ContourWriter";

  nodes = [123,124,125, ... ,175,176,177];
};
```

(The file lists all node IDs from 123 to 177.) The analysis with
[DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md) takes 28
steps and writes `PeelTest60-contour-0.out` to `PeelTest60-contour-27.out`.
The nodes run from $x = 0$ to $x = 9$ at $y = 0$; the columns `Tn` and
`Ts` are the normal and shear tractions of the cohesive law (with the
shift of the warning above, as the nodes are numbered from 1).

### Additional examples

- The same peel test with a different mesh and loading:
  [`examples/ch13/PeelTest60pres.pro`](../../examples/ch13/PeelTest60pres.pro),
  [`examples/elements/interface/PeelTest.pro`](../../examples/elements/interface/PeelTest.pro).

(contourwriter-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/io/ContourWriter.py`, class
  {py:class}`pyfem.io.ContourWriter.ContourWriter`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.

### globdat attributes

The module reads `globdat.prefix` (constructor),
`globdat.solverStatus.cycle`, `globdat.nodes` (coordinates),
`globdat.dofs`, `globdat.state` and the nodal output through
`globdat.outputNames` and `globdat.getData`. It writes nothing to
`globdat`.

### Pitfalls

- The nodal output is read as

  ```python
  stress = globdat.getData( name , list(range(len(globdat.nodes))) )
  outfile.write( f' {stress[iNod]:10.3e}' )
  ```

  `getData` returns the values in the order of the node list, but
  `stress[iNod]` indexes with the node ID. The position of a node is
  `globdat.nodes.getIndices( iNod )`. `getData` is also called once per
  node and label, for all nodes.
- The number of coordinates of the first node in `nodes` decides whether
  the `z-coor` column is written.
- `self.columndata` is created but not used.

### Extending

A node group can be supported by replacing a string `nodes` by
`globdat.nodes.groups[ name ]` in the constructor, as
[GraphWriter](GraphWriter.md) does for its `node` key. See
[developing I/O modules](../develop/io_dev.md).

## See also

- [Output modules in an analysis](#outputwriter-output-modules).
- [Interface](../elements/interface.md): interface elements, whose
  tractions are a typical result along a contour.
- [GraphWriter](GraphWriter.md), [OutputWriter](OutputWriter.md),
  [MeshWriter](MeshWriter.md), [HDF5Writer](HDF5Writer.md).
- [Modules](../modules.md).
- [Developing I/O modules](../develop/io_dev.md).

### Textbook

- Section 1.6, pp. 25–29: the PyFEM finite element library.
