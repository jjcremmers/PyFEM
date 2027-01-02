# InputReader

`InputReader` reads the input of an analysis and builds the two objects that
all other parts of PyFEM work with: `props`, the tree of input parameters, and
`globdat`, the global data (mesh, degrees of freedom, constraints, loads and
state vectors). It is not an output module and has no block in the input
file: the `pyfem` command calls it once, before the solver and the output
modules are created. This page is the reference for the two input files it
reads:

- the **property file** (`.pro`), with the element groups, the solver, the
  output modules and the models; see
  [The property file](#inputreader-pro);
- the **mesh file** (usually `.dat`), named by the key `input` in the
  property file, with the nodes, elements, node groups, constraints and
  nodal forces, or a reference to a [Gmsh mesh](#inputreader-gmsh); see
  [The mesh file](#inputreader-mesh).

`InputReader` can also restore a complete analysis state from a dump file
written by [DataDump](DataDump.md); see
[Restart from a dump file](#inputreader-restart).

The PyFEM library is introduced in Section 1.6 (pp. 25–29) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012). Section 2.6 (pp. 53–62) of the
book presents a linear finite element code and the patch tests whose input
files are used in [Example 1](#inputreader-example-1).

## Implementation

### Algorithm

`InputRead( fname , dname , parameters )` performs these steps:

1. If a dump file `dname` is given, it is loaded with `pickle`, and `props`
   is taken from it.
2. If an input file `fname` is given, `.pro` is appended when the name does
   not end with `.pro`, and the file is parsed into `props` (this replaces
   the `props` of the dump file).
3. Every override `name=value` of the command-line option `-p` is stored in
   `props` (see [Command-line options](#inputreader-cli)).
4. If a dump file was given, `props` and the `globdat` of the dump file are
   returned; the mesh file is not read.
5. Otherwise the mesh file is the value of `input`, relative to the
   directory of the `.pro` file. The logger is configured from the block
   `logger` and the header `PyFEM analysis: <file>` is written.
6. The nodes are read: the `<Nodes>` blocks or the Gmsh mesh, and the
   `<NodeGroup>` blocks.
7. The elements are read: the `<Elements>` block or the Gmsh mesh. Every
   element object is created here, with its material, from the element group
   block of the same name in `props`.
8. The degrees of freedom are created from the elements, and the
   `<NodeConstraints>` blocks are read.
9. `globdat` is created, with zero state and force vectors, and the
   `<ExternalForces>` block is read into the external force vector.
10. `globdat.active` is set to `True`, `globdat.prefix` to the name of the
    `.pro` file without extension, and the models listed in `models` are
    created.

Each of steps 6 to 9 opens the mesh file again and looks for its own
sections; text outside these sections is ignored.

### Degrees of freedom

The degree-of-freedom types are collected from the elements (for example
`u`, `v` for 2D continuum elements, `u`, `v`, `w` in 3D, `phase` or `temp`
for coupled elements), in the order in which they first occur. **Every node
gets every type**, also nodes that are not connected to an element of that
type. The degrees of freedom are numbered per node, in the order in which
the nodes are read and, within a node, in the order of the types.

(inputreader-restart)=
### Restart from a dump file

A dump file written by [DataDump](DataDump.md) contains `props` and
`globdat` at the end of a cycle. With, for example,

```bash
pyfem -d PatchTest4_3.dump
```

the analysis continues from that state: the solver and the output modules
are created again from `props`, and the solver continues with the next
cycle (`globdat.solverStatus.cycle` is in the dump). With an input file as
well,

```bash
pyfem PatchTest4.pro -d PatchTest4_3.dump
```

`props` is read from the `.pro` file instead of the dump file, so that
solver or output settings can be changed; the mesh file is not read.
Overrides with `-p` are applied in both cases. Output files are written
with the prefix stored in the dump. A dump written in the last cycle has
`globdat.active = False`, and a restart from it stops immediately.

### Output

`InputRead` returns `props` and `globdat`. The log shows the number of nodes
and elements, the node and element groups with their sizes, and the models.

| `globdat` attribute | Contents |
| --- | --- |
| `nodes` | {py:class}`~pyfem.fem.NodeSet.NodeSet`: coordinates per node ID, `rank` (dimension) and `groups` (node groups). |
| `elements` | {py:class}`~pyfem.fem.ElementSet.ElementSet`: element objects per element ID and `groups` (element groups). |
| `dofs` | {py:class}`~pyfem.fem.DofSpace.DofSpace`: `dofTypes`, the numbering, and the constraints `cons`. |
| `state`, `Dstate`, `fint`, `velo`, `acce` | Zero vectors of the length of the number of degrees of freedom. |
| `fhat` | External force vector from `<ExternalForces>`. |
| `solverStatus` | Cycle, iteration, time and load factor, all at their initial values. |
| `outputNames` | Empty list of nodal output names. |
| `active` | `True`. |
| `prefix` | Name of the `.pro` file without extension, used by the output modules for their file names. |
| `models` | {py:class}`~pyfem.models.ModelManager.ModelManager` with the models of `models`. |
| `startTime` | Wall-clock time at the start of `InputRead`. |

(inputreader-pro)=
## The property file

### Syntax

The property file is a list of assignments, each ending with a semicolon:

```text
key = value;

name =
{
  key = value;
  ...
};
```

The parser works in two passes:

1. Every line whose first non-blank character is `#` is removed. Then **all
   whitespace** (spaces, tabs and line breaks) is removed from the file, also
   inside strings.
2. The remaining text is read statement by statement: the text up to the
   next `=` is the key, and the value ends at the next `;`. A value that
   starts with `{` opens a block, which ends with `};`. Blocks can be nested
   to any depth.

Keys are case-sensitive. A key that is assigned twice keeps the last value;
a block that is defined twice is replaced, not merged. Every key is
accepted: there is no check on misspelled or unused keys (see the page of
the class that reads them).

A value is converted as follows: `true` and `false` become Booleans;
otherwise the text is evaluated with Python's `eval`, and when that fails
the text itself is kept as a string. This gives these value types:

| Value | Example | Result |
| --- | --- | --- |
| String | `type = "PlaneStress";` | `"PlaneStress"`. Whitespace inside the quotes is removed: `"my mesh.dat"` becomes `"mymesh.dat"`. |
| Integer, float | `maxCycle = 20;`, `E = 1.e6;` | Python `int` or `float`. |
| Arithmetic expression | `E = 2*1.e5;`, `d = 1/3;` | Evaluated once when the file is read (`200000.0`, `0.333...`). Only Python literals and operators can be used, no other keys and no functions such as `sin`. |
| Boolean | `onScreen = true;` | `True`; `false`, and Python's `True` and `False`, also work. |
| Array | `outputModules = ["vtk","graph"];`, `unitStrain = [0.034,0.15,0.01];` | Python `list`. The text between the brackets is split at the commas and every element is converted as above. |
| Block | `material = { ... };` | A nested property tree. |
| Unquoted word | `type = PlaneStress;` | The string `"PlaneStress"`, because `eval` fails; but a word that is a Python built-in name (`all`, `input`, `min`, `max`, ...) gives that Python object. Always quote strings. |

Keys of the type Expression, such as `loadFunc = "t";` in the solvers, are
stored as strings and evaluated later by the class that uses them; see the
page of that class for the variables they may use.

Arrays cannot be nested: `[[1,2],[3,4]]` gives the four strings `"[1"`,
`"2]"`, `"[3"` and `"4]"`. An empty array `[]` gives a list with one empty
string.

### Comments

The only safe comment is a line that starts with `#` (leading spaces are
allowed):

```text
# Young's modulus and Poisson's ratio
E  = 1.e6;
nu = 0.25;
```

```{warning}
Comments anywhere else change the input without an error message:

- A `#` **after a value** is not removed. Because whitespace is removed,
  the comment text is glued to the next key: in `E = 1.e6; # modulus`
  followed by `nu = 0.25;`, the key `nu` becomes `#modulusnu` and `nu` is
  lost. When the next text is `};`, the block is not closed, and all
  following input ends up inside it. The example files
  `examples/materials/crystal/oriented_shear.pro`, `simple_tension.pro` and
  `examples/materials/sintering/free_sintering.pro`,
  `pressure_sintering.pro` are affected.
- A `//` comment removes the comment text **and the next assignment** up to
  its `;`. `// h = 8;` therefore disables the assignment `h = 8;`, but
  `// modulus` followed by `E = 1.e6;` removes `E`. A `//` comment in front
  of a block removes the block name and its first assignment; the rest of
  the block is read at the wrong level and the parser stops at its `};`.
```

### Other pitfalls

- A missing `;` after a value makes the next assignment part of the value:
  `d = 1.0 e = 2.0;` gives the string `"1.0e=2.0"` for `d`.
- A missing `;` after `}` makes all following keys part of the block.
- A string cannot contain `;`.
- Dotted keys such as `solver.type = "LinearSolver";` stop the parser with a
  `TypeError`; write the block instead. Dotted names do work with `-p`.
- The `include "file";` statement exists in the parser, but it always stops
  with an `AttributeError` after reading the included file, so it cannot be
  used.

## Parameters

### Top-level keys

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `input` | Name of the mesh file, relative to the directory of the `.pro` file. | String | Required. |
| `solver` | Solver block with its `type`; see the solver pages, for example [NonlinearSolver](../solvers/NonlinearSolver.md). | Block | Required. |
| `outputModules` | Names of the output modules, in the order in which they run. | Array | Optional; default no output. Every name needs a block with a `type`. A name without a block stops with an `UnboundLocalError` when it is the first name, and otherwise creates the module of the previous name again. |
| `models` | Names of the models, for example `["rve"]`; see the [models overview](../models/overview.md). | Array | Optional. Every name needs a block with a `type`. |
| `logger` | Block with the key `level`: `"info"` (or `"normal"`), `"debug"`, `"warning"`, `"critical"` or `"silent"`. | Block | Optional; default `"info"`. |
| *element group* | One block per element group of the mesh file, named as the group, with the element `type`, the element keys and a `material` block; see the [elements overview](../elements/overview.md). | Block | Required for every group whose elements are to be used. |
| *module block* | One block per name in `outputModules` and `models`, with its `type`. | Block | See the page of the module. |

The order of the blocks in the file does not matter. Element lines in the
mesh file whose group has no block in the `.pro` file are skipped without
a message. An element group block without `type` stops with
`Missing type for model <name>`.

(inputreader-cli)=
### Command-line options

```bash
pyfem [input_file] [-i INPUT] [-d DUMP] [-p NAME=VALUE ...] [--version]
```

| Option | Description |
| --- | --- |
| `input_file`, `-i`, `--input` | The `.pro` file; the extension may be left out. Give it in only one of the two ways. |
| `-d`, `--dump` | A dump file of [DataDump](DataDump.md) to restart from; see [Restart from a dump file](#inputreader-restart). |
| `-p`, `--param` | Override a key, as `name=value`; can be repeated. |
| `--version` | Print the PyFEM version. |
| `-test`, `-coverage` | Run the unit tests (developers); see the [installation guide](../installation/installation.md). |

An override is applied after the `.pro` file is read and before the mesh file
is read, so `-p input=other.dat` selects another mesh file. A name with dots
selects a key in a block, for example `-p solver.maxCycle=10` or
`-p ContElem.material.E=2.e6`; the value is converted as in the `.pro` file,
and the blocks on the path must exist. A name without dots sets a top-level
key, and its value is stored as a string **without conversion**: for
example, `-p E=210000` stores the string `"210000"` at the top level, which
no element reads.

(inputreader-mesh)=
## The mesh file

The mesh file contains sections between tags such as `<Nodes>` and
`</Nodes>`. Text outside the sections is ignored, so a header of `#` lines is
allowed. Node and element IDs are integers; they need not be contiguous or
start at 0. The readers recognise the tags in different ways:

| Section | Opening tag | Blocks read | Separator of entries |
| --- | --- | --- | --- |
| `<Nodes>` | leading spaces allowed | all | `;` |
| `<Elements>` | **must start in column 1**, also `</Elements>` | the first | `;` |
| `<NodeGroup name="...">` | leading spaces allowed | all | whitespace |
| `<NodeConstraints>`, `<NodeConstraints name="...">` | leading whitespace allowed | all | one entry per line |
| `<ExternalForces>` | anywhere on the line; no `name` | the first | one entry per line |
| `gmsh = "file.msh"` | must start in column 1 | — | — |

```{warning}
When the mesh file has no `<Elements>` tag in column 1 and no `gmsh` line,
the element reader does not stop at the end of the file: PyFEM hangs
after `Reading elements`. An indented `</Elements>` makes the reader read the
next sections as elements and stop with a `NameError`.
```

### Nodes

```text
<Nodes>
  ID  x  y  [z] ;
</Nodes>
```

One node per entry: the node ID and its coordinates, separated by spaces.
Several entries can be on one line, each ended by `;`. The dimension of the
mesh (`rank`, 1, 2 or 3) is the number of coordinates of the first node; the
other nodes are not checked. An entry that starts with `//` or `#` ends the
line. A node ID that is used twice stops with `ID ... already exists`.

```{warning}
A single tab is not a separator: a line `3<TAB>1.0<TAB>1.0;` is skipped
without a message, and an element that uses node 3 then stops with
`Node ID 3 does not exist`. Use spaces, or at least two whitespace
characters, between the values. The same holds for `<Elements>`.
```

### Elements

```text
<Elements>
  ID  "group"  node1  node2  ...  ;
</Elements>
```

One element per entry: the element ID, the name of the element group in
quotes (single or double), and the node IDs. Several entries can be on one
line. The group name selects the block of that name in the `.pro` file,
which gives the element type and its material; the number of nodes gives
the shape of the element (see the [elements overview](../elements/overview.md)
and the page of the element). A node that does not exist stops with
`Node ID ... does not exist`. Elements of a group without a block in the
`.pro` file are skipped.

### Node groups

```text
<NodeGroup name="Left">
  0 10 20 30
</NodeGroup>
```

All integers on the lines of the block, separated by whitespace, are node
IDs; other text is ignored, so braces `{ 0 10 20 30 }` are allowed, but
`0; 10;` gives no node at all. Blocks with the same name are merged, and
duplicate IDs are removed. A group with no valid ID is not created. Node
groups are used in `<NodeConstraints>`, by output modules such as
[GraphWriter](GraphWriter.md) and by models such as
[RVE](../models/rve.md).

(inputreader-nodeconstraints)=
### Node constraints

```text
<NodeConstraints>
  dof[node] = value;
</NodeConstraints>
```

Each line prescribes the value of one degree of freedom: the type (`u`, `v`,
`w`, `phase`, ...), in brackets a node ID or the name of a node group, and
the value, a number or an arithmetic expression. With a group name, the
value is prescribed on all nodes of the group. The type must be a
degree-of-freedom type of the elements; otherwise the reader stops with
`DOF type "..." does not exist`.

The prescribed values are multiplied by the load factor of the solver.
A table can be given a name:

```text
<NodeConstraints name="nodes1">
  u[10] = 0.001;
</NodeConstraints>
```

A table without a name has the name `None`. Solvers with load cases, such as
[NonlinearSolver](../solvers/NonlinearSolver.md) and
[StaggeredSolver](../solvers/StaggeredSolver.md), scale a named table with
the load function of a load case (`nodeTable = "nodes1";`), and all other
tables with the main load factor.

```{warning}
The line format is strict:

- Exactly one `;` per line. A line with two entries, `u[1] = 0.0; v[1] = 0.0;`,
  is **ignored** without a message.
- A comment after the `;` is allowed. A comment line that contains a `;`,
  such as `// u[4] = 0.0;`, stops with `DOF type "// u" does not exist`;
  remove such lines instead of commenting them out.
- The same degree of freedom twice in one table **adds** the values.
- Two tables with the same name (also two tables without a name): the
  values of the first table are lost, and its degrees of freedom are fixed
  at zero.
- A node group named as a Python built-in (`all`, `min`, `max`, `id`, ...)
  cannot be used.
- The reader also accepts linear dependencies such as `u[3] = 0.5*u[4];`,
  but building the constraints then stops with a `TypeError`, so they cannot
  be used.
```

### External forces

```text
<ExternalForces>
  dof[node] = value;
</ExternalForces>
```

Each line gives the value of one component of the external force vector
`globdat.fhat`, which the solvers multiply by their load factor. The node
must be a node ID: a group name stops with a `NameError`. Only the first
`<ExternalForces>` block is read, and a `name` in the tag makes the block
unrecognised. The same degree of freedom twice keeps the last value. The
rules of [Node constraints](#inputreader-nodeconstraints) for `;` and
comments also apply here. The
section can be empty or left out.

(inputreader-gmsh)=
### Gmsh meshes

Instead of `<Nodes>` and `<Elements>`, the mesh file can refer to a Gmsh
mesh in its first column:

```text
gmsh = "two_fibres.msh"
```

The quotes are required; a final `;` is optional. The mesh is read with
[meshio](https://github.com/nschloe/meshio) (`file_format="gmsh"`), which
must be installed. Then:

- The **file name is relative to the working directory**, not to the
  directory of the mesh file. Run PyFEM from the directory of the mesh, or
  give a path that is valid from where PyFEM is started.
- All nodes of the mesh are read, numbered from 0 in the order of
  `mesh.points` in meshio; these are the node IDs to use in
  `<NodeConstraints>` and `<ExternalForces>`, not the Gmsh node tags.
- The mesh is 3D when it contains tetrahedra, hexahedra, wedges or pyramids,
  and 2D otherwise; in 2D the $z$ coordinate is dropped.
- Every physical group (`Physical Point`, `Curve`, `Surface`, `Volume`)
  becomes a **node group** with all nodes of its cells.
- The cells of a physical group whose name is an element group in the
  `.pro` file become the **elements** of that group. The element IDs are
  numbered from 0 over the cells of all physical groups, so they are not
  contiguous. Cells that are not in a physical group are not used.

`<NodeGroup>`, `<NodeConstraints>` and `<ExternalForces>` are read from the
mesh file as usual. The [Gmsh tutorial](../tutorials/gmsh_input_tutorial.md)
shows the complete workflow.

## Examples

(inputreader-example-1)=
### Example 1: patch test

The patch tests of Section 2.6 of the book. From
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro),
without the header of `#` lines:

```text
input = "PatchTest4.dat";

ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStress";
    E    = 1.e6;
    nu   = 0.25;
  };
};

solver =
{
  type = "LinearSolver";
};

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

The mesh file
[`examples/ch02/PatchTest4.dat`](../../examples/ch02/PatchTest4.dat) has
several nodes and elements on one line, IDs that are not contiguous, and
lines disabled with `//` (in the mesh file, unlike the `.pro` file, a `//`
at the start of an entry only disables that line):

```text
<Nodes>
  0 0.0  0.0  ; 1 0.24 0.0 ;
//  1 0.24 0.0  ;
 22 0.24 0.12 ;
  3 0.0  0.12 ;
 14 0.04 0.02 ;
  5 0.18 0.03 ;
  6 0.16 0.08 ;
 99 0.08 0.08 ;
</Nodes>

<Elements>
  1 "ContElem" 0 1 5 14;  4 "ContElem" 3 0 14 99;

  2 "ContElem" 1 22 6 5;
  3 "ContElem" 22 3 99 6;
//  4 "ContElem" 3 0 4 99;
  5 "ContElem" 14 5    6 99;
</Elements>

<NodeConstraints>
 u[0] = 0.0;
 v[0] = 0.0;
 u[1]    = 2.4e-4;
 v[1] = 1.2e-4;
 u[22] = 3.0e-4;
 v[22] = 2.4e-4;
 u[3] = 6.0e-5;
 v[3] = 1.2e-4;
</NodeConstraints>

<ExternalForces>

</ExternalForces>
```

The group name `ContElem` in the element lines is the name of the element
group block in the `.pro` file.

### Example 2: nodal force

From [`examples/ch03/cantilever8.dat`](../../examples/ch03/cantilever8.dat),
a cantilever beam with eight-node elements, loaded by a vertical force on
node 48 (single quotes around the group name are also allowed; lines left
out):

```text
<Elements>
  1  'ContElem'    0  1  2  22  34  33  32  21  ;
  2  'ContElem'    2  3  4  23  36  35  34  22  ;
  ...
</Elements>

<ExternalForces>
 v[48] = 0.01;
</ExternalForces>
```

### Example 3: node groups

From [`examples/models/rve/rve_test01.dat`](../../examples/models/rve/rve_test01.dat),
where the [RVE](../models/rve.md) model uses the node groups `Left`,
`Right`, `Top` and `Bottom` of a unit cell:

```text
<NodeGroup name="Left">
 { 0 10 20 30 }
</NodeGroup>

<NodeGroup name="Right">
 { 3 13 23 33 }
</NodeGroup>

<NodeGroup name="Top">
 { 30 31 32 33 }
</NodeGroup>

<NodeGroup name="Bottom">
 { 0 1 2 3 }
</NodeGroup>
```

The model is activated in
[`examples/models/rve/rve_test01.pro`](../../examples/models/rve/rve_test01.pro)
with a `models` line and a block of that name:

```text
models = ["rve"];

rve =
{
  type = "RVE";
  unitStrain = [0.034,0.15,0.01];
};
```

### Example 4: Gmsh mesh

From [`examples/gmsh/two_fibres.dat`](../../examples/gmsh/two_fibres.dat),
the complete mesh file:

```text
gmsh = "two_fibres.msh"

<NodeConstraints>
  u[Right] = 2.5;
  v[Right] = 0.0;
  u[Left]  = 0.0;
  v[Left]  = 0.0;
</NodeConstraints>

<ExternalForces>
</ExternalForces>
```

The Gmsh geometry `two_fibres.geo` defines the physical surfaces `Epoxy`,
`Fibre` and `Fibre2`, the physical curves `Left` and `Right` and the
physical point `SinglePoint`. In
[`examples/gmsh/two_fibres.pro`](../../examples/gmsh/two_fibres.pro), the
three surfaces are element groups:

```text
Epoxy =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 1.e5;
    nu   = 0.25;
  };
};
```

and similarly `Fibre` and `Fibre2` with `E = 1.e6`. The curves and the point
have no block; they are only node groups, used in `<NodeConstraints>` and by
the [GraphWriter](GraphWriter.md) (`node = "SinglePoint";`). The example must
be run from `examples/gmsh`, because the name `two_fibres.msh` is relative to
the working directory.

### Example 5: a named constraint table

From
[`examples/elements/phasefield/dogbone/Dogbone9new.dat`](../../examples/elements/phasefield/dogbone/Dogbone9new.dat),
a table without a name with the supports, and a table `nodes1` with the
prescribed displacement:

```text
<NodeConstraints>
 u[1] = 0.0;
 v[1] = 0.0;
 u[11] = 0.0;
 v[11] = 0.0;

 v[10] = 0.0;
 v[20] = 0.0;

</NodeConstraints>

<NodeConstraints name = "nodes1" >
 u[10] = 0.001;
 u[20] = 0.001;
</NodeConstraints>
```

The solver block of
[`examples/elements/phasefield/dogbone/Dogbone9new.pro`](../../examples/elements/phasefield/dogbone/Dogbone9new.pro)
scales the table `nodes1` with a load case (other keys left out):

```text
solver =
{
  type = "StaggeredSolver";
  ...
  loadCases = ["loadCase1"];

  loadCase1 =
  {
    nodeTable = "nodes1";
    loadFunc  = "0.25*t";
  };
};
```

### Example 6: overriding keys on the command line

This is an illustration. The patch test of Example 1 with another Young's
modulus, and a run with another mesh file:

```bash
pyfem PatchTest4.pro -p ContElem.material.E=2.e6
pyfem PatchTest4.pro -p input=PatchTest4_fine.dat
```

### Additional examples

- Other patch tests, in 2D and 3D:
  [`examples/ch02/PatchTest3.pro`](../../examples/ch02/PatchTest3.pro),
  [`examples/ch02/PatchTest8.pro`](../../examples/ch02/PatchTest8.pro),
  [`examples/ch02/PatchTest9.pro`](../../examples/ch02/PatchTest9.pro),
  [`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro).
- A 3D Gmsh mesh:
  [`examples/gmsh/twist.pro`](../../examples/gmsh/twist.pro) with
  [`examples/gmsh/twist.dat`](../../examples/gmsh/twist.dat).
- Gmsh meshes of unit cells:
  [`examples/models/rve/composite/twofibres.pro`](../../examples/models/rve/composite/twofibres.pro).

## Developer notes

### Source and classes

- `pyfem/io/InputReader.py`: the functions
  {py:func}`pyfem.io.InputReader.InputRead` (the reader),
  {py:func}`pyfem.io.InputReader.InputReader` (the same, from an argument
  list) and `getArguments`, which calls `parse_arguments` in
  `pyfem/core/cli.py`. There is no class and no base class.
- `pyfem/util/fileParser.py`: the `.pro` parser
  {py:func}`pyfem.util.fileParser.fileParser` with `readBlock`, `readItem`,
  `storeValue` and `cleanVariable`, and
  {py:func}`pyfem.util.fileParser.readNodeTable` for tables of the form
  `dof[node] = value;`.
- `pyfem/util/dataStructures.py`:
  {py:class}`pyfem.util.dataStructures.Properties` (the `props` tree) and
  {py:class}`pyfem.util.dataStructures.GlobalData` (`globdat`, reads
  `<ExternalForces>`).
- `pyfem/fem/NodeSet.py`, `pyfem/fem/ElementSet.py`, `pyfem/fem/DofSpace.py`
  and `pyfem/fem/Constrainer.py`: the classes that read and store the mesh,
  the elements, the degrees of freedom and the constraints.
- Callers of `InputRead`: `main` in `pyfem/core/cli.py` (the `pyfem`
  command), {py:class}`pyfem.core.api.PyFEMAPI`, the GUI in
  `pyfem/gui/app.py`, and the material
  [MicroModel](../materials/micromodel.md), which reads the input of the
  micro model with it.

### The property tree

`Properties` stores every key as an attribute; `props.solver.type` is the
key `type` in the block `solver`. Iteration (`for name, val in props`) uses
`dir()`: the keys come in alphabetical order, not in the order of the file,
and the method `store` is included. The base classes of elements, materials,
modules and models copy all pairs to attributes, so they also get an
attribute `store`. `Properties.store( key , val )` is used by `-p`: it
converts the value with `cleanVariable` only for dotted keys.

`ElementSet.add` adds two keys to every element group block before the
element is created: `rank` (the dimension of the mesh) and `solverStat` (the
shared `solverStatus` object, also `globdat.solverStatus`). The modules set
`props.currentModule` while they are created (see `BaseModule`).

### Parser

`fileParser` removes the comment lines and the whitespace, and calls
`readBlock`, which splits the text at the first `=`. A value starting with
`{` gives a recursive call to `readBlock` for a new `Properties` object;
`};` returns to the caller. Other values go to `readItem`, which splits at
the first `;`; values starting with `[` are split at commas. `cleanVariable`
converts each value; it is defined twice, identically, in `fileParser.py`
and `dataStructures.py`. `eval` runs in the namespace of `fileParser.py`, so
the names imported there (`Properties`, `Path`, `re`) and the Python
built-ins are values too.

### Mesh readers

| Data | Reader | Stored in |
| --- | --- | --- |
| `<Nodes>`, `gmsh` | `NodeSet.readFromFile`, `readNodalCoords`, `readGmshFile` | `NodeSet` (an `itemList`: node ID to coordinates), `rank` |
| `<NodeGroup>` | `NodeSet.readFromFile`, `readNodegroup` | `NodeSet.groups` |
| `<Elements>`, `gmsh` | `ElementSet.readFromFile`, `readGmshFile`, `add` | `ElementSet` (element ID to element object), `groups` |
| `<NodeConstraints>` | `DofSpace.readFromFile`, `readNodeTable`, `createConstrainer` | `DofSpace.cons`: `constrainedDofs`, `constrainedVals` and `constrainedFac` per table name, and the matrix `C` that maps the free degrees of freedom to all |
| `<ExternalForces>` | `GlobalData.readFromFile` | `globdat.fhat` |

The degree-of-freedom array `DofSpace.dofs` has one row per node (in the
order of the `NodeSet`) and one column per type; `IDmap` maps node IDs to
rows. A new section of the mesh file needs its own reader, called from
`InputRead`; for tables of the form `dof[node] = value;`, reuse
`readNodeTable`.

### Pitfalls

- `deepFileParser` (the `include` statement) ends with `ln.close()` on a
  string, so every include stops with an `AttributeError`; the included file
  is also opened relative to the working directory and its `#` lines are
  not removed.
- `readItem` tests `l2[0] in db` and assigns `db[l2[0]] = child` on a
  `Properties` object, which supports neither; dotted keys in the `.pro`
  file stop with a `TypeError`.
- `ElementSet.readFromFile` loops with `while True` and `readline`, and
  only leaves the loop at `</Elements>` or a `gmsh` line in column 1; at the
  end of the file `readline` returns an empty string forever.
- `readNodeTable` stores the node of a linear dependency
  (`u[3] = 0.5*u[4]`) as a list; `createConstrainer` turns it into a NumPy
  array, and `Constrainer.flush` then uses it as a dictionary key
  (`item[1] in self.constrainData`), which gives
  `TypeError: unhashable type`.
- `createConstrainer` starts a table with empty lists for its name, so a
  second table with the same name overwrites the values of the first, while
  `constrainData` still removes its degrees of freedom from `C`.
- `GlobalData.readFromFile` evaluates the node in `dof[node]` with `eval`,
  so group names are not possible, and it stops at the first
  `</ExternalForces>`.
- The node and element readers split on single spaces after replacing runs
  of two or more whitespace characters, so a single tab joins two values.
- The `gmsh` file name is passed to meshio as it is, not joined with the
  directory of the mesh file as `input` is.

## See also

- [DataDump](DataDump.md): writes the dump files for a restart.
- [Gmsh tutorial](../tutorials/gmsh_input_tutorial.md).
- [Making meshes with Python](../introduction/mesher.md) and the
  [GUI](../introduction/gui.md): write 3D mesh files in the native format.
- [Elements overview](../elements/overview.md),
  [materials overview](../materials/overview.md),
  [models overview](../models/overview.md).
- [Developing I/O modules](../develop/io_dev.md).
- {py:mod}`pyfem.io.InputReader` and {py:mod}`pyfem.util.fileParser` in the
  API reference.

### Textbook

- Section 1.6, pp. 25–29: the PyFEM finite element library.
- Section 2.6, pp. 53–62: a linear finite element code and the patch tests.
