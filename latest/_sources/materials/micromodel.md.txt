# MicroModel

`MicroModel` is a multiscale (FE²) material model: the stress at every
integration point of the macro-scale model follows from a complete
finite element analysis of a micro-scale representative volume element
(RVE). The micro problem is an ordinary PyFEM input file with the
[RVE](../models/rve.md) model, which applies the macro-scale strain to the
RVE with periodic (or prescribed) boundary conditions and returns the
homogenised stress and tangent. Any element groups and material models can
be used in the micro problem, for example fibres and matrix with different
elastic properties, or a damage model.

The model is 2D only: it is used with
[SmallStrainContinuum](../elements/smallstraincontinuum.md) elements in a 2D
mesh and returns three stress components. Every macro integration point
holds its own copy of the micro problem, so the model is expensive; use it
for small macro meshes.

## Theory

Multiscale analysis by computational homogenisation is not treated in
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012). The FE² approach was
introduced by F. Feyel and J.-L. Chaboche, "FE² multiscale approach for
modelling the elastoviscoplastic behaviour of long fibre SiC/Ti composite
materials", *Computer Methods in Applied Mechanics and Engineering* 183
(2000) 309–330.

### Assumptions

Strains are small. The macro strain and stress vectors are
$\bar{\boldsymbol{\varepsilon}} = [\bar{\varepsilon}_{xx},\
\bar{\varepsilon}_{yy},\ \bar{\gamma}_{xy}]^{\mathrm{T}}$ and
$\bar{\boldsymbol{\sigma}} = [\bar{\sigma}_{xx},\ \bar{\sigma}_{yy},\
\bar{\sigma}_{xy}]^{\mathrm{T}}$. The RVE is a rectangle of width $L_x$ and
height $L_y$, meshed with matching nodes on opposite sides. Whether the
analysis is plane stress or plane strain follows from the materials of the
micro problem.

### Micro boundary conditions

The macro strain increment $\Delta\bar{\boldsymbol{\varepsilon}}$ of the
integration point (the increment since the last converged macro step) is
applied to the micro problem in its last converged state. With periodic
boundary conditions, the bottom-left corner node is fixed, and with

```{math}
\Delta\mathbf{u}_{12} =
\begin{bmatrix} L_x\,\Delta\bar{\varepsilon}_{xx} \\
                \tfrac{1}{2} L_x\,\Delta\bar{\gamma}_{xy} \end{bmatrix} ,
\qquad
\Delta\mathbf{u}_{14} =
\begin{bmatrix} \tfrac{1}{2} L_y\,\Delta\bar{\gamma}_{xy} \\
                L_y\,\Delta\bar{\varepsilon}_{yy} \end{bmatrix} ,
```

the other three corners get the displacement increments
$\Delta\mathbf{u}_{12}$ (bottom right), $\Delta\mathbf{u}_{14}$ (top left)
and $\Delta\mathbf{u}_{12} + \Delta\mathbf{u}_{14}$ (top right), and the
other boundary nodes are coupled to the node on the opposite side:

```{math}
\mathbf{u}_{\mathrm{right}} = \mathbf{u}_{\mathrm{left}} + \Delta\mathbf{u}_{12} ,
\qquad
\mathbf{u}_{\mathrm{top}} = \mathbf{u}_{\mathrm{bottom}} + \Delta\mathbf{u}_{14}
```

(in incremental form). With `boundaryType = "Prescribed"` in the `rve`
block, all boundary nodes instead follow the linear displacement field of
the strain. See [RVE](../models/rve.md).

### Homogenised stress and tangent

After the micro problem has converged, the [RVE](../models/rve.md) model
computes the macro stress from the internal forces $\mathbf{f}$ of the
boundary nodes:

```{math}
\bar{\sigma}_{xx} = \frac{1}{L_y} \sum_{\mathrm{right}} f_x ,
\qquad
\bar{\sigma}_{yy} = \frac{1}{L_x} \sum_{\mathrm{top}} f_y ,
\qquad
\bar{\sigma}_{xy} = \frac{1}{L_y} \sum_{\mathrm{top}} f_x .
```

The sums include the corner nodes of the groups. For $\bar{\sigma}_{xy}$ the
code divides the force on the top side (length $L_x$) by $L_y$; this is
correct only for a square RVE.

The macro tangent $\bar{\mathbf{D}} = \partial\bar{\boldsymbol{\sigma}} /
\partial\bar{\boldsymbol{\varepsilon}}$ follows from the micro stiffness
matrix $\mathbf{K}$ of the converged state: for each unit strain
$\bar{\boldsymbol{\varepsilon}} = \mathbf{e}_j$, the model solves
$\mathbf{K}\,\mathbf{u} = \mathbf{0}$ with the boundary conditions of that
strain, and column $j$ of $\bar{\mathbf{D}}$ is the stress computed from
$\mathbf{K}\,\mathbf{u}$ with the formulas above. This tangent is as
consistent as the tangents of the micro materials.

## Implementation

### Stress update and tangent

- **Set-up.** For every integration point the constructor reads the micro
  input file `rveFile` (mesh, element groups, models) and keeps it as the
  *committed* micro state.
- **Stress.** `getStress` uses the strain increment `deformation.dstrain`.
  It copies the committed micro state, sets `unitStrain` of the RVE model to
  the increment and runs one step of a
  [NonlinearSolver](../solvers/NonlinearSolver.md) on the copy
  (`loadTable = [1.0]`). It returns the homogenised stress `equivStress` of
  the RVE model and, as tangent, `equivTangent`. The result is kept as the
  *trial* micro state.
- **Finite-difference tangent.** Only when the micro problem provides no
  `equivTangent`, the tangent is computed by three more micro solves, each
  with one strain component increased by `perturbation`. The RVE model
  always provides `equivTangent`, so this branch is not used with the micro
  problems of the examples.
- **History.** The complete micro problem (displacements, material history
  of all micro integration points) is the history. `commitHistory`, called
  after convergence of the macro step, makes the trial state the committed
  state. Every macro iteration restarts from the committed state.
- **Micro solver.** The `solver` block of the micro file is replaced: the
  micro problem is always solved with `NonlinearSolver`, with `tol` and
  `iterMax` from the micro `solver` block (defaults `1.0e-6` and 20). When a
  micro problem does not converge, `NonlinearSolver` raises
  `Newton-Raphson iterations did not converge!` and the macro analysis
  stops.
- **Cost.** Every call of `getStress` is one micro analysis, so each
  assembly of the macro model costs one micro analysis per macro integration
  point. In addition, every macro element reads the micro file once more
  (see [Developer notes](#micromodel-developer-notes)). A run of
  `macro_bending.pro` (4 macro elements, 16 integration points) read the
  micro file 21 times and solved 32 micro problems.
- **Dissipation.** Not computed.

### Stress components and output

| Component | Output label |
| --- | --- |
| $\bar{\sigma}_{xx}$ | `S11` |
| $\bar{\sigma}_{yy}$ | `S22` |
| $\bar{\sigma}_{xy}$ | `S12` |

Quantities of the micro problem (for example the damage of a
[PlaneStrainDamage](PlaneStrainDamage.md) micro material) are not passed to
the macro output. They can be inspected by exporting selected micro
problems.

(micromodel-export)=
### Export of micro problems

With `exportSamples`, selected micro problems are written after every
converged macro step (in `commitHistory`). A *sample* is an integration
point, numbered from 0 within each macro element, in the order of the
element's integration loop. `exportSamples = [0]` therefore selects the
first integration point of *every* macro element.

The file names start with `exportPrefix` when it is given. Otherwise the
prefix is

```text
<directory of rveFile>/<stem of rveFile>_gp<sample>_macro_t<macro step>
```

With `exportFormat = "vtu"` the [MeshWriter](../io/MeshWriter.md) writes
`<prefix>_t<step>.vtu` and `<prefix>.pvd`; with `"h5"` the
[HDF5Writer](../io/HDF5Writer.md) writes `<prefix>.h5`. For sample 0 of
`micro_rve.pro` after macro step 1, the files are
`micro_rve_gp0_macro_t1.pvd` and `micro_rve_gp0_macro_t1_t1.vtu`. The
prefix contains neither the element number nor, with `exportPrefix`, the
sample or the step: in a mesh with more than one element, the exports of
the same sample number in different elements overwrite each other.

### Restrictions

- 2D only: the element must pass three strain components and the dimension
  (`rank`) must be 2, otherwise the constructor raises
  `NotImplementedError` or `getStress` a `ValueError`.
- The element must provide the strain increment `dstrain`, as
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) does.
- `rveFile` is resolved relative to the current working directory, not
  relative to the macro input file: run the analysis from the directory for
  which the path is written (see the examples).
- The micro problem must define the [RVE](../models/rve.md) model; see
  [Micro problem](#micromodel-micro-problem).
- The `outputModules` of the micro file are not used; output of the micro
  problems is written only through `exportSamples`.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"MicroModel"`. |
| `rveFile` | Path of the micro-scale input file (`.pro`), relative to the working directory. | String | Required; checked in the constructor. |
| `perturbation` | Strain perturbation of the finite-difference tangent. | Float | Optional; default `1.0e-7`. Used only when the micro problem provides no `equivTangent`. |
| `exportSamples` | Samples (integration points) whose micro problem is exported: a list of sample numbers, one number, or `"all"`. | Array | Optional; default: no export. See [Export](#micromodel-export). |
| `exportFormat` | Export format: `"vtu"` (or `"vtk"`), `"h5"` (or `"hdf5"`), or a list such as `["vtu","h5"]`. | String | Optional; default `"vtu"`. Other values raise a `ValueError` at the first export. |
| `exportPrefix` | Prefix of the exported file names. | String | Optional; default: generated from `rveFile`, see [Export](#micromodel-export). |

(micromodel-micro-problem)=
### Micro problem

The file `rveFile` is a complete PyFEM input file with an `input` mesh file
and element groups with their materials. In addition:

| Key | Description | Remarks |
| --- | --- | --- |
| `models` | Must contain `"rve"`. | Required; otherwise `ValueError`. |
| `rve` | Block with `type = "RVE"`, `boundaryType` and `unitStrain`. | Required; `unitStrain` must be present with three values (the RVE model checks this), but its value is replaced by the macro strain increment. |
| `solver` | Only `tol` and `iterMax` are read. | Optional; defaults `1.0e-6` and 20. |

The mesh must contain the node groups `Left`, `Right`, `Top` and `Bottom`,
read by the [RVE](../models/rve.md) model. Opposite groups must have nodes at
matching positions.

### Parameters read by the element

[SmallStrainContinuum](../elements/smallstraincontinuum.md) reads the mass
density `rho` from the material block, only for analyses that need the mass
matrix. `MicroModel` does not homogenise a density.

## Examples

Both examples are in `examples/materials/micromodel/`. They are solved in
one macro step.

### Example 1: one macro element with a damaging RVE

The macro problem
[`examples/materials/micromodel/macro_fe2.pro`](../../examples/materials/micromodel/macro_fe2.pro)
is a single four-node element, the unit square, stretched in the
$x$-direction by a prescribed displacement of $2\times10^{-3}$:

```text
MacroElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "MicroModel";
    rveFile = "examples/materials/micromodel/micro_rve.pro";
    perturbation = 1.0e-7;
    exportSamples = [0];
  };
};

solver =
{
  type = "NonlinearSolver";
  tol = 1.0e-6;
  iterMax = 12;
  maxCycle = 1;
  loadTable = [1.0];
};
```

The micro problem
[`examples/materials/micromodel/micro_rve.pro`](../../examples/materials/micromodel/micro_rve.pro)
is a square RVE of four elements of
[PlaneStrainDamage](PlaneStrainDamage.md) material with periodic boundary
conditions:

```text
models = ["rve"];

rve =
{
  type = "RVE";
  boundaryType = "Periodic";
  unitStrain = [0.0,0.0,0.0];
};

solver =
{
  type = "NonlinearSolver";
  tol = 1.0e-8;
  iterMax = 30;
};
```

`rveFile` is written relative to the root of the repository, so the
analysis must be run from there:

```bash
pyfem examples/materials/micromodel/macro_fe2.pro
```

A run gives a homogenised stress $\bar{\sigma}_{xx} \approx 0.20$, about a
tenth of the elastic value, because the micro material is damaged. The
micro problem of sample 0 is exported next to `micro_rve.pro`, as
`micro_rve_gp0_macro_t1.pvd` and `micro_rve_gp0_macro_t1_t1.vtu`.

### Example 2: bending with a fibre microstructure

The macro problem
[`examples/materials/micromodel/macro_bending.pro`](../../examples/materials/micromodel/macro_bending.pro)
is a cantilever of four elements, clamped on the left and loaded by
opposite horizontal forces at the top and bottom of the free end:

```text
MacroElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "MicroModel";
    rveFile = "micro_rve_fibres.pro";
    perturbation = 1.0e-7;
  };
};
```

The micro problem
[`examples/materials/micromodel/micro_rve_fibres.pro`](../../examples/materials/micromodel/micro_rve_fibres.pro)
is a square RVE with fibres in an epoxy matrix, both
[PlaneStress](planestress.md), with the Gmsh mesh
`examples/models/rve/composite/fibre.msh`:

```text
Fibre =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStress";
    E = 1.0e5;
    nu = 0.22;
  };
};

Epoxy =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStress";
    E = 1.0e4;
    nu = 0.30;
  };
};

models = ["rve"];

rve =
{
  type = "RVE";
  boundaryType = "Periodic";
  unitStrain = [0.0,0.0,0.0];
};
```

Here `rveFile` is relative to the example directory, so the analysis must
be run from there:

```bash
cd examples/materials/micromodel
pyfem macro_bending.pro
```

A run took about 35 seconds. Because the micro materials are linear, the
macro step converges in one iteration.

(micromodel-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/materials/MicroModel.py`, class
  {py:class}`pyfem.materials.MicroModel.MicroModel`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Uses {py:class}`pyfem.models.RVE.RVE` in the micro problem,
  `InputRead` ({py:func}`pyfem.io.InputReader.InputRead`) to read it,
  {py:class}`pyfem.solvers.Solver.Solver` to solve it, and
  {py:class}`pyfem.io.MeshWriter.MeshWriter` and
  {py:class}`pyfem.io.HDF5Writer.HDF5Writer` for the export.
- Overrides the constructor, `getStress` and `commitHistory`. Other methods:
  `_readMicroProblem`, `_buildSolverProps`, `_solveMicroProblem`,
  `_computeTangent`, `storeMicroModel` and helpers for the export.

### History variables

`MicroModel` does not use `setHistoryParameter`. Its history is the micro
problem itself:

| Attribute | Content | Initial value |
| --- | --- | --- |
| `_committed_state` | `{"props": ..., "globdat": ...}` of the micro problem after the last converged macro step. | As read from `rveFile`. |
| `_trial_state` | The same, after the last call of `getStress`. | A deep copy of `_committed_state`. |

Every call of `getStress` deep-copies `_committed_state`, so the cost of a
call includes copying the complete micro problem.

### Data exchange with the RVE model

`_solveMicroProblem` sets `props.rve.unitStrain` and the attribute
`unitStrain` of every model in `globdat.models.modelss` that has one, resets
`globdat.solverStatus` (cycle, time, load factor, iteration counter) and
creates a new constrainer. The RVE model applies the constraints in its
`prepare` hook with `strain = unitStrain * lam`, where the micro solver sets
`lam = 1` and the constraint factor to 1 in the single step. In its
`commit` hook the RVE model stores `equivStress`, `equivStrain` and
`equivTangent` in the micro `globdat`, which `getStress` reads.

### Deformation object

The element must provide `deformation.dstrain` with three components; the
total strain is not used.

### Pitfalls

- `MaterialManager.__init__` creates one material instance
  (`self.material`) that is never used for a stress evaluation. For
  `MicroModel` this instance reads the micro file, so every macro element
  reads it once more than it has integration points.
- `sampleID` comes from `MaterialManager` and is the index of the
  integration point within one element, so it does not identify an
  integration point in the mesh; see
  [Export](#micromodel-export). A key `sampleID` in the input is
  overwritten.
- Every `InputRead` of the micro file writes the log header of a new PyFEM
  analysis, so the log of a macro analysis contains one header per micro
  problem that is read.
- The finite-difference tangent of `_computeTangent` is a forward
  difference that is reached only when the micro `globdat` has no
  `equivTangent`.

### Deriving a variant

A 3D version needs an RVE model for three-dimensional periodic boundary
conditions and six strain components; the structure of `getStress` and
`commitHistory` can stay. See
[developing material models](../develop/materials_dev.md).

## See also

- [RVE](../models/rve.md): the model that applies the macro strain to the
  micro problem.
- [PlaneStrainDamage](PlaneStrainDamage.md) and
  [PlaneStress](planestress.md): the micro materials of the examples.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md): the macro
  and micro element of the examples.
- [NonlinearSolver](../solvers/NonlinearSolver.md): the solver of the
  macro and micro problems.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).
