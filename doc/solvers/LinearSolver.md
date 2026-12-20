# LinearSolver

`LinearSolver` solves a linear problem in one step: it assembles the
stiffness matrix and the external force vector once, solves the system of
equations with the prescribed displacements, and ends the analysis. It is
the solver for linear-elastic analyses with small displacements, such as the
patch tests, plate and shell benchmarks and the homogenisation of a
representative volume element.

The solver does not iterate and does not check equilibrium. For non-linear
material models or geometrically non-linear elements, use
[NonlinearSolver](NonlinearSolver.md); its page also describes how
[solvers are selected](#nonlinearsolver-selection) and how
[loads and prescribed displacements](#nonlinearsolver-loads)
are given in the mesh file.

## Theory

A linear finite element code with prescribed displacements is described in
Section 2.6 (pp. 53–62) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012).

`LinearSolver` solves

```{math}
\mathbf{K}\,\mathbf{a} = \lambda\,\hat{\mathbf{f}} ,
```

where $\mathbf{K}$ is the stiffness matrix, $\mathbf{a}$ the vector of
nodal displacements, $\hat{\mathbf{f}}$ the vector of external forces of the
mesh file and $\lambda$ the load factor, which is 1 in a stand-alone
analysis. With the prescribed displacements $\mathbf{a}_\mathrm{p}$ and the
free degrees of freedom $\mathbf{a}_\mathrm{f}$, the system is solved for the
free degrees of freedom only:

```{math}
\mathbf{K}_{\mathrm{ff}}\,\mathbf{a}_{\mathrm{f}} =
\hat{\mathbf{f}}_{\mathrm{f}} - \mathbf{K}_{\mathrm{fp}}\,\mathbf{a}_{\mathrm{p}} .
```

The internal force vector $\mathbf{f}_{\mathrm{int}} = \mathbf{K}\mathbf{a}$
is then computed again from the solution. At the free degrees of freedom it
equals the external forces; at the prescribed degrees of freedom it contains
the reaction forces.

The solution is the total displacement vector, computed with the stiffness
matrix of the initial state. It is the exact solution of a linear problem
that starts from a stress-free state; a non-linear problem is linearised once
and not corrected. The incremental-iterative methods of Section 2.4
(pp. 41–50) of the book are implemented in
[NonlinearSolver](NonlinearSolver.md).

## Implementation

### Algorithm

One call of `run`:

1. Increase the step number by one.
2. Call the `prepare` action of the models (see the
   [models overview](../models/overview.md)).
3. Assemble the stiffness matrix $\mathbf{K}$ at the current state and the
   external force vector $\lambda\hat{\mathbf{f}}$ (plus the contributions of
   elements that compute an external force, such as
   [DistributedLoad](../elements/distributedload.md)).
4. Solve $\mathbf{K}\,\mathbf{a} = \mathbf{f}_{\mathrm{ext}}$ with the
   prescribed displacements; the solution replaces the displacements
   `globdat.state`, and the difference with the previous displacements is
   stored in `globdat.Dstate`.
5. Assemble the internal force vector at the new displacements.
6. Call the `commit` method of the elements and models, and commit the
   history of the material models.
7. End the analysis.

The prescribed displacements are the values of `<NodeConstraints>` in the
mesh file, times their factor, which is 1 in a stand-alone analysis.

### Convergence and termination

There is no convergence check: the solver performs one step and sets
`globdat.active = False`. The output modules then write the results of this
step, and the analysis ends. In a [MultiSolver](MultiSolver.md), the next
solver continues from this state.

The solver does not set a time step: the time increment is 0 unless another
solver of a [MultiSolver](MultiSolver.md) has set it. Elements that divide
by the time increment, such as the thermal elements, therefore stop with a
`ZeroDivisionError` under `LinearSolver`.

### Output

The solver writes no files; the output modules in `outputModules` write the
results once. The log contains only a header and the elapsed time:

```text
    LinearSolver
  ...
    Elapsed time (this step).. : 1.2e-02 sec.
```

After the step, `globdat` contains the displacements (`state`), the internal
force vector (`fint`, with the reaction forces) and the stiffness matrix
(`K`). The load factor `globdat.lam` is not set; a
[GraphWriter](../io/GraphWriter.md) column with `type = "lam"` then writes
the load factor of the solver status, 1.0.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"LinearSolver"`. |

The solver has no other parameters; any other key in the block is ignored.

## Examples

### Example 1: patch test with prescribed displacements

The patch tests of Section 2.6 of the book. From
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro):

```text
solver =
{
  type = "LinearSolver";
};
```

The mesh file
[`PatchTest4.dat`](../../examples/ch02/PatchTest4.dat) prescribes the
displacements of the four corner nodes and has no external forces:

```text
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

The solution is a state of constant strain: the
[OutputWriter](../io/OutputWriter.md) of the file prints the same stresses
in all nodes, and the internal forces `fint-u` and `fint-v` are zero at the
interior nodes and equal to the reaction forces at the corner nodes. The
same solver block is used with three-node triangles
([`examples/ch02/PatchTest3.pro`](../../examples/ch02/PatchTest3.pro)),
eight- and nine-node quadrilaterals
([`examples/ch02/PatchTest8.pro`](../../examples/ch02/PatchTest8.pro),
[`examples/ch02/PatchTest9.pro`](../../examples/ch02/PatchTest9.pro)) and
in 3D
([`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro)).

### Example 2: external forces

From
[`examples/elements/plate/plate_cantilever01.pro`](../../examples/elements/plate/plate_cantilever01.pro),
a cantilever of [Plate](../elements/plate.md) elements. The solver block is
the same; the mesh file clamps nodes 0 and 5 and loads nodes 4 and 9:

```text
<ExternalForces>
  w[4] = 0.1;
  w[9] = 0.1;
</ExternalForces>
```

### Example 3: a representative volume element

Models can take part in a linear analysis. From
[`examples/models/rve/rve_test01.pro`](../../examples/models/rve/rve_test01.pro),
where the [RVE](../models/rve.md) model applies a macroscopic strain that is
scaled by the load factor, here 1:

```text
models = ["rve"];

rve =
{
  type = "RVE";
  unitStrain = [0.034,0.15,0.01];
};

solver =
{
  type = "LinearSolver";
};
```

### Additional examples

- Elements:
  [`examples/elements/axisymmetric/axisymmetric_smallstrain4.pro`](../../examples/elements/axisymmetric/axisymmetric_smallstrain4.pro),
  [`examples/elements/plate/plate_cantilever02.pro`](../../examples/elements/plate/plate_cantilever02.pro),
  [`examples/elements/reissnermindlin/linear/clamped_bending.pro`](../../examples/elements/reissnermindlin/linear/clamped_bending.pro),
  [`examples/elements/sls/sls_cantilever02.pro`](../../examples/elements/sls/sls_cantilever02.pro).
- 3D meshes from Gmsh:
  [`examples/gmsh/twist.pro`](../../examples/gmsh/twist.pro),
  [`examples/gmsh/two_fibres.pro`](../../examples/gmsh/two_fibres.pro).
- Representative volume elements:
  [`examples/models/rve/rve_test_periodic.pro`](../../examples/models/rve/rve_test_periodic.pro),
  [`examples/models/rve/rve_test_prescribed.pro`](../../examples/models/rve/rve_test_prescribed.pro),
  [`examples/models/rve/composite/twofibres.pro`](../../examples/models/rve/composite/twofibres.pro).
- Two linear solves in sequence:
  [`examples/solver/multisolver/multisolver_test01.pro`](../../examples/solver/multisolver/multisolver_test01.pro);
  see [MultiSolver](MultiSolver.md).

## Developer notes

### Source and classes

- Source: `pyfem/solvers/LinearSolver.py`, class
  {py:class}`pyfem.solvers.LinearSolver.LinearSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Assembly: `prepare`, `assembleTangentStiffness`, `assembleExternalForce`,
  `assembleInternalForce` and `commit` in `pyfem/fem/Assembly.py`.
- The constrained solve is `globdat.dofs.solve( K , fext )`
  ({py:meth}`pyfem.fem.DofSpace.DofSpace.solve`); see the
  [developer notes of NonlinearSolver](#nonlinearsolver-developer-notes)
  for the `Constrainer` and the selection of the solver.

### Order of calls

`writeHeader`, `solverStatus.increaseStep`, `prepare` (models),
`assembleTangentStiffness`, `assembleExternalForce`, `dofs.solve`,
`assembleInternalForce`, `commit` (elements and models),
`globdat.elements.commitHistory`, `globdat.active = False`, `writeFooter`.
Unlike `NonlinearSolver`, the material history is committed *after* the
`commit` hooks.

### Data in globdat

| Attribute | Read | Written |
| --- | --- | --- |
| `solverStatus` | `lam` (through `assembleExternalForce`), `dtime` | `increaseStep()` |
| `state` | as the initial state for the assembly | replaced by a new array with the solution |
| `Dstate` | | replaced by `state - state0` (not reset to zero) |
| `fhat` | through `assembleExternalForce` | |
| `K`, `fint` | | `K` of the initial state, `fint` of the solution |
| `active` | | `False` |

### Pitfalls

- `dofs.solve` returns the *total* solution of $\mathbf{K}\mathbf{a} =
  \mathbf{f}_{\mathrm{ext}}$; the internal force of the current state is not
  subtracted. After another solver in a [MultiSolver](MultiSolver.md), the
  result is not an increment on top of the current state.
- The prescribed values are multiplied by the constraint factor of the
  `Constrainer`, which is 1.0 after reading the input. A
  [NonlinearSolver](NonlinearSolver.md) sets this factor to zero after each
  iteration, so a `LinearSolver` that follows it in a `MultiSolver` solves
  with zero prescribed displacements.
- The load factor is `globdat.solverStatus.lam`, initially 1.0. A preceding
  `NonlinearSolver` changes it.
- The attribute `self.fext`, set in the constructor, is not used.

### Deriving

`LinearSolver` is the simplest solver and a starting point for a new one; see
[developing solvers](../develop/solvers_dev.md).

## See also

- [NonlinearSolver](NonlinearSolver.md): incremental-iterative analysis,
  loads and prescribed displacements.
- [MultiSolver](MultiSolver.md): several solvers in sequence.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md): the element
  of the patch tests.
- [Modules](../modules.md): all solvers.
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 2.4, pp. 41–50: incremental-iterative analysis (not used by this
  solver).
- Section 2.6, pp. 53–62: a linear finite element code with displacement
  control and the patch tests.
