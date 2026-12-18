# RiksSolver

`RiksSolver` is a path-following (arc-length) solver for quasi-static,
load-controlled analyses. The load factor $\lambda$ is not prescribed, as in
[NonlinearSolver](NonlinearSolver.md), but is an unknown that is solved
together with the displacements, so that the solver can follow an
equilibrium path through limit points: snap-through of shallow trusses and
arches, buckling of imperfect beams and frames. Each step consists of a
predictor and Newton–Raphson corrections under an arc-length constraint, and
the step size is adapted to the number of iterations of the previous step.

The load is the reference load vector $\hat{\mathbf{f}}$ of the
`<ExternalForces>` block of the mesh file, multiplied by $\lambda$. For
problems where a material softens or fails, such as delamination and
peeling, use [DissipatedEnergySolver](DissipatedEnergySolver.md), which
starts with the same arc-length method and switches to control of the
dissipated energy.

## Theory

Path-following or arc-length methods are described in Section 4.2
(pp. 116–124) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012);
Section 4.3 (pp. 124–129) of the book presents the PyFEM implementation of
Riks' arc-length solver.

Under load control, the equilibrium equations for the nodal displacements
$\mathbf{a}$ are

```{math}
\mathbf{r}(\mathbf{a},\lambda) =
\lambda\,\hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int}}(\mathbf{a}) =
\mathbf{0} .
```

At a limit point the tangent stiffness matrix $\mathbf{K}$ is singular and
$\lambda$ reaches a maximum or minimum, so a scheme that increases $\lambda$
in every step fails there. An arc-length method adds the increment of the
load factor $\Delta\lambda$ to the unknowns of a step, and adds one
constraint equation that fixes the size of the step.

**Predictor.** In the first step, the solver computes the linear solution
for the reference load with $\Delta\lambda_1 = 1$:

```{math}
\Delta\mathbf{a}_1 = \mathbf{K}^{-1}\,\hat{\mathbf{f}} .
```

In every later step, the predictor is the converged increment of the
previous step, scaled with a factor $\eta$:

```{math}
\Delta\mathbf{a}_1 = \eta\,\Delta\mathbf{a}^{\mathrm{prev}} , \qquad
\Delta\lambda_1 = \eta\,\Delta\lambda^{\mathrm{prev}} .
```

Because the predictor follows the direction of the previous step, the load
factor decreases after a limit point without further measures.

**Corrector.** In iteration $j$, with $\mathbf{K}$ and the residual
$\mathbf{r}_j$ at the current estimate, the solver computes two solutions,

```{math}
\delta\mathbf{a}^{\mathrm{I}} = \mathbf{K}^{-1}\,\hat{\mathbf{f}} , \qquad
\delta\mathbf{a}^{\mathrm{II}} = \mathbf{K}^{-1}\,\mathbf{r}_j ,
```

and combines them into the correction

```{math}
\delta\mathbf{a} = \delta\lambda\,\delta\mathbf{a}^{\mathrm{I}} +
\delta\mathbf{a}^{\mathrm{II}} .
```

The load factor correction $\delta\lambda$ follows from the constraint that
the correction is orthogonal to the predictor,
$\Delta\mathbf{a}_1^{\mathrm{T}}\,\delta\mathbf{a} = 0$:

```{math}
\delta\lambda = -\frac{\Delta\mathbf{a}_1^{\mathrm{T}}\,
\delta\mathbf{a}^{\mathrm{II}}}{\Delta\mathbf{a}_1^{\mathrm{T}}\,
\delta\mathbf{a}^{\mathrm{I}}} .
```

The iterations thus stay in the hyperplane through the end of the predictor
that is normal to $\Delta\mathbf{a}_1$, and the projection of the step on the
predictor, $\Delta\mathbf{a}_1^{\mathrm{T}}\Delta\mathbf{a} =
\Delta\mathbf{a}_1^{\mathrm{T}}\Delta\mathbf{a}_1$, is the same in every
iteration. Only displacements enter the constraint; the load factor has no
weight in it.

**Step size.** After a converged step that needed $n$ iterations, the
factor for the next predictor is

```{math}
\eta = 0.5^{\,(n - n_{\mathrm{opt}})/4} ,
```

with $n_{\mathrm{opt}}$ the key `optiter`. A step that converges in fewer
iterations than `optiter` makes the next step larger (for example
$\eta = 2$ for $n = 1$ and $n_{\mathrm{opt}} = 5$), a step that needs more
makes it smaller. With `fixedStep = true`, $\eta = 1$ and every predictor is
the previous converged increment.

## Implementation

### Algorithm

The constructor sets $\lambda = 1$, the step factors
`globdat.factor = globdat.totalFactor = 1`, and, unless they already exist,
`globdat.Daprev` (zeros) and `globdat.Dlamprev = 1`. Every call of `run`
performs one step (cycle):

1. Increase the step counter and set the iteration counter to zero.
2. Predictor. In step 1, assemble $\mathbf{K}$ at the initial state and
   solve $\Delta\mathbf{a}_1 = \mathbf{K}^{-1}(\lambda\hat{\mathbf{f}})$ with
   $\lambda = \Delta\lambda_1 = 1$. In later steps, set
   $\Delta\mathbf{a}_1$ and $\Delta\lambda_1$ to the previous converged
   increments times `globdat.factor`, and add $\Delta\lambda_1$ to
   $\lambda$.
3. Add $\Delta\mathbf{a}_1$ to the state, set the step increment
   `globdat.Dstate` to $\Delta\mathbf{a}_1$, and assemble $\mathbf{K}$ and
   $\mathbf{f}_{\mathrm{int}}$ (`assembleTangentStiffness`).
4. Iterate:
   1. solve $\delta\mathbf{a}^{\mathrm{I}}$ and $\delta\mathbf{a}^{\mathrm{II}}$
      with the current $\mathbf{K}$ and
      $\mathbf{r} = \lambda\hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int}}$;
   2. compute $\delta\lambda$ and $\delta\mathbf{a}$ and add them to
      $\lambda$, to the state and to the step increment;
   3. assemble $\mathbf{K}$ and $\mathbf{f}_{\mathrm{int}}$ at the new state
      and compute the relative residual (see
      [Convergence and termination](#rikssolver-convergence));
   4. stop with a `RuntimeError` when the iteration counter equals
      `iterMax`.
5. After convergence, commit the history of all elements
   (`globdat.elements.commitHistory()`) and store
   $\mathbf{f}_{\mathrm{int}}$ in `globdat.fint`.
6. Unless `fixedStep` is true, compute the factor
   $\eta = 0.5^{(n-\mathtt{optiter})/4}$ for the next step and multiply
   `globdat.totalFactor` by it. When `globdat.totalFactor` exceeds
   `maxFactor`, the factor of the next step is set to 1.
7. Store the converged increments $\Delta\mathbf{a}$ and $\Delta\lambda$ as
   the base of the next predictor, and check for termination.

The matrix $\mathbf{K}$ is assembled once for the predictor and once per
iteration (full Newton–Raphson). The linear systems are solved by
`globdat.dofs.solve`, which eliminates the constrained degrees of freedom.

(rikssolver-convergence)=
### Convergence and termination

- **Convergence.** A step has converged when

  ```{math}
  \frac{\| \lambda\hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int}} \|}
  {\| \lambda\hat{\mathbf{f}} \|} \le \mathtt{tol} ,
  ```

  with the L2 norms taken over the unconstrained degrees of freedom. The
  residual is computed after the first correction, so every step takes at
  least one iteration. The denominator is proportional to $|\lambda|$: near
  $\lambda = 0$ (for example on a snap-through path that passes through a
  negative load) the criterion becomes strict, and at $\lambda = 0$ it is not
  defined.
- **No convergence.** The check on `iterMax` comes after the convergence
  test but does not use it: when the iteration counter reaches `iterMax`,
  the analysis stops with `RuntimeError: Newton-Raphson iterations did not
  converge!`, even if that iteration converged. A step must therefore
  converge in at most `iterMax` − 1 iterations. There is no step reduction
  and no retry.
- **End of the analysis.** After a converged step, the analysis stops
  (`globdat.active = False`) when $\lambda$ > `maxLam` or when the step
  number is larger than 1000. The last step, in which $\lambda$ exceeds
  `maxLam`, is completed and written by the output modules. The number of
  steps cannot be set: a key `maxCycle` is ignored. With the default
  `maxLam`, an analysis therefore runs 1001 steps, unless it fails before.

### Output

- The solver writes no files. Results are written by the output modules
  (for example [GraphWriter](../io/GraphWriter.md),
  [OutputWriter](../io/OutputWriter.md) and
  [MeshWriter](../io/MeshWriter.md)) after every step.
- The load factor is stored in `globdat.lam`; a `GraphWriter` column with
  `type = "lam"` writes it. The internal force vector of the converged state
  is stored in `globdat.fint` (columns with `type = "fint"`), the
  displacements in `globdat.state` (`type = "state"`).
- Log output per step: a header `RiksSolver  step: <n>`, the relative
  residual of every iteration (`Iteration    1 ........... : 1.2345e-03`),
  `Converged`, and the elapsed time.

(rikssolver-restrictions)=
### Restrictions

- **Loads.** Only the nodal forces of `<ExternalForces>` (`globdat.fhat`)
  are scaled with $\lambda$. The solver does not call
  `assembleExternalForce`, so element loads are ignored: a
  [DistributedLoad](../elements/distributedload.md) element and the
  self-weight of beam elements (for example
  [BeamNL](../elements/beamnl.md)) have no effect.
- **Prescribed displacements.** `globdat.dofs.solve` adds the prescribed
  values of `<NodeConstraints>` to every solution, also to
  $\delta\mathbf{a}^{\mathrm{I}}$ and $\delta\mathbf{a}^{\mathrm{II}}$, and
  they are not scaled with the load factor. Use the solver with zero
  prescribed displacements (supports); for displacement control use
  [NonlinearSolver](NonlinearSolver.md).
- **Commit.** After a converged step, only the history of the materials and
  elements is committed (`commitHistory`). The `commit` routine of
  `pyfem/fem/Assembly.py` is not called, so the `commit` methods of elements
  (for example `Beam3D`, `SolidLikeShell`, `PhaseField`) and models are not
  executed, and neither is `prepare`.
- **Time.** The solver does not change the time increment
  (`globdat.solverStatus.dtime`, 0 by default) or
  `globdat.solverStatus.lam` (1.0). Rate-dependent materials see
  $\Delta t = 0$, and models that use `solverStatus.lam` do not follow the
  load factor.
- **Initial step.** The first step always has $\Delta\lambda = 1$, so the
  size of the first step is set by the magnitude of the forces in
  `<ExternalForces>`. There is no key for the initial load factor or arc
  length.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"RiksSolver"`. |
| `tol` | Tolerance on the relative residual norm. | Float | Optional; default `1.0e-5`. |
| `iterMax` | Iteration count at which the analysis stops with an error. | Integer | Optional; default 10. A step must converge in at most `iterMax` − 1 iterations. |
| `optiter` | Optimal number of iterations per step, $n_{\mathrm{opt}}$ in the step size factor. | Integer | Optional; default 5. Not used when `fixedStep = true`. |
| `fixedStep` | Use the previous converged increment as predictor without scaling. | Boolean | Optional; default `false`. |
| `maxFactor` | Upper bound on the product of all step factors $\eta$ (see below). | Float | Optional; default `1.0e20`. |
| `maxLam` | The analysis stops after the first step with $\lambda$ > `maxLam`. | Float | Optional; default `1.0e20`. Set it: otherwise the analysis runs 1001 steps. |

`maxFactor` limits the growth of the step: `globdat.totalFactor` is the
product of all factors $\eta$ computed after the converged steps, and when it
exceeds `maxFactor`, the next step uses $\eta = 1$. The product also contains
the factors that were replaced by 1, so once the bound is exceeded, steps can
still become smaller but not larger again until the product has dropped
below `maxFactor`.

The keys `maxCycle` and `lam`, used by other solvers, are accepted but
ignored. The solver block is `solver = { type = "RiksSolver"; ... };` at
the top level of the input file.

## Examples

### Example 1: snap-through of a shallow truss

[`examples/ch04/ShallowtrussRiks.pro`](../../examples/ch04/ShallowtrussRiks.pro)
is the shallow truss of Sections 3.2 and 4.3 of the book: two
[Truss](../elements/truss.md) elements and a vertical
[Spring](../elements/spring.md), loaded by a vertical force of $-100$ at the
top node (the `<ExternalForces>` block of `ShallowtrussRiks.dat`). The solver
block uses a fixed step:

```text
solver =
{
  type = 'RiksSolver';

  fixedStep = true;
  maxLam    = 10.0;
};
```

The [GraphWriter](../io/GraphWriter.md) writes the displacement and the
internal force of the loaded node, the step number and the load factor:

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

In a run of this file, every step converged in one iteration: the vertical
displacement of node 4 is the only non-zero degree of freedom, so the
constraint fixes the displacement increment (0.0386, the linear solution of
the first step) and the corrections change only $\lambda$. The load factor
reaches its maximum of 2.61 in step 6, becomes negative after step 14
(snap-through), reaches its minimum of $-1.61$ in step 20 and rises again;
the analysis stops after step 32 with $\lambda = 11.9$ > `maxLam`.

With `fixedStep = false` in a copy of the file (an illustration, not an
example file), the step doubles after every step that converges in one
iteration ($\eta = 0.5^{(1-5)/4} = 2$). The solver then steps over both
limit points: the six steps of that run had $\lambda$ = 0.89, 2.08, 2.53,
$-0.38$, 9.36 and 337, which shows why the example uses a fixed step.

### Example 2: buckling of an imperfect beam

[`examples/ch09/KirchhoffEuler.pro`](../../examples/ch09/KirchhoffEuler.pro)
is the Euler beam with a sinusoidal imperfection of Section 9.2 (pp. 317–321)
of the book, with [KirchhoffBeam](../elements/kirchhoffbeam.md) elements. The
step size is adapted, and `maxFactor` stops the growth of the step once the
product of the step factors exceeds 5:

```text
solver =
{
  type = "RiksSolver";

  maxLam    = 35;
  maxFactor = 5;
};
```

In a run of this file the analysis stopped after 42 steps, when $\lambda$
exceeded 35.

### Additional examples

- [`examples/ch09/KirchhoffEuler_01.pro`](../../examples/ch09/KirchhoffEuler_01.pro),
  [`examples/ch09/KirchhoffEuler_1.pro`](../../examples/ch09/KirchhoffEuler_1.pro):
  the beam of Example 2 with other imperfections (Section 9.2 of the book).
- [`examples/ch09/Frame.pro`](../../examples/ch09/Frame.pro),
  [`examples/ch09/FrameKirchhoff.pro`](../../examples/ch09/FrameKirchhoff.pro),
  [`examples/ch09/FrameTimoshenko.pro`](../../examples/ch09/FrameTimoshenko.pro):
  a hinged frame with beam elements.
- [`examples/elements/reissnermindlin/nonlinear/pinched_hemisphere.pro`](../../examples/elements/reissnermindlin/nonlinear/pinched_hemisphere.pro),
  [`examples/elements/reissnermindlin/pinched_hemisphere_fine.pro`](../../examples/elements/reissnermindlin/pinched_hemisphere_fine.pro):
  a pinched hemisphere with [ReissnerMindlinShell](../elements/reissnermindlinshell.md)
  elements. The `maxCycle = 20` of `pinched_hemisphere.pro` is ignored by
  this solver.
- [`examples/elements/beam/beam3D/deployable_ring.pro`](../../examples/elements/beam/beam3D/deployable_ring.pro):
  a deployable ring with [Beam3D](../elements/beam3d.md) elements. The
  `maxCycle = 40` of the file is ignored; in a run of this file the analysis
  continued after step 40 and stopped in step 56 with `RuntimeError:
  Newton-Raphson iterations did not converge!`. `Beam3D` has a `commit`
  method, which this solver does not call (see
  [Restrictions](#rikssolver-restrictions)).

## Developer notes

### Source and classes

- Source: `pyfem/solvers/RiksSolver.py`, class
  {py:class}`pyfem.solvers.RiksSolver.RiksSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- The solver is created by {py:class}`pyfem.solvers.Solver.Solver` from
  `solver.type`; `BaseModule.__init__` copies the keys of the `solver` block
  to attributes. The defaults are assigned before that call, so input values
  overwrite them.
- Assembly: only `assembleTangentStiffness` from `pyfem/fem/Assembly.py`.

### Data in globdat

| Attribute | Use |
| --- | --- |
| `fhat` | Read: reference load vector from `<ExternalForces>`. |
| `state`, `Dstate` | Updated in place: total displacements and the increment of the current step. |
| `lam` | Load factor; set to 1.0 in the constructor and updated in every iteration. |
| `factor`, `totalFactor` | Step factor $\eta$ for the next predictor and the product of all computed factors. |
| `Daprev`, `Dlamprev` | Converged increments of the previous step, the base of the predictor; created in the constructor only when `globdat` has no `Daprev` yet. |
| `fint` | Written after convergence: internal force vector. |
| `solverStatus` | `increaseStep()` at the start of a step; `iiter` counts the iterations; `cycle` is the step number. `lam` and `dtime` are not changed. |
| `active` | Set to `False` at the end of the analysis. |
| `elements` | `commitHistory()` after convergence. |

The step data (`factor`, `Daprev`, ...) are stored on `globdat` rather than
on the solver object. Because the constructor does not overwrite an existing
`Daprev`, a second `RiksSolver` (for example in a
[MultiSolver](MultiSolver.md)) continues from the increments of the first;
`globdat.lam` and `factor` are reset to 1, however.

### Order of the calls in one step

`solverStatus.increaseStep` → `writeHeader` → (step 1 only)
`assembleTangentStiffness` and solve → `assembleTangentStiffness` → per
iteration: two calls of `dofs.solve`, update, `assembleTangentStiffness`,
`dofs.norm` → `elements.commitHistory` → step factor → `writeFooter`.

Each iteration costs one assembly and two solves with the same matrix; the
solves do not reuse a factorisation.

### Pitfalls and extensions

- Not called: `assembleExternalForce`, `assembleInternalForce`, `prepare`,
  `commit` (see [Restrictions](#rikssolver-restrictions)). A solver derived
  from this class that needs element loads must assemble them as in
  [DissipatedEnergySolver](DissipatedEnergySolver.md).
- The check on `iterMax` is made after the convergence test without using
  its result, so a step that converges in exactly `iterMax` iterations still
  raises the error.
- The termination test uses a fixed limit of 1000 steps instead of a key.
- The constraint uses only the displacement part of the predictor. A
  spherical constraint with a load term, or a different predictor, can be
  implemented by replacing the computation of `ddlam` in the iteration loop.

## See also

- [NonlinearSolver](NonlinearSolver.md): load or displacement control with a
  prescribed load factor.
- [DissipatedEnergySolver](DissipatedEnergySolver.md): arc-length control
  followed by control of the dissipated energy, for material failure.
- [Truss](../elements/truss.md), [Spring](../elements/spring.md),
  [KirchhoffBeam](../elements/kirchhoffbeam.md): elements of the examples.
- [GraphWriter](../io/GraphWriter.md): load–displacement curves.
- [Modules](../modules.md): overview of the solvers.
- [Developing solver modules](../develop/solvers_dev.md).

### Textbook

- Section 4.2, pp. 116–124: path-following or arc-length methods.
- Section 4.3, pp. 124–129: PyFEM implementation of Riks' arc-length solver.
- Section 3.2, pp. 76–85: the shallow truss problem.
- Section 9.2, pp. 317–321: the Kirchhoff beam example.
