# DissipatedEnergySolver

`DissipatedEnergySolver` is a path-following solver for quasi-static
analyses of material failure: delamination, debonding, peeling and other
problems with softening, where the load–displacement curve can have limit
points and snap-backs. Like [RiksSolver](RiksSolver.md), it treats the load
factor $\lambda$ as an unknown. It starts with the same arc-length method and,
once the energy dissipated in a step exceeds `switchEnergy`, it switches to
control of the dissipated energy: from then on, every step dissipates a
prescribed amount of energy $\Delta\tau$.

The load is the reference load vector $\hat{\mathbf{f}}$ (the forces of the
`<ExternalForces>` block of the mesh file and the element loads), multiplied
by $\lambda$. The dissipated energy is either assembled from the elements and
materials (`disstype = "Local"`, the default), which requires a material that
computes it, such as the cohesive law [XuNeedleman](../materials/xuneedleman.md)
in [Interface](../elements/interface.md) elements, or computed from the load
and the displacements (`disstype = "Classic"`). For problems without
material failure, use [RiksSolver](RiksSolver.md) or
[NonlinearSolver](NonlinearSolver.md).

## Theory

Path-following or arc-length methods are described in Section 4.2
(pp. 116–124) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012),
and the PyFEM implementation of Riks' arc-length method, which this solver
uses until it switches, in Section 4.3 (pp. 124–129).

% TODO book reference: section, pages and equations for the arc-length
% constraint based on the dissipated (released) energy, if the book treats it

The solver, with the switch from arc-length to dissipation control and the
`Local` formulation, is presented in:

> E. Börjesson, J.J.C. Remmers and M. Fagerström, "A generalised
> path-following solver for robust analysis of material failure",
> *Computational Mechanics*, 2023.
> [doi:10.1007/s00466-022-02175-w](https://doi.org/10.1007/s00466-022-02175-w)

% TODO literature reference: original paper of the energy-release
% (dissipation-based) arc-length constraint of disstype = "Classic"

### Equilibrium and corrections

The equilibrium equations under load control are

```{math}
\mathbf{r}(\mathbf{a},\lambda) =
\lambda\,\hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int}}(\mathbf{a}) =
\mathbf{0} .
```

A step starts from the converged state $(\mathbf{a}_0, \lambda_0)$ and
determines the increments $\Delta\mathbf{a}$ and $\Delta\lambda$. In every
iteration, with the tangent stiffness matrix $\mathbf{K}$ and the residual
$\mathbf{r}$ at the current estimate, the solver computes

```{math}
\delta\mathbf{a}^{\mathrm{I}} = \mathbf{K}^{-1}\,\hat{\mathbf{f}} , \qquad
\delta\mathbf{a}^{\mathrm{II}} = \mathbf{K}^{-1}\,\mathbf{r} , \qquad
\delta\mathbf{a} = \delta\lambda\,\delta\mathbf{a}^{\mathrm{I}} +
\delta\mathbf{a}^{\mathrm{II}} ,
```

and determines $\delta\lambda$ from a constraint equation. Two constraints
are used, one after the other.

### Arc-length control

Until the switch, the solver uses the constraint of
[RiksSolver](RiksSolver.md): the correction is orthogonal to the predictor
$\Delta\mathbf{a}_1$,

```{math}
\delta\lambda = -\frac{\Delta\mathbf{a}_1^{\mathrm{T}}\,
\delta\mathbf{a}^{\mathrm{II}}}{\Delta\mathbf{a}_1^{\mathrm{T}}\,
\delta\mathbf{a}^{\mathrm{I}}} .
```

### Dissipation control

After the switch, the constraint is that the energy $g$ dissipated in the
step equals the target $\Delta\tau$:

```{math}
\varphi = g(\mathbf{a}, \lambda) - \Delta\tau = 0 .
```

Linearised, with $\mathbf{h} = \partial g/\partial\mathbf{a}$ and
$w = \partial g/\partial\lambda$, the condition
$g + \mathbf{h}^{\mathrm{T}}\delta\mathbf{a} + w\,\delta\lambda =
\Delta\tau$ gives

```{math}
\delta\lambda = -\frac{g - \Delta\tau + \mathbf{h}^{\mathrm{T}}\,
\delta\mathbf{a}^{\mathrm{II}}}{\mathbf{h}^{\mathrm{T}}\,
\delta\mathbf{a}^{\mathrm{I}} + w} .
```

(A numerical check confirms that the expressions in the code are this
solution of the bordered system.) The two formulations differ in $g$:

- **`Local`.** $g$ and $\mathbf{h}$ are assembled from the elements:
  $g$ is the sum of the dissipation of all integration points in the current
  step, and $\mathbf{h}$ its derivative with respect to the nodal
  displacements; $w = 0$. With `XuNeedleman`, $g$ is the increase of the
  energy that would be dissipated if the interface were unloaded along a
  secant to the origin (see
  [Dissipation](#xuneedleman-dissipation) of that page).
- **`Classic`.** $g$ is computed from the reference load and the
  displacements:

  ```{math}
  g = \tfrac{1}{2} \left( \lambda_0\,\Delta\mathbf{a} -
  \Delta\lambda\,\mathbf{a}_0 \right)^{\mathrm{T}} \hat{\mathbf{f}} ,
  \qquad
  \mathbf{h} = \tfrac{1}{2}\,\lambda_0\,\hat{\mathbf{f}} , \qquad
  w = -\tfrac{1}{2}\,\mathbf{a}_0^{\mathrm{T}}\,\hat{\mathbf{f}} .
  ```

  This is the work of the external load in the step (trapezoidal rule)
  minus the increase of the elastic energy on a secant to the origin,
  $\tfrac{1}{2}\lambda\,\mathbf{a}^{\mathrm{T}}\hat{\mathbf{f}}$ (verified
  by expanding both). It needs no dissipation from the elements, but it
  assumes that the structure unloads along a secant to the origin.

### Predictor and step size

In the first step, the predictor is the linear solution for
$\lambda\hat{\mathbf{f}}$ with the initial load factor $\lambda$ = `lam`,
and $\Delta\lambda_1$ = `lam`. In every later step, the predictor is the
converged increment of the previous step times a factor $\eta$:
$\Delta\mathbf{a}_1 = \eta\,\Delta\mathbf{a}^{\mathrm{prev}}$,
$\Delta\lambda_1 = \eta\,\Delta\lambda^{\mathrm{prev}}$. After a step that
converged in $n$ iterations,

```{math}
\eta = 0.5^{\,(n - n_{\mathrm{opt}})/4} ,
```

with $n_{\mathrm{opt}}$ = `optiter`, as in `RiksSolver`. Under arc-length
control, $\eta$ only scales the predictor. Under dissipation control, it also
scales the target: $\Delta\tau$ of the next step is $\eta$ times the energy
dissipated in the step just converged, limited to `maxdTau` (and when the
limit is active, $\eta$ is reduced by the same ratio). In the step in which
the solver switches, $\eta = 1$ and $\Delta\tau$ is the energy dissipated in
that step.

## Implementation

### Algorithm

The constructor sets $\lambda$ = `lam`, the control method to arc-length
control, and the factor $\eta = 1$. Every call of `run` performs one step:

1. Increase the step counter and set the iteration counter to zero.
2. Assemble the reference load vector with `assembleExternalForce`: the
   forces of `<ExternalForces>` plus the element loads (`getExternalForce`,
   for example of [DistributedLoad](../elements/distributedload.md)). The
   whole vector is multiplied by $\lambda$. Store $\lambda_0 = \lambda$.
3. Predictor. In step 1, assemble $\mathbf{K}$ and solve
   $\Delta\mathbf{a}_1 = \mathbf{K}^{-1}(\lambda\hat{\mathbf{f}})$ with
   $\Delta\lambda_1 = \lambda$. In later steps, scale the previous converged
   increments with $\eta$ and add $\Delta\lambda_1$ to $\lambda$. Add
   $\Delta\mathbf{a}_1$ to the state and set `globdat.Dstate` to it.
4. Assemble $\mathbf{K}$, $\mathbf{f}_{\mathrm{int}}$
   (`assembleTangentStiffness`), and the dissipation $g$ and
   $\partial g/\partial\mathbf{a}$ (`assembleDissipation`).
5. Iterate until convergence:
   1. solve $\delta\mathbf{a}^{\mathrm{I}}$ and $\delta\mathbf{a}^{\mathrm{II}}$;
   2. compute $\delta\lambda$ and $\delta\mathbf{a}$ with the arc-length
      constraint or, after the switch, with the dissipation constraint of
      `disstype`, and add them to $\lambda$, the state and the step
      increment;
   3. assemble the dissipation and $\mathbf{K}$, $\mathbf{f}_{\mathrm{int}}$
      at the new state, and compute the relative residual.
6. For `disstype = "Classic"`, compute the dissipated energy $g$ of the step
   from the formula above; for `Local`, $g$ is the assembled value of the
   last iteration.
7. Store the converged increments, compute $\eta$ and set
   $\Delta\tau = g$. Under arc-length control, switch to dissipation control
   when $g$ > `switchEnergy` (and set $\eta = 1$). Under dissipation
   control, multiply $\Delta\tau$ by $\eta$ and limit it to `maxdTau`.
8. Commit the history of all elements (`globdat.elements.commitHistory()`),
   store $\mathbf{f}_{\mathrm{int}}$ in `globdat.fint` and check for
   termination.

The switch is made once; the solver does not return to arc-length control.
`assembleDissipation` is called in every iteration, also under arc-length
control and with `disstype = "Classic"`.

(dissipatedenergysolver-convergence)=
### Convergence and termination

- **Convergence.** A step has converged when
  $\| \lambda\hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int}} \| /
  \| \lambda\hat{\mathbf{f}} \| \le$ `tol`, with the L2 norms over the
  unconstrained degrees of freedom. Only the residual is checked, not the
  constraint. Every step takes at least one iteration.
- **No convergence.** There is no limit on the number of iterations: the
  key `iterMax` is not used. A step that does not converge iterates without
  end, and the analysis must be stopped by hand.
- **End of the analysis.** After a converged step, the analysis stops when
  $\lambda$ > `maxLam` or when the step number is larger than `maxCycle`.
  The analysis therefore runs at most `maxCycle` + 1 steps: in a run of
  `delam_buckling100.pro` (`maxCycle = 30`), 31 steps.
- **Missing keys.** `switchEnergy` and `maxCycle` have no default. Without
  them, the analysis stops at the end of the first step with an
  `AttributeError` (verified on copies of `PeelTest60.pro`).

### Output

- The solver writes no files; output modules such as
  [GraphWriter](../io/GraphWriter.md), [MeshWriter](../io/MeshWriter.md) and
  [HDF5Writer](../io/HDF5Writer.md) write the results after every step.
- `globdat.lam` holds the load factor (`GraphWriter` column type `"lam"`),
  `globdat.fint` the internal forces of the converged state (type
  `"fint"`), and `globdat.dtau` the target $\Delta\tau$ for the next step.
- Log output per step: a header `DissipatedEnergySolver  step: <n>`, the
  relative residual of every iteration (`Iteration    1   : 1.2345e-03`),
  `Converged in <n> iterations with arclength-controlled.` (or
  `nrg-controlled.`) and the elapsed time. At the switch, the solver prints
  `Switch to nrg diss. arc-length` with `print`, not through the logger. The
  dissipated energy itself is not written.

(dissipatedenergysolver-dissipation)=
### Elements and materials that provide the dissipation

With `disstype = "Local"`, the dissipation comes from the `getDissipation`
methods of the elements, which pass on `g` and `dgdstrain` of the material:

- [Interface](../elements/interface.md) with
  [XuNeedleman](../materials/xuneedleman.md): the only combination that
  provides a non-zero dissipation. The other cohesive laws
  ([PowerLawModeI](../materials/powerlawmodei.md),
  [ThoulessModeI](../materials/thoulessmodei.md),
  [Dummy](../materials/dummy.md)) do not set it.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md) and
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md): the
  contribution is always zero. In a 3D mesh, `getDissipation` of these
  elements stops with a `ValueError`, so this solver cannot be used with 3D
  continuum elements (with either `disstype`).
- Elements without `getDissipation` contribute nothing.

When the assembled dissipation is zero, the solver never switches, and the
whole analysis is a Riks arc-length analysis. In a run of
[`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro), with
`PowerLawModeI`, all 38 steps were arc-length controlled. With
`disstype = "Classic"` added to a copy of that file (an illustration), the
solver switched after 5 steps and the remaining 23 steps were dissipation
controlled.

(dissipatedenergysolver-restrictions)=
### Restrictions

- **Prescribed displacements.** `globdat.dofs.solve` adds the prescribed
  values of `<NodeConstraints>` to every solution, and they are not scaled
  with the load factor. Use the solver with zero prescribed displacements.
- **Element loads** are part of $\hat{\mathbf{f}}$ and are multiplied by
  $\lambda$, also a self-weight.
- **Commit.** Only `commitHistory` is called after a converged step; the
  `commit` methods of elements and models and `prepare` are not called (as
  in [RiksSolver](RiksSolver.md)).
- **Time.** The solver does not change `globdat.solverStatus.dtime` (0) or
  `globdat.solverStatus.lam` (1.0); rate-dependent materials see
  $\Delta t = 0$.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"DissipatedEnergySolver"`. |
| `switchEnergy` | Dissipated energy of a step above which the solver switches from arc-length to dissipation control. | Float | Required. |
| `maxCycle` | The analysis stops after the first step with a step number larger than `maxCycle`. | Integer | Required; the analysis runs at most `maxCycle` + 1 steps. |
| `maxLam` | The analysis stops after the first step with $\lambda$ > `maxLam`. | Float | Optional; default `1.0e20`. |
| `lam` | Initial load factor; also the load increment of the first step. | Float | Optional; default 1.0. |
| `disstype` | Dissipation formulation: `"Local"` or `"Classic"`. | String | Optional; default `"Local"`. Another value gives `RuntimeError: Not implemented!` in the first iteration after the switch. |
| `maxdTau` | Upper bound on the target dissipated energy $\Delta\tau$ of a step. | Float | Optional; default `1.0e20`. Used under dissipation control only. |
| `tol` | Tolerance on the relative residual norm. | Float | Optional; default `1.0e-4`. |
| `optiter` | Optimal number of iterations per step, $n_{\mathrm{opt}}$ in the step factor. | Integer | Optional; default 5. |

The key `iterMax` is accepted but not used (see
[Convergence and termination](#dissipatedenergysolver-convergence)). The
solver block is `solver = { type = "DissipatedEnergySolver"; ... };` at the
top level of the input file.

## Examples

### Example 1: peel test with an interface

[`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro) is a
peel test: two layers of
[SmallStrainContinuum](../elements/smallstraincontinuum.md) elements,
connected by [Interface](../elements/interface.md) elements with the
[XuNeedleman](../materials/xuneedleman.md) law, pulled apart by two opposite
forces of 0.005 at the end (`<ExternalForces>` of `PeelTest60.dat`). The
solver block is

```text
solver =
{
  type = "DissipatedEnergySolver";

  maxCycle   = 60;
  tol        = 10e-4;
  maxLam     = 50;

  disstype   = "Local";
  switchEnergy = 1.0e-3;
  maxdTau    = 0.05;
};
```

Note that `tol = 10e-4` is $10^{-3}$. In a run of this file, the first 5
steps were arc-length controlled and the remaining 23 dissipation
controlled; the peak force (0.161, $\lambda \approx 32$) was passed in
step 9, and the analysis stopped after step 28, in which $\lambda$
exceeded `maxLam` ($\lambda \approx 169$). With `disstype = "Classic"` in a
copy of the file (an illustration), the solver also switched after 5 steps
and stopped after step 29.

### Example 2: delamination buckling

[`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro)
is the delamination buckling example of Section 3.1 of the paper by
Börjesson, Remmers and Fagerström, with
[FiniteStrainContinuum](../elements/finitestraincontinuum.md) elements and
`XuNeedleman` interface elements. The reference load consists of two
horizontal forces of $-1$ and two small transverse forces of $\pm 10^{-3}$
(`<ExternalForces>` of `delam_buckling100.dat`):

```text
solver =
{
  type = "DissipatedEnergySolver";

  maxCycle   = 30;
  tol        = 10e-4;
  maxLam     = 5000;
  lam        = 1.0;

  disstype   = "Local";
  switchEnergy = 1.0e-3;
  maxdTau    = 1.0;
};
```

In a run of this file (about 2 minutes), 9 steps were arc-length controlled
and 22 dissipation controlled; the analysis stopped after step 31
(`maxCycle` + 1), past the peak load, on the descending branch. The
[tutorial](../tutorials/dissnrg_tutorial.md) shows the load–displacement
curve of the finer mesh.

### Additional examples

- [`examples/solver/dissipatedEnergySolver/delam_buckling200.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling200.pro):
  delamination buckling with a finer mesh and `maxCycle = 60`.
- [`examples/elements/interface/PeelTest.pro`](../../examples/elements/interface/PeelTest.pro):
  the peel test of Example 1 with its own mesh file.
- [`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro),
  [`examples/ch13/PeelTest80.pro`](../../examples/ch13/PeelTest80.pro),
  [`examples/ch13/PeelTest100.pro`](../../examples/ch13/PeelTest100.pro):
  peel tests with `PowerLawModeI` and the default `disstype = "Local"`; the
  assembled dissipation is zero, so these analyses stay under arc-length
  control (see
  [Elements and materials](#dissipatedenergysolver-dissipation)).

## Developer notes

### Source and classes

- Source: `pyfem/solvers/DissipatedEnergySolver.py`, class
  {py:class}`pyfem.solvers.DissipatedEnergySolver.DissipatedEnergySolver`,
  derived from {py:class}`pyfem.util.BaseModule.BaseModule`. The header of
  the file cites the paper of Börjesson, Remmers and Fagerström.
- Assembly: `assembleExternalForce`, `assembleTangentStiffness` and
  `assembleDissipation` from `pyfem/fem/Assembly.py`.
- Defaults are assigned before `BaseModule.__init__`, so input values
  overwrite them; `method` is set after it and cannot be set from the input.
- Helper methods: `printHeader`, `printIteration` and `printConverged`
  write the log lines; the argument `dissnrg` of `printConverged` is not
  used.

### Data in globdat and in the solver

| Attribute | Use |
| --- | --- |
| `globdat.fhat` | Read through `assembleExternalForce`, which returns element loads plus `fhat` times `solverStatus.lam` (1.0). |
| `globdat.state`, `globdat.Dstate` | Updated in place: total displacements and step increment. |
| `globdat.lam` | Load factor. |
| `globdat.dtau` | Target dissipated energy $\Delta\tau$ of the next step; set at the end of every step. |
| `globdat.dTau` | Set to 0.0 in the constructor and never used. |
| `globdat.fint` | Written after convergence. |
| `globdat.active` | Set to `False` at the end of the analysis. |
| `self.method` | `"arclength-controlled"` or `"nrg-controlled"`. |
| `self.factor` | Step factor $\eta$. |
| `self.Daprev`, `self.Dlamprev` | Converged increments of the previous step. `self.Daprev` is a reference to `globdat.Dstate`, not a copy; this works because the next predictor is computed before `Dstate` is overwritten. |
| `self.Dlam`, `self.iterMax` | Set but not used. |

Unlike `RiksSolver`, the step data are attributes of the solver, not of
`globdat`.

### Assembly hooks used

`assembleDissipation` calls `getDissipation( elemdat )` of every element
that has it. The element must add $\partial g/\partial\mathbf{a}$ to
`elemdat.fint` and $g$ to `elemdat.diss`; in the existing elements these
come from `deformation.g` and `deformation.dgdstrain`, set by the material in
`getStress`. A material to be used with `disstype = "Local"` must set both
(see [XuNeedleman](../materials/xuneedleman.md) and
[developing material models](../develop/materials_dev.md)). Each assembly
routine clears the nodal output; the last one in an iteration is
`assembleTangentStiffness`, so the output modules write its output.

### Order of the calls in one step

`increaseStep` → `writeHeader` → `assembleExternalForce` → (step 1 only)
`assembleTangentStiffness` and solve → `assembleTangentStiffness`,
`assembleDissipation` → per iteration: two `dofs.solve`, update,
`assembleDissipation`, `assembleTangentStiffness`, `dofs.norm` → step size
and switch → `elements.commitHistory` → `writeFooter`.

### Pitfalls and extensions

- No `iterMax` check: add one to the iteration loop to stop a diverging step.
- The arc-length correction is computed in every iteration, also under
  dissipation control, where it is not used.
- An unknown `disstype` is only detected after the switch; before it, the
  `Local` dissipation is used for the switch criterion.
- A new formulation of the constraint needs $g$, $\mathbf{h}$ and $w$ in the
  branch on `disstype`, and, if $g$ is not assembled, its value after
  convergence (as for `Classic`).

## See also

- [RiksSolver](RiksSolver.md): the arc-length method of the first phase.
- [NonlinearSolver](NonlinearSolver.md): load or displacement control.
- [Interface](../elements/interface.md) and
  [XuNeedleman](../materials/xuneedleman.md): elements and the cohesive law
  that provide the dissipation.
- [Tutorial: the dissipated energy path-following solver](../tutorials/dissnrg_tutorial.md).
- [Modules](../modules.md): overview of the solvers.
- [Developing solver modules](../develop/solvers_dev.md).

### Textbook

- Section 4.2, pp. 116–124: path-following or arc-length methods.
- Section 4.3, pp. 124–129: PyFEM implementation of Riks' arc-length solver.
- Section 6.5, pp. 185–190: cohesive-zone models.
- Section 13.1, pp. 428–436: interface elements.
