# ExplicitSolver

`ExplicitSolver` integrates the equations of motion in time with the explicit
central difference scheme and a lumped (diagonal) mass matrix. It is meant for
short, fast dynamic events such as stress waves and impact, where the time
step is small anyway. Every step needs one assembly of the internal force
vector and no system of equations has to be solved, but the time step must be
smaller than a critical value. The method is described in Sections 5.1–5.3
(pp. 143–152) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012);
Section 5.3 (pp. 149–152) presents this PyFEM solver and the stress wave
example.

The elements must provide a lumped mass, which for the continuum elements
requires the density `rho` in the material block (see
[SmallStrainContinuum](../elements/smallstraincontinuum.md) and
[FiniteStrainContinuum](../elements/finitestraincontinuum.md)). PyFEM has no
implicit time integration solver (Section 5.4 of the book). For the natural
frequencies and modes of a structure, use [DynEigSolver](DynEigSolver.md).

## Theory

### Semi-discrete equations of motion

After discretisation in space, the equations of motion are (Section 5.1 of
the book)

```{math}
\mathbf{M}\,\ddot{\mathbf{a}} + \mathbf{f}_{\mathrm{int}}(\mathbf{a})
= \mathbf{f}_{\mathrm{ext}}(t) ,
```

with $\mathbf{a}$ the nodal displacements, $\mathbf{M}$ the mass matrix and
$\mathbf{f}_{\mathrm{int}}$ the internal force vector, which may depend
non-linearly on $\mathbf{a}$. In `ExplicitSolver`, the external force is a
fixed load vector $\hat{\mathbf{f}}$ scaled by a load function of time,
$\mathbf{f}_{\mathrm{ext}}(t) = \lambda(t)\,\hat{\mathbf{f}}$. There is no
damping term.

### Central difference scheme

The solver uses the central difference scheme (Section 5.2 of the book) in
its velocity form, with a half-step velocity. With the time step $\Delta t$
and $t_{n+1} = t_n + \Delta t$, a step from $t_n$ to $t_{n+1}$ is

```{math}
\begin{aligned}
\dot{\mathbf{a}}_{n+1/2} &= \dot{\mathbf{a}}_n
  + \tfrac{1}{2}\Delta t\,\ddot{\mathbf{a}}_n , \\
\mathbf{a}_{n+1} &= \mathbf{a}_n + \Delta t\,\dot{\mathbf{a}}_{n+1/2} , \\
\ddot{\mathbf{a}}_{n+1} &= \mathbf{M}_{\mathrm{L}}^{-1}
  \left( \lambda(t_{n+1})\,\hat{\mathbf{f}}
  - \mathbf{f}_{\mathrm{int}}(\mathbf{a}_{n+1}) \right) , \\
\dot{\mathbf{a}}_{n+1} &= \dot{\mathbf{a}}_{n+1/2}
  + \tfrac{1}{2}\Delta t\,\ddot{\mathbf{a}}_{n+1} .
\end{aligned}
```

$\mathbf{M}_{\mathrm{L}}$ is the lumped mass matrix. Because it is diagonal,
the accelerations follow from a division per degree of freedom. The new
displacements depend only on known quantities, so the scheme is explicit; a
non-linear internal force needs no iterations.

### Critical time step

The central difference scheme is conditionally stable: the time step must
satisfy

```{math}
\Delta t \le \Delta t_{\mathrm{crit}} = \frac{2}{\omega_{\max}} ,
```

where $\omega_{\max}$ is the highest natural frequency of the discretised
system with the lumped mass. For low-order continuum elements,
$\Delta t_{\mathrm{crit}}$ is of the order of the element size divided by the
dilatational wave speed. The solver does not check the time step: with a time
step that is too large, the solution grows without bound.

For the mesh of [Example 1](#explicitsolver-example-1) with
`SmallStrainContinuum` elements, $2/\omega_{\max} = 2.34 \cdot 10^{-7}$
(computed from the assembled stiffness and lumped mass with a short script),
close to $h / c_{\mathrm{d}} = 2.39 \cdot 10^{-7}$ for the element size
$h = 5 \cdot 10^{-4}$ and the plane-strain dilatational wave speed
$c_{\mathrm{d}} = \sqrt{E(1-\nu)/((1+\nu)(1-2\nu)\rho)} = 2090$. A run with
$\Delta t = 2.2 \cdot 10^{-7}$ stays bounded; with
$\Delta t = 2.5 \cdot 10^{-7}$ the kinetic energy grows to $10^{21}$ in 50
steps. The example itself uses $\Delta t = 10^{-8}$.

## Implementation

### Algorithm

The constructor assembles the mass matrix once
(`assembleMassMatrix`) and keeps only the lumped mass vector
$\mathbf{M}_{\mathrm{L}}$. It converts `lam` to the function $\lambda(t)$ and
sets the time step of the solver status to `dtime`. The analysis starts at
$t = 0$ with zero displacements, velocities and accelerations.

Each call of `run` performs one time step:

1. Increase the cycle counter and the time: $t_{n+1} = t_n + \Delta t$.
2. Evaluate the load factor $\lambda(t_{n+1})$.
3. Update the velocity to the half step and the displacements to
   $t_{n+1}$.
4. Assemble the internal force $\mathbf{f}_{\mathrm{int}}(\mathbf{a}_{n+1})$
   (`assembleInternalForce`).
5. Compute the accelerations
   $(\lambda\,\hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int}})/\mathbf{M}_{\mathrm{L}}$,
   degree of freedom by degree of freedom, and set the prescribed degrees of
   freedom (see [Constraints and loads](#explicitsolver-constraints)).
6. Complete the velocity update with the new accelerations.
7. Commit the history of the elements and materials.
8. Print a line with the cycle, the time and the kinetic energy.

(explicitsolver-constraints)=
### Constraints and loads

- **Loads.** The forces in the `<ExternalForces>` block of the mesh file form
  $\hat{\mathbf{f}}$, which is multiplied by $\lambda(t)$. The solver does not
  call `assembleExternalForce`, so element loads (`getExternalForce`, for
  example the self-weight of beams or a
  [DistributedLoad](../elements/distributedload.md)) are not applied.
- **Prescribed degrees of freedom.** The values in the `<NodeConstraints>`
  block are **accelerations**, multiplied by $\lambda(t_{n+1})$: after the
  division by the mass, the acceleration of a prescribed degree of freedom is
  overwritten with $\lambda(t_{n+1})$ times its value. A zero value therefore
  fixes the degree of freedom (it starts at rest). A non-zero value combined
  with a load function that is non-zero only for a short time gives a
  velocity: in Example 1, the value 1.0 and $\lambda = 10^8$ during
  $10^{-7}$ give the top edge a velocity of 10, after which it moves at this
  constant velocity.
- **Initial conditions.** All displacements and velocities are zero at
  $t = 0$; initial velocities cannot be given in the input.

### Convergence and termination

There are no iterations and no convergence check. The analysis stops after
`maxCycle` steps. The default of `maxCycle` is `sys.maxsize`, which in
practice means that the analysis does not stop: always give `maxCycle`.

### Output

- **Log.** Every step prints the cycle number, the time and the kinetic
  energy $\tfrac{1}{2}\dot{\mathbf{a}}^{\mathrm{T}}\mathbf{M}_{\mathrm{L}}
  \dot{\mathbf{a}}$, with a header line before the first step and before
  every 20th step. These lines are written with `print`, not with the logger.
- **Global data.** The solver updates the displacements `globdat.state`, the
  velocities `globdat.velo` and the accelerations `globdat.acce`. The nodal
  output of the elements (for example stresses) comes from the internal force
  assembly of the step, so output modules such as
  [MeshWriter](../io/MeshWriter.md) and [GraphWriter](../io/GraphWriter.md)
  write the state at $t_{n+1}$.
- **Not updated.** `globdat.fint` (it stays zero), `globdat.Dstate` (it stays
  zero) and `globdat.solverStatus.lam`; see
  [Limitations](#explicitsolver-limitations).

(explicitsolver-limitations)=
### Limitations

- **Incremental material models.** The solver does not set the displacement
  increment `globdat.Dstate`, so elements pass a zero strain increment to the
  material. Material models that update the stress from the strain increment
  (for example [IsotropicKinematicHardening](../materials/isokinematichardening.md)
  and the other plasticity models) then return the stress of the start of the
  analysis: with the mesh of Example 1, `SmallStrainContinuum` elements and
  `IsotropicKinematicHardening` (a test, not an input file in `examples/`),
  the stress stays zero. Use material models that compute the stress from the total
  strain (for example [PlaneStrain](../materials/planestrain.md),
  [PlaneStress](../materials/planestress.md)).
- **Lumped mass of the elements.** The result is only as good as the lumped
  mass of the elements. Some elements have a lumped mass that is not valid
  or not computed: [BeamNL](../elements/beamnl.md),
  [ReissnerMindlinShell](../elements/reissnermindlinshell.md),
  [Plate](../elements/plate.md); others stop when the mass is assembled
  ([SmallStrainAxiSym](../elements/smallstrainaxisym.md),
  [SLS](../elements/sls.md)). An element without `getMassMatrix` contributes
  no mass; a free degree of freedom with zero lumped mass gives a division
  by zero.
- **Element loads** are not applied (see
  [Constraints and loads](#explicitsolver-constraints)).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"ExplicitSolver"`. |
| `dtime` | Time step $\Delta t$, in consistent units. | Float | Required; a missing value gives an `AttributeError` when the solver is created. Must be smaller than $\Delta t_{\mathrm{crit}}$. |
| `lam` | Load function $\lambda(t)$: a number or a Python expression in the time `t`, given as a string. Multiplies the external forces and the prescribed values of the constraints. | Expression | Required; a missing value gives an `AttributeError` when the solver is created. |
| `maxCycle` | Number of time steps. | Integer | Optional; default `sys.maxsize` (no end). |

The expression `lam` is evaluated as `eval( "lambda t : " + str(lam) )` in
the module `pyfem/solvers/ExplicitSolver.py`. It may use `t`, numbers,
comparisons (a comparison counts as 0 or 1, as in
`"1.0e8*(t<1.0e-7)"`) and Python built-in functions such as `min`, `max` and
`abs`. Mathematical functions such as `sin` or `exp` are not available: an
expression with these is accepted when the solver is created, but stops with
a `NameError` in the first step.

## Examples

(explicitsolver-example-1)=
### Example 1: stress wave in a block

The example of Section 5.3 of the book: a square block of $0.01 \times 0.01$,
meshed with 20 × 20 four-node
[FiniteStrainContinuum](../elements/finitestraincontinuum.md) elements. The
left edge has $u = 0$, and the top edge gets an acceleration in $y$-direction
of $1.0 \times \lambda(t)$, with $\lambda = 10^8$ for $t < 10^{-7}$ and zero
afterwards, so that from step 11 on it moves upwards with a velocity of
10. From
[`examples/ch05/StressWave_20x20.pro`](../../examples/ch05/StressWave_20x20.pro):

```text
ContElem =
{
  type = "FiniteStrainContinuum";

  material =
  {
    type = "PlaneStrain";

    E    = 3.24e9;
    nu   = 0.35;
    rho  = 1190.0;
  };
};

solver =
{
  type = 'ExplicitSolver';

  dtime    = 1.0e-8;
  lam      = "1.0e8*(t<1.0e-7)";

  maxCycle = 400;
};
```

The prescribed values are in the mesh file
[`examples/ch05/StressWave_20x20.dat`](../../examples/ch05/StressWave_20x20.dat):

```text
<NodeConstraints>
  u[21] = 0.0;
  ...
  v[420] = 1.0;
  ...
</NodeConstraints>
```

A [GraphWriter](../io/GraphWriter.md) writes the displacement `v` and the
stress `S22` of node 363, 1.5 mm below the top edge, and a
[MeshWriter](../io/MeshWriter.md) writes the mesh every 10 steps. The
kinetic energy after eleven steps is 0.149, the energy of the top row of nodes
(lumped mass $2.98 \cdot 10^{-3}$) at a velocity of 10. The stress at node
363 rises mainly between 0.5 and 1.2 µs (the dilatational wave needs
0.72 µs for the 1.5 mm), reaches a maximum of $2.7 \cdot 10^7$ at 1.3 µs and
is $2.3 \cdot 10^7$ at the end of the analysis ($t = 4$ µs). The 400 steps take about three minutes.

### Additional examples

There are no other input files with `ExplicitSolver` in `examples/`.

## Developer notes

### Source and classes

- Source: `pyfem/solvers/ExplicitSolver.py`, class
  {py:class}`pyfem.solvers.ExplicitSolver.ExplicitSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Assembly: `assembleMassMatrix` (constructor) and `assembleInternalForce`
  (every step) from `pyfem/fem/Assembly.py`.
- Solve: `globdat.dofs.solve( self.Mlumped , lam*fhat-fint )` in
  `pyfem/fem/DofSpace.py`. For a one-dimensional `A` it computes `b / A` and
  then calls `Constrainer.setConstrainedValues`, which overwrites the
  constrained entries with `constrainedFac * constrainedVals`; the factor is
  set to $\lambda$ by `globdat.dofs.setConstrainFactor(lam)` just before.

### Data in globdat

| Attribute | Read | Written | Remarks |
| --- | --- | --- | --- |
| `solverStatus` | yes | yes | `dtime` set in the constructor; `cycle` and `time` advanced by `increaseStep()`. |
| `state` | yes | yes | Updated in place. |
| `velo`, `acce` | yes | yes | Allocated (zero) by `GlobalData`; updated in place. |
| `fhat` | yes | no | The `<ExternalForces>` block. |
| `fint` | yes | no | Only bound to a local variable, which is then replaced by the result of `assembleInternalForce`; `globdat.fint` stays zero. |
| `Dstate` | no | no | Stays zero. |
| `active` | no | yes | Set to `False` when `cycle == maxCycle`. |

The lumped mass is stored in the solver as `self.Mlumped`; the consistent
mass matrix returned by `assembleMassMatrix` is not kept.

### Pitfalls

- The start acceleration $\ddot{\mathbf{a}}_0$ is zero and is not computed
  from the loads at $t = 0$. With $\lambda(0) \ne 0$, the first half step
  misses the initial acceleration.
- The mass is assembled in the constructor. In a
  [MultiSolver](MultiSolver.md), all sub-solvers are created before the
  first one runs, so the mass is that of the initial configuration.
- `globdat.dofs.solve` for a diagonal matrix only overwrites the constrained
  entries. Linear constraints (ties between degrees of freedom) are not
  imposed: a tied degree of freedom gets the offset value of the tie as its
  acceleration.
- `lam` is evaluated with the globals of the module, which contain `zeros`,
  `array`, `dot`, `time` (the function from the `time` module) and `sys`
  but no mathematical functions.

### Deriving a solver

A derived explicit solver can override `run` and reuse `self.Mlumped` and
`self.loadfunc`, and `printStep` for the log. To use incremental material
models, set `globdat.Dstate` to the displacement increment of the step
($\Delta t\,\dot{\mathbf{a}}_{n+1/2}$) before `assembleInternalForce`; to
apply element loads, add `assembleExternalForce` to the right-hand side. See
[developing solvers](../develop/solvers_dev.md) for the general procedure.

## See also

- [DynEigSolver](DynEigSolver.md): natural frequencies and modes.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md) and
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md): elements
  with a lumped mass.
- [GraphWriter](../io/GraphWriter.md), [MeshWriter](../io/MeshWriter.md):
  output of time histories and fields.
- [Solvers overview](overview.md).
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 5.1, pp. 143–144: semi-discrete equations of motion.
- Section 5.2, pp. 144–149: explicit time integration, central difference
  scheme.
- Section 5.3, pp. 149–152: the PyFEM explicit solver and the stress wave
  example.
- Section 5.4, pp. 152–156: implicit time integration (not available in
  PyFEM).
