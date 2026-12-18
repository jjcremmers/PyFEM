# ViscoElasticity

`ViscoElasticity` is a small-strain, linear visco-elastic material: a
generalised Maxwell model with an equilibrium spring and a number of Maxwell
elements (spring and dashpot in series) in parallel. It describes stress
relaxation under constant strain and creep under constant load. All branches
have the same Poisson's ratio, so the relaxation acts on the full stiffness
matrix.

The model works in 3D (six strain components) and in 2D (three strain
components, plane strain). It is time dependent: the time increment comes
from the solver, in practice the key `dtime` of
[NonlinearSolver](../solvers/NonlinearSolver.md). For rate-dependent
plasticity, see [ViscoPlasticity](ViscoPlasticity.md).

## Theory

Linear visco-elasticity is described in Section 8.1 (pp. 281–287) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012).

% TODO book reference: equation numbers for the generalised Maxwell model and its time integration in Section 8.1

### Assumptions

Strains are small. Internally the model works with six components in the
Voigt order

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \varepsilon_{zz},\
\gamma_{yz},\ \gamma_{xz},\ \gamma_{xy} \right]^{\mathrm{T}} ,
```

with engineering shear strains; the stress has the same order. In 2D, the
element provides $[\varepsilon_{xx}, \varepsilon_{yy}, \gamma_{xy}]$; the
model sets the other strain components to zero (plane strain) and returns
$[\sigma_{xx}, \sigma_{yy}, \sigma_{xy}]$.

### Constitutive relation

The relaxation modulus is a Prony series,

```{math}
E(t) = E_{\infty} + \sum_{i=1}^{N} E_i \, \mathrm{e}^{-t/\tau_i} ,
```

with the long-term modulus $E_\infty$ (`Einf`), and the moduli $E_i$
(`relaxModuli`) and relaxation times $\tau_i$ (`relaxTimes`) of the $N$
(`nMaxwell`) Maxwell elements. With $\mathbf{D}_\infty$ the isotropic
elastic matrix of $E_\infty$ and $\nu$, the stress is

```{math}
\boldsymbol{\sigma}(t) = \int_0^t \frac{E(t-s)}{E_\infty}\,
\mathbf{D}_\infty \, \dot{\boldsymbol{\varepsilon}}(s)\, \mathrm{d}s
= \mathbf{D}_\infty \boldsymbol{\varepsilon}
+ \sum_{i=1}^{N} \frac{E_i}{E_\infty} \mathbf{D}_\infty \boldsymbol{\varepsilon}_i ,
\qquad
\dot{\boldsymbol{\varepsilon}}_i = \dot{\boldsymbol{\varepsilon}} -
\frac{\boldsymbol{\varepsilon}_i}{\tau_i} ,
```

where $\boldsymbol{\varepsilon}_i$ is the strain in the spring of Maxwell
element $i$. In a uniaxial stress state $\sigma_{xx}(t) = E(t)\,\varepsilon_0$
after a strain step $\varepsilon_0$. The instantaneous modulus is $E(0) =
E_\infty + \sum_i E_i$. The input key `E` does not enter this relation; it
is only used for the defaults of `Einf` and `relaxModuli`, which give
$E(0) = E$.

## Implementation

(viscoelasticity-stress-update)=
### Stress update and tangent

The model is incremental. With $\Delta t$ the difference between the solver
time and the time of the last converged step, $\Delta\boldsymbol{\varepsilon}$
the strain increment since that step and $e_i = \exp(-\Delta t/\tau_i)$, the
code updates an internal variable $\mathbf{q}_i$ per Maxwell element and the
stress:

```{math}
\mathbf{q}_i^{n+1} = e_i\,\mathbf{q}_i^{n} + (1 - e_i)\,\Delta\boldsymbol{\varepsilon} ,
\qquad
\boldsymbol{\sigma}^{n+1} = \boldsymbol{\sigma}^{n} + \mathbf{D}_\infty \Delta\boldsymbol{\varepsilon}
+ \sum_i \frac{E_i}{E_\infty}\, \mathbf{D}_\infty
\left( \Delta\boldsymbol{\varepsilon} - \mathbf{q}_i^{n+1} \right) .
```

For a constant $\Delta t$ this is the same as applying the strain increment
at the start of the step and letting the Maxwell springs relax exactly over
the step, $\boldsymbol{\varepsilon}_i^{n+1} = e_i (\boldsymbol{\varepsilon}_i^{n}
+ \Delta\boldsymbol{\varepsilon})$. After a strain step in the first
increment, the stress at $t_n = n\,\Delta t$ is exactly
$E(t_n)/E_\infty\,\mathbf{D}_\infty \boldsymbol{\varepsilon}_0$ (checked
numerically); the first step therefore gives $E(\Delta t)$, not $E(0)$. For
a time step that changes between steps the update is not equivalent and the
relaxation is wrong (a check with the step sizes 0.1, 0.5, 0.05 and 1.0
after a strain step gave 1.8 times the exact stress). Use a constant
`dtime`.

The returned tangent is

```{math}
\mathbf{D}_{\mathrm{t}} = \mathbf{D}_\infty \left( 1 + \sum_i \frac{E_i}{E_\infty} (1 - e_i) \right) ,
```

but the derivative of the stress update is
$\mathbf{D}_\infty (1 + \sum_i E_i e_i / E_\infty)$; a finite-difference
check confirms the latter. The tangent is therefore **not consistent**:

- under prescribed displacements of a homogeneous specimen the error has no
  effect (the tangent is a multiple of the exact one);
- under applied forces Newton-Raphson converges only linearly (two or three
  iterations per step in `creep_test.pro`), and for a homogeneous specimen
  it diverges when the exact factor is more than twice the returned one, for
  example when $\Delta t$ is small compared with all $\tau_i$ and
  $E(0) > 2E_\infty$; `creep_test.pro` with `dtime = 0.001` diverges in the
  first step.

Because the stress depends linearly on the strain increment, the numerical
tangent of the material manager is exact here: with `numericalTangent =
true;` in the material block, `creep_test.pro` with `dtime = 0.001`
converges in one iteration per step.

When $\Delta t = 0$ (a solver that does not advance the time, for example
[RiksSolver](../solvers/RiksSolver.md) or
[DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md), which leave
the time increment at zero), the Maxwell elements are skipped: the response
is elastic with $E_\infty$ only. There is no dissipation output.

### Stress components and output

| Mesh | Components returned | Output labels |
| --- | --- | --- |
| 2D | 3: $xx$, $yy$, $xy$ (plane strain) | `S11`, `S22`, `S33`, `S23`, `S13`, `S12` |
| 3D | 6: $xx$, $yy$, $zz$, $yz$, $xz$, $xy$ | `S11`, `S22`, `S33`, `S23`, `S13`, `S12` |

The output always contains the six stress components, also in 2D.

### Restrictions

- Use a solver that advances the time with a constant step, such as
  [NonlinearSolver](../solvers/NonlinearSolver.md) with `dtime` (default
  1.0). The relaxation times are in the same unit as `dtime`.
- Poisson's ratio is the same for all branches; there is no separate bulk
  and shear relaxation.
- Plane stress is not available; in 2D the model is plane strain.
- `Einf` must be non-zero (the moduli are scaled by $1/E_\infty$).
- The element must provide the strain increment `dstrain`, as
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) does.
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md) and
  [SmallStrainAxiSym](../elements/smallstrainaxisym.md) do not set it; the
  model then stops with an `AttributeError`.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"ViscoElasticity"`. |
| `E` | Young's modulus, used only for the defaults of `Einf` and `relaxModuli`. | Float | Required unless both `Einf` and `relaxModuli` are given; then it is not read. |
| `nu` | Poisson's ratio $\nu$ of all branches. | Float | Required. |
| `Einf` | Long-term modulus $E_\infty$, in consistent units. | Float | Optional; default `0.1*E`. |
| `nMaxwell` | Number of Maxwell elements $N$. | Integer | Optional; default 3. |
| `relaxModuli` | Moduli $E_i$ of the Maxwell elements. | Array | Optional; default $N$ equal values $(E - E_\infty)/N$. Length must be `nMaxwell` (otherwise `ValueError`). |
| `relaxTimes` | Relaxation times $\tau_i$, in the time unit of the solver. | Array | Optional; default $N$ values logarithmically spaced from 0.1 to 100. Length must be `nMaxwell` (otherwise `ValueError`). |
| `numericalTangent` | Let the material manager compute the tangent by finite differences (a key of every material). | Boolean | Optional; default `false`. Recommended under applied forces, see [Stress update and tangent](#viscoelasticity-stress-update). |

### Parameters read by the element

[SmallStrainContinuum](../elements/smallstraincontinuum.md) reads the mass
density `rho` from the material block when an analysis needs the mass
matrix; the material itself does not use it.

## Examples

### Example 1: relaxation after a strain step

From
[`examples/materials/viscoelasticity/strain_step.pro`](../../examples/materials/viscoelasticity/strain_step.pro),
one eight-node hexahedron with a prescribed displacement:

```text
Continuum =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "ViscoElasticity";

    # Elastic properties
    E    = 1000.0;
    nu   = 0.3;
    Einf = 100.0;

    # Viscoelastic properties - 3 Maxwell elements
    nMaxwell = 3;
    relaxTimes  = [0.1, 1.0, 10.0];
    relaxModuli = [300.0, 300.0, 300.0];
  };
};
```

With $E_\infty + \sum_i E_i = 1000$ the instantaneous modulus equals `E`.
The solver has `dtime = 0.1` and a `loadTable` of ones: the full
displacement is applied in the first step and then held, and the
`GraphWriter` output shows the stress `S11` relaxing over time. Each step
converges in one iteration (prescribed displacements).

### Example 2: loading under applied forces

From
[`examples/materials/viscoelasticity/creep_test.pro`](../../examples/materials/viscoelasticity/creep_test.pro),
the same element and material with nodal forces instead of prescribed
displacements, and the solver block

```text
solver =
{
  type = "NonlinearSolver";

  maxCycle = 100;

  # Time stepping
  tmax = 50.0;
  dtime = 0.5;

  loadFunc = "t*(t<10)+10*(t>=10)";
};
```

The load factor grows linearly to 10 at $t = 10$ and is then held, so the
second part of the analysis is a creep test. The key `tmax` is not read by
`NonlinearSolver`; the analysis stops after `maxCycle` steps. Because of the
non-consistent tangent, each step takes two or three iterations.

### Additional examples

See also `examples/materials/viscoelasticity/README.md`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/ViscoElasticity.py`, class
  {py:class}`pyfem.materials.ViscoElasticity.ViscoElasticity`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Helpers from `pyfem/materials/MatUtils.py`: `transform2To3` and
  `transform3To2` for 2D.
- The time comes from `self.solverStat.time` (the solver status object that
  `Element` passes to the material properties); the solver advances it by
  `solverStatus.dtime` in `increaseStep`.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Sets the defaults, checks the lengths of `relaxModuli` and `relaxTimes`, builds `self.Cinf` ($\mathbf{D}_\infty$), initialises the history. |
| `getStress( kinematics )` | Update and tangent above; reads only `kinematics.dstrain`. |

### History variables

| Name | Shape | Initial value |
| --- | --- | --- |
| `eps_i_0`, ..., `eps_i_{N-1}` | (6,) | zeros; the variables $\mathbf{q}_i$ of the update above (not the spring strains $\boldsymbol{\varepsilon}_i$) |
| `sigma` | (6,) | zeros |
| `time_old` | float | 0.0; time of the last converged step |

The time step is `self.solverStat.time - time_old`; since `time_old` is
committed history, it is the same in every iteration of a step. The variables
`eps_i_*` are only updated when $\Delta t > 0$.

### Tangent

To make the tangent consistent, the factor `(1.0 - exp_factor)` in
`tang_factor` would become `exp_factor`. A variant with a different Poisson's
ratio per branch, or separate bulk and shear relaxation, needs one stiffness
matrix per Maxwell element. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [ViscoPlasticity](ViscoPlasticity.md): rate-dependent plasticity.
- [Isotropic](isotropic.md): linear elasticity.
- [NonlinearSolver](../solvers/NonlinearSolver.md): the solver with the time
  step `dtime`.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md).
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 8.1, pp. 281–287: linear visco-elasticity.
