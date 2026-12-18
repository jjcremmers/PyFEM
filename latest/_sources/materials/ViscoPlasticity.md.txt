# ViscoPlasticity

`ViscoPlasticity` is a small-strain, rate-dependent elasto-plastic material
of Perzyna (overstress) type, with a von Mises (J2) yield surface and linear
isotropic hardening. Plastic flow occurs only when the equivalent stress
exceeds the current yield stress, at a rate that grows with the overstress;
the stress can therefore lie outside the yield surface, and the response
depends on the loading rate.

The model works in 3D (six strain components) and in 2D (three strain
components, plane strain). It is integrated with a backward-Euler return
mapping and returns the consistent tangent. It needs the time increment of
the solver, in practice the key `dtime` of
[NonlinearSolver](../solvers/NonlinearSolver.md). For rate-independent
plasticity, see [IsotropicKinematicHardening](isokinematichardening.md); for
linear visco-elasticity, see [ViscoElasticity](ViscoElasticity.md).

## Theory

Visco-plasticity is described in Section 8.3 (pp. 289–303) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012); the underlying flow theory of
plasticity and the return mapping are treated in Sections 7.2 (pp. 223–239)
and 7.3 (pp. 239–249).

% TODO book reference: equation numbers for the Perzyna model and its backward-Euler integration in Section 8.3

### Assumptions

Strains are small, and the strain is split additively into an elastic and a
visco-plastic part, $\boldsymbol{\varepsilon} =
\boldsymbol{\varepsilon}^{\mathrm{e}} + \boldsymbol{\varepsilon}^{\mathrm{vp}}$.
Internally the model works with six components in the Voigt order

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

The elastic part is isotropic linear elasticity,
$\boldsymbol{\sigma} = \mathbf{D}^{\mathrm{e}}\boldsymbol{\varepsilon}^{\mathrm{e}}$,
with Young's modulus $E$, Poisson's ratio $\nu$, bulk modulus
$K = E/(3(1-2\nu))$ and shear modulus $G = E/(2(1+\nu))$.

### Yield function and flow rule

With the von Mises equivalent stress $\sigma_{\mathrm{eq}} =
\sqrt{\tfrac{3}{2}\,\mathbf{s}:\mathbf{s}}$ ($\mathbf{s}$ the deviatoric
stress), the equivalent visco-plastic strain $\kappa$ and the linearly
hardening yield stress

```{math}
\bar{\sigma}(\kappa) = \sigma_{\mathrm{y}} + H \kappa ,
```

the overstress function and the flow rule are

```{math}
\phi = \frac{\sigma_{\mathrm{eq}} - \bar{\sigma}(\kappa)}{\bar{\sigma}(\kappa)} ,
\qquad
\dot{\kappa} = \gamma \left\langle \phi \right\rangle^{n} ,
\qquad
\dot{\boldsymbol{\varepsilon}}^{\mathrm{vp}} = \dot{\kappa}\,
\frac{3}{2} \frac{\mathbf{s}}{\sigma_{\mathrm{eq}}} ,
```

where $\langle\cdot\rangle$ are Macaulay brackets, $\gamma$ (`gamma`) is the
fluidity (in 1/time) and $n$ (`n`) the rate exponent. For a stress state on
the visco-plastic branch,
$\sigma_{\mathrm{eq}} = \bar{\sigma}(\kappa)\,[1 + (\dot\kappa/\gamma)^{1/n}]$:
the stress exceeds the yield stress by an amount that grows with the rate.
For $\gamma \to \infty$ the model approaches rate-independent J2 plasticity
with linear isotropic hardening; for $\gamma \to 0$ it stays elastic.

## Implementation

(viscoplasticity-stress-update)=
### Stress update and tangent

The model is incremental. With $\Delta t$ the difference between the solver
time and the time of the last converged step, and $\Delta\boldsymbol{\varepsilon}$
the strain increment since that step, `getStress`

1. computes the trial stress from the converged elastic strain,
   $\boldsymbol{\sigma}^{\mathrm{tr}} = \mathbf{D}^{\mathrm{e}}
   (\boldsymbol{\varepsilon}^{\mathrm{e}}_n + \Delta\boldsymbol{\varepsilon})$,
   and $q^{\mathrm{tr}} = \sigma_{\mathrm{eq}}(\boldsymbol{\sigma}^{\mathrm{tr}})$;
2. if $q^{\mathrm{tr}} \le \bar\sigma(\kappa_n)$ or $\Delta t \le 0$, the step
   is elastic and the tangent is $\mathbf{D}^{\mathrm{e}}$;
3. otherwise it solves the backward-Euler equation for $\Delta\kappa$,

   ```{math}
   r(\Delta\kappa) = q^{\mathrm{tr}} - 3G\,\Delta\kappa
   - \bar{\sigma}(\kappa_n + \Delta\kappa)
   \left[ 1 + \left( \frac{\Delta\kappa}{\gamma\,\Delta t} \right)^{1/n} \right] = 0 ,
   ```

   with a local Newton-Raphson iteration that starts from the explicit
   estimate $\Delta\kappa = \gamma\,\Delta t\,\phi^{\mathrm{tr}\,n}$ and stops
   when $|r| < 10^{-8}\,\sigma_{\mathrm{y}}$ (at most 20 iterations; if it
   does not converge, Python issues a warning and the last iterate is used);
4. updates the state with a radial return,

   ```{math}
   \mathbf{n} = \frac{\mathbf{s}^{\mathrm{tr}}}{q^{\mathrm{tr}}} ,
   \qquad
   \Delta\boldsymbol{\varepsilon}^{\mathrm{vp}} = \tfrac{3}{2}\Delta\kappa\,\mathbf{n} ,
   \qquad
   \boldsymbol{\sigma}_{n+1} = \left( q^{\mathrm{tr}} - 3G\,\Delta\kappa \right)\mathbf{n}
   + p^{\mathrm{tr}}\mathbf{1} ,
   ```

   with $p^{\mathrm{tr}}$ the hydrostatic trial stress (in the Voigt vector
   the shear components of $\Delta\boldsymbol{\varepsilon}^{\mathrm{vp}}$
   get the factor 3 instead of $\tfrac{3}{2}$);
5. returns the tangent

   ```{math}
   \mathbf{D} = K\, \mathbf{1}\mathbf{1}^{\mathrm{T}} + 2G^{*} \mathbf{I}_{\mathrm{dev}}
   + \frac{9G^2}{q^{\mathrm{tr}}} \left( \Delta\kappa + \frac{q^{\mathrm{tr}}}{J} \right)
   \mathbf{n}\mathbf{n}^{\mathrm{T}} ,
   \qquad
   G^{*} = G\, \frac{q^{\mathrm{tr}} - 3G\,\Delta\kappa}{q^{\mathrm{tr}}} ,
   ```

   with $J = \mathrm{d}r/\mathrm{d}\Delta\kappa$ at the solution and
   $2G^{*}\mathbf{I}_{\mathrm{dev}}$ standing for $\tfrac{4}{3}G^{*}$ on the
   normal diagonal, $-\tfrac{2}{3}G^{*}$ off the diagonal and $G^{*}$ on the
   shear diagonal.

A finite-difference check of the stress against this tangent, in 3D and 2D,
for $n$ from 0.5 to 10, with and without hardening and for $\gamma\Delta t$
from $10^{-12}$ to $10^{8}$, agrees to a relative error of about
$10^{-9}$ (at most $10^{-5}$ for $\gamma\Delta t = 10^{8}$, $n = 5$): the
tangent is the consistent tangent. In
`bar_tension_dispcontrol.pro` every step converges in two Newton-Raphson
iterations. The solution of the local equation satisfies the Perzyna
relation $\Delta\kappa = \gamma\,\Delta t\,\phi^n$, with $\phi$ evaluated at
the end of the step.

When the overstress is very large, the explicit starting value is far too
large and the local iteration can fail: in
`bar_tension_forcecontrol.pro` it stops in step 48 with a
`ZeroDivisionError` (an overstress $\phi^{\mathrm{tr}} \approx 990$). When
$\Delta t = 0$ (a solver that does not advance the time, for example
[RiksSolver](../solvers/RiksSolver.md) or
[DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md)), the
response is purely elastic. There is no dissipation output.

### Stress components and output

| Mesh | Components returned | Output labels |
| --- | --- | --- |
| 2D | 3: $xx$, $yy$, $xy$ (plane strain) | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `Epl`, `EqPl` |
| 3D | 6: $xx$, $yy$, $zz$, $yz$, $xz$, $xy$ | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `Epl`, `EqPl` |

The output always contains the six stress components, also in 2D. `Epl` is
the $xx$ component of the visco-plastic strain
$\varepsilon^{\mathrm{vp}}_{xx}$, and `EqPl` the equivalent visco-plastic
strain $\kappa$.

### Restrictions

- Use a solver that advances the time, such as
  [NonlinearSolver](../solvers/NonlinearSolver.md) with `dtime` (default
  1.0); `gamma` is in 1/(time unit of `dtime`).
- Hardening is linear and isotropic; plane stress is not available.
- `syield` must be positive (it divides the overstress).
- The element must provide the strain increment `dstrain`, as
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) does.
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md) and
  [SmallStrainAxiSym](../elements/smallstrainaxisym.md) do not set it; the
  model then stops with an `AttributeError`.
- The constructor prints the material object (a line such as
  `<pyfem.materials.ViscoPlasticity.ViscoPlasticity object at ...>`) for
  every integration point, and once more per element.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"ViscoPlasticity"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required. |
| `syield` | Initial yield stress $\sigma_{\mathrm{y}}$, in consistent units. | Float | Required; a missing value gives a `ValueError`. |
| `gamma` | Fluidity $\gamma$, in 1/time. | Float | Required; a missing value gives a `ValueError`. |
| `n` | Rate exponent $n$. | Float | Optional; default 1.0. |
| `hard` | Linear hardening modulus $H$, in consistent units. | Float | Optional; default 0.0 (no hardening). |

The tolerance ($10^{-8}$) and the maximum number of local iterations (20)
are fixed in the code; keys `tolerance` and `maxIter` in the input are
overwritten.

### Parameters read by the element

[SmallStrainContinuum](../elements/smallstraincontinuum.md) reads the mass
density `rho` from the material block when an analysis needs the mass
matrix; the material itself does not use it.

## Examples

### Example 1: notched bar under prescribed displacement

From
[`examples/materials/viscoplasticity/bar_tension_dispcontrol.pro`](../../examples/materials/viscoplasticity/bar_tension_dispcontrol.pro),
a 3D bar of 16 eight-node hexahedra with a notch, loaded by a prescribed
displacement of the end nodes:

```text
Continuum =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "ViscoPlasticity";

    # Elastic properties
    E      = 200000.0;
    nu     = 0.3;

    # Yield properties
    syield = 10.0;
    hard   = 0.0;

    # Viscoplastic properties
    gamma  = 0.1;
    n      = 5.0;
  };
};

solver =
{
  type = "NonlinearSolver";
  iterMax = 50;

  dtime = 0.0005;

  loadTable = [0.02, 0.04, ... , 0.98, 1.0];
};
```

The `loadTable` (shortened here) applies the displacement in 50 equal steps
of `dtime = 0.0005`; the loading rate follows from the prescribed
displacement in the mesh file and `dtime`. A smaller `dtime` with the same
table means faster loading and a higher force: the final reaction force in
the `GraphWriter` output is about 0.98, 1.12 and 1.35 for `dtime` = 0.005,
0.0005 and 0.00005. The run completes; each step converges in two
iterations.

### Example 2: notched bar under applied forces

[`examples/materials/viscoplasticity/bar_tension_forcecontrol.pro`](../../examples/materials/viscoplasticity/bar_tension_forcecontrol.pro)
uses the same material and solver with `dtime = 0.5` and nodal forces
instead of prescribed displacements. The displacement grows rapidly at the
end of the load table, and the run stops in step 48 with a
`ZeroDivisionError` in the local iteration (see
[Stress update and tangent](#viscoplasticity-stress-update)).

### Additional examples

See also `examples/materials/viscoplasticity/README.md`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/ViscoPlasticity.py`, class
  {py:class}`pyfem.materials.ViscoPlasticity.ViscoPlasticity`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Helpers from `pyfem/materials/MatUtils.py`: `vonMisesStress`,
  `hydrostaticStress`, `transform2To3` and `transform3To2`.
- The time comes from `self.solverStat.time` (the solver status object that
  `Element` passes to the material properties); the solver advances it by
  `solverStatus.dtime` in `increaseStep`.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Sets the defaults of `n` and `hard`, checks `gamma` and `syield`, builds the elastic matrix `self.ctang`, initialises the history, sets `self.tolerance = 1.0e-8` and `self.maxIter = 20` (after `BaseMaterial.__init__`, so not from the input). |
| `getStress( kinematics )` | Return mapping and consistent tangent; reads only `kinematics.dstrain`. |

### History variables

| Name | Shape | Initial value |
| --- | --- | --- |
| `sigma` | (6,) | zeros; stress, stored but not used to compute the next trial stress |
| `eelas` | (6,) | zeros; elastic strain (engineering shear), the basis of the trial stress |
| `eplas` | (6,) | zeros; visco-plastic strain (engineering shear) |
| `eqplas` | float | 0.0; equivalent visco-plastic strain $\kappa$ |
| `time_old` | float | 0.0; time of the last converged step |

The time step is `self.solverStat.time - time_old`; since `time_old` is
committed history, it is the same in every iteration of a step.

### Local iteration

The derivative used in the local Newton-Raphson iteration is

```{math}
J = -3G - H - H\,Q - \frac{\bar{\sigma}\,Q}{n\,\Delta\kappa} ,
\qquad
Q = \left( \frac{\Delta\kappa}{\gamma\,\Delta t} \right)^{1/n} ,
```

which is undefined for $\Delta\kappa = 0$ and, for non-integer $1/n$,
complex for $\Delta\kappa < 0$. A more robust variant would start from the
rate-independent solution $\Delta\kappa = (q^{\mathrm{tr}} -
\bar\sigma(\kappa_n))/(3G + H)$, which is an upper bound of the root, or
safeguard the update. The commented-out block after the iteration prints a
check of the Perzyna relation. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [ViscoElasticity](ViscoElasticity.md): linear visco-elasticity.
- [IsotropicKinematicHardening](isokinematichardening.md): rate-independent
  J2 plasticity with kinematic hardening.
- [IsotropicHardeningPlasticity](isotropichardeningplasticity.md):
  rate-independent J2 plasticity with isotropic hardening.
- [NonlinearSolver](../solvers/NonlinearSolver.md): the solver with the time
  step `dtime`.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md).
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 7.2, pp. 223–239: flow theory of plasticity.
- Section 7.3, pp. 239–249: integration of the stress-strain relation.
- Section 8.3, pp. 289–303: visco-plasticity.
