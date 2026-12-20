# IsotropicKinematicHardening

`IsotropicKinematicHardening` is a small-strain elasto-plastic material with
a von Mises (J2) yield surface and linear kinematic hardening: the yield
surface keeps its size and translates in stress space with a back stress.
Under reversed loading it shows the Bauschinger effect. Despite the name, the
model has no isotropic hardening; for a yield stress that grows with the
equivalent plastic strain, see
[IsotropicHardeningPlasticity](isotropichardeningplasticity.md), and for a
rate-dependent version of J2 plasticity with linear isotropic hardening, see
[ViscoPlasticity](ViscoPlasticity.md).

The model works in 3D (six strain components) and in 2D (three strain
components), where it assumes plane strain. It is integrated with an
incremental return mapping and returns the consistent tangent, so it must be
used with a non-linear solver such as
[NonlinearSolver](../solvers/NonlinearSolver.md).

## Theory

The flow theory of plasticity, the integration of the stress-strain relation
and the consistent tangent stiffness are described in Sections 7.2 (pp.
223–239), 7.3 (pp. 239–249) and 7.4 (pp. 249–252) of *Non-Linear Finite
Element Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012).

% TODO book reference: subsection and equation numbers for J2 plasticity with kinematic hardening, the radial return and its consistent tangent in Chapter 7

### Assumptions

Strains are small, and the strain is split additively into an elastic and a
plastic part, $\boldsymbol{\varepsilon} = \boldsymbol{\varepsilon}^{\mathrm{e}}
+ \boldsymbol{\varepsilon}^{\mathrm{p}}$. Internally the model works with six
components in the Voigt order

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \varepsilon_{zz},\
\gamma_{yz},\ \gamma_{xz},\ \gamma_{xy} \right]^{\mathrm{T}} ,
```

with engineering shear strains; the stress vector $\boldsymbol{\sigma}$ has
the same order. In 2D, the element provides
$[\varepsilon_{xx}, \varepsilon_{yy}, \gamma_{xy}]$; the model sets
$\varepsilon_{zz} = \gamma_{yz} = \gamma_{xz} = 0$ (plane strain) and returns
$[\sigma_{xx}, \sigma_{yy}, \sigma_{xy}]$. The out-of-plane stress
$\sigma_{zz}$ is computed and stored, and appears in the output.

### Constitutive relation

The elastic part is isotropic linear elasticity with Young's modulus $E$ and
Poisson's ratio $\nu$:

```{math}
\boldsymbol{\sigma} = \mathbf{D}^{\mathrm{e}}
\left( \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}^{\mathrm{p}} \right) ,
\qquad
K = \frac{E}{3(1-2\nu)} , \quad G = \frac{E}{2(1+\nu)} ,
```

where $\mathbf{D}^{\mathrm{e}}$ has $K + \tfrac{4}{3}G$ on the normal
diagonal, $K - \tfrac{2}{3}G$ off the diagonal and $G$ on the shear diagonal.

### Yield function and hardening

The yield function is of von Mises type, written in the relative stress
$\boldsymbol{\xi} = \mathbf{s} - \boldsymbol{\alpha}$, with $\mathbf{s}$ the
deviatoric stress and $\boldsymbol{\alpha}$ the (deviatoric) back stress:

```{math}
f = \sqrt{\tfrac{3}{2}\, \boldsymbol{\xi} : \boldsymbol{\xi}} - \sigma_{\mathrm{y}} ,
```

with a constant yield stress $\sigma_{\mathrm{y}}$ (`syield`). The flow rule is
associated, and the back stress evolves linearly with the plastic strain
(Prager's rule):

```{math}
\dot{\boldsymbol{\varepsilon}}^{\mathrm{p}} = \dot{\lambda}\,
\frac{3}{2} \frac{\boldsymbol{\xi}}{\sqrt{\tfrac{3}{2}\boldsymbol{\xi}:\boldsymbol{\xi}}} ,
\qquad
\dot{\boldsymbol{\alpha}} = \frac{2}{3} H \dot{\boldsymbol{\varepsilon}}^{\mathrm{p}} ,
```

where $\dot\lambda$ is the rate of the equivalent plastic strain and $H$
(`hard`) the hardening modulus. In a uniaxial stress test, the stress after
yielding is $\sigma = \sigma_{\mathrm{y}} + H \varepsilon^{\mathrm{p}}$, and
the slope of the stress-strain curve is $EH/(E+H)$; on load reversal, the
material yields again when the stress has changed by $2\sigma_{\mathrm{y}}$.
Both were checked numerically with the code.

## Implementation

(isokinematichardening-stress-update)=
### Stress update and tangent

The model is incremental: it uses the strain increment `dstrain` since the
last converged step, not the total strain. At every call it starts from the
converged history and

1. computes the trial stress
   $\boldsymbol{\sigma}^{\mathrm{tr}} = \boldsymbol{\sigma}_n +
   \mathbf{D}^{\mathrm{e}} \Delta\boldsymbol{\varepsilon}$ and the trial
   equivalent stress $q^{\mathrm{tr}} =
   \sigma_{\mathrm{eq}}(\boldsymbol{\sigma}^{\mathrm{tr}} - \boldsymbol{\alpha}_n)$;
2. if $q^{\mathrm{tr}} \le (1 + \mathrm{tol})\,\sigma_{\mathrm{y}}$, the step
   is elastic and the tangent is $\mathbf{D}^{\mathrm{e}}$;
3. otherwise it performs a radial return. Because the hardening is linear,
   the increment of the equivalent plastic strain follows in closed form:

   ```{math}
   \Delta\lambda = \frac{q^{\mathrm{tr}} - \sigma_{\mathrm{y}}}{3G + H} ,
   \qquad
   \mathbf{n} = \frac{\boldsymbol{\xi}^{\mathrm{tr}}}{q^{\mathrm{tr}}} ,
   ```

   and the back stress, plastic strain and stress are updated as

   ```{math}
   \boldsymbol{\alpha}_{n+1} = \boldsymbol{\alpha}_n + H \Delta\lambda\, \mathbf{n} ,
   \qquad
   \Delta\boldsymbol{\varepsilon}^{\mathrm{p}} = \tfrac{3}{2} \Delta\lambda\, \mathbf{n} ,
   \qquad
   \boldsymbol{\sigma}_{n+1} = \boldsymbol{\alpha}_{n+1} +
   \sigma_{\mathrm{y}} \mathbf{n} + p^{\mathrm{tr}} \mathbf{1} ,
   ```

   with $p^{\mathrm{tr}}$ the hydrostatic part of the trial stress. In the
   Voigt vector the shear components of
   $\Delta\boldsymbol{\varepsilon}^{\mathrm{p}}$ get the factor 3 instead of
   $\tfrac{3}{2}$ (engineering shear strains).
4. In a plastic step the tangent is

   ```{math}
   \mathbf{D} = K\, \mathbf{1}\mathbf{1}^{\mathrm{T}} + 2G^{*} \mathbf{I}_{\mathrm{dev}}
   + \left( \frac{3GH}{3G+H} - 3G^{*} \right) \mathbf{n}\mathbf{n}^{\mathrm{T}} ,
   \qquad
   G^{*} = G\, \frac{\sigma_{\mathrm{y}} + H \Delta\lambda}{q^{\mathrm{tr}}} ,
   ```

   where $2G^{*}\mathbf{I}_{\mathrm{dev}}$ stands for $\tfrac{4}{3}G^{*}$ on
   the normal diagonal, $-\tfrac{2}{3}G^{*}$ off the diagonal and $G^{*}$ on
   the shear diagonal. A finite-difference check of the returned stress
   against this matrix, in 3D and in 2D, after loading and after load
   reversal, agrees to a relative error of about $10^{-9}$: the tangent is
   the consistent (algorithmic) tangent, and Newton-Raphson iterations
   converge quadratically.

There is no dissipation output (`g` and `dgdstrain` of the kinematics object
are not set).

### Stress components and output

| Mesh | Components returned | Output labels |
| --- | --- | --- |
| 2D | 3: $xx$, $yy$, $xy$ (plane strain) | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `Epl` |
| 3D | 6: $xx$, $yy$, $zz$, $yz$, $xz$, $xy$ | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `Epl` |

The output always contains the six stress components, also in 2D. `Epl` is
the $xx$ component of the plastic strain $\varepsilon^{\mathrm{p}}_{xx}$, not
the equivalent plastic strain.

### Restrictions

- Plane stress is not available; in 2D the model is plane strain.
- Hardening is linear and purely kinematic; the yield stress does not
  change. With `hard = 0` the model is perfectly plastic.
- The element must provide the strain increment `dstrain`, as
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) does.
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md) and
  [SmallStrainAxiSym](../elements/smallstrainaxisym.md) do not set it; the
  model then stops with an `AttributeError`.
- The model is not rate dependent; the time step of the solver is not used.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"IsotropicKinematicHardening"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required. |
| `syield` | Yield stress $\sigma_{\mathrm{y}}$ in uniaxial tension, in consistent units. | Float | Required. |
| `hard` | Kinematic hardening modulus $H$: the slope of the uniaxial stress versus plastic strain curve. | Float | Required; read at the first plastic step, so a missing value gives an `AttributeError` only when the material yields. |
| `tolerance` | Relative tolerance of the yield check: the step is plastic when $q^{\mathrm{tr}} > (1 + \mathrm{tol})\,\sigma_{\mathrm{y}}$. | Float | Optional; default `1.0e-6`. |

### Parameters read by the element

[SmallStrainContinuum](../elements/smallstraincontinuum.md) reads the mass
density `rho` from the material block when an analysis needs the mass
matrix; the material itself does not use it.

## Examples

### Example 1: cyclic loading of a dog-bone specimen

From
[`examples/materials/plasticity/dogbone.pro`](../../examples/materials/plasticity/dogbone.pro),
a 3D dog-bone specimen of 16 eight-node hexahedra, clamped at one end and
loaded by a prescribed displacement at the other end:

```text
Continuum =
{
  type = "SmallStrainContinuum";

  material =
  {
    type   = "IsotropicKinematicHardening";
    E      = 1.e6;
    nu     = 0.25;
    syield = 6000.;
    hard   = 2.e5;
  };
};
```

The `loadTable` of the [NonlinearSolver](../solvers/NonlinearSolver.md)
loads the specimen to the full displacement in 20 steps, unloads it to zero
in 20 steps and reloads it in 20 steps. A run of this file converges in at
most four Newton-Raphson iterations per step. At zero displacement after
unloading, the reaction force in the `GraphWriter` output is negative
(compression), because the specimen yields again in reversed loading
(Bauschinger effect).

### Additional examples

No other input files use this material. The element page
[SmallStrainContinuum](../elements/smallstraincontinuum.md) shows the same
material block.

## Developer notes

### Source and classes

- Source: `pyfem/materials/IsotropicKinematicHardening.py`, class
  {py:class}`pyfem.materials.IsotropicKinematicHardening.IsotropicKinematicHardening`,
  derived from {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Helpers from `pyfem/materials/MatUtils.py`: `vonMisesStress`,
  `hydrostaticStress`, `transform2To3` (2D strain to six components, with
  zero out-of-plane strains) and `transform3To2` (six stress components and
  the $6 \times 6$ tangent back to the $xx$, $yy$, $xy$ components).
- The element creates the material through
  {py:class}`pyfem.materials.MaterialManager.MaterialManager`, which keeps
  one material object per integration point.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Sets `self.tolerance` before `BaseMaterial.__init__` (so the input can override it), computes the elastic constants and the $6 \times 6$ elastic matrix `self.ctang`, initialises the history and the output labels. |
| `getStress( kinematics )` | Return mapping and consistent tangent, as described in [Stress update and tangent](#isokinematichardening-stress-update). Returns six or three components, depending on the length of `kinematics.dstrain`. |

### History variables

All are arrays of six components in the Voigt order, initialised to zero:

| Name | Contents |
| --- | --- |
| `sigma` | Stress, including $\sigma_{zz}$ in 2D. |
| `eelas` | Elastic strain (engineering shear). Updated, but not used in the stress computation. |
| `eplas` | Plastic strain (engineering shear); `eplas[0]` is the output `Epl`. |
| `alpha` | Back stress $\boldsymbol{\alpha}$. |

`getStress` always starts from the history of the last converged step
(`getHistoryParameter` returns copies of `oldHistory`), so it can be called
any number of times per step; `commitHistory` is called by the element after
convergence. The equivalent plastic strain is not stored.

### Kinematics and tangent

The model reads only `kinematics.dstrain`; `strain`, `F` and the other
attributes are not used. The tangent is the consistent tangent (checked by
finite differences, see above). In the elastic branch in 3D, the method
returns the array `self.ctang` itself, not a copy; an element that modifies
the returned tangent in place would change the elastic stiffness of the
material.

### Deriving a variant

Combined isotropic-kinematic hardening needs a hardening function
$\sigma_{\mathrm{y}}(\lambda)$, an extra history variable for the equivalent
plastic strain and a local iteration for $\Delta\lambda$, as in
[ViscoPlasticity](ViscoPlasticity.md). See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [IsotropicHardeningPlasticity](isotropichardeningplasticity.md): J2
  plasticity with isotropic hardening.
- [ViscoPlasticity](ViscoPlasticity.md): rate-dependent J2 plasticity.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md): the element
  that uses this material.
- [NonlinearSolver](../solvers/NonlinearSolver.md).
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 7.2, pp. 223–239: flow theory of plasticity.
- Section 7.3, pp. 239–249: integration of the stress-strain relation.
- Section 7.4, pp. 249–252: tangent stiffness operators.
