# IsotropicHardeningPlasticity

`IsotropicHardeningPlasticity` is meant as a small-strain elasto-plastic
material with a von Mises (J2) yield surface and isotropic hardening: the
yield stress grows with the equivalent plastic strain according to a
piecewise-linear hardening curve, given as a table or generated from a power
law. The model is 3D only (six strain components).

```{warning}
In the current code this material cannot be used: every call of `getStress`
stops with an error, and the code has further defects behind the first error
(see [Known defects](#isotropichardeningplasticity-defects)). The page
documents the implemented algorithm and the input keys so that the model can
be repaired. For J2 plasticity that works, use
[IsotropicKinematicHardening](isokinematichardening.md) (linear kinematic
hardening) or [ViscoPlasticity](ViscoPlasticity.md) (rate-dependent, linear
isotropic hardening; with a large fluidity `gamma` it approaches
rate-independent plasticity).
```

## Theory

The flow theory of plasticity, the integration of the stress-strain relation
and the consistent tangent stiffness are described in Sections 7.2 (pp.
223–239), 7.3 (pp. 239–249) and 7.4 (pp. 249–252) of *Non-Linear Finite
Element Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012).

% TODO book reference: subsection and equation numbers for J2 plasticity with isotropic hardening, the radial return and its consistent tangent in Chapter 7

### Assumptions

Strains are small, and the strain is split additively into an elastic and a
plastic part, $\boldsymbol{\varepsilon} = \boldsymbol{\varepsilon}^{\mathrm{e}}
+ \boldsymbol{\varepsilon}^{\mathrm{p}}$. The model works with six components
in the Voigt order

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \varepsilon_{zz},\
\gamma_{yz},\ \gamma_{xz},\ \gamma_{xy} \right]^{\mathrm{T}} ,
```

with engineering shear strains; the stress vector has the same order. There
is no 2D version (no plane strain or plane stress conversion).

### Constitutive relation

The elastic part is isotropic linear elasticity with Young's modulus $E$ and
Poisson's ratio $\nu$, bulk modulus $K = E/(3(1-2\nu))$ and shear modulus
$G = E/(2(1+\nu))$:
$\boldsymbol{\sigma} = \mathbf{D}^{\mathrm{e}}(\boldsymbol{\varepsilon} -
\boldsymbol{\varepsilon}^{\mathrm{p}})$.

### Yield function and hardening

The yield function is

```{math}
f = \sigma_{\mathrm{eq}}(\boldsymbol{\sigma}) - \bar{\sigma}(\kappa) ,
\qquad
\sigma_{\mathrm{eq}} = \sqrt{\tfrac{3}{2}\, \mathbf{s} : \mathbf{s}} ,
```

with $\mathbf{s}$ the deviatoric stress and $\kappa$ the equivalent plastic
strain. The flow rule is associated,
$\dot{\boldsymbol{\varepsilon}}^{\mathrm{p}} = \tfrac{3}{2}\dot\kappa\,
\mathbf{s}/\sigma_{\mathrm{eq}}$.

The hardening curve $\bar{\sigma}(\kappa)$ is piecewise linear between points
$(\kappa_i, \bar{\sigma}_i)$, $i = 0, \ldots, n$, and the hardening modulus
$h = \mathrm{d}\bar{\sigma}/\mathrm{d}\kappa$ is the slope of the segment that
contains $\kappa$. The points are either

- a **table**, given with `EqPlasStrains` ($\kappa_i$) and `Stresses`
  ($\bar\sigma_i$); or
- a **power law**, when the key `q` is given:

  ```{math}
  \bar{\sigma}(\kappa) = K_{\mathrm{h}} \left( \kappa + \frac{\sigma_{\mathrm{y}}}{E} \right)^{q} ,
  \qquad
  K_{\mathrm{h}} = \sigma_{\mathrm{y}} \left( \frac{E}{\sigma_{\mathrm{y}}} \right)^{q}
  \ \text{(default)} ,
  ```

  sampled at $\kappa_i = i\,\kappa_{\max}/n$, with $\bar{\sigma}_0 =
  \sigma_{\mathrm{y}}$ (`syield`). With the default $K_{\mathrm{h}}$ the curve
  starts at $\bar\sigma(0) = \sigma_{\mathrm{y}}$.

When both `EqPlasStrains` and `q` are given, the table is used. When neither
is given, there is no hardening curve and the model stops (see
[Known defects](#isotropichardeningplasticity-defects)).

## Implementation

### Stress update and tangent

The model is incremental: it uses the strain increment `dstrain` since the
last converged step. Starting from the converged history, `getStress`

1. computes the trial stress $\boldsymbol{\sigma}^{\mathrm{tr}} =
   \boldsymbol{\sigma}_n + \mathbf{D}^{\mathrm{e}}\Delta\boldsymbol{\varepsilon}$
   and $q^{\mathrm{tr}} = \sigma_{\mathrm{eq}}(\boldsymbol{\sigma}^{\mathrm{tr}})$;
2. if $q^{\mathrm{tr}} \le (1 + \mathrm{tol})\,\bar\sigma(\kappa_n)$, the step
   is elastic;
3. otherwise it solves the radial-return equation

   ```{math}
   r(\Delta\kappa) = q^{\mathrm{tr}} - 3G\,\Delta\kappa - \bar{\sigma}(\kappa_n + \Delta\kappa) = 0
   ```

   with the iteration $\Delta\kappa \leftarrow \Delta\kappa + r/(3G + h)$,
   until $|r| \le \mathrm{tol}\cdot\sigma_{\mathrm{y}}$, and sets
   $\boldsymbol{\sigma}_{n+1} = \bar{\sigma}(\kappa_{n+1})\,\mathbf{n} +
   p^{\mathrm{tr}}\mathbf{1}$, with $\mathbf{n} =
   \mathbf{s}^{\mathrm{tr}}/q^{\mathrm{tr}}$ and $p^{\mathrm{tr}}$ the
   hydrostatic trial stress. The first iterate uses $\sigma_{\mathrm{y}}$
   instead of $\bar\sigma(\kappa_n)$; the iteration still converges to the
   root. There is no maximum number of iterations.
4. In a plastic step the code builds the tangent

   ```{math}
   \mathbf{D} = K\, \mathbf{1}\mathbf{1}^{\mathrm{T}} + 2G^{*} \mathbf{I}_{\mathrm{dev}}
   + \left( \frac{3G H}{3G + H} - 3G^{*} \right) \mathbf{n}\mathbf{n}^{\mathrm{T}} ,
   \qquad
   G^{*} = G\, \frac{\bar{\sigma}(\kappa_{n+1})}{q^{\mathrm{tr}}} ,
   ```

   with $H$ the input key `hard`. This has the form of the consistent tangent
   of the radial return (the same form is used, and verified, in
   [IsotropicKinematicHardening](isokinematichardening.md)), but the code
   does not produce it: see the defects below.

(isotropichardeningplasticity-defects)=
### Known defects

Found by running the class in a scratch script (NumPy 2.4), with a patched
copy for the defects after the first error:

- **Every call fails.** The history variable `eqplas` is a one-element array;
  `self.outData[6] = eqplas` at the end of `getStress` raises `ValueError:
  setting an array element with a sequence`, in elastic and plastic steps.
- **No hardening curve.** Without `EqPlasStrains` or `q`, the first call
  stops with `AttributeError: 'Hardening' object has no attribute
  'EqPlasStrains'`.
- **No 2D.** With three strain components, the first call stops with a
  `ValueError` (shapes (6,) and (3,)).
- **Elastic matrix overwritten.** The tangent `tang` is the array
  `self.ctang` itself, and the plastic branch changes it in place. After the
  first plastic step, the elastic matrix of that integration point is the
  elasto-plastic tangent, also for later trial stresses and unloading.
- **Tangent not consistent.** The shear diagonal becomes $G + G^{*}$ instead
  of $G^{*}$ (the shear entries are added to the old elastic values), and
  $H$ is the input key `hard` instead of the slope $h$ of the hardening
  curve. A finite-difference check gives a relative error of about 0.5.
  When `hard` is not given, the first plastic step stops with an
  `AttributeError`.
- **Plastic shear strains.** The shear components of the plastic strain are
  incremented with the normal components of $\mathbf{n}$
  (`eplas[3:] += 3.0 * flow[:3] * deqpl`); in pure shear the stored plastic
  strain stays zero. This history variable is not used for the stress.
- **Hardening table.** The code tries to put $(0, \sigma_{\mathrm{y}})$ in
  front of the table with `numpy.insert`, but discards the result; the table
  must therefore start with $\kappa_0 = 0$ and $\bar\sigma_0 = \sigma_{\mathrm{y}}$
  itself. The number of segments `n` is not taken from the table (default
  20): with a shorter table, $\kappa$ beyond the last point gives an
  `IndexError`. Beyond the last point of the curve, also with the right `n`
  or with the power law beyond `maxStrain`, the evaluation fails with a
  `ValueError` (shapes that cannot be broadcast).
- **Screen output.** `getStress` prints the yield stress and $\kappa$ at
  every call, and `rrrr` in every local iteration after the tenth.

### Stress components and output

| Mesh | Components returned | Output labels |
| --- | --- | --- |
| 3D | 6: $xx$, $yy$, $zz$, $yz$, $xz$, $xy$ | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `Epl` |

`Epl` is meant to be the equivalent plastic strain $\kappa$ (this is the
assignment that fails, see above).

### Restrictions

- 3D only.
- The element must provide the strain increment `dstrain`, as
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) does.
- Not rate dependent; the time step is not used.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"IsotropicHardeningPlasticity"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required. |
| `syield` | Initial yield stress $\sigma_{\mathrm{y}}$, in consistent units. | Float | Required; also the start of the power law. |
| `hard` | Hardening modulus $H$ used in the tangent. | Float | Required at the first plastic step (see [Known defects](#isotropichardeningplasticity-defects)). |
| `tolerance` | Relative tolerance of the yield check and of the local iteration. | Float | Optional; default `1.0e-6`. |
| `EqPlasStrains` | Equivalent plastic strains $\kappa_i$ of the hardening table, starting with 0. | Array | Table; together with `Stresses`. |
| `Stresses` | Yield stresses $\bar\sigma_i$ of the hardening table, starting with `syield`. | Array | Table; together with `EqPlasStrains`. |
| `q` | Exponent of the power law. | Float | Power law; ignored when `EqPlasStrains` is given. |
| `K` | Coefficient $K_{\mathrm{h}}$ of the power law. | Float | Optional; default $\sigma_{\mathrm{y}}(E/\sigma_{\mathrm{y}})^q$. |
| `maxStrain` | Largest $\kappa$ of the sampled power law. | Float | Optional; default `1.0`. |
| `n` | Number of segments of the hardening curve. | Integer | Optional; default 20. For a table, set it to the number of points minus one. |

## Examples

No input file in `examples/` or `exercises/` uses this material.

### Example 1: power-law hardening

This is an illustration, not a file from the repository, and it does not
run with the current code (see the warning at the top of the page):

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type   = "IsotropicHardeningPlasticity";
    E      = 200000.0;
    nu     = 0.3;
    syield = 250.0;
    hard   = 1000.0;
    q      = 0.2;
  };
};
```

A tabulated curve would replace `q` by, for example,
`EqPlasStrains = [0.0, 0.01, 0.1];`, `Stresses = [250.0, 300.0, 350.0];` and
`n = 2;`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/IsotropicHardeningPlasticity.py`, class
  {py:class}`pyfem.materials.IsotropicHardeningPlasticity.IsotropicHardeningPlasticity`,
  derived from {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Hardening curve: class `Hardening` in `pyfem/materials/MatUtils.py`
  ({py:class}`pyfem.materials.MatUtils.Hardening`). It copies all keys of the
  material block to attributes, like `BaseMaterial`, sets `htype` (1 for a
  table, 2 for the power law, 0 otherwise) and returns
  `( syield , hard )` from `getHardening( eqplas )`.
- Other helpers from `MatUtils.py`: `vonMisesStress`, `hydrostaticStress`.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Sets `self.tolerance` before `BaseMaterial.__init__` (so the input can override it), stores `self.syield0`, computes the elastic constants and `self.ctang`, creates `self.hardLaw = Hardening( props )`, initialises the history. |
| `getStress( kinematics )` | Return mapping and tangent; reads only `kinematics.dstrain`. |

### History variables

| Name | Shape | Initial value |
| --- | --- | --- |
| `sigma` | (6,) | zeros |
| `eelas` | (6,) | zeros; elastic strain, not used for the stress |
| `eplas` | (6,) | zeros; plastic strain, not used for the stress |
| `eqplas` | (1,) | zeros; equivalent plastic strain $\kappa$ |

The shape (1,) of `eqplas` is the cause of the first error: `getHardening`
then returns one-element arrays, and the assignments to scalar entries of
`outData` and `tang` fail.

### Repairing the model

A working version needs at least: a scalar `eqplas`; a copy of `self.ctang`
for the tangent and a new zero matrix in the plastic branch (as in
`IsotropicKinematicHardening.getStress`); the slope returned by
`getHardening` instead of `self.hard` in the tangent; `flow[3:]` for the
plastic shear strains; the result of `numpy.insert` assigned, `n` taken from
the length of the table and a rule beyond the last point of the curve;
`transform2To3` and `transform3To2` for 2D; and no `print` calls. After the
repair, check the tangent with finite differences. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [IsotropicKinematicHardening](isokinematichardening.md): J2 plasticity
  with linear kinematic hardening; the same algorithm, working.
- [ViscoPlasticity](ViscoPlasticity.md): rate-dependent J2 plasticity with
  linear isotropic hardening.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md).
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 7.2, pp. 223–239: flow theory of plasticity.
- Section 7.3, pp. 239–249: integration of the stress-strain relation.
- Section 7.4, pp. 249–252: tangent stiffness operators.
