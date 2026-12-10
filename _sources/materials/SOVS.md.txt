# SkorohodOlevsky

`SkorohodOlevsky` is a small-strain model for the viscous densification of a
ceramic powder compact during sintering, after the theory of Skorohod and
Olevsky. The strain is split into an elastic part and a viscous part. The
viscous part has a volumetric component, driven by the difference between
the sintering stress and the mean stress, which increases the relative
density, and a deviatoric component, driven by the deviatoric stress. Both
viscosities depend on the temperature through an Arrhenius factor and on the
relative density. The class is in the file `pyfem/materials/SOVS.py`.

For linear visco-elasticity, use [ViscoElasticity](ViscoElasticity.md); for
rate-dependent plasticity, use [ViscoPlasticity](ViscoPlasticity.md).

```{warning}
The model cannot be selected in an input file at present. PyFEM loads class
`X` from module `pyfem/materials/X.py`, but here the module is `SOVS` and
the class is `SkorohodOlevsky`: `type = "SkorohodOlevsky"` stops with
`Solver module 'pyfem.materials.SkorohodOlevsky' not found`, and
`type = "SOVS"` with `Class 'SOVS' not found in module 'pyfem.materials.SOVS'`.
The file or the class must be renamed before the model can be used. This page
documents the class as it is; the behaviour was checked by calling the class
directly.
```

## Theory

The textbook does not treat sintering. Time-dependent material models, among
them linear visco-elasticity and creep, are treated in Sections 8.1 and 8.2
(pp. 281–289) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012).
The continuum theory of sintering is reviewed by Olevsky (1998), see the
[references](#sovs-references); the density functions and the densification
law of the code are simplified forms, described below, that differ from
those in the literature.

### Assumptions

Strains are small and split additively,
$\boldsymbol{\varepsilon} = \boldsymbol{\varepsilon}^{\mathrm{e}} +
\boldsymbol{\varepsilon}^{\mathrm{v}}$. Stresses and strains are vectors in
Voigt notation, in the order

```{math}
\boldsymbol{\sigma} =
\left[ \sigma_{11},\ \sigma_{22},\ \sigma_{33},\
\sigma_{23},\ \sigma_{13},\ \sigma_{12} \right]^{\mathrm{T}} ,
\qquad
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{11},\ \varepsilon_{22},\ \varepsilon_{33},\
\gamma_{23},\ \gamma_{13},\ \gamma_{12} \right]^{\mathrm{T}} ,
```

with engineering shear strains. In a 2D mesh, the model sets
$\varepsilon_{33} = \gamma_{23} = \gamma_{13} = 0$ (plane strain), computes
the 3D response and returns the components 11, 22 and 12. The temperature
$T$ is constant (isothermal). The state variable is the relative density
$\rho$ (density divided by the theoretical density), with initial value
$\rho_0$.

### Constitutive relation

The stress follows from the elastic strain with an isotropic stiffness
$\mathbf{C}(\rho)$:

```{math}
\boldsymbol{\sigma} = \mathbf{C}(\rho)\,
\left( \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}^{\mathrm{v}} \right) ,
\qquad
E(\rho) = 10^{11} \left( \frac{\rho}{\rho_0} \right)^{2.5} ,
\qquad
\nu = 0.25 .
```

Young's modulus and Poisson's ratio are fixed in the code; they are not input
parameters. $E$ is $10^{11}$ (100 GPa when stresses are in Pa) at the
initial density, so the model only makes sense with stresses in Pa and the
other quantities in SI units.

### Viscosities

The viscosities are

```{math}
\eta_{\mathrm{ref}} = \eta_0 \exp\!\left( \frac{Q}{R\,T} \right) ,
\qquad
\eta_{\mathrm{v}} = \eta_{\mathrm{ref}} \left( \rho^{-n_{\mathrm{v}}} - 1 \right) ,
\qquad
\eta_{\mathrm{s}} = \eta_{\mathrm{ref}} \left( \rho^{-n_{\mathrm{s}}} - 1 \right) ,
```

for $\rho < 0.999$, and $\eta_{\mathrm{v}} = \eta_{\mathrm{s}} = 10^{20}$
(Pa s) for $\rho \ge 0.999$. $\eta_0$ is the factor in front of the
Arrhenius term, not the viscosity itself: with the values of the example
files ($\eta_0 = 10^{12}$, $Q = 5 \cdot 10^5$, $T = 1600$, $R = 8.314$),
$\exp(Q/RT) = 2.1 \cdot 10^{16}$ and $\eta_{\mathrm{ref}} = 2.1 \cdot
10^{28}$ Pa s.

### Densification and viscous flow

The mean stress is $\sigma_{\mathrm{m}} = (\sigma_{11} + \sigma_{22} +
\sigma_{33})/3$ and $\mathbf{s}$ is the deviatoric stress in Voigt form
($\sigma_{ii} - \sigma_{\mathrm{m}}$ for the normal components, the shear
stresses unchanged). The relative density and the viscous strain evolve as

```{math}
\dot{\rho} = \frac{3\rho}{2\,\eta_{\mathrm{v}}}
\left( \sigma_{\mathrm{sint}} - \sigma_{\mathrm{m}} \right) ,
\qquad
\dot{\boldsymbol{\varepsilon}}^{\mathrm{v}} =
-\frac{\dot{\rho}}{3\rho}\,\mathbf{m} +
\frac{\mathbf{s}}{2\,\eta_{\mathrm{s}}} ,
```

with $\mathbf{m} = [1, 1, 1, 0, 0, 0]^{\mathrm{T}}$.

The sintering stress $\sigma_{\mathrm{sint}}$ drives the densification
without load; a compressive mean stress ($\sigma_{\mathrm{m}} < 0$)
accelerates it and a tensile mean stress larger than
$\sigma_{\mathrm{sint}}$ reverses the volumetric flow. The deviatoric rate
$\mathbf{s}/(2\eta_{\mathrm{s}})$ is added to all six Voigt components,
also to the engineering shear strains; for the shear components this is half
the rate of a Newtonian fluid with viscosity $\eta_{\mathrm{s}}$
($\dot{\gamma}_{ij} = \sigma_{ij}/\eta_{\mathrm{s}}$).

## Implementation

(sovs-stress-update)=
### Stress update and tangent

The model is incremental, with an explicit (forward Euler) step. The time
increment is $\Delta t = t - t_n$, where $t$ is the current time of the
solver status and $t_n$ the time stored at the last converged state. Per
call:

1. Total strain $\boldsymbol{\varepsilon} = \boldsymbol{\varepsilon}_n +
   \Delta\boldsymbol{\varepsilon}$ from the strain increment `dstrain`.
2. Viscosities and $\mathbf{C}$ with the density $\rho_n$ at the start of
   the increment.
3. Trial stress $\boldsymbol{\sigma}_{\mathrm{trial}} = \mathbf{C}\,
   (\boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}^{\mathrm{v}}_n)$, and
   its mean and deviatoric parts.
4. When $\Delta t > 0$: $\Delta\rho = \dot{\rho}\,\Delta t$ with the trial
   stress; $\rho_{n+1} = \min(\max(\rho_n + \Delta\rho,\ \rho_0),\ 1)$;
   viscous strain increment $-\Delta\rho/(3\rho_n)$ on the normal components
   plus $\mathbf{s}_{\mathrm{trial}}\,\Delta t/(2\eta_{\mathrm{s}})$. The
   volumetric increment uses the unbounded $\Delta\rho$, also when the
   density is cut off at $\rho_0$ or 1.
5. Stress $\boldsymbol{\sigma} = \mathbf{C}\,(\boldsymbol{\varepsilon} -
   \boldsymbol{\varepsilon}^{\mathrm{v}}_{n+1})$.

With $\Delta t = 0$ the response is elastic. The step is stable only when
$\Delta t$ is small compared with the relaxation times; with
$K = E/(3(1-2\nu))$ and $G = E/(2(1+\nu))$, the factors
$a = 3K\Delta t/(2\eta_{\mathrm{v}})$ and
$b = G\Delta t/\eta_{\mathrm{s}}$ must be well below 1.

The tangent is the isotropic matrix built from

```{math}
K_{\mathrm{t}} = \frac{K}{1 + a} ,
\qquad
G_{\mathrm{t}} = \frac{G}{1 + b} ,
```

($\mathbf{C}$ when $\Delta t = 0$). The derivative of the explicit update
above is instead $K(1-a)$ for the volumetric part, $2G(1-b)$ for the
deviatoric normal part and $G(1 - b/2)$ for the shear components. The
tangent is therefore exact for $\Delta t = 0$ and correct to first order in
$\Delta t$ for the normal components, but not for the shear components. A
finite-difference check of the returned stress confirms these expressions:
with $a \approx b \approx 0.006$ the largest relative difference between the
returned and the finite-difference tangent is $10^{-3}$, with
$a \approx b \approx 0.06$ it is $10^{-2}$.

### Stress components and output

| Mesh | Components returned | Output labels |
| --- | --- | --- |
| 2D | 3: 11, 22, 12 (plane strain) | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `Density`, `VolumeStrain` |
| 3D | 6: 11, 22, 33, 23, 13, 12 | the same |

`Density` is the relative density $\rho_n$ at the *start* of the increment
(the updated value is stored in the history but not in the output), and
`VolumeStrain` is the trace of the *elastic* strain,
$\varepsilon^{\mathrm{e}}_{11} + \varepsilon^{\mathrm{e}}_{22} +
\varepsilon^{\mathrm{e}}_{33}$, not the total volume change.

### Restrictions

- SI units, stresses in Pa: the elastic modulus $10^{11}$ and the viscosity
  $10^{20}$ near full density are fixed numbers in the code.
- Elements: the model needs the strain increment `dstrain`, which
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) provides in
  2D and 3D. [FiniteStrainContinuum](../elements/finitestraincontinuum.md)
  and [SmallStrainAxiSym](../elements/smallstrainaxisym.md) do not set it.
- Solver: the time must advance, as in
  [NonlinearSolver](../solvers/NonlinearSolver.md) (time increment `dtime`,
  default 1.0); otherwise the response is elastic.
- The density stays between $\rho_0$ and 1; above 0.999 the viscosities are
  $10^{20}$ and the material is practically elastic.
- Parameter checks in the constructor: $\eta_0 > 0$, $Q > 0$, $T > 0$ and
  $0 < \rho_0 \le 1$, otherwise a `ValueError`. With $\rho_0 = 1$ the
  viscosities are $10^{20}$ from the start.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; see the warning at the top of the page: neither `"SkorohodOlevsky"` nor `"SOVS"` works at present. |
| `eta0` | Factor $\eta_0$ of the viscosity, in Pa s. | Float | Required; > 0. |
| `Q` | Activation energy $Q$, in J/mol. | Float | Required; > 0. |
| `T` | Temperature $T$, in K. | Float | Required; > 0. |
| `rho0` | Initial relative density $\rho_0$. | Float | Required; $0 < \rho_0 \le 1$. |
| `sigma_sint` | Sintering stress $\sigma_{\mathrm{sint}}$, in Pa. | Float | Required. |
| `n_vol` | Exponent $n_{\mathrm{v}}$ of the volumetric viscosity. | Float | Optional; default 2.0. |
| `n_shear` | Exponent $n_{\mathrm{s}}$ of the shear viscosity. | Float | Optional; default 1.0. |
| `R` | Gas constant $R$, in J/(mol K). | Float | Optional; default 8.314. |

A missing required parameter gives a `ValueError` when the material is
created. The model has no `E` or `nu`; such keys are accepted but ignored.

### Parameters read by the element

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, read by the element. | Float | Required only for analyses that need the mass matrix; not related to the relative density $\rho$ of the model. |

## Examples

### Example 1: free sintering

From
[`examples/materials/sintering/free_sintering.pro`](../../examples/materials/sintering/free_sintering.pro),
a rectangular sample of 4 × 4 four-node elements without load:

```text
Continuum =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "SkorohodOlevsky";

    # Viscosity parameters
    eta0 = 1.0e12;         # Pa·s - Reference viscosity at reference temp
    Q = 500000.0;          # J/mol - Activation energy for sintering
    R = 8.314;             # J/(mol·K) - Gas constant
    T = 1600.0;            # K - Sintering temperature

    # Density parameters
    rho0 = 0.6;            # Initial relative density (60% of theoretical)

    # Sintering stress
    sigma_sint = 1.0e6;    # Pa - Capillary-driven sintering stress

    # Viscosity exponents (Skorohod functions)
    n_vol = 2.0;           # Volumetric viscosity exponent
    n_shear = 1.0;         # Shear viscosity exponent
  };
};

solver =
{
  type = "NonlinearSolver";

  maxCycle = 10;

  # Time stepping for sintering process
  # Total time: 100 seconds of simulated sintering
  tmax = 100.0;
  dtime = 2.0;
};
```

This file does not run, for several reasons:

- the material type cannot be loaded (see the warning at the top);
- PyFEM removes only lines that *start* with `#`. A comment after a value is
  glued to the next key (`#Pa·s-ReferenceviscosityatreferencetempQ`), so
  every key after `eta0` is lost, and the closing `};` of the blocks as
  well, so that the `solver` block ends up inside the material block. The
  constructor stops with `Required parameter 'Q' must be specified`;
- the mesh file `free_sintering.dat` gives three coordinates per node for
  a 2D mesh, and writes constraints as `u 1 0.0;` instead of
  `u[1] = 0.0;`;
- `NonlinearSolver` does not read `tmax`: the analysis stops after
  `maxCycle = 10` steps, at $t = 20$.

Even with these problems fixed, the viscosity with these parameters is
$\eta_{\mathrm{v}} \approx 3.7 \cdot 10^{28}$ Pa s, and the density
increases by about $5 \cdot 10^{-23}$ per step: the sample does not sinter.

### Example 2: pressure-assisted sintering

[`examples/materials/sintering/pressure_sintering.pro`](../../examples/materials/sintering/pressure_sintering.pro)
uses the same material block, with the bottom of the sample supported and a
pressure on the top. It has the same problems as Example 1; in addition, the
loads in the mesh file are written as `v 21 "-5.0e5*t";`, a form the mesh
reader ignores, so no load is applied.

### Additional examples

- A description of both examples, with typical parameter values:
  `examples/materials/sintering/README.md`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/SOVS.py`, class
  {py:class}`pyfem.materials.SOVS.SkorohodOlevsky`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`. The module name and
  the class name differ, so `MaterialManager` cannot load the class (see the
  warning at the top).
- Helpers: `hydrostaticStress`, `transform2To3` and `transform3To2` in
  `pyfem/materials/MatUtils.py`.

### Methods

| Method | Purpose |
| --- | --- |
| `__init__` | Reads the parameters (defaults of `R`, `n_vol`, `n_shear` through `hasattr` after `BaseMaterial.__init__`), checks the required ones and their ranges, computes `self.eta_ref`, initialises and commits the history, sets the output labels. |
| {py:meth}`~pyfem.materials.SOVS.SkorohodOlevsky.getStress` | Stress update and tangent; returns 3 or 6 components. |
| `maximum_principal_stress` | Largest in-plane principal stress of $\sigma_{11}$, $\sigma_{22}$, $\sigma_{12}$, at least 0. Not called by the model or elsewhere in PyFEM. |

### History variables

| Name | Shape | Initial value | Meaning |
| --- | --- | --- | --- |
| `rho` | scalar | `rho0` | Relative density. |
| `strain` | 6 | zeros | Total strain (3D Voigt), accumulated from `dstrain`. |
| `strain_visc` | 6 | zeros | Viscous strain. |
| `sigma` | 6 | zeros | Stress; stored but not read. |
| `time_old` | scalar | 0.0 | Time of the last converged state. |

### Deformation object

`getStress` uses only `kinematics.dstrain` (3 or 6 components; any length
other than 6 is treated as 3) and `self.solverStat.time`, the time of the
solver status that the element set passes to the material. It does not set
`kinematics.g` or `kinematics.dgdstrain`.

### Pitfalls

- The tangent is not the derivative of the explicit update (see
  [Stress update and tangent](#sovs-stress-update)); an implicit (backward
  Euler) update of $\rho$ and $\boldsymbol{\varepsilon}^{\mathrm{v}}$ would
  match the tangent better.
- The viscous strain increment of the shear components should be
  $\tau_{ij}\Delta t/\eta_{\mathrm{s}}$ for engineering shear strains.
- `Density` in the output is the value at the start of the increment.
- The docstring shows an input block in a `<Material>` syntax that PyFEM
  does not use; it also calls $\eta_0$ the reference viscosity, while the
  code multiplies it by $\exp(Q/RT)$.

See [developing material models](../develop/materials_dev.md) for the
general procedure.

## See also

- [ViscoElasticity](ViscoElasticity.md): linear visco-elasticity.
- [ViscoPlasticity](ViscoPlasticity.md): rate-dependent plasticity.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md): the element
  to use with this model.
- [NonlinearSolver](../solvers/NonlinearSolver.md): advances the time.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 8.1, pp. 281–287: linear visco-elasticity.
- Section 8.2, pp. 287–289: creep models.

(sovs-references)=
### Literature

- E.A. Olevsky, Theory of sintering: from discrete to continuum, *Materials
  Science and Engineering: R: Reports* 23 (1998) 41–100. Cited in the class
  docstring.
- The class docstring also cites V.V. Skorohod, *Rheological Basis of the
  Theory of Sintering*, Naukova Dumka, Kiev, 1972, and E.A. Olevsky and
  L. Froyen, Scripta Materialia 55 (2006) 1175–1178 (spark-plasma
  sintering).
