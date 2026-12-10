# Isotropic

`Isotropic` is the three-dimensional, linear-elastic, isotropic material
model. It is the standard material for 3D solid elements, for the
axisymmetric elements and for the solid-like shell element `SLS`, all of
which pass six strain components. In 2D meshes use
[PlaneStress](planestress.md) or [PlaneStrain](planestrain.md); for a
material with a preferred direction, use
[TransverseIsotropic](transverseisotropic.md). By default the stress is
computed from the total strain; with `incremental = true` it is accumulated
from strain increments.

## Theory

Linear elasticity is treated in Section 1.5 (pp. 23–25) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012); the stress and strain tensors are
introduced in Section 1.4 (pp. 17–23). The 3D patch test in the directory of
the examples of Section 2.6 (pp. 53–62) of the book uses this material.

% TODO book reference: equation number of the isotropic 3D stiffness matrix
% in Section 1.5

### Assumptions

The material is isotropic and linear elastic. The strain and the stress are
given in Voigt notation with engineering shear strains:

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \varepsilon_{zz},\
\gamma_{yz},\ \gamma_{xz},\ \gamma_{xy} \right]^{\mathrm{T}} ,
\qquad
\boldsymbol{\sigma} =
\left[ \sigma_{xx},\ \sigma_{yy},\ \sigma_{zz},\
\sigma_{yz},\ \sigma_{xz},\ \sigma_{xy} \right]^{\mathrm{T}} .
```

The model itself makes no assumption on the size of the strains: it relates
whatever strain the element passes to a stress (see
[Stress update and tangent](#isotropic-stress-update)).

### Constitutive relation

With Young's modulus $E$, Poisson's ratio $\nu$ and the Lamé constants

```{math}
\lambda = \frac{E\nu}{(1+\nu)(1-2\nu)} ,
\qquad
\mu = \frac{E}{2(1+\nu)} ,
```

the stress is

```{math}
\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon} ,
\qquad
\mathbf{D} =
\begin{bmatrix}
\lambda+2\mu & \lambda & \lambda & 0 & 0 & 0 \\
\lambda & \lambda+2\mu & \lambda & 0 & 0 & 0 \\
\lambda & \lambda & \lambda+2\mu & 0 & 0 & 0 \\
0 & 0 & 0 & \mu & 0 & 0 \\
0 & 0 & 0 & 0 & \mu & 0 \\
0 & 0 & 0 & 0 & 0 & \mu
\end{bmatrix} .
```

The code writes the normal terms as $\lambda + 2\mu = E(1-\nu)/[(1+\nu)(1-2\nu)]$
and $\lambda = E\nu/[(1+\nu)(1-2\nu)]$, through the factor
$1/(2\nu^2+\nu-1) = -1/[(1+\nu)(1-2\nu)]$; the matrix above was checked
numerically against the code.

In the incremental form, the stress is updated from the stress
$\boldsymbol{\sigma}_0$ of the last converged step and the strain increment
$\Delta\boldsymbol{\varepsilon}$ since that step:

```{math}
\boldsymbol{\sigma} = \boldsymbol{\sigma}_0 + \mathbf{D}\,\Delta\boldsymbol{\varepsilon} .
```

For this linear model, both forms give the same stress when the analysis
starts from a stress-free state (checked with a 3D patch test in a
three-step non-linear analysis). The tangent is $\mathbf{D}$ in both forms.

## Implementation

(isotropic-stress-update)=
### Stress update and tangent

- **Total form** (default): `getStress` computes
  $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$ from
  `deformation.strain` and returns $\mathbf{D}$ as the tangent. No history is
  stored.
- **Incremental form** (`incremental = true`): the stress is a history
  variable `sigma` (six components, initially zero). `getStress` takes the
  stress of the last converged step, adds $\mathbf{D}\,\Delta\boldsymbol{\varepsilon}$
  with $\Delta\boldsymbol{\varepsilon}$ = `deformation.dstrain`, and stores
  the result as the new history value; it is committed when the step has
  converged. The element must pass the strain increment. The elements that do
  not ([FiniteStrainContinuum](../elements/finitestraincontinuum.md),
  [SmallStrainAxiSym](../elements/smallstrainaxisym.md) and
  [FiniteStrainAxiSym](../elements/finitestrainaxisym.md)) stop with an
  `AttributeError`.
- The matrix $\mathbf{D}$ is computed once, in the constructor. There is no
  dissipation.
- With the geometrically non-linear elements
  ([FiniteStrainContinuum](../elements/finitestraincontinuum.md),
  [FiniteStrainAxiSym](../elements/finitestrainaxisym.md),
  [SLS](../elements/sls.md)) the strain is the Green–Lagrange strain and
  the stress is the second Piola–Kirchhoff stress, which gives the
  St. Venant–Kirchhoff model.

### Stress components and output

| Component | Stress | Output label |
| --- | --- | --- |
| 1 | $\sigma_{xx}$ | `S11` |
| 2 | $\sigma_{yy}$ | `S22` |
| 3 | $\sigma_{zz}$ | `S33` |
| 4 | $\sigma_{yz}$ | `S23` |
| 5 | $\sigma_{xz}$ | `S13` |
| 6 | $\sigma_{xy}$ | `S12` |

The labels follow the order above. Elements that pass the strain in another
order or frame change the meaning of the labels: the `SLS` element passes
the strain in the layer frame with the shear components in the order
$12$, $23$, $13$ (see [Output](#sls-output) of `SLS`), and the axisymmetric
elements use $r$, $z$, $\theta$ for the axes (see their pages). Because all
three shear moduli are equal, the order of the shear components does not
change the stresses, only the labels.

### Restrictions

- **Six components only.** In a 2D mesh (three strain components) the first
  call of `getStress` stops with a `ValueError`.
- **Elements.** [SmallStrainContinuum](../elements/smallstraincontinuum.md)
  and [FiniteStrainContinuum](../elements/finitestraincontinuum.md) in 3D,
  [SmallStrainAxiSym](../elements/smallstrainaxisym.md),
  [FiniteStrainAxiSym](../elements/finitestrainaxisym.md),
  [SLS](../elements/sls.md), [PhaseField](../elements/phasefield.md) in 3D,
  [ThermoSmallStrainContinuum](../elements/thermosmallstraincontinuum.md) in
  3D and [ThermoSmallStrainAxiSym](../elements/thermosmallstrainaxiym.md).
  The incremental form needs an element that passes the strain increment
  (see above).
- **Parameters.** $\nu = 0.5$ and $\nu = -1$ stop the constructor with a
  `ZeroDivisionError`. A physically admissible material needs $E > 0$ and
  $-1 < \nu < 0.5$; there is no check. Close to $\nu = 0.5$ low-order
  elements lock (Section 7.8 of the book).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"Isotropic"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required; $\nu \neq 0.5$, $\nu \neq -1$. |
| `incremental` | Use the incremental form. | Boolean | Optional; default `false`. |

Other keys in the block are accepted without a message and are not used by
the material.

### Parameters read by the element

The continuum and shell elements read the mass density from the material
block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, in consistent units. | Float | Required for analyses that need the mass matrix; see [Material](#smallstraincontinuum-material) of `SmallStrainContinuum`. The `SLS` element has its own rules; see [Material](#sls-material) of `SLS`. |

## Examples

### Example 1: patch test in 3D

From
[`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro),
with eight-node hexahedra:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "Isotropic";
    E    = 1.e6;
    nu   = 0.25;
  };
};
```

### Example 2: geometrically non-linear clamped beam

With [FiniteStrainContinuum](../elements/finitestraincontinuum.md) the
material becomes a St. Venant–Kirchhoff model. From
[`examples/ch03/NewtonRaphson3D.pro`](../../examples/ch03/NewtonRaphson3D.pro):

```text
ContElem =
{
  type = "FiniteStrainContinuum";

  material =
  {
    type = "Isotropic";
    E    = 1.e6;
    nu   = 0.25;
  };
};
```

### Example 3: solid-like shell with a mass density

For an eigenvalue analysis of a cantilever modelled with
[SLS](../elements/sls.md) elements, the material block contains `rho`. From
[`examples/elements/sls/sls_cantilever_dyn.pro`](../../examples/elements/sls/sls_cantilever_dyn.pro):

```text
SLSElem =
{
  type = "SLS";

  material =
  {
    type = "Isotropic";
    E    = 1.e6;
    nu   = 0.0;
    rho  = 1.0e3;
  };
};
```

### Example 4: incremental form

This is an illustration; no input file in `examples/` uses `Isotropic` with
`incremental = true`. In a non-linear analysis with
`SmallStrainContinuum` in 3D, this block gives the same results as
Example 1:

```text
material =
{
  type        = "Isotropic";
  E           = 1.e6;
  nu          = 0.25;
  incremental = true;
};
```

The incremental form is used with
[TransverseIsotropic](transverseisotropic.md) in
[`examples/elements/sls/sls_cantilever03.pro`](../../examples/elements/sls/sls_cantilever03.pro).

### Additional examples

- Axisymmetric elements:
  [`examples/elements/axisymmetric/axisymmetric_smallstrain4.pro`](../../examples/elements/axisymmetric/axisymmetric_smallstrain4.pro),
  [`examples/elements/axisymmetric/axisymmetric_finitestrain4.pro`](../../examples/elements/axisymmetric/axisymmetric_finitestrain4.pro).
- Solid-like shells:
  [`examples/elements/sls/sls_cantilever01.pro`](../../examples/elements/sls/sls_cantilever01.pro),
  [`exercises/composites/cantilever_sls_alu.pro`](../../exercises/composites/cantilever_sls_alu.pro).
- Continuum elements in 3D:
  [`exercises/composites/cantilever_continuum_alu.pro`](../../exercises/composites/cantilever_continuum_alu.pro),
  [`examples/gmsh/twist.pro`](../../examples/gmsh/twist.pro),
  [`examples/contact/contact_test3D_01.pro`](../../examples/contact/contact_test3D_01.pro).
- Phase-field fracture in 3D:
  [`examples/elements/phasefield/dogbone/dogbone3D.pro`](../../examples/elements/phasefield/dogbone/dogbone3D.pro).

## Developer notes

### Source and classes

- Source: `pyfem/materials/Isotropic.py`, class
  {py:class}`pyfem.materials.Isotropic.Isotropic`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- The element creates the material through
  {py:class}`pyfem.materials.MaterialManager.MaterialManager`, which keeps
  one `Isotropic` object per integration point, so that the history of the
  incremental form is stored per integration point.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Sets `self.incremental = False` *before* `BaseMaterial.__init__`, so that an input value overwrites it; builds `self.H` ($6 \times 6$) and `self.outLabels`; in the incremental form, initialises the history. |
| `getStress( deformation )` | Total or incremental update; stores the stress in `self.outData` and returns `( sigma , self.H )`. |
| `getTangent()` | Returns `self.H`; not called by the elements or `MaterialManager`. |

### History variables

| Name | Shape | Initial value | Remarks |
| --- | --- | --- | --- |
| `sigma` | `(6,)` | zeros | Only with `incremental = true`. Set with `setHistoryParameter` and committed in the constructor, so that `getHistoryParameter` works in the first step. |

`getHistoryParameter` returns a copy of the committed value, so repeated
calls in one step (Newton iterations) always start from the converged
stress. The tangent is exact in both forms.

### What the element must provide

`deformation.strain` (six components) in the total form, and
`deformation.dstrain` (six components, the increment since the last
converged step) in the incremental form. The other attributes of
{py:class}`pyfem.util.kinematics.Kinematics` are not read.

### Deriving a variant

The incremental form is the pattern for path-dependent models: store the
state with `setHistoryParameter`, read the converged state with
`getHistoryParameter`, and let `MaterialManager.commitHistory` commit it.
[TransverseIsotropic](transverseisotropic.md) uses the same structure with
another matrix. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [PlaneStress](planestress.md), [PlaneStrain](planestrain.md): the 2D
  versions.
- [TransverseIsotropic](transverseisotropic.md): elasticity with a preferred
  direction.
- [MultiMaterial](multimaterial.md): different materials per layer of an
  `SLS` element.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md),
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md),
  [SLS](../elements/sls.md).
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 1.4, pp. 17–23: stress and strain tensors.
- Section 1.5, pp. 23–25: elasticity.
- Section 2.6, pp. 53–62: patch tests (directory of the 3D patch test).
- Section 7.8, pp. 271–277: volumetric locking.
