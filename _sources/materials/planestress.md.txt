# PlaneStress

`PlaneStress` is the linear-elastic, isotropic material model for
two-dimensional analyses of thin bodies, in which the stresses normal to the
plane of the model are zero. It is the material of the patch tests and of
many 2D examples. It works with the three strain components of a 2D mesh;
for thick bodies or long structures use [PlaneStrain](planestrain.md), and
in 3D use [Isotropic](isotropic.md). The model has no history variables and
returns a constant tangent.

## Theory

Linear elasticity is treated in Section 1.5 (pp. 23–25) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012); the stress and strain tensors are
introduced in Section 1.4 (pp. 17–23). The patch tests of Section 2.6
(pp. 53–62) and the cantilever of Section 3.6 (pp. 103–105) of the book use
this material.

% TODO book reference: equation number of the plane-stress stiffness matrix
% (Section 1.5 or Chapter 2)

### Assumptions

Strains are small, and the material is isotropic and linear elastic. The
strain and the stress are given in Voigt notation with the engineering shear
strain:

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \gamma_{xy} \right]^{\mathrm{T}} ,
\qquad
\boldsymbol{\sigma} =
\left[ \sigma_{xx},\ \sigma_{yy},\ \sigma_{xy} \right]^{\mathrm{T}} .
```

The plane stress assumption is $\sigma_{zz} = \sigma_{yz} = \sigma_{xz} = 0$.
The out-of-plane strain is then not zero, but it is not a degree of freedom
and is eliminated from the 3D law.

### Constitutive relation

The stress follows from the total strain:

```{math}
\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon} ,
\qquad
\mathbf{D} = \frac{E}{1-\nu^2}
\begin{bmatrix}
1 & \nu & 0 \\
\nu & 1 & 0 \\
0 & 0 & \dfrac{1-\nu}{2}
\end{bmatrix} ,
```

with Young's modulus $E$ and Poisson's ratio $\nu$. The shear term equals the
shear modulus, $\frac{E}{1-\nu^2}\,\frac{1-\nu}{2} = \frac{E}{2(1+\nu)} = \mu$.
Equivalent forms, checked numerically against the code:

- $\mathbf{D}$ is the inverse of the rows and columns $xx$, $yy$, $xy$ of the
  3D compliance matrix of [Isotropic](isotropic.md);
- with the Lamé constants $\lambda$ and $\mu$ of the 3D law,
  $\mathbf{D}$ has the form of the plane strain matrix with $\lambda$
  replaced by $\lambda^{*} = 2\lambda\mu/(\lambda + 2\mu)$:

  ```{math}
  \mathbf{D} =
  \begin{bmatrix}
  \lambda^{*}+2\mu & \lambda^{*} & 0 \\
  \lambda^{*} & \lambda^{*}+2\mu & 0 \\
  0 & 0 & \mu
  \end{bmatrix} .
  ```

The out-of-plane strain is
$\varepsilon_{zz} = -\frac{\nu}{E}(\sigma_{xx}+\sigma_{yy})
= -\frac{\nu}{1-\nu}(\varepsilon_{xx}+\varepsilon_{yy})$; the model does not
compute or output it. The tangent is $\partial\boldsymbol{\sigma}/\partial
\boldsymbol{\varepsilon} = \mathbf{D}$.

## Implementation

### Stress update and tangent

- `getStress` computes $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$
  from the **total** strain `deformation.strain` and returns $\mathbf{D}$ as
  the tangent. The strain increment is not used, so the model can be used with
  every element that passes the total strain, also elements that do not pass
  an increment.
- The matrix $\mathbf{D}$ is computed once, in the constructor.
- There are no history variables and no dissipation; the model can be used in
  linear and non-linear (for example geometrically non-linear) analyses.
- With [FiniteStrainContinuum](../elements/finitestraincontinuum.md), the
  element passes the Green–Lagrange strain and interprets the stress as the
  second Piola–Kirchhoff stress, which gives the St. Venant–Kirchhoff model
  in 2D (see [Material](#finitestraincontinuum-material) of that element).

### Stress components and output

| Component | Stress | Output label |
| --- | --- | --- |
| 1 | $\sigma_{xx}$ | `S11` |
| 2 | $\sigma_{yy}$ | `S22` |
| 3 | $\sigma_{xy}$ | `S12` |

The components are in the global axes of the mesh. The element averages them
to the nodes; see the page of the element.

### Restrictions

- **2D only.** The matrix has three rows. In a 3D mesh (six strain
  components) the first call of `getStress` stops with
  `ValueError: shapes (3,3) and (6,) not aligned`.
- **Elements.** 2D continuum elements that pass three strain components:
  [SmallStrainContinuum](../elements/smallstraincontinuum.md),
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md),
  [PhaseField](../elements/phasefield.md) (see
  [Material](#phasefield-material)) and
  [ThermoSmallStrainContinuum](../elements/thermosmallstraincontinuum.md).
  It cannot be used with the axisymmetric elements or `SLS`, which pass six
  components.
- **Plates.** In a [Plate](../elements/plate.md) element group, a
  `type = "PlaneStress"` key in the `material` block is not used by the
  element: the plate reads `E` and `nu` itself (see
  [Material](#plate-material) of the plate).
- **Parameters.** The code accepts every value except $\nu = \pm 1$
  (division by zero). A physically admissible material needs $E > 0$ and
  $-1 < \nu < 0.5$; there is no check.
- **Thickness.** There is no thickness parameter; 2D results are per unit
  thickness.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"PlaneStress"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required; $\nu \neq \pm 1$. |

Other keys in the block are accepted without a message and are not used by
the material.

### Parameters read by the element

The continuum elements read the mass density from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, in consistent units. | Float | Required only for analyses that need the mass matrix (for example `ExplicitSolver`, `DynEigSolver`); see [Material](#smallstraincontinuum-material) of `SmallStrainContinuum`. |

## Examples

### Example 1: patch test

The patch tests of Section 2.6 of the book. From
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro), with
four-node quadrilaterals:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStress";
    E    = 1.e6;
    nu   = 0.25;
  };
};
```

The same element group is used in
[`examples/ch02/PatchTest3.pro`](../../examples/ch02/PatchTest3.pro),
[`examples/ch02/PatchTest8.pro`](../../examples/ch02/PatchTest8.pro) and
[`examples/ch02/PatchTest9.pro`](../../examples/ch02/PatchTest9.pro).

### Example 2: geometrically non-linear cantilever

The cantilever of Section 3.6 of the book, where the material is combined
with the geometrically non-linear continuum element. From
[`examples/ch03/cantilever8.pro`](../../examples/ch03/cantilever8.pro):

```text
ContElem =
{
  type = "FiniteStrainContinuum";

  material =
  {
    type = "PlaneStress";
    E    = 100.0;
    nu   = 0.3;
  };
};
```

### Example 3: phase-field fracture

The [PhaseField](../elements/phasefield.md) element degrades the stress of
the material with the phase field, and reads `E` and `nu` from the same
block for its own energy split. From
[`examples/elements/phasefield/PhaseFieldPatch4.pro`](../../examples/elements/phasefield/PhaseFieldPatch4.pro):

```text
ContElem =
{
  type = "PhaseField";

  material =
  {
    type = "PlaneStress";
    E    = 2.e6;
    nu   = 0.3;
  };

  Gc = 1.0;
  l0 = 1.0;
};
```

### Additional examples

- Geometrically non-linear analyses:
  [`examples/ch03/NewtonRaphson.pro`](../../examples/ch03/NewtonRaphson.pro),
  [`examples/ch03/cantilever8PrescribedDisp.pro`](../../examples/ch03/cantilever8PrescribedDisp.pro).
- Interface elements:
  [`examples/ch13/TractionOscillations.pro`](../../examples/ch13/TractionOscillations.pro).
- Representative volume elements:
  [`examples/models/rve/rve_test01.pro`](../../examples/models/rve/rve_test01.pro),
  [`examples/models/rve/rve_test_periodic.pro`](../../examples/models/rve/rve_test_periodic.pro),
  [`examples/models/rve/composite/twofibres.pro`](../../examples/models/rve/composite/twofibres.pro),
  [`examples/materials/micromodel/micro_rve_fibres.pro`](../../examples/materials/micromodel/micro_rve_fibres.pro).
- Phase-field fracture:
  [`examples/elements/phasefield/dogbone/Dogbone9.pro`](../../examples/elements/phasefield/dogbone/Dogbone9.pro).
- Contact:
  [`examples/contact/contact_test.pro`](../../examples/contact/contact_test.pro).
- Other solvers:
  [`examples/solver/multisolver/multisolver_test01.pro`](../../examples/solver/multisolver/multisolver_test01.pro).

## Developer notes

### Source and classes

- Source: `pyfem/materials/PlaneStress.py`, class
  {py:class}`pyfem.materials.PlaneStress.PlaneStress`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- The element creates the material through
  {py:class}`pyfem.materials.MaterialManager.MaterialManager`, which keeps
  one `PlaneStress` object per integration point.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Calls `BaseMaterial.__init__` (which copies `E` and `nu` to attributes), builds `self.H` ($3 \times 3$) and sets `self.outLabels`. |
| `getStress( deformation )` | Returns `( self.H @ deformation.strain , self.H )` and stores the stress in `self.outData`. |
| `getTangent()` | Returns `self.H`; not called by the elements or `MaterialManager`. |

The model has no history variables; `commitHistory` of the base class copies
an empty dictionary. The tangent is exact. The element must provide
`deformation.strain` with three components; `dstrain`, `F` and the other
attributes of {py:class}`pyfem.util.kinematics.Kinematics` are not read.

### Deriving a variant

A variant with another 2D stiffness only needs a new $3 \times 3$ matrix in
`self.H`. For a model with history, use `setHistoryParameter`,
`getHistoryParameter` and `commitHistory` of the base class, as in
[Isotropic](isotropic.md) with `incremental = true`. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [PlaneStrain](planestrain.md): the plane strain version.
- [Isotropic](isotropic.md): the 3D version.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md),
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md): the
  elements that use this material most.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 1.4, pp. 17–23: stress and strain tensors.
- Section 1.5, pp. 23–25: elasticity.
- Section 2.6, pp. 53–62: the patch tests with this material.
- Section 3.6, pp. 103–105: the geometrically non-linear cantilever with this
  material.
