# TransverseIsotropic

`TransverseIsotropic` is a three-dimensional linear-elastic material model
with one preferred direction, the material axis 1, for example the fibre
direction of a unidirectional composite ply. It is defined by the Young's
moduli `E1` along and `E2` across the fibres, the Poisson's ratio `nu12` and
the shear modulus `G12`. It works with the six strain components of the 3D
continuum elements and of the solid-like shell element
[SLS](../elements/sls.md), which passes the strain in the fibre frame of each
layer. For an isotropic material use [Isotropic](isotropic.md). By default the
stress is computed from the total strain; with `incremental = true` it is
accumulated from strain increments.

The [Plate](../elements/plate.md) and
[ReissnerMindlinShell](../elements/reissnermindlinshell.md) elements do not
use this material model. They use a different class with the same name, in
`pyfem/elements/Composite.py`; see
[Relation to the laminate class](#transverseisotropic-composite).

## Theory

Linear elasticity is treated in Section 1.5 (pp. 23–25) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012). Anisotropic elasticity of
composite plies has no section in the table of contents of the book; see,
for example, Reddy (2004).

% TODO book reference: whether Section 1.5 treats anisotropic (orthotropic or
% transversely isotropic) elasticity, and the equation number

### Assumptions

The material is linear elastic. The strain and the stress are given in the
material axes 1, 2, 3 in Voigt notation with engineering shear strains:

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{11},\ \varepsilon_{22},\ \varepsilon_{33},\
\gamma_{23},\ \gamma_{13},\ \gamma_{12} \right]^{\mathrm{T}} ,
\qquad
\boldsymbol{\sigma} =
\left[ \sigma_{11},\ \sigma_{22},\ \sigma_{33},\
\sigma_{23},\ \sigma_{13},\ \sigma_{12} \right]^{\mathrm{T}} .
```

The model has no orientation parameter: the material axes are the axes in
which the element passes the strain. For the continuum elements these are the
global axes $x$, $y$, $z$; the `SLS` element rotates the strain to the fibre
frame of each layer (see [Kinematics](#sls-kinematics) of `SLS`).

(transverseisotropic-constitutive-relation)=
### Constitutive relation

The stress is $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$.
The code builds $\mathbf{D}$ in closed form; it is the inverse of the
compliance matrix (checked numerically against the code)

```{math}
\mathbf{D}^{-1} =
\begin{bmatrix}
\dfrac{1}{E_1} & -\dfrac{\nu_{12}}{E_1} & -\dfrac{\nu_{12}}{E_1} & 0 & 0 & 0 \\[1ex]
-\dfrac{\nu_{12}}{E_1} & \dfrac{1}{E_2} & -\dfrac{\nu_{12}}{E_2} & 0 & 0 & 0 \\[1ex]
-\dfrac{\nu_{12}}{E_1} & -\dfrac{\nu_{12}}{E_2} & \dfrac{1}{E_2} & 0 & 0 & 0 \\[1ex]
0 & 0 & 0 & \dfrac{1}{G_{12}} & 0 & 0 \\[1ex]
0 & 0 & 0 & 0 & \dfrac{1}{G_{12}} & 0 \\[1ex]
0 & 0 & 0 & 0 & 0 & \dfrac{1}{G_{12}}
\end{bmatrix} .
```

In terms of the engineering constants of an orthotropic material this means:

- $E_3 = E_2$ and $\nu_{13} = \nu_{12}$: the directions 2 and 3 are
  equivalent for the normal stresses;
- $\nu_{23} = \nu_{12}$: the Poisson's ratio in the transverse plane is the
  major Poisson's ratio;
- $G_{23} = G_{13} = G_{12}$: all three shear moduli are `G12`.

A material that is transversely isotropic about axis 1 has
$G_{23} = E_2 / [2(1+\nu_{23})]$. The model satisfies this only when
`G12` $= E_2/[2(1+\nu_{12})]$; in general it is an orthotropic material
with the constants above. With `E1` $=$ `E2` $= E$, `nu12` $= \nu$ and
`G12` $= E/[2(1+\nu)]$ it reduces to [Isotropic](isotropic.md) (checked
numerically, also in a 3D patch test).

The incremental form updates the stress from the stress
$\boldsymbol{\sigma}_0$ of the last converged step and the strain increment
$\Delta\boldsymbol{\varepsilon}$:

```{math}
\boldsymbol{\sigma} = \boldsymbol{\sigma}_0 + \mathbf{D}\,\Delta\boldsymbol{\varepsilon} ,
```

which for this linear model gives the same stress as the total form when the
analysis starts from a stress-free state. The tangent is $\mathbf{D}$ in both
forms.

## Implementation

### Stress update and tangent

- **Total form** (default): `getStress` computes
  $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$ from
  `deformation.strain` and returns $\mathbf{D}$ as the tangent.
- **Incremental form** (`incremental = true`): the stress is a history
  variable `sigma` (six components, initially zero), updated with
  `deformation.dstrain` and committed when the step has converged. The
  element must pass the strain increment; the elements that do not
  ([FiniteStrainContinuum](../elements/finitestraincontinuum.md),
  [SmallStrainAxiSym](../elements/smallstrainaxisym.md),
  [FiniteStrainAxiSym](../elements/finitestrainaxisym.md)) stop with an
  `AttributeError`.
- $\mathbf{D}$ is computed once, in the constructor. There is no
  dissipation.
- With the geometrically non-linear elements (including `SLS`) the strain is
  the Green–Lagrange strain and the stress the second Piola–Kirchhoff
  stress, which gives an anisotropic St. Venant–Kirchhoff model.

### Stress components and output

| Component | Stress | Output label |
| --- | --- | --- |
| 1 | $\sigma_{11}$ | `S11` |
| 2 | $\sigma_{22}$ | `S22` |
| 3 | $\sigma_{33}$ | `S33` |
| 4 | $\sigma_{23}$ | `S23` |
| 5 | $\sigma_{13}$ | `S13` |
| 6 | $\sigma_{12}$ | `S12` |

The `SLS` element passes the shear components in the order $12$, $23$,
$13$. Because the three shear moduli of this model are equal, the stresses
are correct, but the labels `S23`, `S13` and `S12` then contain
$\sigma_{12}$, $\sigma_{23}$ and $\sigma_{13}$ in the layer frame; see
[Output](#sls-output) of `SLS`.

### Restrictions

- **Six components only.** In a 2D mesh (three strain components) the first
  call of `getStress` stops with a `ValueError`. There is no 2D (plane
  stress or plane strain) version of this model.
- **Elements.** The 3D continuum elements, the axisymmetric elements and
  [SLS](../elements/sls.md) (also within a
  [MultiMaterial](multimaterial.md) block). Only `SLS` can orient the
  material, per layer.
- **Parameters.** $\mathbf{D}$ is positive definite (for `G12` $> 0$ and
  positive moduli) when $-1 < \nu_{12} < 1$ and
  $E_1(1-\nu_{12}) > 2\nu_{12}^2 E_2$ (checked numerically). When
  $E_1(1-\nu_{12}) = 2\nu_{12}^2 E_2$ or $\nu_{12} = -1$ the constructor
  stops with a `ZeroDivisionError`. There is no check.
- **Ignored keys.** Keys such as `G13`, `G23`, `E3`, `nu23` or an angle are
  accepted without a message and have no effect.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"TransverseIsotropic"`. |
| `E1` | Young's modulus $E_1$ in the preferred (fibre) direction, in consistent units. | Float | Required. |
| `E2` | Young's modulus $E_2 = E_3$ in the transverse directions. | Float | Required. |
| `nu12` | Major Poisson's ratio $\nu_{12}$ (also used as $\nu_{13}$ and $\nu_{23}$). | Float | Required. |
| `G12` | Shear modulus, used for all three shear components. | Float | Required. |
| `incremental` | Use the incremental form. | Boolean | Optional; default `false`. |

Unlike the laminate class of the plate and shell elements, this model has no
aliases (`E`, `nu`) and no default for `G12`.

### Parameters read by the element

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, in consistent units. | Float | Read by the element, not by the material. For `SLS` with `layers` it is required, also in a static analysis; see [Material](#sls-material) of `SLS`. For the continuum elements it is required only for analyses that need the mass matrix. |

(transverseisotropic-composite)=
### Relation to the laminate class

`pyfem/elements/Composite.py` contains a class `TransverseIsotropic` as
well. It is not a material model: it does not derive from `BaseMaterial`,
it is not selected with a `type` key, and it is used only by the class
`Laminate` of the [Plate](../elements/plate.md) and
[ReissnerMindlinShell](../elements/reissnermindlinshell.md) elements. It
computes the plane-stress (reduced) stiffness $\mathbf{Q}$ of a ply, its
rotation $\bar{\mathbf{Q}}$ by the layer angle, and the transverse shear
stiffness. The two classes compare as follows:

| | `pyfem.materials.TransverseIsotropic` (this page) | `pyfem.elements.Composite.TransverseIsotropic` |
| --- | --- | --- |
| Used by | 3D continuum elements, axisymmetric elements, `SLS` | `Plate`, `ReissnerMindlinShell` |
| Selected by | `type = "TransverseIsotropic"` in the `material` block | the element; a `type` key is not needed |
| Stiffness | $6 \times 6$ matrix $\mathbf{D}$ | $3 \times 3$ plane-stress matrix $\mathbf{Q}$ and $2 \times 2$ transverse shear matrix |
| Keys | `E1`, `E2`, `nu12`, `G12`, all required | `E1` and `E2` or `E`; `nu12` or `nu`; `G12` (default $E_1/[2(1+\nu_{12})]$); `G13`, `G23` (default `G12`); `rho` required |
| Orientation | none (the element supplies the frame) | layer angle `theta` in degrees |

With the same `E1`, `E2`, `nu12` and `G12`, the matrix $\mathbf{Q}$ of the
laminate class is the plane-stress reduction of the matrix $\mathbf{D}$ of
this page: the inverse of the rows and columns 11, 22, 12 of
$\mathbf{D}^{-1}$ (checked numerically). For the keys of the laminate
class, see [Material](#plate-material) of `Plate` and
[Material blocks](#reissnermindlinshell-material-blocks) of
`ReissnerMindlinShell`.

A single-layer `material` block of a plate or shell may contain a `type`
key. PyFEM then also creates that material model (through
`Element.__init__`), although the element does not use it. With
`type = "TransverseIsotropic"` this is the class of this page, which needs
`E1`, `E2`, `nu12` and `G12`: a block that relies on the aliases or defaults
of the laminate class (for example only `E` and `nu`) then stops with
`AttributeError: 'TransverseIsotropic' object has no attribute 'E1'`. Leave
the `type` key out of plate and shell material blocks.

## Examples

### Example 1: cross-ply solid-like shell

A $0/90/0$ laminate of three layers of the same material, with the
incremental form. The layer angle `theta` sets the fibre direction of each
layer; the layer key `material` is only read with a
[MultiMaterial](multimaterial.md) block. From
[`examples/elements/sls/sls_cantilever03.pro`](../../examples/elements/sls/sls_cantilever03.pro):

```text
SLSElem =
{
  type = "SLS";

  layers = [ "c0" , "c90" , "c0" ];

  c0 =
  {
    thickness = 1.0;
    theta = 0.0;
    material = 0;
  };

  c90 =
  {
    thickness = 1.0;
    theta = 90.0;
    material = 0;
  };

  material =
  {
    type = "TransverseIsotropic";
    incremental = true;
    E1   = 1.e6;
    E2   = 1.e5;
    nu12 = 0.25;
    G12  = 1.e5;
    rho  = 1.23e4;
  };
};
```

### Example 2: carbon-fibre ply properties

The same set-up with four layers and the total form, with ply properties
of a carbon-epoxy composite. From
[`exercises/composites/cantilever_sls_carb.pro`](../../exercises/composites/cantilever_sls_carb.pro):

```text
material =
{
  type = "TransverseIsotropic";

  E1   = 135000.0;
  E2   = 10000.0;
  nu12 = 0.3;
  G12  = 5000.0;
  rho  = 1600.0;
};
```

### Example 3: different materials per layer

With a [MultiMaterial](multimaterial.md) block, each layer refers to a named
material block. From
[`examples/elements/sls/sls_cantilever04.pro`](../../examples/elements/sls/sls_cantilever04.pro):

```text
material =
{
  type = "MultiMaterial";

  materials = ["AA","BB"];

  AA =
  {
    type = "TransverseIsotropic";
    incremental = true;
    E1   = 1.e6;
    E2   = 1.e5;
    nu12 = 0.25;
    G12  = 1.e5;
    rho  = 1.23e4;
  };

  BB =
  {
    type = "TransverseIsotropic";
    incremental = true;
    E1   = 1.e6;
    E2   = 1.e5;
    nu12 = 0.25;
    G12  = 1.e5;
    rho  = 2.23e4;
  };
};
```

The layers `c0` and `c90` of this file have `material = "AA"` and
`material = "BB"`.

### Additional examples

- Three element groups with different single-layer orientations:
  [`examples/elements/sls/sls_cantilever02.pro`](../../examples/elements/sls/sls_cantilever02.pro)
  (the top-level `theta` of a single-layer `SLS` group is read in radians;
  see the parameter table of [SLS](../elements/sls.md)).
- Exercises:
  [`exercises/composites/sls_cantilever03.pro`](../../exercises/composites/sls_cantilever03.pro),
  [`exercises/composites/cantilever_sls_multiple.pro`](../../exercises/composites/cantilever_sls_multiple.pro).

## Developer notes

### Source and classes

- Source: `pyfem/materials/TransverseIsotropic.py`, class
  {py:class}`pyfem.materials.TransverseIsotropic.TransverseIsotropic`,
  derived from {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Not related in code to
  {py:class}`pyfem.elements.Composite.TransverseIsotropic` (see
  [Relation to the laminate class](#transverseisotropic-composite)); the two
  classes share no code.
- The element creates the material through
  {py:class}`pyfem.materials.MaterialManager.MaterialManager`, which keeps
  one object per integration point (per layer point for `SLS`).

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Sets `self.incremental = False` before `BaseMaterial.__init__`, so that an input value overwrites it; builds `self.H` ($6 \times 6$) with a closed-form inverse (the factor `fac`); sets `self.outLabels`; initialises the history in the incremental form. |
| `getStress( deformation )` | Total or incremental update, as in [Isotropic](isotropic.md); stores the stress in `self.outData` and returns `( sigma , self.H )`. |
| `getTangent()` | Returns `self.H`; not called by the elements or `MaterialManager`. |

The class has the same structure as `Isotropic`; only the matrix differs.

### History variables

| Name | Shape | Initial value | Remarks |
| --- | --- | --- | --- |
| `sigma` | `(6,)` | zeros | Only with `incremental = true`; committed in the constructor. |

The tangent is exact. The element must provide `deformation.strain` (total
form) or `deformation.dstrain` (incremental form), with six components in
the material axes.

### Pitfalls and variants

- The closed-form expression in the constructor is hard to read; compare
  with `numpy.linalg.inv` of the compliance matrix of
  [Constitutive relation](#transverseisotropic-constitutive-relation) when
  changing it.
- A variant with independent $G_{23}$ (or a full orthotropic model) only
  needs another `self.H`; take the order of the shear components of the
  element into account (`SLS` passes $12$, $23$, $13$).
- See [developing material models](../develop/materials_dev.md) for the
  general procedure.

## See also

- [Isotropic](isotropic.md): the isotropic version.
- [SLS](../elements/sls.md): solid-like shell element with layers.
- [MultiMaterial](multimaterial.md): different materials per layer.
- [Plate](../elements/plate.md),
  [ReissnerMindlinShell](../elements/reissnermindlinshell.md): laminated
  plates and shells with their own ply model.
- [LaRC03](larc03.md): failure criterion for unidirectional plies.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).
- J.N. Reddy, *Mechanics of Laminated Composite Plates and Shells: Theory
  and Analysis*, 2nd edition, CRC Press, 2004.

### Textbook

- Section 1.5, pp. 23–25: elasticity.
