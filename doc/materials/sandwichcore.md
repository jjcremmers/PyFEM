# SandwichCore

`SandwichCore` is a three-dimensional linear-elastic material model for the
core of a sandwich panel, such as a foam or honeycomb. The core is stiff in
the thickness direction 3 and in transverse shear, and almost without
stiffness in the plane of the panel. The model has a diagonal stiffness
matrix: there is no Poisson coupling between the normal components.

**In the current code no element in PyFEM can use this model**, because it
reads the strain from an attribute `eps` that none of the elements provides
(see [Restrictions](#sandwichcore-restrictions)). For a core material in an
analysis, use [TransverseIsotropic](transverseisotropic.md) or
[Isotropic](isotropic.md) instead.

## Theory

Linear elasticity is treated in Section 1.5 (pp. 23–25) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012). Sandwich cores have no section in
the table of contents of the book, and the code does not name a source for
this model.

% TODO literature reference: source of the SandwichCore model (antiplane
% core idealisation of sandwich theory), if any

### Assumptions

The material is linear elastic and orthotropic, with axis 3 normal to the
faces of the panel. The in-plane stiffness of the core is neglected, as in
the antiplane core idealisation of sandwich theory, but not set to zero:
it is scaled down by a small `factor` $f$, so that the stiffness matrix
stays regular. The strain is a six-component vector with engineering shear
strains.

(sandwichcore-constitutive-relation)=
### Constitutive relation

The stress is $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$
with the diagonal matrix

```{math}
\mathbf{D} = \operatorname{diag}\left(
f E_3,\ f E_3,\ E_3,\ \tfrac{1}{2} f \left(G_{13} + G_{23}\right),\
G_{23},\ G_{13} \right) ,
```

where $E_3$ is the Young's modulus in the thickness direction, $G_{13}$ and
$G_{23}$ are the transverse shear moduli and $f$ is `factor`. The components
are uncoupled; the tangent is $\mathbf{D}$.

The positions of the shear moduli correspond to the component order
$[\,11,\ 22,\ 33,\ 12,\ 23,\ 13\,]$, which is the order of the
[SLS](../elements/sls.md) element (see [Output](#sls-output) of `SLS`): the
in-plane shear stiffness (position 4) is reduced, and the transverse shear
components $23$ and $13$ get $G_{23}$ and $G_{13}$. In the order
$[\,11,\ 22,\ 33,\ 23,\ 13,\ 12\,]$ of the continuum elements and of the
output labels, the reduced term would act on $\gamma_{23}$ and the in-plane
shear $\gamma_{12}$ would get $G_{13}$.

## Implementation

### Stress update and tangent

- `getStress` computes $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$
  from the **total** strain `deformation.eps` (not `deformation.strain`)
  and returns $\mathbf{D}$ as the tangent.
- There are no history variables and no dissipation.

### Stress components and output

The output labels are `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, for the six
stress components in the order in which the element passes the strain; see
the remark on the shear order in
[Constitutive relation](#sandwichcore-constitutive-relation).

(sandwichcore-restrictions)=
### Restrictions

- **No element provides `eps`.** All elements pass a
  {py:class}`pyfem.util.kinematics.Kinematics` object, which has the
  attribute `strain` but no attribute `eps`. With `SmallStrainContinuum` in
  3D and with `SLS`, the first call of `getStress` stops with
  `AttributeError: 'Kinematics' object has no attribute 'eps'` (checked with
  copies of `examples/ch02/PatchTest8_3D.pro` and
  `examples/elements/sls/sls_cantilever01.pro`).
- **Six components.** The matrix is $6 \times 6$; the model is meant for 3D
  elements.
- **Parameters.** There is no check. $\mathbf{D}$ is positive definite when
  $E_3$, $G_{13}$, $G_{23}$ and $f$ are positive.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"SandwichCore"`. |
| `E3` | Young's modulus $E_3$ in the thickness direction, in consistent units. | Float | Required. |
| `G` | Default for the transverse shear moduli. | Float | Required unless both `G13` and `G23` are given; a missing `G` gives an `AttributeError` in the constructor. |
| `G13` | Transverse shear modulus $G_{13}$. | Float | Optional; default `G`. |
| `G23` | Transverse shear modulus $G_{23}$. | Float | Optional; default `G`. |
| `factor` | Reduction factor $f$ of the in-plane normal and shear stiffness. | Float | Optional; default 0.001. |

Other keys in the block are accepted without a message and are not used by
the material.

## Examples

No input file in `examples/` or `exercises/` uses `SandwichCore`. This is an
illustration of the material block; as explained above, it cannot be used
with the elements of PyFEM in the current code:

```text
material =
{
  type   = "SandwichCore";
  E3     = 100.0;
  G13    = 20.0;
  G23    = 10.0;
  factor = 0.001;
};
```

For these values, the diagonal of $\mathbf{D}$ is
$[0.1,\ 0.1,\ 100,\ 0.015,\ 10,\ 20]$.

## Developer notes

### Source and classes

- Source: `pyfem/materials/SandwichCore.py`, class
  {py:class}`pyfem.materials.SandwichCore.SandwichCore`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Calls `BaseMaterial.__init__`; sets the defaults of `factor`, `G13` and `G23` with `hasattr( props , ... )` after it; builds the diagonal `self.H` and `self.outLabels`. |
| `getStress( deformation )` | Returns `( dot( self.H , deformation.eps ) , self.H )` and stores the stress in `self.outData`. |
| `getTangent()` | Returns `self.H`; not called by the elements or `MaterialManager`. |

The model has no history variables. The tangent is exact.

### Making the model usable

Reading `deformation.strain` instead of `deformation.eps` in `getStress`
would make the model work with the elements that pass six strain components
(this is a change of the code and is not done in the current version). The
positions of the shear moduli then fit the order of `SLS`; for the 3D
continuum elements, positions 4 and 6 of `self.H` would have to be
exchanged. See [developing material models](../develop/materials_dev.md)
for the general procedure.

## See also

- [TransverseIsotropic](transverseisotropic.md),
  [Isotropic](isotropic.md): 3D linear-elastic models that work with the
  elements.
- [SLS](../elements/sls.md): solid-like shell element with layers, and
  [MultiMaterial](multimaterial.md) for different materials per layer.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 1.5, pp. 23–25: elasticity.
