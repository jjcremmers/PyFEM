# PlaneStrain

`PlaneStrain` is the linear-elastic, isotropic material model for
two-dimensional analyses of thick bodies and long prismatic structures, in
which the strains normal to the plane of the model are zero. It works with
the three strain components of a 2D mesh; for thin bodies use
[PlaneStress](planestress.md), and in 3D use [Isotropic](isotropic.md). For
plane strain with damage, see [PlaneStrainDamage](PlaneStrainDamage.md). The
model has no history variables and returns a constant tangent.

## Theory

Linear elasticity is treated in Section 1.5 (pp. 23–25) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012); the stress and strain tensors are
introduced in Section 1.4 (pp. 17–23). The stress wave example of
Section 5.3 (pp. 149–152) of the book uses this material.

% TODO book reference: equation number of the plane-strain stiffness matrix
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

The plane strain assumption is
$\varepsilon_{zz} = \gamma_{yz} = \gamma_{xz} = 0$. The out-of-plane normal
stress is then not zero.

### Constitutive relation

The stress follows from the total strain:

```{math}
\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon} ,
\qquad
\mathbf{D} = \frac{E}{(1+\nu)(1-2\nu)}
\begin{bmatrix}
1-\nu & \nu & 0 \\
\nu & 1-\nu & 0 \\
0 & 0 & \dfrac{1-2\nu}{2}
\end{bmatrix} ,
```

with Young's modulus $E$ and Poisson's ratio $\nu$. With the Lamé constants

```{math}
\lambda = \frac{E\nu}{(1+\nu)(1-2\nu)} ,
\qquad
\mu = \frac{E}{2(1+\nu)} ,
```

this is

```{math}
\mathbf{D} =
\begin{bmatrix}
\lambda+2\mu & \lambda & 0 \\
\lambda & \lambda+2\mu & 0 \\
0 & 0 & \mu
\end{bmatrix} ,
```

the rows and columns $xx$, $yy$, $xy$ of the 3D matrix of
[Isotropic](isotropic.md) (checked numerically against the code). The
out-of-plane stress is
$\sigma_{zz} = \lambda(\varepsilon_{xx}+\varepsilon_{yy}) =
\nu(\sigma_{xx}+\sigma_{yy})$; the model does not compute or output it. The
tangent is $\partial\boldsymbol{\sigma}/\partial\boldsymbol{\varepsilon} =
\mathbf{D}$.

## Implementation

### Stress update and tangent

- `getStress` computes $\boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}$
  from the **total** strain `deformation.strain` and returns $\mathbf{D}$ as
  the tangent. The strain increment is not used, so the model can be used with
  every element that passes the total strain, also elements that do not pass
  an increment.
- The matrix $\mathbf{D}$ is computed once, in the constructor.
- There are no history variables and no dissipation.
- With [FiniteStrainContinuum](../elements/finitestraincontinuum.md), the
  element passes the Green–Lagrange strain and interprets the stress as the
  second Piola–Kirchhoff stress, which gives the St. Venant–Kirchhoff model
  in plane strain (see [Material](#finitestraincontinuum-material) of that
  element).

### Stress components and output

| Component | Stress | Output label |
| --- | --- | --- |
| 1 | $\sigma_{xx}$ | `S11` |
| 2 | $\sigma_{yy}$ | `S22` |
| 3 | $\sigma_{xy}$ | `S12` |

The components are in the global axes of the mesh; $\sigma_{zz}$ is not part
of the output.

### Restrictions

- **2D only.** The matrix has three rows. In a 3D mesh (six strain
  components) the first call of `getStress` stops with a `ValueError`.
- **Elements.** 2D continuum elements that pass three strain components:
  [SmallStrainContinuum](../elements/smallstraincontinuum.md),
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md),
  [PhaseField](../elements/phasefield.md) and
  [ThermoSmallStrainContinuum](../elements/thermosmallstraincontinuum.md).
  With the thermal element, the out-of-plane thermal strain is not included;
  see that page. The model cannot be used with the axisymmetric elements or
  `SLS`, which pass six components.
- **Parameters.** $\nu = 0.5$ and $\nu = -1$ stop the constructor with a
  `ZeroDivisionError`. A physically admissible material needs $E > 0$ and
  $-1 < \nu < 0.5$; there is no check. Close to $\nu = 0.5$ the material is
  nearly incompressible, and low-order elements lock (Section 7.8 of the
  book).
- **Thickness.** There is no thickness parameter; 2D results are per unit
  thickness.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"PlaneStrain"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required; $\nu \neq 0.5$, $\nu \neq -1$. |

Other keys in the block are accepted without a message and are not used by
the material.

### Parameters read by the element

The continuum elements read the mass density from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, in consistent units. | Float | Required only for analyses that need the mass matrix (for example `ExplicitSolver`, `DynEigSolver`); see [Material](#smallstraincontinuum-material) of `SmallStrainContinuum`. |

## Examples

### Example 1: stress wave with explicit time integration

The stress wave example of Section 5.3 of the book, with the geometrically
non-linear continuum element and the explicit solver. The density `rho` is
read by the element for the mass matrix. From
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
```

### Example 2: peel test with interface elements

Two layers of continuum elements connected by
[Interface](../elements/interface.md) elements. From
[`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro):

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 100.0;
    nu   = 0.3;
  };
};
```

### Example 3: several materials in one mesh

Each element group has its own material block. From
[`examples/gmsh/two_fibres.pro`](../../examples/gmsh/two_fibres.pro), two
fibres in an epoxy matrix (the group `Fibre2` is the same as `Fibre`):

```text
Fibre =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 1.e6;
    nu   = 0.25;
  };
};

Epoxy =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 1.e5;
    nu   = 0.25;
  };
};
```

### Additional examples

- Interface elements and cohesive laws:
  [`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro),
  [`examples/ch13/PeelTest80.pro`](../../examples/ch13/PeelTest80.pro),
  [`examples/ch13/PeelTest100.pro`](../../examples/ch13/PeelTest100.pro),
  [`examples/ch13/PeelTest60pres.pro`](../../examples/ch13/PeelTest60pres.pro),
  [`examples/elements/interface/PeelTest.pro`](../../examples/elements/interface/PeelTest.pro).
- Delamination buckling with
  [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md):
  [`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro),
  [`examples/solver/dissipatedEnergySolver/delam_buckling200.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling200.pro).
- Eigenfrequencies and reduced-order modelling (with `rho`):
  [`examples/rom/clamped_beam.pro`](../../examples/rom/clamped_beam.pro),
  [`examples/rom/clamped_beam_FOM.pro`](../../examples/rom/clamped_beam_FOM.pro),
  [`examples/rom/clamped_beam_ROM.pro`](../../examples/rom/clamped_beam_ROM.pro).

## Developer notes

### Source and classes

- Source: `pyfem/materials/PlaneStrain.py`, class
  {py:class}`pyfem.materials.PlaneStrain.PlaneStrain`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- The element creates the material through
  {py:class}`pyfem.materials.MaterialManager.MaterialManager`, which keeps
  one `PlaneStrain` object per integration point.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Calls `BaseMaterial.__init__` (which copies `E` and `nu` to attributes), builds `self.H` ($3 \times 3$) and sets `self.outLabels`. |
| `getStress( deformation )` | Returns `( dot( self.H , deformation.strain ) , self.H )` and stores the stress in `self.outData`. |
| `getTangent()` | Returns `self.H`; not called by the elements or `MaterialManager`. |

The model has no history variables. The tangent is exact. The element must
provide `deformation.strain` with three components; the other attributes of
{py:class}`pyfem.util.kinematics.Kinematics` are not read.

The class does not wrap another material model: there is no key for a
nested 3D model, and keys other than `E` and `nu` are ignored. Non-linear
plane strain models are separate classes, for example
[PlaneStrainDamage](PlaneStrainDamage.md).

### Deriving a variant

To output $\sigma_{zz}$, a variant can compute
$\nu(\sigma_{xx}+\sigma_{yy})$ in `getStress`, add a label `S33` to
`self.outLabels` and store a four-component vector in `self.outData`, while
returning the three-component stress to the element. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [PlaneStress](planestress.md): the plane stress version.
- [Isotropic](isotropic.md): the 3D version.
- [PlaneStrainDamage](PlaneStrainDamage.md): plane strain with damage.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md),
  [FiniteStrainContinuum](../elements/finitestraincontinuum.md): the
  elements that use this material most.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 1.4, pp. 17–23: stress and strain tensors.
- Section 1.5, pp. 23–25: elasticity.
- Section 5.3, pp. 149–152: the stress wave example with this material.
- Section 7.8, pp. 271–277: volumetric locking.
