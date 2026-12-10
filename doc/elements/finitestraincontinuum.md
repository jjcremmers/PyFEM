# FiniteStrainContinuum

`FiniteStrainContinuum` is a displacement-based isoparametric continuum
element for geometrically non-linear analysis: large displacements, large
rotations and finite strains. It uses a total Lagrangian formulation with
the Green–Lagrange strain and the second Piola–Kirchhoff stress. The
geometrically non-linear formulation of continuum elements is described in
Section 3.4 (pp. 91–100) of *Non-Linear Finite Element Analysis of Solids
and Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition,
2012), and its PyFEM implementation in Section 3.6 (pp. 103–110).

The dimension follows from the mesh: in a 2D mesh the element has the
degrees of freedom `u` and `v` per node, in a 3D mesh `u`, `v` and `w`. The
shape follows from the number of nodes. For small deformations,
[SmallStrainContinuum](smallstraincontinuum.md) is cheaper and gives the
same results; for axisymmetric bodies, use
[FiniteStrainAxiSym](finitestrainaxisym.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

### Kinematics

The stress and deformation measures are those of Section 3.3 (pp. 85–91) of
the book. With $\mathbf{X}$ the coordinates in the undeformed (reference)
configuration and $\mathbf{u}$ the displacement, the deformation gradient
and the Green–Lagrange strain tensor are

```{math}
\mathbf{F} = \mathbf{I} + \frac{\partial \mathbf{u}}{\partial \mathbf{X}} ,
\qquad
\mathbf{E} = \tfrac{1}{2} \left( \mathbf{F}^{\mathrm{T}} \mathbf{F} -
\mathbf{I} \right) .
```

The element passes $\mathbf{E}$ to the material in Voigt notation with
engineering shear components ($2E_{ij}$), in the same order as
[SmallStrainContinuum](smallstraincontinuum.md):

```{math}
\boldsymbol{\varepsilon} =
\left[ E_{xx},\ E_{yy},\ E_{zz},\ 2E_{yz},\ 2E_{xz},\ 2E_{xy} \right]^{\mathrm{T}}
\quad \text{(3D)},
\qquad
\boldsymbol{\varepsilon} = \left[ E_{xx},\ E_{yy},\ 2E_{xy} \right]^{\mathrm{T}}
\quad \text{(2D)}.
```

In 2D, $\mathbf{F}$ and $\mathbf{E}$ are $2 \times 2$; the plane stress or
plane strain assumption is made by the material. The stress
$\mathbf{S}$ returned by the material is interpreted as the second
Piola–Kirchhoff stress, and its tangent as $\mathbf{D} = \partial
\mathbf{S} / \partial \mathbf{E}$. A linear-elastic material such as
[PlaneStress](../materials/planestress.md),
[PlaneStrain](../materials/planestrain.md) or
[Isotropic](../materials/isotropic.md) thus gives the St. Venant–Kirchhoff
hyperelastic model.

### Governing equations

In the total Lagrangian formulation, the principle of virtual work is
written in the reference configuration $V_0$:

```{math}
\int_{V_0} \delta\mathbf{E} : \mathbf{S}\,\mathrm{d}V_0 =
\delta\mathbf{a}^{\mathrm{T}}\,\mathbf{f}_{\mathrm{ext}} ,
```

with $\mathbf{f}_{\mathrm{ext}}$ the nodal forces given in the mesh file
(fixed in direction and magnitude, apart from the load factor). In a dynamic
analysis, the inertia term $\int_{V_0} \rho\,\delta\mathbf{u} \cdot
\ddot{\mathbf{u}}\,\mathrm{d}V_0$ is added (Sections 5.1–5.3 of the book).

### Discretisation

With the shape functions $h_i$ and the nodal displacements $\mathbf{a}$, the
deformation gradient at an integration point is $F_{jk} = \delta_{jk} +
\sum_i (\partial h_i / \partial X_k)\, a_{ij}$. The variation of the
Green–Lagrange strain is $\delta\boldsymbol{\varepsilon} =
\mathbf{B}_{\mathrm{L}}\,\delta\mathbf{a}$, which in 2D gives for node $i$
(with $h_{i,X} = \partial h_i / \partial X$):

```{math}
\mathbf{B}_{\mathrm{L},i} =
\begin{bmatrix}
h_{i,X} F_{11} & h_{i,X} F_{21} \\
h_{i,Y} F_{12} & h_{i,Y} F_{22} \\
h_{i,Y} F_{11} + h_{i,X} F_{12} & h_{i,X} F_{22} + h_{i,Y} F_{21}
\end{bmatrix} ,
```

and the analogous $6 \times 3$ block in 3D. The internal force vector and
the tangent stiffness matrix are integrated over the reference
configuration:

```{math}
\mathbf{f}_{\mathrm{int}} = \sum_k \mathbf{B}_{\mathrm{L}}^{\mathrm{T}}
\mathbf{S}\, w_k ,
\qquad
\mathbf{K} = \sum_k \left( \mathbf{B}_{\mathrm{L}}^{\mathrm{T}} \mathbf{D}\,
\mathbf{B}_{\mathrm{L}} + \mathbf{B}_{\mathrm{NL}}^{\mathrm{T}}
\mathbf{T}\, \mathbf{B}_{\mathrm{NL}} \right) w_k ,
```

with $w_k$ the Gauss weight times $|\det\mathbf{J}|$ of the reference
element. The second term is the geometric stiffness.
$\mathbf{B}_{\mathrm{NL}}$ contains the derivatives of the displacement
components, in 2D $[\partial u/\partial X, \partial u/\partial Y, \partial
v/\partial X, \partial v/\partial Y]^{\mathrm{T}} =
\mathbf{B}_{\mathrm{NL}}\,\mathbf{a}$, and $\mathbf{T}$ has the stress
matrix $\hat{\mathbf{S}}$ on its diagonal blocks:

```{math}
\mathbf{T} =
\begin{bmatrix} \hat{\mathbf{S}} & \mathbf{0} \\ \mathbf{0} & \hat{\mathbf{S}}
\end{bmatrix} ,
\qquad
\hat{\mathbf{S}} =
\begin{bmatrix} S_{xx} & S_{xy} \\ S_{xy} & S_{yy} \end{bmatrix}
\quad \text{(2D; three } 3 \times 3 \text{ blocks in 3D)}.
```

$\mathbf{K}$ is the exact linearisation of $\mathbf{f}_{\mathrm{int}}$ for a
consistent material tangent: a finite-difference check in 2D and 3D agrees
to the accuracy of the differences. The consistent mass matrix is $\mathbf{M}
= \sum_k \rho\,\mathbf{N}^{\mathrm{T}}\mathbf{N}\, w_k$ in the reference
configuration, and the lumped mass vector is its row sum.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain and stress components | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v` | 3: $xx$, $yy$, $xy$ | from the material, for example `S11`, `S22`, `S12` |
| 3D | `u`, `v`, `w` | 6: $xx$, $yy$, $zz$, $yz$, $xz$, $xy$ | from the material, for example `S11`, `S22`, `S33`, `S23`, `S13`, `S12` |

The output stresses are the components of the second Piola–Kirchhoff stress
$\mathbf{S}$, not the Cauchy stress. A 1D mesh is not supported.

### Element shapes and integration

The shape follows from the dimension and the number of nodes, with the
default Gauss rule of `getElemShapeData`:

| Mesh | Nodes | Shape | Integration points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 2D | 6 | `Tria6` | 3 |
| 2D | 8 | `Quad8` | 9 (3 × 3) |
| 2D | 9 | `Quad9` | 9 (3 × 3) |
| 3D | 4 | `Tetra4` | 1 |
| 3D | 5 | `Pyramid5` | 1 |
| 3D | 6 | `Prism6` | 14 (7 × 2) |
| 3D | 8 | `Hexa8` | 8 (2 × 2 × 2) |
| 3D | 18 | `Prism18` | not available |

Known issues: an 18-node wedge (`Prism18`) stops with
`Element type not known`, and the default integration weights of
`Pyramid5` add up to 4.74. There is no reduced or selective integration
(see Section 7.8 of the book on volumetric locking).

### Element computations

- **Stiffness and internal force.** At every integration point the element
  computes $\mathbf{F}$, $\mathbf{E}$ and the strain vector, calls the
  material, and adds the material and geometric stiffness and
  $\mathbf{B}_{\mathrm{L}}^{\mathrm{T}}\mathbf{S}$. The element does not
  pass the strain increment (`dstrain`) to the material: material models
  that use it (for example `Isotropic` with `incremental = true`,
  plasticity and visco-elastic models) stop with an `AttributeError`.
  Use a total-strain material.
- **External force.** Not computed by the element. Nodal forces from the
  mesh file do not follow the deformation.
- **Mass.** The consistent mass matrix and the lumped mass vector are
  computed in the reference configuration with the density `rho` of the
  material block; they are used by
  [ExplicitSolver](../solvers/ExplicitSolver.md) (lumped) and
  [DynEigSolver](../solvers/DynEigSolver.md) (consistent).
- **Dissipation.** The element has a `getDissipation` method, so it can be
  used with [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md),
  but its contribution is always zero (the element overwrites the
  dissipation of the material with zero). In a 3D mesh this method stops
  with a `ValueError`, so `DissipatedEnergySolver` cannot be used with 3D
  `FiniteStrainContinuum` elements.
- **Output.** The output of the material at every integration point is added
  to all nodes of the element; the nodal value is the average over all
  integration points of all elements connected to the node.

(finitestraincontinuum-parameters)=
## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"FiniteStrainContinuum"`. |
| `method` | Kinematic formulation: `"TL"` (total Lagrangian) or `"UL"` (updated Lagrangian). | String | Optional; default `"TL"`. Any other value stops the analysis with a `RuntimeError`. Use `"TL"`; see the warning below. |
| `material` | Material model of the element group. | Block | Required; see [Material](#finitestraincontinuum-material). |

The name of the element group (for example `ContElem`) must be the name used
in the `<Elements>` block of the mesh file.

```{warning}
The updated Lagrangian option (`method = "UL"`) is not a complete
formulation in the current code. It evaluates the B-matrices, the geometric
stiffness and the integration weights in the configuration at the start of
the load step (coordinates plus the converged displacements), but the stress
is still computed by the material from the total Green–Lagrange strain and
is used without transformation as if it were a Cauchy stress in that
configuration. As a result, the tangent stiffness is not consistent with the
internal force (Newton–Raphson converges slowly or not at all; the cantilever
of Example 1 does not converge with `"UL"`), and the internal force is not
correct under large rotations. No input file in `examples/` uses `"UL"`.
```

This is an illustration of the syntax; it is not taken from an input file:

```text
ContElem =
{
  type   = "FiniteStrainContinuum";
  method = "TL";

  material =
  {
    type = "PlaneStress";
    E    = 100.0;
    nu   = 0.3;
  };
};
```

(finitestraincontinuum-material)=
### Material

The `material` block contains the `type` of the material model and its
parameters; see the [materials overview](../materials/overview.md). The
material must work with the number of strain components of the mesh (3 in
2D, 6 in 3D), it receives the Green–Lagrange strain, and it must not need
the strain increment. The `Kinematics` object passed to the material also
contains the deformation gradient `F`, the deformation gradient `F0` at the
start of the load step and the tensor `E`.

The element itself reads one key from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density in the reference configuration, in consistent units. | Float | Required only for analyses that need the mass matrix (for example `ExplicitSolver`, `DynEigSolver`). |

## Examples

### Example 1: cantilever beam with large deflection

The example of Section 3.6 (pp. 103–105) of the book: a cantilever beam
under a tip load, with eight-node elements in 2D. From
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

solver =
{
  type = "NonlinearSolver";

  fixedStep = true;
  maxCycle   = 20;
};
```

The group name `ContElem` matches the element lines of the mesh file
`cantilever8.dat`, for example `1 'ContElem' 0 1 2 22 34 33 32 21 ;`.
[`examples/ch03/cantilever8PrescribedDisp.pro`](../../examples/ch03/cantilever8PrescribedDisp.pro)
is the same problem under a prescribed tip displacement.

### Example 2: 3D analysis

In a 3D mesh, the element has the degrees of freedom `u`, `v` and `w`, and
the material is a 3D model. From
[`examples/ch03/NewtonRaphson3D.pro`](../../examples/ch03/NewtonRaphson3D.pro),
with eight-node hexahedra:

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

### Example 3: stress wave with explicit time integration

The example of Section 5.3 (pp. 149–152) of the book: a stress wave in a
block of 20 × 20 four-node elements, solved with
[ExplicitSolver](../solvers/ExplicitSolver.md). The density `rho` is needed
for the lumped mass. From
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

### Example 4: delamination buckling with interface elements

Continuum elements in combination with [Interface](interface.md) elements,
solved with [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md).
From
[`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro):

```text
ContElem =
{
  type = "FiniteStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 135e3;
    nu   = 0.18;
  };
};

InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "XuNeedleman";

    Tult = 75.0;
    Gc   = 0.2;
  };
};
```

### Additional examples

- [`examples/ch03/NewtonRaphson.pro`](../../examples/ch03/NewtonRaphson.pro):
  the 2D version of Example 2.
- [`examples/solver/dissipatedEnergySolver/delam_buckling200.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling200.pro):
  a variant of Example 4.
- [`examples/contact/contact_test02.pro`](../../examples/contact/contact_test02.pro):
  contact with a rigid body, using the `Contact` model.

## Developer notes

### Source and classes

- Source: `pyfem/elements/FiniteStrainContinuum.py`, class
  {py:class}`pyfem.elements.FiniteStrainContinuum.FiniteStrainContinuum`,
  derived from {py:class}`pyfem.elements.Element.Element`.
- Helpers: `getElemShapeData` in `pyfem/util/shapeFunctions.py`,
  {py:class}`pyfem.util.kinematics.Kinematics` and
  {py:class}`pyfem.materials.MaterialManager.MaterialManager` (`self.mat`).

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | Dispatches to `getTLTangentStiffness` or `getULTangentStiffness`; fills `elemdat.stiff` and `elemdat.fint`. |
| `getInternalForce` | yes | Dispatches to `getTLInternalForce` or `getULInternalForce`. |
| `getExternalForce` | no | |
| `getMassMatrix` | yes | Reference configuration; reads `elemdat.matprops.rho`. |
| `getDissipation` | yes | Contribution is zero; fails in 3D (see below). Always uses the TL B-matrix. |
| `commit` | inherited | No-op of `Element`. |

### Kinematics and B-matrices

- `self.method = "TL"` is set before `Element.__init__`, so the input value
  overwrites it.
- `getKinematics( dphi , elemdat )` creates a new `Kinematics(rank, nstr)`
  per integration point and sets `F` (from `elemdat.state`), `F0` (from
  `elemdat.state - elemdat.Dstate`, the start of the load step), `E` and
  `strain`. It does not set `dstrain`; `Kinematics` has no such attribute by
  default.
- `getBmatrix( dphi , F )` gives $\mathbf{B}_{\mathrm{L}}$,
  `getBNLmatrix( dphi )` gives $\mathbf{B}_{\mathrm{NL}}$ (rows ordered per
  displacement component: $u_{,X}, u_{,Y}[, u_{,Z}], v_{,X}, \ldots$), and
  `stress2matrix( stress )` gives $\mathbf{T}$.
- `getULBmatrix( dphi )` is the small-strain B-matrix, evaluated with the
  shape-function derivatives of the configuration at the start of the step.

### Material history

The element stores no history itself. `MaterialManager` keeps one material
object per integration point, selected by the order of the calls to
`self.mat.getStress` after `element.mat.reset()`; every hook calls it once
per integration point.

### Pitfalls

- `getDissipation` sets `self.kin.dgdstrain = zeros( 3 )` and
  `self.kin.g = 0.0` after the call to the material, so the dissipation of
  the material is discarded, and in 3D `dot( B.transpose() ,
  self.kin.dgdstrain )` fails because `B` has six rows.
- The UL branch (`getULTangentStiffness`, `getULInternalForce`) uses
  `curCrds = elemdat.coords + reshape( state0 , ... )` with
  `state0 = elemdat.state - elemdat.Dstate`, the configuration at the start
  of the step, and the material stress from the total Green–Lagrange strain
  without push-forward. In a finite-difference check with a random
  displacement state, the UL tangent differs from the derivative of the UL
  internal force by 10–25 %; a rotated
  element gives UL forces that do not rotate with it. See the warning in
  [Parameters](#finitestraincontinuum-parameters).

### Using the element as a base class

No class in PyFEM derives from `FiniteStrainContinuum`. A material that
needs the deformation gradient (for example a hyperelastic model in terms
of $\mathbf{F}$) can read `deformation.F` from the `Kinematics` object; see
[developing elements](../develop/elements_dev.md) and
[developing material models](../develop/materials_dev.md).

## See also

- [SmallStrainContinuum](smallstraincontinuum.md): the geometrically linear
  version of this element.
- [FiniteStrainAxiSym](finitestrainaxisym.md): the axisymmetric version.
- [NonlinearSolver](../solvers/NonlinearSolver.md),
  [ExplicitSolver](../solvers/ExplicitSolver.md).
- [Materials overview](../materials/overview.md).
- [Elements overview](overview.md).
- [Developing elements](../develop/elements_dev.md).

### Textbook

- Section 3.3, pp. 85–91: stress and deformation measures in continua.
- Section 3.4, pp. 91–100: geometrically non-linear formulation of
  continuum elements.
- Section 3.6, pp. 103–110: the PyFEM implementation; the cantilever example
  on pp. 103–105.
- Section 5.3, pp. 149–152: explicit solver and the stress wave example.
- Sections 5.1–5.3, pp. 143–152: mass matrix and explicit dynamics.
- Section 7.8, pp. 271–277: volumetric locking.
