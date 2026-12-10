# SmallStrainContinuum

`SmallStrainContinuum` is the standard displacement-based isoparametric
continuum element for small displacements and small strains. It is the
element of choice for linear-elastic analyses and for analyses with
non-linear material models (plasticity, damage, visco-elasticity, ...) when
geometric non-linearity can be neglected. This element is described in
Section 2.2 (pp. 33–38) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012);
Section 2.6 (pp. 53–62) presents the PyFEM code and the patch tests that use
this element.

The dimension follows from the mesh: in a 2D mesh the element has the
degrees of freedom `u` and `v` per node, in a 3D mesh `u`, `v` and `w`. The
shape of the element (triangle, quadrilateral, tetrahedron, hexahedron, ...)
follows from the number of nodes. For large displacements or rotations, use
[FiniteStrainContinuum](finitestraincontinuum.md); for axisymmetric bodies,
use [SmallStrainAxiSym](smallstrainaxisym.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

### Kinematics

Displacements and strains are assumed to be small, so that the strain is the
symmetric part of the displacement gradient. The element stores the strain
in Voigt notation with engineering shear strains. In 3D:

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \varepsilon_{zz},\
\gamma_{yz},\ \gamma_{xz},\ \gamma_{xy} \right]^{\mathrm{T}} ,
\qquad
\gamma_{xy} = \frac{\partial u}{\partial y} + \frac{\partial v}{\partial x} ,
```

and similarly for $\gamma_{yz}$ and $\gamma_{xz}$. The stress vector
$\boldsymbol{\sigma}$ has the same order. In 2D, the element provides three
components:

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \gamma_{xy} \right]^{\mathrm{T}} .
```

The element does not make a plane stress or plane strain assumption itself:
the material model does (for example
[PlaneStress](../materials/planestress.md) or
[PlaneStrain](../materials/planestrain.md)). All 2D quantities are per unit
thickness; there is no thickness parameter.

### Governing equations

The element discretises the principle of virtual work (Section 2.1 of the
book) for a body $V$ in static equilibrium:

```{math}
\int_V \delta\boldsymbol{\varepsilon}^{\mathrm{T}} \boldsymbol{\sigma}\,
\mathrm{d}V =
\int_V \delta\mathbf{u}^{\mathrm{T}} \rho\,\mathbf{g}\,\mathrm{d}V +
\int_S \delta\mathbf{u}^{\mathrm{T}} \mathbf{t}\,\mathrm{d}S ,
```

with the inertia term $-\int_V \delta\mathbf{u}^{\mathrm{T}} \rho\,
\ddot{\mathbf{u}}\,\mathrm{d}V$ added on the right-hand side in a dynamic
analysis (Sections 5.1–5.3 of the book). The stress follows from the
material model, $\boldsymbol{\sigma} = \boldsymbol{\sigma}(\boldsymbol{\varepsilon},
\ldots)$, with the tangent $\mathbf{D} = \partial \boldsymbol{\sigma} /
\partial \boldsymbol{\varepsilon}$. Body forces and surface tractions are
not computed by this element; nodal forces are given in the mesh file.

(smallstraincontinuum-discretisation)=
### Discretisation

The displacement field is interpolated with the isoparametric shape
functions $h_i$ of the element, $\mathbf{u} = \mathbf{N}\,\mathbf{a}$, where
$\mathbf{a}$ contains the nodal displacements in the order
$[u_1, v_1, u_2, v_2, \ldots]$ (2D) or $[u_1, v_1, w_1, u_2, \ldots]$ (3D).
The strain is $\boldsymbol{\varepsilon} = \mathbf{B}\,\mathbf{a}$, with, in
2D, for node $i$:

```{math}
\mathbf{B}_i =
\begin{bmatrix}
\partial h_i/\partial x & 0 \\
0 & \partial h_i/\partial y \\
\partial h_i/\partial y & \partial h_i/\partial x
\end{bmatrix} ,
```

and in 3D:

```{math}
\mathbf{B}_i =
\begin{bmatrix}
\partial h_i/\partial x & 0 & 0 \\
0 & \partial h_i/\partial y & 0 \\
0 & 0 & \partial h_i/\partial z \\
0 & \partial h_i/\partial z & \partial h_i/\partial y \\
\partial h_i/\partial z & 0 & \partial h_i/\partial x \\
\partial h_i/\partial y & \partial h_i/\partial x & 0
\end{bmatrix} .
```

The internal force vector, the tangent stiffness matrix and the consistent
mass matrix are evaluated by Gauss integration over the integration points
$k$ with weights $w_k$ (the weight of the parent element times
$|\det\mathbf{J}|$):

```{math}
\mathbf{f}_{\mathrm{int}} = \sum_k \mathbf{B}^{\mathrm{T}}
\boldsymbol{\sigma}\, w_k ,
\qquad
\mathbf{K} = \sum_k \mathbf{B}^{\mathrm{T}} \mathbf{D}\, \mathbf{B}\, w_k ,
\qquad
\mathbf{M} = \sum_k \rho\, \mathbf{N}^{\mathrm{T}} \mathbf{N}\, w_k .
```

Because $\mathbf{B}$ does not depend on the displacements, $\mathbf{K}$ is
the exact linearisation of $\mathbf{f}_{\mathrm{int}}$ when $\mathbf{D}$ is
the consistent tangent of the material; this is what the incremental-iterative
solvers of Section 2.4 (pp. 41–50) of the book need. A finite-difference
check of $\mathbf{K}$ against $\mathbf{f}_{\mathrm{int}}$ with a linear
material agrees to round-off. The lumped mass vector is the row sum of
$\mathbf{M}$.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain and stress components | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v` | 3: $xx$, $yy$, $xy$ | from the material, for example `S11`, `S22`, `S12` |
| 3D | `u`, `v`, `w` | 6: $xx$, $yy$, $zz$, $yz$, $xz$, $xy$ | from the material, for example `S11`, `S22`, `S33`, `S23`, `S13`, `S12` |

The dimension is the rank of the mesh (the number of coordinates per node).
A 1D mesh is not supported.

### Element shapes and integration

The shape follows from the dimension and the number of nodes, and the
element uses the default Gauss rule of `getElemShapeData`:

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

There is no reduced or selective integration and no other measure against
volumetric locking (Section 7.8 of the book). Known issues of the shape
functions:

- An 18-node wedge (`Prism18`) stops with `Element type not known`, because
  the integration rule for this shape is not found.
- The default integration weights of `Pyramid5` add up to 4.74; check
  results for this shape on a reference pyramid before using them.

### Element computations

- **Stiffness and internal force.** At every integration point the element
  computes the total strain $\mathbf{B}\,\mathbf{a}$ and the strain
  increment $\mathbf{B}\,\Delta\mathbf{a}$ since the last converged step,
  calls the material, and adds $\mathbf{B}^{\mathrm{T}}\mathbf{D}\mathbf{B}$
  and $\mathbf{B}^{\mathrm{T}}\boldsymbol{\sigma}$ to the element matrices.
  Both total-strain and incremental material models can therefore be used.
- **External force.** Not computed by the element. Loads are nodal forces in
  the mesh file or prescribed displacements.
- **Mass.** The consistent mass matrix $\mathbf{M}$ and the lumped mass
  vector (row sums of $\mathbf{M}$) are computed with the density `rho` of
  the material block. They are used by mass-dependent solvers such as
  [ExplicitSolver](../solvers/ExplicitSolver.md) (lumped) and
  [DynEigSolver](../solvers/DynEigSolver.md) (consistent).
- **Dissipation.** The element has a `getDissipation` method, so it can be
  used with [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md),
  for example together with [Interface](interface.md) elements. Its
  contribution is always zero: the element overwrites the dissipation
  computed by the material with zero. In a 3D mesh, this method stops with a
  `ValueError` (see [Developer notes](#smallstraincontinuum-developer-notes)), so
  `DissipatedEnergySolver` cannot be used with 3D `SmallStrainContinuum`
  elements.
- **Output.** The stress components (more precisely, the output of the
  material, `outLabels` and `outData`) of every integration point are added
  to all nodes of the element; the nodal value is the average over all
  integration points of all elements connected to the node. The labels
  depend on the material model.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"SmallStrainContinuum"`. |
| `material` | Material model of the element group. | Block | Required; see [Material](#smallstraincontinuum-material). |

The element has no other parameters. The name of the element group (for
example `ContElem`) is free, but it must be the name used in the
`<Elements>` block of the mesh file.

(smallstraincontinuum-material)=
### Material

The `material` block contains the `type` of the material model and its
parameters; see the [materials overview](../materials/overview.md) and the
page of the material. The material must work with the number of strain
components of the mesh: 3 in 2D (for example `PlaneStress`, `PlaneStrain`,
`PlaneStrainDamage`) and 6 in 3D (for example `Isotropic`). Some material
models accept both.

The element itself reads one key from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, in consistent units. | Float | Required only for analyses that need the mass matrix (for example `ExplicitSolver`, `DynEigSolver`); a missing value then gives an `AttributeError`. |

## Examples

### Example 1: patch test in 2D

The patch tests of Section 2.6 of the book use a linear-elastic plane stress
material. From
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

The group name `ContElem` matches the element lines of the mesh file
`PatchTest4.dat`, for example `1 "ContElem" 0 1 5 14;`. The same element
group is used with three-node triangles
([`examples/ch02/PatchTest3.pro`](../../examples/ch02/PatchTest3.pro)),
eight-node quadrilaterals
([`examples/ch02/PatchTest8.pro`](../../examples/ch02/PatchTest8.pro)) and
nine-node quadrilaterals
([`examples/ch02/PatchTest9.pro`](../../examples/ch02/PatchTest9.pro)).

### Example 2: patch test in 3D

In a 3D mesh, the same element type becomes a solid element with the
degrees of freedom `u`, `v` and `w`; the material must be a 3D model. From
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

### Example 3: plasticity

With a non-linear material, the element is used with a non-linear solver.
From
[`examples/materials/plasticity/dogbone.pro`](../../examples/materials/plasticity/dogbone.pro),
a 2D dog-bone specimen with kinematic hardening plasticity under cyclic
loading:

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

See [IsotropicKinematicHardening](../materials/isokinematichardening.md) for
the material parameters.

### Example 4: eigenfrequencies with a mass density

For analyses that need the mass matrix, the material block contains the
density `rho`. From
[`examples/rom/clamped_beam.pro`](../../examples/rom/clamped_beam.pro),
where [DynEigSolver](../solvers/DynEigSolver.md) computes the
eigenfrequencies of a clamped beam:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 100.0;
    nu   = 0.3;
    rho  = 1.0;
  };
};
```

### Example 5: coupling with interface elements

Continuum elements are often combined with other element groups in one mesh.
From [`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro), a
peel test where two layers of continuum elements are connected by
[Interface](interface.md) elements with a cohesive law, solved with
[DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md):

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

InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "PowerLawModeI";

    Tult = 1.0;
    Gc   = 0.1;
  };
};
```

### Additional examples

- Patch tests with other solvers and output:
  [`examples/solver/multisolver/multisolver_test01.pro`](../../examples/solver/multisolver/multisolver_test01.pro).
- Interface elements and cohesive laws:
  [`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro),
  [`examples/ch13/PeelTest80.pro`](../../examples/ch13/PeelTest80.pro),
  [`examples/ch13/PeelTest100.pro`](../../examples/ch13/PeelTest100.pro),
  [`examples/ch13/PeelTest60pres.pro`](../../examples/ch13/PeelTest60pres.pro),
  [`examples/ch13/TractionOscillations.pro`](../../examples/ch13/TractionOscillations.pro),
  [`examples/elements/interface/PeelTest.pro`](../../examples/elements/interface/PeelTest.pro).
- Material models:
  [`examples/materials/viscoelasticity/creep_test.pro`](../../examples/materials/viscoelasticity/creep_test.pro),
  [`examples/materials/viscoelasticity/strain_step.pro`](../../examples/materials/viscoelasticity/strain_step.pro),
  [`examples/materials/viscoplasticity/bar_tension_dispcontrol.pro`](../../examples/materials/viscoplasticity/bar_tension_dispcontrol.pro),
  [`examples/materials/viscoplasticity/bar_tension_forcecontrol.pro`](../../examples/materials/viscoplasticity/bar_tension_forcecontrol.pro),
  [`examples/materials/crystal/simple_tension.pro`](../../examples/materials/crystal/simple_tension.pro),
  [`examples/materials/crystal/oriented_shear.pro`](../../examples/materials/crystal/oriented_shear.pro),
  [`examples/materials/crystal/minimal_single_slip.pro`](../../examples/materials/crystal/minimal_single_slip.pro).
- Multiscale (FE²) and representative volume elements:
  [`examples/materials/micromodel/macro_bending.pro`](../../examples/materials/micromodel/macro_bending.pro),
  [`examples/materials/micromodel/micro_rve.pro`](../../examples/materials/micromodel/micro_rve.pro),
  [`examples/models/rve/rve_test01.pro`](../../examples/models/rve/rve_test01.pro),
  [`examples/models/rve/composite/twofibres.pro`](../../examples/models/rve/composite/twofibres.pro).
- 3D meshes from Gmsh and contact:
  [`examples/gmsh/twist.pro`](../../examples/gmsh/twist.pro),
  [`examples/gmsh/two_fibres.pro`](../../examples/gmsh/two_fibres.pro),
  [`examples/contact/contact_test3D_01.pro`](../../examples/contact/contact_test3D_01.pro).
- Reduced-order modelling:
  [`examples/rom/clamped_beam_FOM.pro`](../../examples/rom/clamped_beam_FOM.pro),
  [`examples/rom/clamped_beam_ROM.pro`](../../examples/rom/clamped_beam_ROM.pro).

(smallstraincontinuum-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/elements/SmallStrainContinuum.py`, class
  {py:class}`pyfem.elements.SmallStrainContinuum.SmallStrainContinuum`,
  derived from {py:class}`pyfem.elements.Element.Element`.
- Helpers: `getElemShapeData` in `pyfem/util/shapeFunctions.py` (shapes and
  integration points), {py:class}`pyfem.util.kinematics.Kinematics` (the
  strain container passed to the material) and
  {py:class}`pyfem.materials.MaterialManager.MaterialManager` (created by
  `Element.__init__` from the `material` block, available as `self.mat`).

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | Fills `elemdat.stiff` and `elemdat.fint`; writes nodal output. |
| `getInternalForce` | yes | Fills `elemdat.fint`; writes nodal output. |
| `getExternalForce` | no | |
| `getMassMatrix` | yes | Fills `elemdat.mass` and `elemdat.lumped`; reads `elemdat.matprops.rho`. |
| `getDissipation` | yes | Contribution is zero; fails in 3D (see below). |
| `commit` | inherited | No-op of `Element`. |

### Kinematics and B-matrix

The constructor sets `self.dofTypes`, `self.nstr` (3 or 6) and one
`Kinematics(rank, nstr)` object `self.kin`, which is reused for all
integration points. Per integration point the element sets only
`self.kin.strain = b @ elemdat.state` and
`self.kin.dstrain = b @ elemdat.Dstate`; the attributes `F` and `E` of the
`Kinematics` object keep their initial value (zero matrices), so a material
that needs the deformation gradient cannot be used with this element.
`getBmatrix( dhdx )` builds the matrix of the section
[Discretisation](#smallstraincontinuum-discretisation); `getNmatrix( h )` builds $\mathbf{N}$
for the mass matrix.

### Material history

The element does not store history itself. `MaterialManager` keeps one
material object per integration point, selected by the order of the calls
to `self.mat.getStress`; the assembly routines call `element.mat.reset()`
before every element. Every hook must therefore call `getStress` exactly
once per integration point, in the order of `getElemShapeData`. History is
committed by `Element.commitHistory`, which calls
`self.mat.commitHistory()`.

### Pitfalls

- `getDissipation` calls the material and then overwrites the result:

  ```python
  self.kin.dgdstrain = np.zeros( 3 )
  self.kin.g = 0.0
  ```

  The dissipation of the material (`g`, `dgdstrain`) is therefore never
  used, and in 3D `b.T @ self.kin.dgdstrain` fails because `b` has six rows.
- The nodal output arrays are cleared by every assembly routine
  (`globdat.resetNodalOutput()`), so the output written to file is that of
  the last assembly before the output module runs.

### Using the element as a base class

No class in PyFEM derives from `SmallStrainContinuum`; the thermo-mechanical
elements, for example, derive directly from `Element`. A derived element can
reuse `getBmatrix` and `getNmatrix` and override the hooks; see
[developing elements](../develop/elements_dev.md) for the general procedure.

## See also

- [FiniteStrainContinuum](finitestraincontinuum.md): the geometrically
  non-linear version of this element.
- [SmallStrainAxiSym](smallstrainaxisym.md): the axisymmetric version.
- [Interface](interface.md): interface elements between continuum elements.
- [Materials overview](../materials/overview.md).
- [Elements overview](overview.md).
- [Developing elements](../develop/elements_dev.md).

### Textbook

- Section 2.1, pp. 31–33: equilibrium and virtual work.
- Section 2.2, pp. 33–38: spatial discretisation, B-matrix, stiffness matrix
  and internal force.
- Section 2.4, pp. 41–50: incremental-iterative analysis.
- Section 2.6, pp. 53–62: the PyFEM implementation and the patch tests.
- Sections 5.1–5.3, pp. 143–152: mass matrix and explicit dynamics.
- Section 7.8, pp. 271–277: volumetric locking.
