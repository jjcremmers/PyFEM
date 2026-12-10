# Beam3D

The `Beam3D` element is a straight two-node beam element in three
dimensions for large displacements and large rotations. It accounts for
axial deformation, transverse shear, bending about two axes and torsion. The
mesh must be three-dimensional (three coordinates per node), and every node
has six degrees of freedom: the displacements `u`, `v`, `w` and the rotations
`rx`, `ry`, `rz`, all in global axes. The section is described by six
stiffnesses (or a $6 \times 6$ section matrix) and the material is linear
elastic: the element has no `material` block.

For beams in a plane, see [KirchhoffBeam](kirchhoffbeam.md),
[TimoshenkoBeam](timoshenkobeam.md), [BeamLin](beamlin.md) and
[BeamNL](beamnl.md). All structural elements are listed in the
[elements overview](overview.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

Beams are the subject of Chapter 9 of *Non-Linear Finite Element Analysis of
Solids and Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd
edition, 2012). Section 9.5 (pp. 333–341) of the book treats a
three-dimensional beam element, but as an isoparametric degenerate continuum
element. `Beam3D` uses a different formulation: the geometrically exact rod
model of Simo, with the rotation of the cross-section updated by the
exponential map at every integration point (Simo, 1985; Simo and Vu-Quoc,
1986). The equations below are those of the code.

% TODO book reference: section, pages and equations of Chapter 9 that treat
% the parametrisation of finite rotations in 3D (Rodrigues formula), if any

### Kinematics

The element has a local triad $(\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3)$
that is built once from the initial coordinates and then kept fixed. The axis
$\mathbf{e}_3$ points from node 1 to node 2; $\mathbf{e}_1$ (the local $x$
axis) and $\mathbf{e}_2 = \mathbf{e}_3 \times \mathbf{e}_1$ (the local $y$
axis) span the cross-section (see [Local axes](#beam3d-local-axes)). All
quantities below are components in this triad.

Let $s \in [0, L]$ be the arc length along the initial axis. The position of
the axis is $\boldsymbol{\varphi}(s) = \boldsymbol{\varphi}_0(s) +
\mathbf{u}(s)$, with $\boldsymbol{\varphi}_0' = \mathbf{e}_3$, so that

```{math}
\boldsymbol{\varphi}' = \mathbf{e}_3 + \mathbf{u}' .
```

The orientation of the cross-section is the rotation matrix
$\boldsymbol{\Lambda}$, which maps the initial triad to the current one.
Within a load step, it is updated with the incremental rotation vector
$\boldsymbol{\theta}$:

```{math}
\boldsymbol{\Lambda} = \exp(\hat{\boldsymbol{\theta}})\,\boldsymbol{\Lambda}_n ,
\qquad
\exp(\hat{\boldsymbol{\theta}}) = \mathbf{I}
  + \frac{\sin\theta}{\theta}\,\hat{\boldsymbol{\theta}}
  + \frac{1-\cos\theta}{\theta^2}\,\hat{\boldsymbol{\theta}}^2 ,
```

where $\theta = |\boldsymbol{\theta}|$, $\hat{\boldsymbol{\theta}}$ is the
skew-symmetric matrix with $\hat{\boldsymbol{\theta}}\,\mathbf{a} =
\boldsymbol{\theta} \times \mathbf{a}$, and $\boldsymbol{\Lambda}_n$ is the
rotation at the end of the previous step. The spatial curvature
$\boldsymbol{\omega}$ is updated in the same way,

```{math}
\boldsymbol{\omega} = \exp(\hat{\boldsymbol{\theta}})
  \left( \boldsymbol{\omega}_n + \frac{\sin\theta}{\theta}\,\boldsymbol{\theta}'
  + \frac{1-\cos\theta}{\theta^2}\,\boldsymbol{\theta}' \times \boldsymbol{\theta}
  + \frac{\theta-\sin\theta}{\theta^3}\,
    (\boldsymbol{\theta}\cdot\boldsymbol{\theta}')\,\boldsymbol{\theta} \right) .
```

The material strain measures are the axial and shear strains
$\boldsymbol{\Gamma}$ and the curvatures $\mathbf{K}$:

```{math}
\boldsymbol{\Gamma} = \boldsymbol{\Lambda}^{\mathrm{T}}\boldsymbol{\varphi}'
  - \mathbf{e}_3 ,
\qquad
\mathbf{K} = \boldsymbol{\Lambda}^{\mathrm{T}}\boldsymbol{\omega} .
```

$\Gamma_1$ and $\Gamma_2$ are the shear strains in the local $x$ and $y$
directions and $\Gamma_3$ is the axial strain; $K_1$ and $K_2$ are the
bending curvatures about the local $x$ and $y$ axes and $K_3$ is the twist.

### Section law

The section resultants follow from a constant section stiffness matrix
$\mathbf{C}$, ordered as $[\Gamma_1, \Gamma_2, \Gamma_3, K_1, K_2, K_3]$:

```{math}
\begin{bmatrix} \mathbf{N} \\ \mathbf{M} \end{bmatrix}
= \begin{bmatrix} \mathbf{C}_{\Gamma} & \mathbf{0} \\
                  \mathbf{0} & \mathbf{C}_{K} \end{bmatrix}
\begin{bmatrix} \boldsymbol{\Gamma} \\ \mathbf{K} \end{bmatrix},
\qquad
\mathbf{C} = \mathrm{diag}\left( GA_y,\, GA_z,\, EA,\, EI_y,\, EI_z,\, GJ
\right)
```

for the scalar input. The spatial resultants are $\mathbf{n} =
\boldsymbol{\Lambda}\mathbf{N}$ and $\mathbf{m} =
\boldsymbol{\Lambda}\mathbf{M}$. With `sectionStiffness`, the two
$3 \times 3$ blocks $\mathbf{C}_{\Gamma}$ and $\mathbf{C}_{K}$ may be full,
but the blocks that couple $\boldsymbol{\Gamma}$ and $\mathbf{K}$ must be
zero (see
[Element shapes and integration](#beam3d-element-shapes-and-integration)).

### Governing equations

The internal virtual work of the beam is

```{math}
\delta W_{\mathrm{int}} = \int_0^L \left[ \mathbf{n} \cdot
  \left( \delta\mathbf{u}' - \delta\boldsymbol{\theta} \times
  \boldsymbol{\varphi}' \right)
  + \mathbf{m} \cdot \delta\boldsymbol{\theta}' \right] \mathrm{d}s ,
```

with $\delta\boldsymbol{\theta}$ the variation of the rotation, and it must
equal the virtual work of the nodal forces and moments.

(beam3d-discretisation)=
### Discretisation

The displacements and the incremental rotations are interpolated linearly,
$\mathbf{u} = \sum_a N_a \mathbf{u}_a$ and $\boldsymbol{\theta} = \sum_a N_a
\Delta\boldsymbol{\theta}_a$, with $N_{1,2} = \frac{1}{2}(1 \mp \xi)$ and
$N_a' = \mp 1/L$. The nodal internal force vector (forces and moments) is

```{math}
\mathbf{f}_a = \int_0^L \boldsymbol{\Xi}_a
  \begin{bmatrix} \mathbf{n} \\ \mathbf{m} \end{bmatrix} \mathrm{d}s ,
\qquad
\boldsymbol{\Xi}_a = \begin{bmatrix} N_a'\,\mathbf{I} & \mathbf{0} \\
  -N_a\,\hat{\boldsymbol{\varphi}}' & N_a'\,\mathbf{I} \end{bmatrix} .
```

The tangent stiffness matrix is the sum of a material and a geometric part:

```{math}
\mathbf{K}_{ab} = \int_0^L \boldsymbol{\Xi}_a\,\mathbf{c}\,
  \boldsymbol{\Xi}_b^{\mathrm{T}}\,\mathrm{d}s
  + \int_0^L \boldsymbol{\Psi}_a\,\mathbf{B}\,
  \boldsymbol{\Psi}_b^{\mathrm{T}}\,\mathrm{d}s ,
\qquad
\mathbf{c} = \boldsymbol{\Pi}\,\mathbf{C}\,\boldsymbol{\Pi}^{\mathrm{T}},
\quad
\boldsymbol{\Pi} = \begin{bmatrix} \boldsymbol{\Lambda} & \mathbf{0} \\
  \mathbf{0} & \boldsymbol{\Lambda} \end{bmatrix},
```

with

```{math}
\boldsymbol{\Psi}_a = \begin{bmatrix}
  N_a'\,\mathbf{I} & \mathbf{0} & \mathbf{0} \\
  \mathbf{0} & N_a'\,\mathbf{I} & N_a\,\mathbf{I} \end{bmatrix},
\qquad
\mathbf{B} = \begin{bmatrix}
  \mathbf{0} & \mathbf{0} & -\hat{\mathbf{n}} \\
  \mathbf{0} & \mathbf{0} & -\hat{\mathbf{m}} \\
  \hat{\mathbf{n}} & \mathbf{0} &
  \mathbf{n} \otimes \boldsymbol{\varphi}'
  - (\mathbf{n}\cdot\boldsymbol{\varphi}')\,\mathbf{I} \end{bmatrix} .
```

$\mathbf{B}$ is not symmetric, so the tangent stiffness matrix is in general
not symmetric. It is the linearisation with respect to superposed rotation
increments, not with respect to the additive rotation degrees of freedom; at
finite rotations it differs slightly from the derivative of the internal
force with respect to `rx`, `ry` and `rz`.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain components | Output labels |
| --- | --- | --- | --- |
| 3D, 2 nodes | `u`, `v`, `w`, `rx`, `ry`, `rz` | $\Gamma_1, \Gamma_2, \Gamma_3, K_1, K_2, K_3$ | none |

The degrees of freedom are global components. The element transforms them
to the local triad, computes the local force vector and stiffness matrix, and
transforms these back. The rotational degrees of freedom are the sums of the
rotation increments of all steps; for finite rotations about more than one
axis this sum is not the rotation vector of the total rotation, which is
stored inside the element.

(beam3d-local-axes)=
### Local axes

The local triad is built from the initial coordinates at the first call of
the element:

- $\mathbf{e}_3$ is the unit vector from node 1 to node 2;
- $\mathbf{e}_1$ is the vector `orientation`, normalised, minus its
  component along $\mathbf{e}_3$;
- $\mathbf{e}_2 = \mathbf{e}_3 \times \mathbf{e}_1$.

`orientation` must have three components, must be non-zero and must not be
parallel to the beam axis; otherwise the element stops with an error.
Without `orientation`, the global $z$ axis is used, or the global $x$ axis
when $|\mathbf{e}_3 \cdot \mathbf{e}_z| > 0.99$. For example, a beam along
the global $x$ axis without `orientation` has $\mathbf{e}_1 = \mathbf{e}_z$
and $\mathbf{e}_2 = -\mathbf{e}_y$.

The element stops with an error when the element length is zero or when the
nodal coordinates change after the triad has been built.

(beam3d-element-shapes-and-integration)=
### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 3D | 2 | straight line | 3: 1 for $\mathbf{C}_{\Gamma}$, 2 for $\mathbf{C}_{K}$ |

The element does its own integration and does not use
`pyfem/util/shapeFunctions.py`. It has three integration points:

- two Gauss points at $\xi = \pm 1/\sqrt{3}$, each with weight $L/2$, where
  only the curvature block $\mathbf{C}_{K}$ is evaluated (bending and
  torsion);
- one point at $\xi = 0$ with weight $L$, where only the block
  $\mathbf{C}_{\Gamma}$ is evaluated (shear and axial force). This reduced
  integration of the shear terms avoids shear locking.

Because each block is evaluated at different points, a coupling between
$\boldsymbol{\Gamma}$ and $\mathbf{K}$ in `sectionStiffness` cannot be
represented; the element stops with an error when one of the off-diagonal
$3 \times 3$ blocks has a norm larger than $10^{-12}$.

(beam3d-element-computations)=
### Element computations

- **Stiffness and internal force.** `getTangentStiffness` computes the
  internal force vector and the tangent stiffness matrix of
  [Discretisation](#beam3d-discretisation); `getInternalForce` computes only
  the internal force. The total displacements (`state`) give
  $\boldsymbol{\varphi}'$, the step increment of the rotations (`Dstate`)
  gives $\boldsymbol{\theta}$.
- **Rotation update.** The rotation $\boldsymbol{\Lambda}$ and the curvature
  $\boldsymbol{\omega}$ of each integration point are stored in the element.
  They are made the new reference $\boldsymbol{\Lambda}_n$,
  $\boldsymbol{\omega}_n$ in `commit`, at the end of a converged step.
- **External force.** The element has no `getExternalForce`; loads are nodal
  forces and moments in global axes, given in the mesh file.
- **Mass.** `getMassMatrix` gives a consistent mass matrix (see below) and,
  as lumped mass, the row sums of that matrix.
- **Dissipation.** Not available.
- **Output.** The element writes no stresses or section forces. The nodal
  internal forces (`fint`) and the reactions are available through the
  output modules.

The consistent mass matrix is the $12 \times 12$ matrix of a two-node
Euler–Bernoulli beam with rotary inertia: cubic interpolation for the
transverse displacements and bending rotations, linear interpolation for the
axial displacement and the twist, with mass per length $\mu$
(`massPerLength`) and the rotary inertias `rotaryInertia1`,
`rotaryInertia2` and `polarRotaryInertia`. The matrix is written for a local
frame whose *first* axis is the beam axis, but it is transformed with the
element triad, whose *third* axis is the beam axis. The linear "axial"
pattern is therefore applied to the local $x$ direction and the "torsion"
pattern to the rotation about the local $x$ axis. The total translational
mass $\mu L$ is correct, but the mass distribution is not consistent with
the stiffness of the element; check dynamic results with care. The row sums
used as lumped mass contain the coupling terms between displacements and
rotations, and can be negative for the rotational degrees of freedom.

## Parameters

All keys are element-level keys in the element group. The stiffness of the
section is given in one of three ways: with `E`, `G`, `A`, `Ix`, `Iy` and
`J`; with the stiffnesses `EA`, `GAy`, `GAz`, `EIy`, `EIz`, `GJ`; or with
`sectionStiffness`. Use consistent units.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"Beam3D"`. |
| `orientation` | Vector that defines the local $x$ axis. | Array | Optional; three components; default global $z$ (global $x$ for beams nearly parallel to $z$). |
| `E` | Young's modulus. | Float | Required without `sectionStiffness`, also when `EA` is given. |
| `G` | Shear modulus. | Float | Required without `sectionStiffness`, also when `GJ` is given. |
| `A` | Cross-sectional area. | Float | Required without `sectionStiffness`; also for the mass, see `massPerLength`. |
| `Ix` | Second moment of area for bending about the local $y$ axis ($K_2$). | Float | Required unless `EIz` or `sectionStiffness` is given; also for the mass, see `rotaryInertia1`. |
| `Iy` | Second moment of area for bending about the local $x$ axis ($K_1$). | Float | Required unless `EIy` or `sectionStiffness` is given; also for the mass, see `rotaryInertia2`. |
| `J` | Torsion constant. | Float | Required without `sectionStiffness`, also when `GJ` is given; also for the mass, see `polarRotaryInertia`. |
| `EA` | Axial stiffness, $C_{33}$. | Float | Optional; default `E*A`. |
| `GAy` | Shear stiffness for $\Gamma_1$ (local $x$), $C_{11}$. | Float | Optional; default `ky*G*A`. |
| `GAz` | Shear stiffness for $\Gamma_2$ (local $y$), $C_{22}$. | Float | Optional; default `kz*G*A`. |
| `ky`, `kz` | Shear correction factors for `GAy` and `GAz`. | Float | Optional; default 5/6; not used when `GAy` or `GAz` is given. |
| `EIy` | Bending stiffness about the local $x$ axis, $C_{44}$. | Float | Optional; default `E*Iy`. |
| `EIz` | Bending stiffness about the local $y$ axis, $C_{55}$. | Float | Optional; default `E*Ix`. |
| `GJ` | Torsional stiffness, $C_{66}$. | Float | Optional; default `G*J`. |
| `sectionStiffness` | Section matrix $\mathbf{C}$, ordered $[\Gamma_1, \Gamma_2, \Gamma_3, K_1, K_2, K_3]$: 36 values row by row, or a list of six rows of six values. | Array | Optional; when given, all stiffness keys above are ignored; the blocks that couple $\boldsymbol{\Gamma}$ and $\mathbf{K}$ must be zero. |
| `rho` | Density. | Float | Required unless all four inertia keys below are given. |
| `massPerLength`, `rhoA` | Mass per unit length $\mu$. | Float | Optional; default `rho*A`; `massPerLength` wins; `rhoA` is used only when `rho` and `A` are also given; must be positive. |
| `rotaryInertia1`, `rhoIx` | Rotary inertia used with `Ix`. | Float | Optional; default `rho*Ix`; `rotaryInertia1` wins; `rhoIx` is used only when `rho` and `Ix` are also given; must be non-negative. |
| `rotaryInertia2`, `rhoIy` | Rotary inertia used with `Iy`. | Float | Optional; default `rho*Iy`; `rotaryInertia2` wins; `rhoIy` is used only when `rho` and `Iy` are also given; must be non-negative. |
| `polarRotaryInertia`, `rhoJ` | Polar rotary inertia. | Float | Optional; default `rho*J`; `polarRotaryInertia` wins; `rhoJ` is used only when `rho` and `J` are also given; must be non-negative. |

The mass properties are computed in the constructor, also in a static
analysis. Therefore `rho` (or the four keys `massPerLength`,
`rotaryInertia1`, `rotaryInertia2` and `polarRotaryInertia`) is always
required, and `massPerLength` (or `rho*A`) must be positive.

The defaults of `EA` and `GJ` are evaluated also when these keys are given,
so `E`, `A`, `G` and `J` are required whenever `sectionStiffness` is absent.
In the same way, `rhoA`, `rhoIx`, `rhoIy` and `rhoJ` do not replace `rho`
and the section properties.

## Examples

All examples are in `examples/elements/beam/beam3D/`, with a `README.md`
that describes them. They use the scalar section input. No example uses `sectionStiffness`, the
explicit stiffnesses or the explicit mass keys.

### Example 1: cantilever under a tip force

A cantilever of length 5 along the global $x$ axis, with five elements, is
clamped at node 0 and loaded by a force in the $y$ direction at node 5.
With ten load steps of the `NonlinearSolver`, the tip rotates about 1.3 rad,
so the example shows the large-rotation behaviour. The element group
`BeamElem` must have the same name as the group in the `<Elements>` block of
the mesh file `cantilever_bending.dat`.

```text
BeamElem =
{
  type = "Beam3D";

  E   = 2.10e5;
  G   = 8.00e4;
  A   = 1.00e-2;
  Ix  = 1.00e-4;
  Iy  = 1.00e-4;
  J   = 2.00e-4;
  rho = 7.85e-9;
};
```

Source:
[`examples/elements/beam/beam3D/cantilever_bending.pro`](../../examples/elements/beam/beam3D/cantilever_bending.pro).

### Example 2: torsion with a given orientation

A two-element cantilever along the global $x$ axis is twisted by a
prescribed rotation `rx` at the free end. The local $x$ axis is set with
`orientation`; here it equals the default.

```text
BeamElem =
{
  type = "Beam3D";

  E   = 2.10e5;
  G   = 8.00e4;
  A   = 1.00e-2;
  Ix  = 1.00e-4;
  Iy  = 1.00e-4;
  J   = 2.00e-4;
  rho = 7.85e-9;
  orientation = [ 0.0 , 0.0 , 1.0 ];
};
```

The reaction moment at the clamped node is $GJ\,\varphi/L$, with $\varphi$
the total twist and $L = 2$ the length of the cantilever.

Source:
[`examples/elements/beam/beam3D/cantilever_torsion.pro`](../../examples/elements/beam/beam3D/cantilever_torsion.pro).

### Example 3: section stiffness matrix

This is an illustration; no input file in `examples/` uses
`sectionStiffness`. It gives the same section as Example 1
($GA_y = GA_z = \frac{5}{6}GA$, $EA$, $EI_y = EI_z$, $GJ$) as a matrix, and
the mass properties explicitly, so that `E`, `G`, `A`, `Ix`, `Iy`, `J` and
`rho` are not needed. With the mesh of Example 1 it gives the same results.

```text
BeamElem =
{
  type = "Beam3D";

  orientation      = [ 0.0, 0.0, 1.0 ];
  sectionStiffness = [ 6.67e2, 0.0,    0.0,    0.0,  0.0,  0.0,
                       0.0,    6.67e2, 0.0,    0.0,  0.0,  0.0,
                       0.0,    0.0,    2.10e3, 0.0,  0.0,  0.0,
                       0.0,    0.0,    0.0,    21.0, 0.0,  0.0,
                       0.0,    0.0,    0.0,    0.0,  21.0, 0.0,
                       0.0,    0.0,    0.0,    0.0,  0.0,  16.0 ];

  massPerLength      = 7.85e-11;
  rotaryInertia1     = 7.85e-13;
  rotaryInertia2     = 7.85e-13;
  polarRotaryInertia = 1.57e-12;
};
```

### Additional examples

- [`cantilever_axial.pro`](../../examples/elements/beam/beam3D/cantilever_axial.pro):
  two-element cantilever along $x$ with a prescribed axial displacement.
- [`vertical_member.pro`](../../examples/elements/beam/beam3D/vertical_member.pro):
  two-element member along the global $z$ axis with a prescribed axial
  shortening; without `orientation`, the local $x$ axis is the global $x$
  axis.
- [`deployable_ring.pro`](../../examples/elements/beam/beam3D/deployable_ring.pro):
  a closed ring of 48 elements loaded by a nodal moment, solved with the
  `RiksSolver`; inspired by Goto et al. (1992). See the remark on
  `RiksSolver` in [Rotation update](#beam3d-rotation-update).

## Developer notes

### Source and classes

- `pyfem/elements/Beam3D.py`: class `Beam3D`, derived from `Element`
  (`pyfem/elements/Element.py`), and the helper classes `ShapeFunc` (shape
  functions, derivatives and weight of one integration point) and
  `Kinematic` (a plain container for the kinematic quantities).
- `pyfem/elements/BeamUtil.py`: class `BeamRotation` (rotation and curvature
  update and storage per integration point) and the functions `glob2loc` and
  `loc2glob`, which transform 12-vectors and $12 \times 12$ matrices between
  the global axes and the element triad.
- `pyfem/util/utilFunctions.py`: `array2tensor`, `tensor2array` and the
  series expansions `sintot`, `costot2`, `sintot3` of $\sin\theta/\theta$,
  $(1-\cos\theta)/\theta^2$ and $(\theta-\sin\theta)/\theta^3$.
- API reference: {py:class}`pyfem.elements.Beam3D.Beam3D`,
  {py:class}`pyfem.elements.BeamUtil.BeamRotation`.

### Assembly hooks

`Beam3D` implements `getTangentStiffness`, `getInternalForce`,
`getMassMatrix` and `commit`. It has no `getExternalForce` and no
`getDissipation`, and no `material` block, so `self.mat` does not exist.
`self.family = "BEAM"` makes `MeshWriter` write the element as a line.

### Construction and reference geometry

The constructor reads the keys (`buildSectionStiffness`,
`buildMassProperties`), stores the blocks `sectionStiffnessReduced`
($\mathbf{C}_{\Gamma}$) and `sectionStiffnessCurvature` ($\mathbf{C}_{K}$),
creates the three `ShapeFunc` objects and a `BeamRotation(3)`. The nodal
coordinates are not known in the constructor: `ensureReferenceGeometry` is
called at the start of every hook; the first call builds the triad
`self.trans` (rows $\mathbf{e}_1$, $\mathbf{e}_2$, $\mathbf{e}_3$), the
length, the shape-function derivatives and the weights; later calls check
that the coordinates have not changed.

### Kinematics per integration point

`glob2loc` returns a `Kinematic` object with the local total displacements
`kin.disp` (from `elemdat.state`) and the local step increments `kin.ddis`
(from `elemdat.Dstate`). `updateKinematics` computes $\boldsymbol{\theta}$,
$\boldsymbol{\theta}'$ and $\boldsymbol{\varphi}'$ (`kin.dphi`), calls
`BeamRotation.update`, which sets `kin.lambda_` and `kin.kappa`
($\mathbf{K}$), and computes `kin.gamma` ($\boldsymbol{\Gamma}$).
`getNMspat` and `getCspat` give the spatial resultants and section matrix
for the block that belongs to the point (`shp.reduced`); `getXi`, `getPsi`
and `getGeomStiff` give $\boldsymbol{\Xi}_a$, $\boldsymbol{\Psi}_a$ and
$\mathbf{B}$.

(beam3d-rotation-update)=
### Rotation update

`BeamRotation` stores `lamOld`, `lamNew` ($3 \times 3$ per point) and
`omeOld`, `omeNew` (spatial curvature per point). `update` computes the new
values from `lamOld` and `omeOld`; `commit` copies the new values to the old
ones. `Beam3D.commit` calls it; it is called by `Assembly.commit`, which
`LinearSolver`, `NonlinearSolver` and `StaggeredSolver` call after a
converged step. Two consequences:

- the rotation increment is taken from `Dstate`, so a solver must reset
  `Dstate` at the start of every step, as `NonlinearSolver` does;
- `RiksSolver` does not call `Assembly.commit`. With this solver
  `lamOld` stays the identity, and from the second step on the rotation is
  computed from the increment of the current step only. This affects
  `deployable_ring.pro`.

### Pitfalls and extension

- The element has no stress or section-force output. Section forces could
  be written with `appendElementOutput` from `nmspat` in
  `getInternalForce`.
- The consistent mass matrix is written for a frame with the beam axis
  first, while the triad has the beam axis third (see
  [Element computations](#beam3d-element-computations)).
- Coupling between $\boldsymbol{\Gamma}$ and $\mathbf{K}$ requires that
  both blocks are evaluated at the same integration points.

## See also

- [KirchhoffBeam](kirchhoffbeam.md), [TimoshenkoBeam](timoshenkobeam.md),
  [BeamLin](beamlin.md), [BeamNL](beamnl.md): beam elements in a plane
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)
- J.C. Simo, A finite strain beam formulation. The three-dimensional dynamic
  problem. Part I, *Computer Methods in Applied Mechanics and Engineering*
  49 (1985) 55–70.
- J.C. Simo and L. Vu-Quoc, A three-dimensional finite-strain rod model.
  Part II: Computational aspects, *Computer Methods in Applied Mechanics and
  Engineering* 58 (1986) 79–116.
- Y. Goto, Y. Watanabe, T. Kasugai and M. Obata, Elastic buckling phenomenon
  applicable to deployable rings, *International Journal of Solids and
  Structures* 29 (1992) 893–909.

### Textbook

- Chapter 9: beams and arches
- Section 9.5, pp. 333–341: three-dimensional degenerate continuum beam
  element (a different formulation)
