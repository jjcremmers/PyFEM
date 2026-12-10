# ReissnerMindlinShell

The `ReissnerMindlinShell` element models flat and curved shell midsurfaces
with transverse shear deformation and geometrically nonlinear kinematics. It
is a four-node quadrilateral element with six degrees of freedom per node:

```text
u, v, w, rx, ry, rz
```

The translational degrees of freedom are `u`, `v`, and `w`; `rx`, `ry` and
`rz` are the components of a rotation vector in the global axes, which
rotates the director of the node. The rotation about the element normal is
the drilling rotation; it is held by a small artificial stiffness. The element
is formulated in a local shell frame and supports layer-wise integration
through the thickness. It is used in 3D meshes, where the mesh gives the
midsurface of the shell and the thickness is an input parameter. For a shell
modelled with nodes on both surfaces and translational degrees of freedom
only, use [SLS](sls.md); for flat laminated plates, [Plate](plate.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

```{warning}
Only four-node quadrilateral midsurfaces are supported. The element can be
used for flat and initially curved geometries, but other interpolation types
are not supported.
```

## Theory

The element is an isoparametric degenerate continuum shell element. This
type of element is described in Section 10.2 (pp. 351–356) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012). The rotation vector
parametrisation, the drilling stabilisation and the layer-wise integration
described below are those of the PyFEM code.

% TODO book reference: check whether Section 10.2 uses the same rotation
% parametrisation and strain measure as the code, and add equation numbers.

### Kinematics

The midsurface is interpolated with the bilinear `Quad4` shape functions
$h_k(\xi,\eta)$. Each node $k$ has a reference director $\mathbf{D}_k$, the
unit normal of the element surface at the node, computed per element from
the element geometry. The current director follows from the nodal rotation
vector $\boldsymbol{\theta}_k$ with the Rodrigues formula:

```{math}
\mathbf{d}_k = \mathbf{R}(\boldsymbol{\theta}_k)\,\mathbf{D}_k ,
\qquad
\mathbf{R} = \mathbf{I} + \frac{\sin\theta}{\theta}\,\boldsymbol{\Theta}
+ \frac{1-\cos\theta}{\theta^2}\,\boldsymbol{\Theta}^2 ,
\qquad
\theta = |\boldsymbol{\theta}_k| ,
```

where $\boldsymbol{\Theta}$ is the skew-symmetric matrix of
$\boldsymbol{\theta}_k$. The rotation vector is total: it is the sum of the
increments and is applied to the reference director. The current position
of a point at distance $\zeta$ from the midsurface,
$-t/2 \le \zeta \le t/2$, is

```{math}
\mathbf{x}(\xi,\eta,\zeta) = \sum_k h_k \left( \mathbf{X}_k + \mathbf{u}_k
\right) + \zeta \sum_k h_k\, \mathbf{d}_k .
```

The director has unit length, so the thickness does not change.

At each integration point the element builds an orthonormal reference frame:
$\mathbf{e}_3$ is the normalised interpolated reference director,
$\mathbf{e}_1$ is the projection of $\partial\mathbf{X}/\partial\xi$ on the
plane normal to $\mathbf{e}_3$, and $\mathbf{e}_2 = \mathbf{e}_3 \times
\mathbf{e}_1$. With the current covariant vectors
$\mathbf{g}_\beta = \partial\mathbf{x}/\partial\xi^\beta$ and the reference
contravariant vectors $\mathbf{G}^\beta$ of the midsurface, the element uses
the current vectors in the directions $\mathbf{e}_1$ and $\mathbf{e}_2$,

```{math}
\mathbf{a}_\alpha = \left( \mathbf{e}_\alpha \cdot \mathbf{G}^\beta \right)
\mathbf{g}_\beta ,
\qquad
\mathbf{d} = \sum_k h_k\, \mathbf{d}_k ,
```

and computes five strain components in the local frame, in the order
$[\,11,\ 22,\ 12,\ 13,\ 23\,]$:

```{math}
\varepsilon_{11} = \tfrac{1}{2}\left( \mathbf{a}_1 \cdot \mathbf{a}_1 - 1
\right) , \quad
\varepsilon_{22} = \tfrac{1}{2}\left( \mathbf{a}_2 \cdot \mathbf{a}_2 - 1
\right) , \quad
\gamma_{12} = \mathbf{a}_1 \cdot \mathbf{a}_2 , \quad
\gamma_{13} = \mathbf{a}_1 \cdot \mathbf{d} , \quad
\gamma_{23} = \mathbf{a}_2 \cdot \mathbf{d} .
```

These are Green–Lagrange type strains measured from an orthonormal frame:
they are zero in the reference configuration of a flat element. The normal
stress in the thickness direction is zero (plane stress in each layer).

(reissnermindlinshell-constitutive-relation)=

### Constitutive relation

The material response is evaluated layer by layer. Each layer has an
orthotropic material with the principal moduli $E_1$, $E_2$, Poisson's ratio
$\nu_{12}$ and shear moduli $G_{12}$, $G_{13}$, $G_{23}$, rotated by the
layer angle $\theta$ about $\mathbf{e}_3$ (measured from $\mathbf{e}_1$):

```{math}
\begin{bmatrix} \sigma_{11} \\ \sigma_{22} \\ \sigma_{12} \end{bmatrix}
= \bar{\mathbf{Q}}(\theta)
\begin{bmatrix} \varepsilon_{11} \\ \varepsilon_{22} \\ \gamma_{12}
\end{bmatrix} ,
\qquad
\begin{bmatrix} \sigma_{13} \\ \sigma_{23} \end{bmatrix}
= k\, \bar{\mathbf{Q}}_{s}(\theta)
\begin{bmatrix} \gamma_{13} \\ \gamma_{23} \end{bmatrix} ,
```

with the reduced stiffness

```{math}
Q_{11} = \frac{E_1}{1-\nu_{12}\nu_{21}} , \quad
Q_{12} = \frac{\nu_{12} E_2}{1-\nu_{12}\nu_{21}} , \quad
Q_{22} = \frac{E_2}{1-\nu_{12}\nu_{21}} , \quad
Q_{66} = G_{12} , \quad
\nu_{21} = \frac{E_2}{E_1}\,\nu_{12} ,
```

transformed to $\bar{\mathbf{Q}}(\theta)$ with the usual laminate
transformation, and

```{math}
\bar{\mathbf{Q}}_{s}(\theta) =
\begin{bmatrix}
G_{13}\cos^2\theta + G_{23}\sin^2\theta & (G_{23}-G_{13})\cos\theta\sin\theta \\
(G_{23}-G_{13})\cos\theta\sin\theta & G_{23}\cos^2\theta + G_{13}\sin^2\theta
\end{bmatrix} .
```

$k$ is the shear-correction factor `shearCorrection`. For an isotropic
material, $E_1 = E_2 = E$ and $G_{12} = G_{13} = G_{23} = E/[2(1+\nu)]$.

For small displacements of a flat element, the in-plane strains vary
linearly through the thickness, $\boldsymbol{\varepsilon}(\zeta) =
\boldsymbol{\varepsilon}^{0} + \zeta\,\boldsymbol{\kappa}$, and the
two-point rule per layer integrates the stresses exactly. The in-plane
resultants and bending moments then follow the laminate relation

$$
\begin{bmatrix}
\boldsymbol{N} \\
\boldsymbol{M}
\end{bmatrix}
=
\begin{bmatrix}
\boldsymbol{A} & \boldsymbol{B} \\
\boldsymbol{B} & \boldsymbol{D}
\end{bmatrix}
\begin{bmatrix}
\boldsymbol{\varepsilon}^{0} \\
\boldsymbol{\kappa}
\end{bmatrix},
$$

with $\boldsymbol{A} = \sum_i \bar{\mathbf{Q}}_i (z_{i+1} - z_i)$,
$\boldsymbol{B} = \tfrac{1}{2}\sum_i \bar{\mathbf{Q}}_i (z_{i+1}^2 -
z_i^2)$ and $\boldsymbol{D} = \tfrac{1}{3}\sum_i \bar{\mathbf{Q}}_i
(z_{i+1}^3 - z_i^3)$, where $z_i$ and $z_{i+1}$ are the bottom and top of
layer $i$. The element does not form these matrices; it integrates the layer
stresses directly.

### Governing equations

The element discretises the principle of virtual work,

```{math}
\int_{A} \int_{-t/2}^{t/2} \delta\boldsymbol{\varepsilon}^{\mathrm{T}}
\boldsymbol{\sigma}\, \mathrm{d}\zeta\, \mathrm{d}A
+ \delta\mathbf{a}^{\mathrm{T}} \mathbf{f}_{\mathrm{drill}}
= \delta\mathbf{a}^{\mathrm{T}} \mathbf{f}_{\mathrm{ext}} ,
```

where $A$ is the reference midsurface, $\mathbf{a}$ contains the nodal
displacements and rotations, and $\mathbf{f}_{\mathrm{drill}}$ is the force
of the drilling stabilisation. The volume element is the area element of the
midsurface times $\mathrm{d}\zeta$.

(reissnermindlinshell-discretisation)=

### Discretisation

The variations of the strains give the rows of the matrix $\mathbf{B}$ (5 ×
24):

```{math}
\delta\varepsilon_{11} = \mathbf{a}_1 \cdot \delta\mathbf{a}_1 , \quad
\delta\varepsilon_{22} = \mathbf{a}_2 \cdot \delta\mathbf{a}_2 , \quad
\delta\gamma_{12} = \mathbf{a}_2 \cdot \delta\mathbf{a}_1 + \mathbf{a}_1
\cdot \delta\mathbf{a}_2 , \quad
\delta\gamma_{\alpha 3} = \mathbf{d} \cdot \delta\mathbf{a}_\alpha +
\mathbf{a}_\alpha \cdot \delta\mathbf{d} ,
```

with

```{math}
\delta\mathbf{a}_\alpha = \sum_k \alpha_\alpha^k \left( \delta\mathbf{u}_k
+ \zeta\, \mathbf{J}_k\, \delta\boldsymbol{\theta}_k \right) , \qquad
\delta\mathbf{d} = \sum_k h_k\, \mathbf{J}_k\, \delta\boldsymbol{\theta}_k ,
\qquad
\alpha_\alpha^k = \left( \mathbf{e}_\alpha \cdot \mathbf{G}^\beta \right)
\frac{\partial h_k}{\partial \xi^\beta} ,
```

where $\mathbf{J}_k = \partial\mathbf{d}_k/\partial\boldsymbol{\theta}_k$ is
the director Jacobian. The element stiffness matrix and internal force are

```{math}
\mathbf{K} = \int \mathbf{B}^{\mathrm{T}} \mathbf{C}\, \mathbf{B}\,
\mathrm{d}V + \mathbf{K}_{\mathrm{geo}} + \mathbf{K}_{\mathrm{drill}} ,
\qquad
\mathbf{f}_{\mathrm{int}} = \int \mathbf{B}^{\mathrm{T}}
\boldsymbol{\sigma}\, \mathrm{d}V + \mathbf{f}_{\mathrm{drill}} ,
```

where $\mathbf{C}$ is the 5 × 5 layer matrix of the
[Constitutive relation](#reissnermindlinshell-constitutive-relation) and the geometric stiffness
$\mathbf{K}_{\mathrm{geo}}$ contains the products of the derivatives of
$\mathbf{a}_\alpha$ and $\mathbf{d}$, weighted by the stresses. The second
derivatives of the director with respect to the rotations are not included.

The drilling stabilisation adds a spring on the rotation about the element
normal at each node,

```{math}
k_{\mathrm{drill}} = s\, A_e \max\!\left(1,\ \sum_i t_i \left( |\bar{Q}_{11}|
+ |\bar{Q}_{22}| + 2|\bar{Q}_{66}| \right)_i \right) ,
```

with the scale $s$ (`drillingScale`), the element area $A_e$ and the layer
thicknesses $t_i$. The force is $k_{\mathrm{drill}}$ times the drilling
rotation.

## Implementation

The implementation is in `pyfem/elements/ReissnerMindlinShell.py`. It uses
the same material and laminate definitions as the [`Plate`](plate.md)
element (class `Laminate` in `pyfem/elements/Composite.py`).

The element computes a local frame at the element centre and transforms the
nodal coordinates, displacements and rotation vectors to this frame. At each
integration point, the element evaluates the current shell basis and
director, then computes the generalized membrane, bending, and transverse
shear strains. The results are transformed back to the global frame, and the
stiffness matrix is made symmetric, $\tfrac{1}{2}(\mathbf{K} +
\mathbf{K}^{\mathrm{T}})$.

### Dimensions and degrees of freedom

| Mesh | Nodes | DOFs per node | Strain components | Output labels |
| --- | --- | --- | --- | --- |
| 3D | 4 | `u`, `v`, `w`, `rx`, `ry`, `rz` | 5: 11, 22, 12, 13, 23 | `S11_top`, `S22_top`, `S12_top`, `S13_top`, `S23_top`, `S11_bot`, `S22_bot`, `S12_bot`, `S13_bot`, `S23_bot` |

### Element shapes and integration

| Nodes | Shape | In-plane points | Points through the thickness |
| --- | --- | --- | --- |
| 4 | `Quad4` | 4 (2 × 2 Gauss) | 2 Gauss points per layer |

By default (`reducedShearIntegration = true`), the transverse shear terms use
selective reduced integration: the in-plane terms are integrated at the 2 × 2
× 2 points per layer, and the transverse shear terms at one point per layer,
at the element centre and the middle of the layer. The weight of this point
is half the layer thickness times the area of the element, so the transverse
shear stiffness is half that of full integration (see
[Pitfalls](#reissnermindlinshell-pitfalls)). With `reducedShearIntegration = false`, all five
components are integrated at the 2 × 2 × 2 points per layer.

An element with another number of nodes stops with
`NotImplementedError: ReissnerMindlinShell currently only supports Quad4
elements.`

### Element computations

- **Stiffness and internal force** (`getTangentStiffness`): material,
  geometric and drilling stiffness, and the internal force, as in
  [Discretisation](#reissnermindlinshell-discretisation). The tangent contains both material and
  geometric contributions. The director Jacobian $\mathbf{J}_k$ is evaluated
  locally by central differences, with the perturbation
  `tangentPerturbation` × max(1, $|\theta_i|$, $t$) for each component
  $\theta_i$ of the rotation vector.
- **Internal force** (`getInternalForce`): the same integration without the
  stiffness matrix.
- **External force**: the element has no `getExternalForce`; loads are nodal
  forces and moments.
- **Mass** (`getMassMatrix`): consistent mass with the 2 × 2 Gauss rule,
  with $\sum_i \rho_i t_i$ for the three translations and
  $\sum_i \rho_i (z_{i+1}^3 - z_i^3)/3$ (for one layer $\rho t^3/12$) for
  the three rotations, including the drilling rotation. The lumped mass is
  not usable (see [Pitfalls](#reissnermindlinshell-pitfalls)).
- **Dissipation**, **history**: not implemented; the material is linear
  elastic.

A small drilling stabilization prevents the drilling rotation from being
singular. The default drilling scale is deliberately small so that it does
not significantly affect the shell response.

### Output

Stress output is reported at the top and bottom surfaces using these labels:

```text
S11_top, S22_top, S12_top, S13_top, S23_top,
S11_bot, S22_bot, S12_bot, S13_bot, S23_bot
```

The stresses are evaluated at the corner nodes of the element, at $\zeta =
t/2$ (top, with the material of the top layer) and $\zeta = -t/2$ (bottom,
with the material of the bottom layer), with the full layer matrix
$\mathbf{C}$, including the shear-correction factor. They are the components
in the local frame $\mathbf{e}_1$, $\mathbf{e}_2$ at the node, not in the
material axes of the layer, and they are averaged over the elements that
share a node. The output is written by `getTangentStiffness` and
`getInternalForce`.

(reissnermindlinshell-analysis-types)=

### Analysis types

The element has a tangent stiffness, an internal force and a consistent mass
matrix, and can be used with the `LinearSolver`, the `NonlinearSolver`, the
`RiksSolver`, the `DynEigSolver` and the `BuckEigSolver`. The examples
`clamped_bending.pro`, `panel_eigenfrequencies.pro` and `panel_buckling.pro`
run to the end. The non-linear examples `curved_cantilever.pro` and
`curved_cantilever_composite.pro` stop in load step 5 and 4 with
`Newton-Raphson iterations did not converge!`.

## Parameters

The element block must contain `type = "ReissnerMindlinShell"` and either a
single material definition or a laminate definition. The element reads the
material data itself; the material block has no `type`.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Must be `"ReissnerMindlinShell"`. | String | Required |
| `material` | Single material definition. | Block | Required without `layers`; see [Material blocks](#reissnermindlinshell-material-blocks). |
| `thickness` | Shell thickness. | Float | Required without `layers`. |
| `theta` | Material orientation in degrees, measured from $\mathbf{e}_1$. | Float | Optional; default 0. Only without `layers`. |
| `materials` | Names of material blocks. | Array | Required with `layers`. |
| `layers` | Ordered layer-block names, from bottom to top. | Array | Optional; selects the laminate form. |
| `shearCorrection` | Transverse shear correction factor. | Float | Optional; default $5/6$. |
| `tangentPerturbation` | Relative perturbation for the finite-difference director Jacobian. | Float | Optional; default $10^{-7}$. |
| `drillingScale` | Stabilization scale for the drilling rotation. | Float | Optional; default $10^{-6}$. |
| `reducedShearIntegration` | Enables selective reduced integration of shear terms. | Boolean | Optional; default `true`. |

The total shell thickness is the sum of the layer thicknesses:

$$
t = \sum_{i=1}^{n} t_i.
$$

The midsurface lies halfway: the layers run from $\zeta = -t/2$ (first layer)
to $\zeta = t/2$ (last layer).

(reissnermindlinshell-material-blocks)=

### Material blocks

The `material` block of the single-material form and each block named in
`materials` contain:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `E1`, `E2` | Principal Young's moduli. | Float | Required, or `E`; when `E1` is given, `E2` is required and `E` is not read. |
| `E` | Young's modulus; a scalar or a list `[E]` gives $E_1 = E_2 = E$, a list `[E1, E2]` gives both moduli. | Float or Array | Used when `E1` is not given. |
| `nu12` or `nu` | Poisson's ratio $\nu_{12}$ in material axes. | Float | Required; `nu12` is used when both are given. |
| `G12` | In-plane shear modulus. | Float | Optional; default $E_1/[2(1+\nu_{12})]$. |
| `G13` | 1–3 shear modulus. | Float | Optional; default `G12`. |
| `G23` | 2–3 shear modulus. | Float | Optional; default `G12`. |
| `rho` | Material density. | Float | Required, also in a static analysis (read when the element is created). |

### Layer blocks

Each name in `layers` refers to a block with:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `material` | Name of a material in `materials`. | String | Required |
| `thickness` | Thickness of the layer. | Float | Required |
| `theta` | Layer orientation in degrees, measured from $\mathbf{e}_1$. | Float | Optional; default $0^\circ$. |

## Examples

The examples are in `examples/elements/reissnermindlin`. In all of them the
element group is called `Shell`, the name used in the `<Elements>` block of
the mesh files.

### Example 1: linear bending of a single-material shell

This is the form used by
[`clamped_bending.pro`](../../examples/elements/reissnermindlin/linear/clamped_bending.pro),
a flat strip of 4 × 1 elements, clamped at one end and loaded by two nodal
forces in `w` at the other end, with the `LinearSolver`:

```text
Shell =
{
  type = "ReissnerMindlinShell";

  material =
  {
    E   = 2.1e5;
    nu  = 0.3;
    rho = 7.85e-9;
  };

  thickness = 1.0;

  drillingScale = 1.0e-6;
};
```

The group name `Shell` must match the name in the mesh file
[`clamped_bending.dat`](../../examples/elements/reissnermindlin/linear/clamped_bending.dat):

```text
<Elements>
  1 "Shell"  0  1  6  5 ;
  ...
</Elements>
```

### Example 2: laminated curved strip

For a layered shell, define the material names in `materials` and the layer
names in `layers`. This is demonstrated by
[`curved_cantilever_composite.pro`](../../examples/elements/reissnermindlin/curved_cantilever_composite.pro),
a 0/90/90/0 laminate on a curved strip of four flat elements with a
prescribed end displacement and the `NonlinearSolver`. The element group is
given here in a compact form:

```text
Shell =
{
  type      = "ReissnerMindlinShell";
  materials = [ "UD" ];
  layers    = [ "ply0_bot" , "ply90_bot" , "ply90_top" , "ply0_top" ];

  UD =
  {
    E1   = 1.35e5;
    E2   = 1.0e4;
    nu12 = 0.3;
    G12  = 5.0e3;
    G13  = 4.0e3;
    G23  = 3.8e3;
    rho  = 1.6e-9;
  };

  ply0_bot  = { material = "UD"; theta = 0.0;  thickness = 0.005; };
  ply90_bot = { material = "UD"; theta = 90.0; thickness = 0.005; };
  ply90_top = { material = "UD"; theta = 90.0; thickness = 0.005; };
  ply0_top  = { material = "UD"; theta = 0.0;  thickness = 0.005; };

  drillingScale = 1.0e-6;
};
```

In the current code this analysis stops in load step 4 (see
[Analysis types](#reissnermindlinshell-analysis-types)).

### Example 3: eigenfrequencies and buckling of a panel

[`panel_eigenfrequencies.pro`](../../examples/elements/reissnermindlin/dynamic/panel_eigenfrequencies.pro)
uses the element group of Example 1 (with `rho` for the mass matrix) and the
`DynEigSolver`:

```text
solver =
{
  type = "DynEigSolver";
};
```

[`panel_buckling.pro`](../../examples/elements/reissnermindlin/buckling/panel_buckling.pro)
uses the same element group with the `BuckEigSolver`.

### Additional examples

- [`pinched_hemisphere.pro`](../../examples/elements/reissnermindlin/nonlinear/pinched_hemisphere.pro):
  geometrically nonlinear analysis of a pinched hemisphere with the
  `RiksSolver`.
- [`pinched_hemisphere_fine.pro`](../../examples/elements/reissnermindlin/pinched_hemisphere_fine.pro):
  the same benchmark on a finer mesh.
- [`curved_cantilever.pro`](../../examples/elements/reissnermindlin/curved_cantilever.pro):
  the curved strip of Example 2 with a single material.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ReissnerMindlinShell.py`, class
  {py:class}`pyfem.elements.ReissnerMindlinShell.ReissnerMindlinShell`,
  derived from {py:class}`pyfem.elements.Element.Element`. The containers
  `CurrentBasisData`, `KinematicOperatorData` and `ReferenceBasisData` in the
  same file hold the data of one integration point.
- Material: {py:class}`pyfem.elements.Composite.Laminate` (in
  `self.material`), with one `pyfem.elements.Composite.TransverseIsotropic`
  per material and one `Layer` per layer; `Laminate.h` holds the layer
  boundaries $z_i$, `Laminate.thick` the total thickness and
  `Laminate.shearCorr` the shear-correction factor. These are classes of
  `Composite.py`, not material models of `pyfem/materials/`.
- Helpers: `getShapeData` and `getShapeQuad4` in
  `pyfem/util/shapeFunctions.py`, `skew` in `pyfem/util/matrixUtils.py`,
  `sin_over_x` and `one_minus_cos_over_x2` in `pyfem/util/utilFunctions.py`.

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | Fills `elemdat.stiff` and `elemdat.fint`; writes nodal output. |
| `getInternalForce` | yes | Fills `elemdat.fint` through `getLocalInternalForce`; writes nodal output. |
| `getExternalForce` | no | |
| `getMassMatrix` | yes | Fills `elemdat.mass` and `elemdat.lumped`. |
| `getDissipation` | no | |
| `commit` | inherited | No-op of `Element`. |

### Kinematics and B-matrix

`getTangentStiffness` calls `getElementRotation` (the frame at the element
centre), `getElementTransformation` (a 24 × 24 block-diagonal matrix with
the same 3 × 3 rotation for the translations and the rotations of each
node), and `assembleElement` in the local frame. `assembleElement` loops
over the layers (`iterateLayers`, which also stores `z0` and `z1` on each
`Layer`), the in-plane points and the thickness points. Per point it calls
`getReferenceBasis` (the frame $\mathbf{e}_i$ and the coefficients
`ref.c1`, `ref.c2` $= \mathbf{e}_\alpha \cdot \mathbf{G}^\beta$),
`getCurrentBasis` ($\mathbf{a}_1$, $\mathbf{a}_2$, $\mathbf{d}$),
`getKinematicOperators` (the matrices `A1`, `A2`, `D` per node, which map
$\delta\mathbf{u}_k$, $\delta\boldsymbol{\theta}_k$ to
$\delta\mathbf{a}_\alpha$, $\delta\mathbf{d}$, and the matrix `B`),
`getStrainFromBasis` and `getGeometricStiffness`. The reference directors
are computed by `getReferenceDirectors` at every call; they are not stored.
`getLayerMatrix` builds the 5 × 5 matrix $\mathbf{C}$ from
`Laminate.materials[name].getQbar(theta)` and `getQshearbar(theta)`.

The element does not use the `MaterialManager` of `Element`: when the
`material` block contains a `type`, `Element.__init__` creates `self.mat`,
but the shell does not call it.

(reissnermindlinshell-pitfalls)=

### Pitfalls

- With `reducedShearIntegration = true` (the default), the weight of the
  shear point is `getShapeWeight(...) * 0.5 * (layer.z1 - layer.z0)`, half
  the layer thickness. A constant transverse shear strain on a flat element
  gives half the strain energy of the full integration.
- `getMassMatrix` sets `elemdat.lumped = sum(mass)` with `sum` imported from
  NumPy, which gives a scalar (the sum of all entries), not a vector. The
  assembly adds this scalar to every degree of freedom of the element, so the
  lumped mass (used by the `ExplicitSolver`) is wrong. The consistent mass is
  correct.
- The strains are measured from an orthonormal frame and not from the
  reference configuration. For a warped element (four nodes not in one
  plane), the reference directors differ per node and the internal force is
  not zero at zero displacement.
- The director Jacobian is computed by finite differences and the geometric
  stiffness does not contain the second derivatives of the director, so the
  tangent is not fully consistent at non-zero rotations (in a check with
  rotations of about 0.05 the relative difference with a finite-difference
  tangent was about $10^{-3}$).
- `rx`, `ry`, `rz` form a total rotation vector, which is added to like
  translations by the solvers; it is not an incremental (multiplicative)
  rotation update.
- In a layer block, a `material` that is not a string is replaced by the
  name `"mat"`, which only exists in the single-material form.

### Using the element as a base class

No class in PyFEM derives from `ReissnerMindlinShell`. A derived element can
override `getShapeData`, `getReducedShearPoint` or `getLayerMatrix`; note that
`checkElementShape`, `getReferenceDirectors` and `getElementTransformation`
assume four nodes. See [developing elements](../develop/elements_dev.md) for
the general procedure.

## See also

- [Plate](plate.md): laminated plate element with the same laminate input.
- [SLS](sls.md): solid-like shell element with translational degrees of
  freedom only.
- [Elements overview](overview.md).
- [Developing elements](../develop/elements_dev.md).

### Textbook

- Section 10.2, pp. 351–356: isoparametric degenerate continuum shell
  elements.
