# Plate

The `Plate` element models flat plates in the global $x$-$y$ plane under
small displacements, with Reissner–Mindlin kinematics (transverse shear
deformation included). The plate can consist of a single layer of one
material or of a laminate of layers with different materials, thicknesses and
fibre angles. The mesh must be two-dimensional (two coordinates per node);
the thickness direction is the global $z$ axis. Every node has five degrees
of freedom: the in-plane displacements `u` and `v`, the deflection `w`, and
the rotations `rx` and `ry` of the normal.

The material is linear elastic and orthotropic and is defined inside the
element group; the element does not use the material models of
`pyfem/materials/`. For curved shells with the same laminate input, see
[ReissnerMindlinShell](reissnermindlinshell.md); for solid-like shell
elements, see [SLS](sls.md). All structural elements are listed in the
[elements overview](overview.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

Plates and shells are the subject of Chapter 10 of *Non-Linear Finite
Element Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). The `Plate` element is linear, and its
laminate stiffness follows classical lamination theory, which has no
section in the table of contents of the book; see, for example, Reddy
(2004).

% TODO book reference: section and pages of Chapter 10 (for example
% Section 10.1, pp. 344–351) that treat Reissner–Mindlin plate kinematics,
% if any

### Kinematics

The displacements through the thickness are

```{math}
u_x(x,y,z) = u + z\,r_x , \qquad
u_y(x,y,z) = v + z\,r_y , \qquad
u_z(x,y,z) = w ,
```

where $u$, $v$, $w$ are the displacements of the mid-plane $z = 0$ and
$r_x$, $r_y$ are the degrees of freedom `rx` and `ry`. Note that, with this
definition, `rx` is the rotation of the normal in the $x$-$z$ plane, which is
a positive rotation about the $y$ axis, and `ry` is a negative rotation about
the $x$ axis. For a thin plate, $r_x \approx -\partial w/\partial x$ and
$r_y \approx -\partial w/\partial y$.

The generalised strains are the membrane strains $\boldsymbol{\varepsilon}^0$,
the curvatures $\boldsymbol{\kappa}$ and the transverse shear strains
$\boldsymbol{\gamma}$:

```{math}
\boldsymbol{\varepsilon}^0 =
\begin{bmatrix} u_{,x} \\ v_{,y} \\ u_{,y} + v_{,x} \end{bmatrix},
\qquad
\boldsymbol{\kappa} =
\begin{bmatrix} r_{x,x} \\ r_{y,y} \\ r_{x,y} + r_{y,x} \end{bmatrix},
\qquad
\boldsymbol{\gamma} =
\begin{bmatrix} \gamma_{xz} \\ \gamma_{yz} \end{bmatrix} =
\begin{bmatrix} w_{,x} + r_x \\ w_{,y} + r_y \end{bmatrix} .
```

The in-plane strain at height $z$ is $\boldsymbol{\varepsilon} =
\boldsymbol{\varepsilon}^0 + z\,\boldsymbol{\kappa}$, in the Voigt order
$[\varepsilon_{xx}, \varepsilon_{yy}, \gamma_{xy}]$.

### Layer stiffness

Each material is transversely isotropic in its axes 1 (fibre direction) and
2 (in-plane, perpendicular to the fibres), in plane stress. Its stiffness
matrix in the material axes is

```{math}
\mathbf{Q} =
\begin{bmatrix}
\dfrac{E_1}{1-\nu_{12}\nu_{21}} & \dfrac{\nu_{12}E_2}{1-\nu_{12}\nu_{21}} & 0 \\
\dfrac{\nu_{12}E_2}{1-\nu_{12}\nu_{21}} & \dfrac{E_2}{1-\nu_{12}\nu_{21}} & 0 \\
0 & 0 & G_{12}
\end{bmatrix},
\qquad
\nu_{21} = \nu_{12}\,\frac{E_2}{E_1} .
```

A layer with fibre angle $\theta$ (in degrees, counter-clockwise from the
global $x$ axis to the fibre direction) has the stiffness
$\bar{\mathbf{Q}}(\theta) = \mathbf{T}^{\mathrm{T}}\mathbf{Q}\,\mathbf{T}$
in global axes, with $\mathbf{T}$ the transformation of the engineering
strains from global to material axes. The code evaluates
$\bar{\mathbf{Q}}$ with the invariant (Tsai–Pagano) form. The transverse
shear stiffness of a layer is

```{math}
\bar{\mathbf{Q}}^{s}(\theta) =
\begin{bmatrix}
G_{13}\cos^2\theta + G_{23}\sin^2\theta & (G_{23}-G_{13})\cos\theta\sin\theta \\
(G_{23}-G_{13})\cos\theta\sin\theta & G_{23}\cos^2\theta + G_{13}\sin^2\theta
\end{bmatrix},
```

acting on $[\gamma_{xz}, \gamma_{yz}]$.

### Laminate stiffness

The layers are stacked from the bottom ($z = -t/2$) to the top ($z = t/2$),
with $t = \sum_k t_k$ the total thickness. Layer $k$ lies between $z_k$ and
$z_{k+1}$. The resultants are

```{math}
\begin{bmatrix} \mathbf{N} \\ \mathbf{M} \end{bmatrix}
=
\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{B} & \mathbf{D} \end{bmatrix}
\begin{bmatrix} \boldsymbol{\varepsilon}^{0} \\ \boldsymbol{\kappa} \end{bmatrix},
\qquad
\mathbf{Q}^{s} = \mathbf{A}^{s}\,\boldsymbol{\gamma},
```

with

```{math}
\mathbf{A} = \sum_k \bar{\mathbf{Q}}_k\,(z_{k+1}-z_k), \quad
\mathbf{B} = \frac{1}{2}\sum_k \bar{\mathbf{Q}}_k\,(z_{k+1}^2-z_k^2), \quad
\mathbf{D} = \frac{1}{3}\sum_k \bar{\mathbf{Q}}_k\,(z_{k+1}^3-z_k^3), \quad
\mathbf{A}^{s} = k_s \sum_k \bar{\mathbf{Q}}^{s}_k\,(z_{k+1}-z_k),
```

where $k_s$ is the shear correction factor `shearCorrection` (default
$5/6$). $\mathbf{A}$ is the extensional stiffness, $\mathbf{B}$ the coupling
between membrane and bending deformation (zero for a symmetric laminate) and
$\mathbf{D}$ the bending stiffness.

### Governing equations

The principle of virtual work for the plate reads

```{math}
\int_{\Omega} \left( \delta\boldsymbol{\varepsilon}^{0} \cdot \mathbf{N}
+ \delta\boldsymbol{\kappa} \cdot \mathbf{M}
+ \delta\boldsymbol{\gamma} \cdot \mathbf{Q}^{s} \right) \mathrm{d}\Omega
= \delta W_{\mathrm{ext}} ,
```

with $\Omega$ the mid-plane of the plate and $\delta W_{\mathrm{ext}}$ the
virtual work of the nodal forces and moments.

### Discretisation

All five fields are interpolated with the same shape functions $h_i$ of the
element. The internal force vector of node $i$ is

```{math}
\mathbf{f}_i = \int_{\Omega_e}
\begin{bmatrix}
h_{i,x} N_{xx} + h_{i,y} N_{xy} \\
h_{i,y} N_{yy} + h_{i,x} N_{xy} \\
h_{i,x} Q^{s}_{x} + h_{i,y} Q^{s}_{y} \\
h_{i,x} M_{xx} + h_{i,y} M_{xy} + h_i\,Q^{s}_{x} \\
h_{i,y} M_{yy} + h_{i,x} M_{xy} + h_i\,Q^{s}_{y}
\end{bmatrix} \mathrm{d}\Omega ,
```

for the degrees of freedom $(u, v, w, r_x, r_y)$. The membrane and bending
terms and the transverse shear terms are integrated with different rules
(see
[Element shapes and integration](#plate-element-shapes-and-integration)).
The problem is linear, so the stiffness matrix is constant.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain components | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v`, `w`, `rx`, `ry` | $\boldsymbol{\varepsilon}^0$ (3), $\boldsymbol{\kappa}$ (3), $\boldsymbol{\gamma}$ (2) | `s11bot`, `s22bot`, `s12bot`, `s11top`, `s22top`, `s12top` |

(plate-element-shapes-and-integration)=
### Element shapes and integration

The element uses the shape functions of `pyfem/util/shapeFunctions.py`. The
membrane and bending terms use the default rule of the shape; the transverse
shear terms use the rule one order lower (`getElemShapeData( coords , -1 )`),
to avoid shear locking.

| Mesh | Nodes | Shape (`elemType`) | Points membrane and bending | Points shear |
| --- | --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 | 7 (see below) |
| 2D | 4 | `Quad4` | 4 (2 × 2) | 1 |
| 2D | 6 | `Tria6` | 3 | 1 |
| 2D | 8 | `Quad8` | 9 (3 × 3) | 4 (2 × 2) |
| 2D | 9 | `Quad9` | 9 (3 × 3) | 4 (2 × 2) |

All examples use 4-node elements; the other shapes have not been tested.
For `Tria3`, the lower-order rule is the 7-point triangle rule, whose
weights add up to 1 instead of 0.5 (the area of the reference triangle):
the transverse shear stiffness of a 3-node element is twice too large. The
mass matrix is available for 4-node elements only.

(plate-element-computations)=
### Element computations

- **Stiffness and internal force.** `getTangentStiffness` computes the
  stiffness matrix and the internal force vector from the total
  displacements `state`; `getInternalForce` computes only the internal
  force. The element is linear, so it can be used with `LinearSolver` and
  with `NonlinearSolver` (which then converges in one iteration).
- **External force.** The element has no `getExternalForce`; loads are nodal
  forces and moments, given in the mesh file. Distributed pressure is not
  available.
- **Mass.** `getMassMatrix` integrates a mass matrix for 4-node elements
  with the 2 × 2 rule, from the inertia terms $I_0 = \sum_k \rho_k
  (z_{k+1}-z_k)$ and $I_1 = \frac{1}{2}\sum_k \rho_k (z_{k+1}^2-z_k^2)$.
  It uses $I_0$ for all five degrees of freedom (also for `rx` and `ry`,
  where $I_2 = \frac{1}{3}\sum_k \rho_k (z_{k+1}^3-z_k^3)$ would be
  expected), and $I_1$ for the couplings `u`–`rx`, `v`–`ry` and `rx`–`ry`.
  The contribution of an integration point is added to a matrix that is not
  reset between the points, so earlier points are counted more than once:
  for a rectangular element the mass is 2.5 times too large. No lumped mass
  is computed (it stays zero), so solvers that use the lumped mass, such as
  `ExplicitSolver`, cannot be used. Check results of dynamic analyses with
  care.
- **Dissipation.** Not available.
- **Output.** At every membrane integration point, the element computes the
  in-plane stresses at the bottom ($z = -t/2$, bottom layer) and top
  ($z = t/2$, top layer) surfaces, $\bar{\mathbf{Q}}_k(\boldsymbol{\varepsilon}^0
  + z\boldsymbol{\kappa})$, and transforms them to the material axes of that
  layer. The labels `s11`, `s22` and `s12` are therefore the stresses in
  the fibre direction, perpendicular to it, and the in-plane shear stress
  of the bottom or top layer. The values are written as nodal output, with
  equal weights for all integration points of all elements around a node.
  Transverse shear stresses and resultants are not written.

## Parameters

The element group contains either a single material (`material` and
`thickness`) or a laminate (`materials` and `layers`). The laminate input is
used when `layers` is present. Use consistent units.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"Plate"`. |
| `material` | Material of a single-layer plate. | Block | Required without `layers`; see [Material](#plate-material). |
| `thickness` | Thickness of a single-layer plate. | Float | Required without `layers`. |
| `theta` | Fibre angle of a single-layer plate, in degrees. | Float | Optional; default 0.0; without `layers` only. |
| `materials` | Names of the material blocks of a laminate. | Array | Required with `layers`; strings. |
| `layers` | Names of the layer blocks, from bottom to top. | Array | Optional; strings; selects the laminate input. |
| `shearCorrection` | Shear correction factor $k_s$. | Float | Optional; default 5/6. |
| *material name* | One block for each name in `materials`. | Block | Required with `layers`; see [Material](#plate-material). |
| *layer name* | One block for each name in `layers`. | Block | Required with `layers`; see [Layer](#plate-layer). |

Other keys, such as the `stack` key in some files in `examples/plate/`, are
ignored.

(plate-material)=
### Material

The keys of the `material` block, or of a block named in `materials`:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `E1`, `E2` | Young's moduli in the fibre direction and perpendicular to it. | Float | Required unless `E` is given; `E2` is required when `E1` is given. |
| `E` | Young's modulus: one value for $E_1 = E_2$, or a list `[E1, E2]`. | Float or Array | Used only without `E1`. |
| `nu12`, `nu` | Poisson's ratio $\nu_{12}$. | Float | Required; `nu12` wins. |
| `G12` | In-plane shear modulus. | Float | Optional; default $E_1/[2(1+\nu_{12})]$. |
| `G13` | Transverse shear modulus in the 1-3 plane. | Float | Optional; default `G12`. |
| `G23` | Transverse shear modulus in the 2-3 plane. | Float | Optional; default `G12`. |
| `rho` | Density. | Float | Required, also in a static analysis. |

The element does not need a `type` key in the `material` block. When a
single-layer `material` block has one (for example `type = "PlaneStress"`
in some files in `examples/plate/`), PyFEM also creates that material model,
but the `Plate` element does not use it.

(plate-layer)=
### Layer

The keys of a block named in `layers`:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `material` | Name of a material in `materials`. | String | Required. |
| `thickness` | Thickness of the layer. | Float | Required. |
| `theta` | Fibre angle, in degrees, counter-clockwise from the $x$ axis. | Float | Optional; default 0.0. |

A layer block may be used more than once in `layers`; a block that is not
named in `layers` is ignored.

## Examples

### Example 1: single-layer cantilever

A cantilever plate of $10 \times 2$, meshed with four 4-node elements, is
clamped at $x = 0$ and loaded by two nodal forces in the $z$ direction at
$x = 10$. The element group `PlateElem` must have the same name as the group
in the `<Elements>` block of the mesh file `plate_cantilever01.dat`.

```text
PlateElem =
{
  type = "Plate";

  material =
  {
    E    = 1.e6;
    nu   = 0.0;
    rho  = 1.0e3;
  };

  thickness = 0.1;
};
```

With a `LinearSolver`, the tip deflection is 0.394 and the tip rotation `rx`
is −0.060, close to the beam solutions $PL^3/(3EI) = 0.4$ and
$-PL^2/(2EI) = -0.06$.

Source:
[`examples/elements/plate/plate_cantilever01.pro`](../../examples/elements/plate/plate_cantilever01.pro).

### Example 2: laminated cantilever

The same cantilever as a three-layer laminate $[0/90/0]$ of one orthotropic
material. The layer block `l0` is used twice.

```text
PlateElem =
{
  type = "Plate";

  materials = ["UD"];

  layers    = ["l0","l90","l0"];

  UD =
  {
    E1   = 1.e6;
    E2   = 5.e5;
    nu12 = 0.25;
    G12  = 4.e5;
    rho  = 1.0e3;
  };

  l0 =
  {
    material  = "UD";
    theta     = 0.0;
    thickness = 0.05;
  };

  l90 =
  {
    material  = "UD";
    theta     = 90.0;
    thickness = 0.05;
  };
};
```

Source:
[`examples/elements/plate/plate_cantilever02.pro`](../../examples/elements/plate/plate_cantilever02.pro).

### Example 3: free vibrations

A single-layer plate given as a laminate, with the eigenfrequencies computed
by the `DynEigSolver`. The mass matrix of the element is used here; see the
remarks under [Element computations](#plate-element-computations).

```text
ContElem =
{
  type = "Plate";

  materials = [ "carb" ];

  layers = ["c0"];

  carb =
  {
    type = "PlaneStress";
    E    = 1.e6;
    nu   = 0.25;
    rho  = 1.0e3;
  };

  c0 =
  {
    material = "carb";
    theta    = 0.;
    thickness    = 0.005;
  };

  stack = ["c0"];
};

solver =
{
  type = "DynEigSolver";
};
```

The keys `type` in `carb` and `stack` are not used by the element.

Source: [`examples/plate/platedyn.pro`](../../examples/plate/platedyn.pro).

### Additional examples

- [`examples/plate/platedynSS.pro`](../../examples/plate/platedynSS.pro):
  free vibrations with `eigenCount = 10`.
- [`examples/plate/plate_test_05.pro`](../../examples/plate/plate_test_05.pro):
  two-layer laminate $[0/90]$ with `LinearSolver`.
- [`exercises/composites/cantilever_plate_alu.pro`](../../exercises/composites/cantilever_plate_alu.pro),
  [`exercises/composites/cantilever_plate_carb.pro`](../../exercises/composites/cantilever_plate_carb.pro):
  cantilever plates of aluminium (one layer) and of a carbon laminate
  $[90/0/0/90]$.
- [`exercises/composites/tension_plate_carb.pro`](../../exercises/composites/tension_plate_carb.pro):
  laminate $[0/90/90/0]$ under in-plane tension.

The files `plate_test_01.pro` to `plate_test_04.pro`, `plate_test_06.pro`,
`plate_test_07.pro` and `platetest2.pro` in `examples/plate/` use the key
`thick` instead of `thickness` in their layer blocks, and `platetest.pro` has
no `thickness` and no `rho`; these files stop with an error.

## Developer notes

### Source and classes

- `pyfem/elements/Plate.py`: class `Plate`, derived from `Element`
  (`pyfem/elements/Element.py`), and the container class
  `postProcessPoint`.
- `pyfem/elements/Composite.py`: class `Laminate` (layers, $\mathbf{A}$,
  $\mathbf{B}$, $\mathbf{D}$, $\mathbf{A}^s$, inertia terms), class `Layer`,
  class `TransverseIsotropic` (material: $\mathbf{Q}$, $\bar{\mathbf{Q}}$,
  $\bar{\mathbf{Q}}^s$, compliance $\mathbf{S}$, $\bar{\mathbf{S}}$) and the
  function `stressTransformation`. `ReissnerMindlinShell` uses the same
  `Laminate` class.
- API reference: {py:class}`pyfem.elements.Plate.Plate`,
  {py:class}`pyfem.elements.Composite.Laminate`,
  {py:class}`pyfem.elements.Composite.TransverseIsotropic`.

### Assembly hooks

`Plate` implements `getTangentStiffness`, `getInternalForce` and
`getMassMatrix`. It has no `getExternalForce`, no `getDissipation` and no
`commit`, and it stores no history. `self.family = "SHELL"` makes
`MeshWriter` write the element as a shell.

### Construction

The constructor creates `self.material = Laminate( props )` and stores the
constant matrices `self.A`, `self.B`, `self.D`, `self.Ashear` (with
`self.A44 = Ashear[0,0]`, `self.A45 = Ashear[0,1]`, `self.A55 =
Ashear[1,1]`) and `self.inertia` ($[I_0, I_1, I_2]$). `initPostProcessing`
creates two `postProcessPoint` objects with the height $z$, the matrix
$\bar{\mathbf{Q}}$ and the angle of the bottom and the top layer, and the
output labels. Because a single-layer plate has a `material` key,
`Element.__init__` also creates a `MaterialManager` in `self.mat`; it is not
used.

### Stiffness, internal force and output

The stiffness matrix is assembled term by term per degree of freedom
(the arrays `N11` ... `M56` for membrane and bending, `Q31` ... `Q52` for
shear) instead of with a B-matrix. The nodal output is written in both
`getTangentStiffness` and `getInternalForce`; since `Assembly` resets the
nodal output before each assembly, only the last assembly counts.

### Known issues

- The shear part of the stiffness matrix uses `A55` where the internal
  force uses `Ashear[0,0]` (= `A44`), and vice versa. When $A^s_{11} \neq
  A^s_{22}$ (that is, $G_{13} \neq G_{23}$), the stiffness matrix is not
  the derivative of the internal force; with the default $G_{13} = G_{23} =
  G_{12}$ they agree (checked numerically).
- `TransverseIsotropic.getQshearbar` gives the off-diagonal term
  $(G_{23}-G_{13})\cos\theta\sin\theta$; the transformation used for
  $\bar{\mathbf{Q}}$ gives $(G_{13}-G_{23})\cos\theta\sin\theta$. This
  matters only for $G_{13} \neq G_{23}$ and angles that are not a multiple
  of 90°.
- `getMassMatrix`: 4-node elements only; the mass matrix is not reset per
  integration point; $I_2$ is not used; no lumped mass (see
  [Element computations](#plate-element-computations)).
- The comment of `stressTransformation` says that it transforms from the
  material to the global axes; the code transforms from the global to the
  material axes.

## See also

- [ReissnerMindlinShell](reissnermindlinshell.md): shell element with the
  same laminate input
- [SLS](sls.md), [SolidLikeShell](solidlikeshell.md): solid-like shell
  elements
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)
- J.N. Reddy, *Mechanics of Laminated Composite Plates and Shells: Theory
  and Analysis*, 2nd edition, CRC Press, 2004.

### Textbook

- Chapter 10: plates and shells
