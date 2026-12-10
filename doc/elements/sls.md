# SLS

The `SLS` element is a solid-like shell formulation for layered and laminated
structures. It is intended for composite plates, sandwich panels, and other
shells for which the through-thickness material response is important.

Unlike conventional shell elements, the SLS formulation uses only the three
translational degrees of freedom at the external nodes:

```text
u, v, w
```

The element has nodes on the bottom and on the top surface of the shell, so
the thickness follows from the mesh. Additional kinematic variables are
introduced internally and statically condensed at element level. The
resulting global system therefore contains only the translational degrees of
freedom, while still representing bending, transverse shear, and
through-thickness behavior. The element is used in 3D meshes only, with 8
nodes (4 on each surface) or 16 nodes (8 on each surface), and with any
three-dimensional material model that returns six stress components.

`SLS` is a backward-compatible name for the `SolidLikeShell` implementation:
`type = "SLS"` and `type = "SolidLikeShell"` give the same element (see
[SolidLikeShell](solidlikeshell.md)). For shells with rotational degrees of
freedom, use [ReissnerMindlinShell](reissnermindlinshell.md); for flat
laminated plates, [Plate](plate.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

```{warning}
The current implementation supports only 8-node and 16-node SLS elements.
The 8-node formulation uses an assumed-natural-strain treatment; the 16-node
formulation uses the higher-order interpolation without that treatment.
```

```{important}
The formulation is geometrically non-linear, but in the current code only
single-step analyses with the `LinearSolver` run to the end. A
`NonlinearSolver` analysis stops in the second load step, and analyses that
need a mass matrix (`DynEigSolver`, `ExplicitSolver`) stop when the mass
matrix is assembled. See [Analysis types](#sls-analysis-types).
```

## Theory

Solid-like shell elements are described in Section 10.3 (pp. 356–357) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012). The Green–Lagrange
strain and the geometrically non-linear formulation of continuum elements,
on which the element is built, are treated in Sections 3.3 and 3.4 of the
book.

(sls-kinematics)=

### Kinematics

The element nodes are split into a bottom and a top set: the first half of
the node list lies on the bottom surface, the second half on the top surface,
in the same in-plane order, so that node $k + n/2$ lies above node $k$. With
the in-plane shape functions $h_k(\xi,\eta)$ of a `Quad4` (8 nodes) or `Quad8`
(16 nodes) surface, the element defines a midsurface position and a thickness
director

```{math}
\mathbf{x}_0 = \tfrac{1}{2}\sum_k h_k \left( \mathbf{x}_k^{\mathrm{bot}} +
\mathbf{x}_k^{\mathrm{top}} \right) ,
\qquad
\mathbf{d} = \tfrac{1}{2}\sum_k h_k \left( \mathbf{x}_k^{\mathrm{top}} -
\mathbf{x}_k^{\mathrm{bot}} \right) ,
```

and the position in the shell is
$\mathbf{x}(\xi,\eta,\zeta) = \mathbf{x}_0 + \zeta\,\mathbf{d}$ with
$-1 \le \zeta \le 1$ from the bottom to the top surface. The displacements
$\mathbf{u}_0$ and $\mathbf{u}_1$ of the midsurface and of the director are
interpolated in the same way from the nodal displacements. In addition, the
element has an internal stretch parameter

```{math}
w(\xi,\eta) = \sum_{k=1}^{4} \phi_k(\xi,\eta)\, w_k ,
```

with the bilinear `Quad4` functions $\phi_k$ and four parameters $w_k$ per
element (for both the 8-node and the 16-node element). It adds a term linear
in $\zeta$ to the thickness strain.

With the reference base vectors $\mathbf{e}_1 = \mathbf{x}_{0,\xi}$,
$\mathbf{e}_2 = \mathbf{x}_{0,\eta}$ and $\mathbf{d}$, the covariant
Green–Lagrange strains are written as a constant and a linear part in
$\zeta$, $\mathbf{E} = \boldsymbol{\varepsilon} + \zeta\,\boldsymbol{\rho}$,
with engineering shear components in the order
$[\,11,\ 22,\ 33,\ 12,\ 23,\ 13\,]$:

```{math}
\begin{aligned}
\varepsilon_{11} &= \mathbf{e}_1 \cdot \mathbf{u}_{0,1}
  + \tfrac{1}{2}\, \mathbf{u}_{0,1} \cdot \mathbf{u}_{0,1} , &
\rho_{11} &= \mathbf{d}_{,1} \cdot \mathbf{u}_{0,1}
  + \mathbf{u}_{1,1} \cdot \mathbf{e}_1
  + \mathbf{u}_{1,1} \cdot \mathbf{u}_{0,1} , \\
\varepsilon_{33} &= \mathbf{d} \cdot \mathbf{u}_1
  + \tfrac{1}{2}\, \mathbf{u}_1 \cdot \mathbf{u}_1 , &
\rho_{33} &= -2\, w\, \mathbf{d}^{\mathrm{c}} \cdot \mathbf{d}^{\mathrm{c}} , \\
\gamma_{12} &= \mathbf{e}_2 \cdot \mathbf{u}_{0,1}
  + \mathbf{e}_1 \cdot \mathbf{u}_{0,2}
  + \mathbf{u}_{0,1} \cdot \mathbf{u}_{0,2} , &
\gamma_{13} &= \mathbf{e}_1 \cdot \mathbf{u}_1
  + \mathbf{d} \cdot \mathbf{u}_{0,1}
  + \mathbf{u}_{0,1} \cdot \mathbf{u}_1 ,
\end{aligned}
```

where $(\cdot)_{,\alpha}$ is the derivative to $\xi$ or $\eta$ and
$\mathbf{d}^{\mathrm{c}} = \mathbf{d} + \mathbf{u}_1$ is the current
director. The components 22 and 23 follow from 11 and 13 by exchanging the
indices 1 and 2, and $\rho_{12}$, $\rho_{13}$ are the corresponding
first-order terms in $\zeta$ (see `getEps` and `getRho` in
`pyfem/elements/SLSkinematic.py`).

The covariant strains are transformed to the material frame of the layer
before they are passed to the material. At each in-plane integration point
the element builds a local frame $\mathbf{t}_1, \mathbf{t}_2, \mathbf{t}_3$:
$\mathbf{t}_3$ is the unit thickness director, $\mathbf{t}_1$ is the
projection of the global $x$ axis on the plane normal to $\mathbf{t}_3$, and
$\mathbf{t}_2 = \mathbf{t}_3 \times \mathbf{t}_1$. The layer axes are
rotated by the layer angle $\theta$ about $\mathbf{t}_3$:

```{math}
\mathbf{a}_1 = \cos\theta\,\mathbf{t}_1 + \sin\theta\,\mathbf{t}_2 ,
\qquad
\mathbf{a}_2 = -\sin\theta\,\mathbf{t}_1 + \cos\theta\,\mathbf{t}_2 ,
\qquad
\mathbf{a}_3 = \mathbf{t}_3 ,
```

and the strain components in the layer frame are
$E_{kl}^{\mathrm{loc}} = E_{ij}\,\lambda_{ik}\,\lambda_{jl}$ with
$\lambda_{ij} = \mathbf{g}^i \cdot \mathbf{a}_j$, where $\mathbf{g}^i$ are the
contravariant base vectors of the reference midsurface. The material thus
works in the fibre frame of the layer; the order of the components stays
$[\,11,\ 22,\ 33,\ 12,\ 23,\ 13\,]$.

### Governing equations

The element discretises the principle of virtual work in the total
Lagrangian form of Section 3.4 of the book: the virtual Green–Lagrange
strains $\delta\mathbf{E}$ work with the stresses $\boldsymbol{\sigma}$
returned by the material,

```{math}
\int_{V_0} \delta\mathbf{E}^{\mathrm{T}} \boldsymbol{\sigma}\, \mathrm{d}V
= \delta\mathbf{a}^{\mathrm{T}} \mathbf{f}_{\mathrm{ext}} ,
```

where the integral runs over the reference volume of the shell and
$\mathbf{a}$ contains the nodal displacements and the internal parameters
$w_k$.

(sls-discretisation)=

### Discretisation

The variation of the strains gives the matrix $\mathbf{B}$ of six rows and
$3n + 4$ columns (the nodal displacements followed by the four internal
parameters), evaluated with the current base vectors. The element stiffness
matrix and internal force vector are

```{math}
\mathbf{K} = \int_{V_0} \mathbf{B}^{\mathrm{T}} \mathbf{D}\, \mathbf{B}\,
\mathrm{d}V + \mathbf{K}_{\mathrm{geo}} ,
\qquad
\mathbf{f}_{\mathrm{int}} = \int_{V_0} \mathbf{B}^{\mathrm{T}}
\boldsymbol{\sigma}\, \mathrm{d}V ,
```

with the material tangent $\mathbf{D}$ and the geometric stiffness
$\mathbf{K}_{\mathrm{geo}}$, which contains the stresses transformed back
from the layer frame to the covariant frame. The rows of $\mathbf{B}$ are
transformed to the layer frame in the same way as the strains.

For the 8-node element, the transverse shear rows of $\mathbf{B}$ (23 and
13) are replaced by an assumed natural strain interpolation: $\gamma_{13}$ is
sampled at the midpoints of the edges $\eta = \pm 1$ and interpolated
linearly in $\eta$, $\gamma_{23}$ is sampled at the midpoints of the edges
$\xi = \pm 1$ and interpolated linearly in $\xi$. This avoids transverse
shear locking.

The internal parameters are condensed at element level. With the partitions
$u$ (nodal displacements) and $w$ (internal parameters),

```{math}
\mathbf{K}^{*} = \mathbf{K}_{uu} - \mathbf{K}_{uw}\mathbf{K}_{ww}^{-1}
\mathbf{K}_{wu} ,
\qquad
\mathbf{f}^{*} = \mathbf{f}_{u} - \mathbf{K}_{uw}\mathbf{K}_{ww}^{-1}
\mathbf{f}_{w} ,
```

In the first step, before anything has been committed, the condensation is
not active: the internal parameters are zero and only $\mathbf{K}_{uu}$ and
$\mathbf{f}_{u}$ are used. From the second step on, the code is meant to
recover the internal parameters from the displacement increment
$\Delta\mathbf{a}$ of the step as
$\Delta\mathbf{w} = -\mathbf{K}_{ww}^{-1}(\mathbf{K}_{wu}\Delta\mathbf{a} +
\mathbf{f}_{w})$, with the matrices stored at the last converged step; in the
current code this recovery stops with an error (see
[Analysis types](#sls-analysis-types)).

## Implementation

The compatibility class is defined in `pyfem/elements/SLS.py`; the element
implementation is in `pyfem/elements/SolidLikeShell.py`. The element performs
the following operations at each integration point:

1. Construct the shell kinematics from the current nodal translations.
2. Evaluate the material response at each through-thickness layer point.
3. Assemble material and geometric stiffness contributions.
4. Condense the internal element degrees of freedom before returning the
   element stiffness and internal force.

### Dimensions and degrees of freedom

| Mesh | Nodes | DOFs per node | Internal parameters | Strain components | Output labels |
| --- | --- | --- | --- | --- | --- |
| 3D | 8 or 16 | `u`, `v`, `w` | 4 per element (condensed) | 6 | from the material, for example `S11`, `S22`, `S33`, `S23`, `S13`, `S12` |

### Element shapes and integration

| Nodes | In-plane shape | In-plane points | Points through the thickness | Transverse shear |
| --- | --- | --- | --- | --- |
| 8 (4 bottom, 4 top) | `Quad4` | 4 (2 × 2 Gauss) | 2 Gauss points per layer | assumed natural strain |
| 16 (8 bottom, 8 top) | `Quad8` | 4 (2 × 2 Gauss, reduced) | 2 Gauss points per layer | compatible |

Another number of nodes stops with an `AttributeError` when the element is
created. The volume weight of a point is the product of the Gauss weights,
the layer fraction of the thickness and $\sqrt{\det(\mathbf{G}_0 +
\zeta\,\mathbf{G}_1)}$, where $\mathbf{G}_0$ is the metric of the midsurface
and $\mathbf{G}_1$ its first-order change in $\zeta$; the term in $\zeta^2$
is neglected.

### Layers and thickness

The physical thickness of the shell is the distance between the bottom and
the top nodes. The layer thicknesses $t_i$ in the input only define the
fraction of this thickness that each layer occupies: layer $i$ spans
$2\,t_i / t$ of the range $-1 \le \zeta \le 1$, with

```{math}
t = \sum_{i=1}^{n} t_i ,
```

starting at the bottom surface. The values may therefore be given in any
unit; `thickness = 1.0` for each of three layers gives three layers of equal
thickness. Without `layers`, the element has one layer that fills the whole
thickness.

### Element computations

- **Stiffness and internal force** (`getTangentStiffness`): for each in-plane
  point, layer and thickness point, the element computes $\mathbf{B}$, the
  strain and the strain increment of the step, calls the material, and adds
  $\mathbf{B}^{\mathrm{T}}\mathbf{D}\mathbf{B}$, the geometric stiffness and
  $\mathbf{B}^{\mathrm{T}}\boldsymbol{\sigma}$. The internal parameters are
  then condensed. `getInternalForce` calls `getTangentStiffness`.
- **External force**: the element has no `getExternalForce`; loads are nodal
  forces.
- **Mass**: `getMassMatrix` exists, but stops with
  `AttributeError: 'layData' object has no attribute 'rho'` (see
  [Analysis types](#sls-analysis-types)).
- **Dissipation**: not implemented.
- **Output**: see [Output](#sls-output).

(sls-analysis-types)=

### Analysis types

The following was verified with the examples of this page:

| Solver | Result |
| --- | --- |
| `LinearSolver` | Runs. The condensation is not yet active in the single step, so the internal parameters are zero (see [Discretisation](#sls-discretisation)). |
| `NonlinearSolver` | The first load step runs; the second stops with `ValueError: shapes (24,4) and (24,) not aligned` in `CondensationManager.decondensate`. |
| `DynEigSolver`, `ExplicitSolver` | Stop in `getMassMatrix` (`rho` missing). |

The strains passed to the material are always the Green–Lagrange strains,
also in a `LinearSolver` analysis. The output stresses of a linear analysis
with large displacements therefore contain the quadratic terms of the strain.

(sls-output)=

### Output

Stress output is generated by the selected material model. For the standard
six-component solid stress state, the labels are typically:

```text
S11, S22, S33, S23, S13, S12
```

The values are written as nodal output and are averaged over the elements
that share a node:

- With one layer, the bottom nodes get the average over the four in-plane
  points of the lower thickness point, the top nodes that of the upper
  thickness point.
- With more than one layer, each layer is averaged over all its integration
  points, but only the values of the first (bottom) layer are written.

The stresses are the components in the material frame of the layer, in the
element order $[\,11,\ 22,\ 33,\ 12,\ 23,\ 13\,]$. The labels of the
`Isotropic` and `TransverseIsotropic` materials assume the order
$[\,11,\ 22,\ 33,\ 23,\ 13,\ 12\,]$: the column `S23` contains
$\sigma_{12}$, `S13` contains $\sigma_{23}$ and `S12` contains
$\sigma_{13}$. With a `MultiMaterial` block, no stress output is written,
because `MultiMaterial` defines no output labels.

## Parameters

The element block must contain `type = "SLS"` and a required `material`
block. The block identifies the continuum material formulation used by the
element. A single material can be used for all layers, or a `MultiMaterial`
block can be used when different layers refer to different material
definitions.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element formulation, `"SLS"` or `"SolidLikeShell"`. | String | Required |
| `material` | Continuum material formulation, or a `MultiMaterial` block. | Block | Required; see [Material](#sls-material). |
| `layers` | Ordered list of layer-block names, from the bottom to the top surface. | Array | Optional; without it the element has one layer. |
| `theta` | Orientation of the single layer. | Float | Optional; default 0. Only without `layers`. In **radians**, unlike the layer angle. |
| *layer name* | One block for each name in `layers`. | Block | Required for each name in `layers`; see [Layer blocks](#sls-layer-blocks). |

A name may appear more than once in `layers`; the same block then defines
several layers. A top-level `thickness` is not read: the thickness follows
from the nodes.

(sls-layer-blocks)=

### Layer blocks

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `thickness` | Layer thickness, relative to the sum over all layers. | Float | Required |
| `theta` | Layer orientation in degrees, about the thickness direction (see [Kinematics](#sls-kinematics)). | Float | Required |
| `material` | Name of a material in the `materials` list of a `MultiMaterial` block. | String | Required with `MultiMaterial`; not read otherwise. |

(sls-material)=

### Material

Material model descriptions can be found in the
[Materials overview](../materials/overview.md). The material must work with
six strain components in 3D, for example
[Isotropic](../materials/isotropic.md) or
[TransverseIsotropic](../materials/transverseisotropic.md); with
`incremental = true` these models use the strain increment of the step
instead of the total strain. Note the order of the shear components given in
[Output](#sls-output): a material with different shear moduli receives
$[\gamma_{12}, \gamma_{23}, \gamma_{13}]$ in the positions where it expects
$[\gamma_{23}, \gamma_{13}, \gamma_{12}]$.

The element reads one key from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density. | Float | Required when `layers` is given (read when the element is created, also in a static analysis); optional otherwise. With `MultiMaterial` and `layers`, required in every material block that a layer uses. |

(sls-multiple-materials)=

### Multiple materials

Use `type = "MultiMaterial"` when different layers use different material
blocks. The layer's `material` value must match one of the names in the
`materials` list. Each named material block must define a supported
continuum material formulation. The layer identifier is resolved through
`materials`; it is not the material model's `type` value. See
[MultiMaterial](../materials/multimaterial.md).

```text
material =
{
  type      = "MultiMaterial";
  materials = ["AA", "BB"];

  AA = { type = "TransverseIsotropic"; E1 = 1.0e6; E2 = 1.0e5;
         nu12 = 0.25; G12 = 1.0e5; rho = 1.23e4; };
  BB = { type = "TransverseIsotropic"; E1 = 1.0e6; E2 = 1.0e5;
         nu12 = 0.25; G12 = 1.0e5; rho = 2.23e4; };
};
```

This block is a condensed form of the one in
[`sls_cantilever04.pro`](../../examples/elements/sls/sls_cantilever04.pro).

## Examples

The examples in `examples/elements/sls` model a cantilever of length 10,
width 2 and thickness 0.1 (`sls_cantilever02.dat`: three elements of 0.05
through the thickness), meshed with 8-node elements. There is no example with 16-node elements.

### Example 1: single material

This is the compact form used by
[`sls_cantilever01.pro`](../../examples/elements/sls/sls_cantilever01.pro):

```text
SLSElem =
{
  type = "SLS";

  material =
  {
    type = "Isotropic";
    E    = 1.e6;
    nu   = 0.0;
    rho  = 1.11e3;
  };
};
```

The group name `SLSElem` must match the name in the `<Elements>` block of the
mesh file
[`sls_cantilever01.dat`](../../examples/elements/sls/sls_cantilever01.dat),
where each element lists its four bottom nodes followed by the four top
nodes:

```text
<Elements>
  1 "SLSElem"  0  1  6  5 10 11 16 15 ;
  ...
</Elements>
```

The file uses the `NonlinearSolver`, and therefore stops in the second load
step (see [Analysis types](#sls-analysis-types)).
[`exercises/composites/cantilever_sls_alu.pro`](../../exercises/composites/cantilever_sls_alu.pro)
has the same element group with a `LinearSolver`.

### Example 2: layered shell with one material

Define the layer names in `layers`. Each layer specifies its thickness and
orientation. This pattern is used by
[`sls_cantilever03.pro`](../../examples/elements/sls/sls_cantilever03.pro),
a 0/90/0 laminate of three layers of equal thickness:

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

The layer key `material = 0` is not read, because the material block is not
a `MultiMaterial`.

### Example 3: layers with different materials

[`sls_cantilever04.pro`](../../examples/elements/sls/sls_cantilever04.pro)
uses the same layers, with the `MultiMaterial` block shown in
[Multiple materials](#sls-multiple-materials); the layers `c0` refer to `"AA"`
and `c90` to `"BB"`. Both files use the `LinearSolver`.

### Additional examples

- [`sls_cantilever02.pro`](../../examples/elements/sls/sls_cantilever02.pro):
  three element groups `SLSElem0`, `SLSElem1`, `SLSElem2`, stacked in the
  thickness direction, each with one layer, its own density and a top-level
  `theta`. The group `SLSElem1` has `theta = 90.0`, which the element reads
  as 90 radians, not degrees.
- [`sls_cantilever_dyn.pro`](../../examples/elements/sls/sls_cantilever_dyn.pro):
  eigenvalue analysis with the `DynEigSolver`; it stops in `getMassMatrix`
  (see [Analysis types](#sls-analysis-types)).
- [`exercises/composites/cantilever_sls_carb.pro`](../../exercises/composites/cantilever_sls_carb.pro):
  a 0/90/90/0 carbon laminate.
- [`exercises/composites/cantilever_sls_multiple.pro`](../../exercises/composites/cantilever_sls_multiple.pro):
  element groups with a top-level `theta = 90.0` (read in radians).
- [`exercises/composites/sls_cantilever03.pro`](../../exercises/composites/sls_cantilever03.pro).

(sls-developer-notes)=

## Developer notes

### Source and classes

- `pyfem/elements/SLS.py`: class {py:class}`pyfem.elements.SLS.SLS`, derived
  from `SolidLikeShell` without changes.
- `pyfem/elements/SolidLikeShell.py`: class
  {py:class}`pyfem.elements.SolidLikeShell.SolidLikeShell`, derived from
  {py:class}`pyfem.elements.Element.Element`. It contains the assembly
  hooks.
- `pyfem/elements/SLSutils.py`: `SLSparameters` (sizes per node count),
  {py:class}`pyfem.elements.SLSutils.LayerData` (the layers from the input),
  `StressContainer` (nodal output), and the transformations `iso2loc` and
  `sigma2omega`.
- `pyfem/elements/SLSgeomdata.py`:
  {py:class}`pyfem.elements.SLSgeomdata.SLSgeomdata`, the shape functions,
  the layer points in $\zeta$, the metric terms and the transformation
  matrix `lamb` per in-plane point and layer.
- `pyfem/elements/SLSkinematic.py`:
  {py:class}`pyfem.elements.SLSkinematic.SLSkinematic`, the strains, the
  $\mathbf{B}$ matrix, the assumed natural strains, the geometric stiffness
  and the $\mathbf{H}$ matrix for the mass.
- `pyfem/elements/CondensationManager.py`:
  {py:class}`pyfem.elements.CondensationManager.CondensationManager`, the
  static condensation of the internal parameters.

`pyfem/elements/Composite.py` is not used by this element.

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | Fills `elemdat.stiff` and `elemdat.fint` (condensed); writes nodal output. |
| `getInternalForce` | yes | Calls `getTangentStiffness`. |
| `getExternalForce` | no | |
| `getMassMatrix` | yes | Fails; see [Pitfalls](#sls-pitfalls). |
| `getDissipation` | no | |
| `commit` | yes | Calls `self.condman.commit()` only. |

### Kinematics and B-matrix

`SLSparameters` sets the sizes: for 8 nodes `totDOF = 28`, `condDOF = 24`,
`midNodes = 4`, `ansFlag = True`; for 16 nodes `totDOF = 52`,
`condDOF = 48`, `midNodes = 8`, `ansFlag = False`. The last
`totDOF - condDOF = 4` entries of the full element vectors belong to the
internal parameters.

`SLSgeomdata` takes the in-plane shape functions from `getShapeData` (with
the parent-domain derivatives in `dhdx`) and multiplies `h` and `dhdx` by
0.5, so that sums over the bottom and top nodes give the midsurface and the
half-thickness director directly. `sdat.psi` holds the `Quad4` functions of
the internal parameters. Per point, `sdat.gbar` is
$(\mathbf{G}_0^{-1}\mathbf{G}_1)$ restricted to the in-plane block, and
`ldat.lamb` the matrix $\lambda_{ij}$ of the layer.

Per in-plane point, `getTangentStiffness` calls `getDefVecs` once (the
original, previous and current base vectors and the displacement
derivatives; for `ansFlag` also `getAns`). Per layer and thickness point it
calls `getBmat`, `getStrains` (which sets `self.kin.strain` and
`self.kin.dstrain`, both transformed with `iso2loc`), the material, and
`addGeomStiff`. The geometric stiffness of the internal parameters is added
by `geom04`. The `Kinematics` object `self.kin` is created as
`Kinematics(3,6)`; its `F` and `E` are not set.

The increments use `elemdat.state0`, which `CondensationManager.decondensate`
sets to `state - Dstate`.

### Static condensation

`CondensationManager` stores `Kwu`, `inv(Kww)`, `fw` and `w` of the last
call as "new" values; `commit` swaps them with the "old" values and sets
`activeFlag = True`. `decondensate` computes `elemdat.dw` and `elemdat.w`
from the old values; `condensate` fills `elemdat.stiff` and `elemdat.fint`
from `elemdat.fullstiff` and `elemdat.fullfint`. As long as `activeFlag` is
false (the first step), the internal parameters are zero and the coupling
terms are dropped.

### Material history

`MaterialManager` keeps one material object per call of `self.mat.getStress`
in an element: 4 in-plane points × number of layers × 2 thickness points, in
this loop order. For a `MultiMaterial` block, the element sets
`self.kin.iMat` to the index of the layer material in `materials`.
History is committed by the solver through `Element.commitHistory`.

(sls-pitfalls)=

### Pitfalls

- `CondensationManager.decondensate` computes
  `dot( self.getKwu().T , elemdat.Dstate )`, but `Kwu` is stored with shape
  `(intDOF, condDOF)`, so the transpose has the wrong shape. This is the
  `ValueError` of the second step of a non-linear analysis.
- `SLSgeomdata.initElement` copies `theta` and `matID` of each layer to the
  point data, but not `rho`, so `getMassMatrix` stops. In addition,
  `getHmat` uses the halved shape functions: a check with a single element
  gives a total mass of 1/4 of $\rho V$.
- `LayerData` converts the layer angle from degrees to radians, but not the
  top-level `theta` of the single-layer form.
- The strain order of the element, $[11, 22, 33, 12, 23, 13]$, differs from
  the order assumed by the output labels of the 3D materials.
- With more than one layer, `StressContainer.getData` returns all layers,
  but `appendNodalOutput` only uses as many columns as there are labels, so
  only the bottom layer is written. `StressContainer.getLabels`, which would
  give per-layer labels, is not used.
- The assumed natural strains replace only the rows of $\mathbf{B}$;
  `getEps` still computes the compatible transverse shear strains, which
  are used for the stresses.
- `getRho` does not use its argument `gbar`, while `getBmat` and `getDRho`
  contain the `gbar` terms. The total strain and its linearisation differ
  for elements with a varying thickness or a curved midsurface. In
  `getRho`, the term $\mathbf{u}_{1,2}\cdot\mathbf{u}_{0,2}$ of `rho[1]`
  appears once where `rho[0]` has the corresponding term twice.
- The local frame uses the global $x$ axis; when the thickness direction is
  parallel to $x$, the frame cannot be built (division by zero).

### Using the element as a base class

`SLS` is the only class derived from `SolidLikeShell`. A derived element can
reuse the helper classes; see
[developing elements](../develop/elements_dev.md) for the general procedure.

## See also

- [SolidLikeShell](solidlikeshell.md): the same element under its new name.
- [ReissnerMindlinShell](reissnermindlinshell.md): shell element with
  rotational degrees of freedom.
- [Plate](plate.md): laminated plate element.
- [MultiMaterial](../materials/multimaterial.md),
  [TransverseIsotropic](../materials/transverseisotropic.md) and the
  [Materials overview](../materials/overview.md).
- [Elements overview](overview.md).
- [Developing elements](../develop/elements_dev.md).

### Textbook

- Section 3.3, pp. 85–91: Green–Lagrange strain.
- Section 3.4, pp. 91–100: geometrically non-linear formulation of continuum
  elements.
- Section 10.3, pp. 356–357: solid-like shell elements.
