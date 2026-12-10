# Interface

The `Interface` element is a zero-thickness, four-node line element that
connects two faces of a two-dimensional continuum mesh. It computes the
displacement jump between the two faces, passes it to a cohesive law and
returns the interface tractions to the neighbouring elements. Use it to model
delamination, debonding or peeling along a path that is known in advance.

The element is two-dimensional only: it always has the degrees of freedom `u`
and `v` per node, whatever the dimension of the mesh. The cohesive law is
given in the `material` block; see the
[materials overview](../materials/overview.md) for the cohesive-zone models
([`XuNeedleman`](../materials/xuneedleman.md),
[`PowerLawModeI`](../materials/powerlawmodei.md),
[`ThoulessModeI`](../materials/thoulessmodei.md) and the linear
[`Dummy`](../materials/dummy.md)). For smeared cracking without a predefined
path, see [`PhaseField`](phasefield.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

Interface elements are described in Section 13.1 (pp. 428–436) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012). The cohesive-zone
models that supply the traction–separation relation are treated in
Section 6.5 (pp. 185–190) of the book.

(interface-kinematics)=
### Kinematics

The element has two faces of two nodes each. Nodes 1 and 2 form the first
face, nodes 3 and 4 the second face; node 3 lies opposite node 1 and node 4
opposite node 2, so that in the undeformed state the two faces usually
coincide. Along the element, the displacements of both faces are
interpolated with the linear shape functions $h_1(\xi)$ and $h_2(\xi)$ of a
two-node line, and the displacement jump is

```{math}
[\![\mathbf{u}]\!] = \sum_{k=1}^{2} h_k(\xi)
\left( \mathbf{u}_{k+2} - \mathbf{u}_k \right) ,
```

the displacement of the second face minus that of the first face. The jump
is rotated to the local components

```{math}
\mathbf{v} = \begin{bmatrix} v_n \\ v_s \end{bmatrix}
= \mathbf{R} \, [\![\mathbf{u}]\!] ,
\qquad
\mathbf{R} = \begin{bmatrix} n_x & n_y \\ n_y & -n_x \end{bmatrix} ,
```

where $v_n$ is passed to the cohesive law as the first (normal) component
and $v_s$ as the second (shear) component. The vector $\mathbf{n}$ is
computed in the current configuration from the midpoints of the node pairs
(1, 3) and (2, 4):

```{math}
\mathbf{m}_1 = \tfrac{1}{2}\left( \mathbf{x}_1 + \mathbf{u}_1 +
\mathbf{x}_3 + \mathbf{u}_3 \right) , \quad
\mathbf{m}_2 = \tfrac{1}{2}\left( \mathbf{x}_2 + \mathbf{u}_2 +
\mathbf{x}_4 + \mathbf{u}_4 \right) , \quad
\Delta\mathbf{m} = \mathbf{m}_2 - \mathbf{m}_1 ,
```

```{math}
\mathbf{n} = \frac{1}{\| \Delta\mathbf{m} \|}
\begin{bmatrix} \Delta m_y \\ \Delta m_x \end{bmatrix} .
```

This gives the expected normal and tangential components for interfaces
parallel to the coordinate axes:

| Direction of $\Delta\mathbf{m}$ | $v_n$ | $v_s$ |
| --- | --- | --- |
| $+x$ (horizontal interface) | $[\![v]\!]$ | $[\![u]\!]$ |
| $+y$ (vertical interface) | $[\![u]\!]$ | $-[\![v]\!]$ |

```{important}
The vector $\mathbf{n}$ is the mirror image of the tangent
$\Delta\mathbf{m}$ in the line $x = y$, not its rotation. It is
perpendicular to the interface only when the interface is parallel to the
$x$- or $y$-axis. For an inclined interface, $v_n$ and $v_s$ are not the
normal and tangential components of the jump; for an interface at 45°, $v_n$
is the tangential jump. Use the element only for interfaces parallel to a
coordinate axis.
```

A positive $v_n$ means opening when the second face (nodes 3 and 4) lies on
the side of $\mathbf{n}$: above the first face for a horizontal interface
numbered in the $+x$ direction, to the right of it for a vertical interface
numbered in the $+y$ direction.

The direction of $\mathbf{n}$ is kept from one step to the next: when the
new vector points against the one of the last converged step, its sign is
reversed.

### Governing equations

The interface contributes the virtual work of the tractions
$\mathbf{t} = [t_n, t_s]^{\mathrm{T}}$ on the jump to the internal virtual
work of the body:

```{math}
\delta W_{\mathrm{int}}^{\Gamma} = \int_{\Gamma} \delta\mathbf{v}^{\mathrm{T}}
\, \mathbf{t}(\mathbf{v}) \, \mathrm{d}\Gamma ,
```

where the traction $\mathbf{t}$ and the tangent
$\mathbf{T} = \partial\mathbf{t}/\partial\mathbf{v}$ follow from the cohesive
law of the `material` block.

### Discretisation

With the element displacement vector
$\mathbf{a} = [u_1, v_1, u_2, v_2, u_3, v_3, u_4, v_4]^{\mathrm{T}}$, the
local jump is $\mathbf{v} = \mathbf{B}\,\mathbf{a}$ with

```{math}
\mathbf{B} = \mathbf{R}
\begin{bmatrix}
-h_1 \mathbf{I} & -h_2 \mathbf{I} & h_1 \mathbf{I} & h_2 \mathbf{I}
\end{bmatrix} ,
```

where $\mathbf{I}$ is the $2 \times 2$ identity matrix. The internal force
vector and the tangent stiffness matrix are

```{math}
\mathbf{f}_{\mathrm{int}} = \sum_{i} w_i \, \mathbf{B}_i^{\mathrm{T}}
\mathbf{t}_i ,
\qquad
\mathbf{K} = \sum_{i} w_i \, \mathbf{B}_i^{\mathrm{T}} \mathbf{T}_i
\mathbf{B}_i ,
```

where $w_i$ is the integration weight times the Jacobian of the first face.
The rotation $\mathbf{R}$ is treated as a constant in the linearisation: the
stiffness matrix contains no term from the change of $\mathbf{R}$ with the
displacements.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Jump components | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v` | 2 ($v_n$, $v_s$) | from the material, `Tn`, `Ts` for all cohesive laws |
| 3D | not supported | – | – |

The degrees of freedom are fixed to `u` and `v` (`dofTypes` is a class
attribute), and the B-matrix and the rotation are two-dimensional, so the
element cannot be used in a 3D mesh.

(interface-shapes)=
### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 4 (2 + 2) | `Line2` on the first face | 2 (Gauss) |

The shape functions and the integration weights are computed for the
undeformed first face (nodes 1 and 2) with `elemType = "Line2"`, so the
weight of each point is half the undeformed length of that face. Other node
counts are not supported.

The element sets `intMethod = "NewtonCotes"` and passes it to
`getElemShapeData`, but `getIntegrationPoints` in
`pyfem/util/shapeFunctions.py` does not use the method name and always
returns Gauss points. The interface is therefore integrated with two Gauss
points at $\xi = \pm 1/\sqrt{3}$; nodal (Newton–Cotes) integration is not
available.

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` computes
  $\mathbf{K}$ and $\mathbf{f}_{\mathrm{int}}$; `getInternalForce` only
  $\mathbf{f}_{\mathrm{int}}$. Both use the total displacements: the
  jump is $\mathbf{B}\,\mathbf{a}$, not an increment.
- **External force**: none; the element has no `getExternalForce`.
- **Mass**: none; the element has no `getMassMatrix` and adds no mass in
  dynamic analyses.
- **Dissipation**: `getDissipation` assembles the dissipated energy
  $g$ and its derivative $\partial g / \partial \mathbf{v}$ supplied by the
  material, as $\sum_i w_i\, g_i$ and
  $\sum_i w_i\, \mathbf{B}_i^{\mathrm{T}} (\partial g / \partial
  \mathbf{v})_i$. This is used by
  [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md). Of the
  cohesive laws, only `XuNeedleman` sets $g$; with the others the
  dissipation is zero.
- **Output**: at each integration point, the material output (`Tn`, `Ts`)
  is added to all four nodes of the element with weight 1, so the nodal
  value is the average over the integration points of the elements at that
  node. Nodes that belong to no interface element get no value (`nan` in
  the `OutputWriter` table).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"Interface"` |
| `material` | Cohesive law, see [Material](#interface-material). | Block | Required |

The element reads no other keys.

(interface-material)=
### Material

The `material` block selects the cohesive law with `type` and contains its
parameters. The law must accept a jump vector with the normal component
first and the shear component second, and return the tractions in the same
order:

| Material `type` | Parameters | Page |
| --- | --- | --- |
| `XuNeedleman` | `Tult`, `Gc` | [XuNeedleman](../materials/xuneedleman.md) |
| `PowerLawModeI` | `Tult`, `Gc` | [PowerLawModeI](../materials/powerlawmodei.md) |
| `ThoulessModeI` | `Tult`, `Gc`, `d1d3`, `d2d3` | [ThoulessModeI](../materials/thoulessmodei.md) |
| `Dummy` | `D` | [Dummy](../materials/dummy.md) |

The element reads no keys from the material block itself.

## Examples

### Example 1: linear interface between two blocks

[`examples/ch13/TractionOscillations.pro`](../../examples/ch13/TractionOscillations.pro)
connects two plane-stress blocks by sixteen interface elements along the
vertical line $x = 0$, with the linear `Dummy` law (normal and shear
stiffness `D`), and solves with `LinearSolver`:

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

InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "Dummy";
    D    = 1.0e5;
  };
};
```

The group names `ContElem` and `InterfaceElem` must match the names in the
`<Elements>` block of the mesh file
[`TractionOscillations.dat`](../../examples/ch13/TractionOscillations.dat),
where each interface element lists the two nodes of one face and then the
two opposite nodes of the other face:

```text
501 'InterfaceElem' 130 156 651 677  ;
```

Nodes 130 and 651 are both at $(0, 20)$, nodes 156 and 677 at $(0, 25)$.

### Example 2: peel test with the Xu–Needleman law

[`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro) is a
peel test with plane-strain continuum elements and 54 interface elements
along the horizontal line $y = 0$. The `XuNeedleman` law gives the
dissipation that the
[`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md) uses to
follow the softening response:

```text
InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "XuNeedleman";

    Tult = 0.5;
    Gc   = 0.1;
  };
};

solver =
{
  type = "DissipatedEnergySolver";

  maxCycle   = 60;
  tol        = 10e-4;
  maxLam     = 50;

  disstype   = "Local";
  switchEnergy = 1.0e-3;
  maxdTau    = 0.05;
};
```

The file writes the tractions along the interface with a `ContourWriter`
and shows the mesh of the continuum only, with `elementGroup = "ContElem"`
in the `MeshWriter` block.

### Example 3: delamination buckling with finite strains

[`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro)
combines the interface with `FiniteStrainContinuum` elements for the
delamination buckling example of Börjesson, Remmers and Fagerström (2022),
cited in the file header:

```text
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

- [`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro),
  [`examples/ch13/PeelTest80.pro`](../../examples/ch13/PeelTest80.pro) and
  [`examples/ch13/PeelTest100.pro`](../../examples/ch13/PeelTest100.pro):
  peel tests with `PowerLawModeI` and `DissipatedEnergySolver`. Because
  `PowerLawModeI` does not set the dissipation, the dissipation assembled by
  the element is zero in these files.
- [`examples/ch13/PeelTest60pres.pro`](../../examples/ch13/PeelTest60pres.pro):
  the peel test with `XuNeedleman` and `NonlinearSolver`.
- [`examples/elements/interface/PeelTest.pro`](../../examples/elements/interface/PeelTest.pro):
  a peel test with the same input blocks as `PeelTest60.pro`, but its own
  mesh file and no HDF5 output.
- [`examples/solver/dissipatedEnergySolver/delam_buckling200.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling200.pro):
  delamination buckling with a finer mesh.

## Developer notes

### Source and classes

- Source: `pyfem/elements/Interface.py`, class `Interface`, derived from
  `Element` (`pyfem/elements/Element.py`).
- Helpers: `getElemShapeData` from `pyfem/util/shapeFunctions.py` and
  `Kinematics` from `pyfem/util/kinematics.py`.
- API reference: {py:class}`pyfem.elements.Interface.Interface`.

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | $\mathbf{K}$, $\mathbf{f}_{\mathrm{int}}$ and nodal output |
| `getInternalForce` | yes | $\mathbf{f}_{\mathrm{int}}$ and nodal output |
| `getDissipation` | yes | writes $\partial g/\partial\mathbf{a}$ into `elemdat.fint` and $g$ into `elemdat.diss` |
| `getExternalForce` | no | |
| `getMassMatrix` | no | |
| `commit` | no | the no-op of `Element` is used |

### Kinematics and B-matrix

- `getRotation( coords , state )` computes $\mathbf{R}$ from the current
  midpoints of the node pairs, as given in
  [Kinematics](#interface-kinematics). It
  assumes the node order and the DOF order of `elemdat.state`
  (`[u1, v1, u2, v2, u3, v3, u4, v4]`, node by node, from
  `DofSpace.getForTypes`).
- `getBmatrix( phi , rot )` builds the $2 \times 8$ matrix
  $\mathbf{B}$ from the two shape function values `phi` and `rot`. It
  hard-codes four nodes and two DOFs per node.
- For each integration point, a new `Kinematics(2,2)` object is filled with
  `strain` $= \mathbf{B}\,\mathbf{a}$ (the local jump) and passed to
  `self.mat.getStress`. The material returns the traction and the tangent,
  and may set `g` and `dgdstrain` for the dissipation.

### History

- Element history: the vector $\mathbf{n}$ is stored with
  `setHistoryParameter( 'normal' , ... )` and read with
  `getHistoryParameter`. It is initialised to zero in the constructor (and
  committed), and computed from the geometry the first time `getRotation` is
  called. `Element.commitHistory` stores it at the end of a converged step.
- Material history (for example the dissipated energy of `XuNeedleman`) is
  stored per integration point by the `MaterialManager`, which keeps one
  material object per point; the counter is reset before each element is
  assembled.

### Pitfalls

- The vector $\mathbf{n}$ is only perpendicular to the interface for
  interfaces parallel to the $x$- or $y$-axis (see the note in
  [Kinematics](#interface-kinematics)). A general 2D interface needs
  $\mathbf{n} = [-\Delta m_y, \Delta m_x]^{\mathrm{T}} / \|\Delta\mathbf{m}\|$
  or its opposite.
- `intMethod = "NewtonCotes"` has no effect; see
  [Element shapes and integration](#interface-shapes).
- The integration weight uses the undeformed length of the first face, while
  $\mathbf{R}$ uses the current configuration.
- The attribute `self.m` and the entries that the element writes to
  `elemdat.outlabel` and `elemdat.outdata` are not used anywhere.
- `self.family = "INTERFACE"` makes `MeshWriter` insert the element as an
  interface cell.

### Deriving a variant

A 3D or higher-order interface element needs its own `dofTypes`, a
`Kinematics` object with three jump components, a `getBmatrix` for the new
number of nodes, a rotation built from the surface tangents, and the
matching shape type in `getElemShapeData`. The cohesive laws already
distinguish `rank == 2` and `rank == 3` (`XuNeedleman`, `Dummy`). See also
[developing elements](../develop/elements_dev.md).

## See also

- [`XuNeedleman`](../materials/xuneedleman.md),
  [`PowerLawModeI`](../materials/powerlawmodei.md),
  [`ThoulessModeI`](../materials/thoulessmodei.md) and
  [`Dummy`](../materials/dummy.md): cohesive laws
- [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md): path
  following with the dissipated energy
- [`SmallStrainContinuum`](smallstraincontinuum.md) and
  [`FiniteStrainContinuum`](finitestraincontinuum.md): the continuum
  elements around the interface
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 13.1, pp. 428–436: interface elements
- Section 6.5, pp. 185–190: cohesive-zone models
