# KirchhoffBeam

The `KirchhoffBeam` element is a three-node beam element for two-dimensional,
geometrically non-linear analyses of slender beams, arches and frames. It
follows Kirchhoff (Euler–Bernoulli) beam theory, so transverse shear
deformation is neglected, and it uses the strain of a shallow arch: the axial
strain contains the quadratic term of the transverse displacement. This makes
the element suitable for moderate rotations, for example buckling and
post-buckling of columns and frames; it is not exact for large rigid-body
rotations.

The element works in 2D meshes only and has the degrees of freedom `u`, `v`
and `rz` at every node. The cross-section properties are element keys; the
element does not use a `material` block. For shear deformation see
[TimoshenkoBeam](timoshenkobeam.md); for a two-node non-linear beam see
[BeamNL](beamnl.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

This element is described in Section 9.2 (pp. 317–321) of *Non-Linear Finite
Element Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). The shallow-arch kinematics are treated in
Section 9.1 (pp. 307–317) of the book.

% TODO book reference: equation numbers of the strain, the internal force
% vector and the tangent stiffness matrix in Sections 9.1 and 9.2

### Kinematics

All quantities are expressed in an element coordinate system with the
$x$-axis along the straight line from the first to the third node, in the
undeformed configuration. With $u(x)$ the axial and $w(x)$ the transverse
displacement of the beam axis, the axial strain and the curvature are

```{math}
\varepsilon = \frac{\mathrm{d}u}{\mathrm{d}x}
  + \frac{1}{2}\left(\frac{\mathrm{d}w}{\mathrm{d}x}\right)^2 ,
\qquad
\chi = \frac{\mathrm{d}^2 w}{\mathrm{d}x^2} .
```

The rotation of the cross-section is $\theta = \mathrm{d}w/\mathrm{d}x$
(Kirchhoff assumption). The stress resultants are linear elastic:

```{math}
N = EA\,\varepsilon , \qquad M = EI\,\chi .
```

Because the strain is that of a shallow arch, a rigid-body rotation of the
element gives a non-zero strain (checked numerically: a rigid rotation of
0.3 rad gives large internal forces). Use enough elements so that the
rotation within each element, relative to its undeformed axis, stays
moderate.

### Governing equations

The internal virtual work of an element of undeformed length $l_0$ is

```{math}
\delta W_\mathrm{int} = \int_0^{l_0}
  \left( N\,\delta\varepsilon + M\,\delta\chi \right) \mathrm{d}x .
```

### Discretisation

The element has a local coordinate $\xi \in [-1, 1]$, with
$\mathrm{d}x = \tfrac{1}{2} l_0\,\mathrm{d}\xi$. The interpolations are:

- axial displacement: linear between the end nodes plus a quadratic bubble
  whose amplitude is the `u` degree of freedom $u_m$ of the middle node,

  ```{math}
  u = \tfrac{1}{2}(1-\xi)\,u_1 + (1-\xi^2)\,u_m + \tfrac{1}{2}(1+\xi)\,u_2 ;
  ```

- transverse displacement: cubic Hermite interpolation of the end
  displacements $w_1$, $w_2$ and rotations $\theta_1$, $\theta_2$,

  ```{math}
  w = \tfrac{1}{4}(1-\xi)^2(2+\xi)\,w_1
    + \tfrac{l_0}{8}(1-\xi)^2(1+\xi)\,\theta_1
    + \tfrac{1}{4}(1+\xi)^2(2-\xi)\,w_2
    - \tfrac{l_0}{8}(1+\xi)^2(1-\xi)\,\theta_2 .
  ```

With the element vector $\mathbf{a}$ (nine entries, see the table below) and
the row vectors $\mathbf{b}_u = \mathrm{d}\mathbf{N}_u/\mathrm{d}x$,
$\mathbf{b}_w = \mathrm{d}\mathbf{N}_w/\mathrm{d}x$ and
$\mathbf{c} = \mathrm{d}^2\mathbf{N}_w/\mathrm{d}x^2$, the strain becomes
$\varepsilon = \mathbf{b}_u\mathbf{a} + \tfrac{1}{2}(\mathbf{b}_w\mathbf{a})^2$
and the curvature $\chi = \mathbf{c}\,\mathbf{a}$. The internal force vector
and the tangent stiffness matrix are

```{math}
\mathbf{f}_\mathrm{int} = \int_0^{l_0}
  \left[ N \left(\mathbf{b}_u + w'\,\mathbf{b}_w\right)^\mathrm{T}
  + M\,\mathbf{c}^\mathrm{T} \right] \mathrm{d}x ,
```

```{math}
\mathbf{K} = \int_0^{l_0}
  \left[ EA \left(\mathbf{b}_u + w'\,\mathbf{b}_w\right)^\mathrm{T}
              \left(\mathbf{b}_u + w'\,\mathbf{b}_w\right)
  + EI\,\mathbf{c}^\mathrm{T}\mathbf{c}
  + N\,\mathbf{b}_w^\mathrm{T}\mathbf{b}_w \right] \mathrm{d}x ,
```

with $w' = \mathbf{b}_w\mathbf{a}$. The last term is the geometric stiffness.
The tangent is the exact derivative of the internal force (checked
numerically).

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strains and stress resultants | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v`, `rz` | $\varepsilon$, $\chi$; $N$, $M$ | none |
| 3D | not available | – | – |

The element vector is ordered per node: $[u_1, v_1, \theta_1, u_m, v_m,
\theta_m, u_2, v_2, \theta_2]$ (index 0 to 8). The degrees of freedom have
different meanings at the end nodes and at the middle node:

| Node | `u` | `v` | `rz` |
| --- | --- | --- | --- |
| first and third (ends) | global displacement | global displacement | rotation $\theta = \mathrm{d}w/\mathrm{d}x$, counter-clockwise positive |
| second (middle) | amplitude $u_m$ of the axial bubble, along the element axis | not used | not used |

The middle-node `u` is not rotated to the global system: for an inclined
element it is still the displacement along the element axis, relative to the
linear interpolation of the end nodes. The unused `v` and `rz` of the middle
node get a stiffness of `1.0` on the diagonal and no internal force, so that
the system matrix is not singular; they remain zero unless a load or a
prescribed value is put on them. Do not load the middle node and do not
interpret its output as a displacement.

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 3 (end, middle, end) | straight line from the first to the third node | 3 (Gauss) |

The coordinates of the middle node are not used: the geometry and the length
$l_0$ follow from the end nodes only. The element defines its own three-point
Gauss rule ($\xi = 0, \pm\sqrt{3/5}$, weights $8/9$, $5/9$); it does not use
`getElemShapeData`.

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` computes
  $\mathbf{K}$ and $\mathbf{f}_\mathrm{int}$ in the element system and rotates
  them to the global system. This is what the
  [NonlinearSolver](../solvers/NonlinearSolver.md) and the
  [RiksSolver](../solvers/RiksSolver.md) use.
- **Internal force only**: `getInternalForce` is called by the
  [LinearSolver](../solvers/LinearSolver.md) (to compute `globdat.fint` after
  the solution) and by the explicit and staggered solvers. It does *not*
  rotate the displacements and forces, so it is correct only for elements
  along the global $x$-axis.
- **External force**: none; loads are applied at the end nodes.
- **Mass**: none. The element has no `getMassMatrix`; it cannot be used in
  dynamic analyses.
- **Dissipation**: none.
- **Output**: the element writes no nodal or element output. Displacements,
  rotations and nodal internal forces (`fint`) are available in the output
  modules.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"KirchhoffBeam"` |
| `E` | Young's modulus, in consistent units. | Float | Required |
| `A` | Cross-sectional area. | Float | Required |
| `I` | Second moment of area for bending in the plane of the mesh. | Float | Required |

The constructor computes `EA = E * A` and `EI = E * I`, so a missing key gives
an `AttributeError` when the mesh is read. The key `G` that appears in the
example files is not used by this element; any other key is accepted and
ignored.

### Material

The element does not use a `material` block.

## Examples

### Example 1: buckling of an imperfect column (book example)

A simply supported column of length 200 with a small sinusoidal imperfection
(amplitude 0.001) is loaded by an axial compressive force at its end; the
load–deflection response is traced with the
[RiksSolver](../solvers/RiksSolver.md):

```text
BeamElem =
{
  type = "KirchhoffBeam";
  E    = 7.2e6;
  A    = 6.0;
  I    = 2.0;
  G    = 5e6;
};
```

The group name `BeamElem` must match the group name in the `<Elements>` block
of the mesh file `KirchhoffEuler.dat`. Each element lists its nodes in the
order end, middle, end:

```text
<Elements>
  1 'BeamElem' 1 2 3 ;
  2 'BeamElem' 3 4 5 ;
  ...
```

The key `G` is not read by this element. The `mesh` output module in this file
contains a key `beam = true`, which [MeshWriter](../io/MeshWriter.md) sets
but does not use. Source:
[`examples/ch09/KirchhoffEuler.pro`](../../examples/ch09/KirchhoffEuler.pro)
(Section 9.2 of the book).

### Example 2: hinged frame

A frame of two members (a column and a beam of length 120, connected at a
rigid corner) is loaded at the beam by a vertical point load. The element
group is the same as in Example 1; the mesh `Frame.dat` contains ten
three-node elements. Source:
[`examples/ch09/FrameKirchhoff.pro`](../../examples/ch09/FrameKirchhoff.pro).
The same frame with the [TimoshenkoBeam](timoshenkobeam.md) and the
[BeamNL](beamnl.md) element is in `FrameTimoshenko.pro` and `Frame.pro`.

### Additional examples

- [`examples/ch09/KirchhoffEuler_01.pro`](../../examples/ch09/KirchhoffEuler_01.pro)
  and [`examples/ch09/KirchhoffEuler_1.pro`](../../examples/ch09/KirchhoffEuler_1.pro):
  the column of Example 1 with imperfection amplitudes 0.01 and 0.1 (Section
  9.2 of the book).

## Developer notes

### Source and classes

- Source file: `pyfem/elements/KirchhoffBeam.py`, class `KirchhoffBeam`,
  derived from `Element` (`pyfem/elements/Element.py`).
- Helper function: `getRotationMatrix` from `pyfem/util/transformations.py`.
- API reference: {py:class}`pyfem.elements.KirchhoffBeam.KirchhoffBeam`.
- `self.family = "BEAM"`; the VTK output draws a line between the end nodes.

### Hooks

| Method | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | stiffness and internal force, rotated |
| `getInternalForce` | yes | internal force, *not* rotated (see below) |
| `getExternalForce` | no | |
| `getMassMatrix` | no | the assembled mass contribution is zero |
| `getDissipation` | no | |

### B-matrices and kinematics

- `getBu( l0 , xi )`, `getBw( l0 , xi )` and `getC( l0 , xi )` return the
  vectors $\mathbf{b}_u$, $\mathbf{b}_w$ and $\mathbf{c}$ of length 9; the
  derivatives with respect to $x$ are already included.
- `glob2Elem` and `elem2Glob` build a $9\times 9$ rotation matrix with the
  $2\times 2$ rotation of the line from node 1 to node 3 in the blocks of the
  end-node translations (indices 0–1 and 6–7); the middle-node entries are
  left unrotated.
- After the integration loop the diagonal entries 4 and 5 (middle-node `v`
  and `rz`) are set to `1.0`.

### History

The element is elastic and stores no history; it implements no `commit`.

### Pitfalls

- `getInternalForce` uses `elemdat.state` directly, without `glob2Elem`, and
  adds the forces to `elemdat.fint` without `elem2Glob`. For inclined
  elements the result differs from the internal force of
  `getTangentStiffness` (checked numerically). This affects `globdat.fint`
  after a [LinearSolver](../solvers/LinearSolver.md) step and the
  explicit and staggered solvers.
- `getInternalForce` reads `elemdat.props.E`, `A` and `I` and repeats the
  integration rule instead of using `self.EA`, `self.EI` and
  `self.intpoints`.
- A new beam element with other interpolations can reuse the structure of
  `getTangentStiffness`: only the three B-vectors and the treatment of unused
  degrees of freedom change. [TimoshenkoBeam](timoshenkobeam.md) is built in
  this way.

## See also

- [TimoshenkoBeam](timoshenkobeam.md): three-node beam with shear deformation
- [BeamNL](beamnl.md): two-node non-linear beam
- [Truss](truss.md): bar element without bending stiffness
- [RiksSolver](../solvers/RiksSolver.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 9.1, pp. 307–317: shallow arch, kinematics
- Section 9.2, pp. 317–321: PyFEM implementation of the Kirchhoff beam element
  and the column example
