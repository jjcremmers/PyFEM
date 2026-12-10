# TimoshenkoBeam

The `TimoshenkoBeam` element is a three-node beam element for
two-dimensional, geometrically non-linear analyses of beams and frames in
which transverse shear deformation is taken into account (Timoshenko beam
theory). The axial strain is the strain of a shallow arch, as in
[KirchhoffBeam](kirchhoffbeam.md), so the element is suitable for moderate
rotations; it is not exact for large rigid-body rotations.

The element works in 2D meshes only and has the degrees of freedom `u`, `v`
and `rz` at every node. The cross-section properties are element keys; the
element does not use a `material` block. Note that the sign convention of the
rotation `rz` is opposite to that of [KirchhoffBeam](kirchhoffbeam.md) (see
*Kinematics* below).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The axial strain and the treatment of geometric non-linearity are those of the
shallow arch in Section 9.1 (pp. 307–317) of *Non-Linear Finite Element
Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). The corresponding element without shear
deformation, [KirchhoffBeam](kirchhoffbeam.md), is described in Section 9.2
(pp. 317–321) of the book. This element adds transverse shear deformation to
that formulation.

% TODO book reference: section and pages where the book treats shear-deformable
% (Timoshenko) beams, if it does; Sections 9.4 and 9.5 treat degenerate
% continuum beams, which is a different formulation

### Kinematics

All quantities are expressed in an element coordinate system with the
$x$-axis along the straight line from the first to the third node, in the
undeformed configuration. The beam axis has the axial displacement $u(x)$
and the transverse displacement $w(x)$, and the cross-section has the
rotation $\theta(x)$, which is independent of $w$. The generalised strains
are

```{math}
\varepsilon = \frac{\mathrm{d}u}{\mathrm{d}x}
  + \frac{1}{2}\left(\frac{\mathrm{d}w}{\mathrm{d}x}\right)^2 ,
\qquad
\gamma = \frac{\mathrm{d}w}{\mathrm{d}x} + \theta ,
\qquad
\chi = \frac{\mathrm{d}\theta}{\mathrm{d}x} .
```

Without shear deformation ($\gamma = 0$) the rotation is
$\theta = -\mathrm{d}w/\mathrm{d}x$: the degree of freedom `rz` of this
element is positive in the clockwise direction, whereas it is
$\theta = +\mathrm{d}w/\mathrm{d}x$ (counter-clockwise) in
[KirchhoffBeam](kirchhoffbeam.md). This was checked numerically. Prescribed
rotations and applied moments must have the opposite sign in the two
elements.

The stress resultants are linear elastic:

```{math}
N = EA\,\varepsilon , \qquad
Q = \tfrac{5}{6}\,GA\,\gamma , \qquad
M = EI\,\chi ,
```

with the shear correction factor $5/6$ (the value for a rectangular cross
section) fixed in the code.

### Governing equations

The internal virtual work of an element of undeformed length $l_0$ is

```{math}
\delta W_\mathrm{int} = \int_0^{l_0}
  \left( N\,\delta\varepsilon + Q\,\delta\gamma + M\,\delta\chi \right)
  \mathrm{d}x .
```

### Discretisation

The element has a local coordinate $\xi \in [-1, 1]$, with
$\mathrm{d}x = \tfrac{1}{2} l_0\,\mathrm{d}\xi$. The interpolations are:

- axial displacement and rotation: linear between the end nodes plus a
  quadratic bubble, whose amplitudes $u_m$ and $\theta_m$ are the `u` and `rz`
  degrees of freedom of the middle node,

  ```{math}
  u = \tfrac{1}{2}(1-\xi)\,u_1 + (1-\xi^2)\,u_m + \tfrac{1}{2}(1+\xi)\,u_2 ,
  \qquad
  \theta = \tfrac{1}{2}(1-\xi)\,\theta_1 + (1-\xi^2)\,\theta_m
         + \tfrac{1}{2}(1+\xi)\,\theta_2 ;
  ```

- transverse displacement: linear between the end nodes plus a quadratic
  term linked to the end rotations,

  ```{math}
  w = \tfrac{1}{2}(1-\xi)\,w_1 + \tfrac{1}{2}(1+\xi)\,w_2
    + \tfrac{l_0}{8}(1-\xi^2)\,(\theta_2-\theta_1) .
  ```

  With this linked interpolation, $\mathrm{d}w/\mathrm{d}x + \theta$ contains
  no linear term in $\xi$; only the bubble $\theta_m$ makes the shear strain
  vary along the element.

With the element vector $\mathbf{a}$ (nine entries), the row vectors
$\mathbf{b}_u = \mathrm{d}\mathbf{N}_u/\mathrm{d}x$,
$\mathbf{b}_w = \mathrm{d}\mathbf{N}_w/\mathrm{d}x$,
$\mathbf{h}_\theta = \mathbf{N}_\theta$ and
$\mathbf{b}_\theta = \mathrm{d}\mathbf{N}_\theta/\mathrm{d}x$, and
$w' = \mathbf{b}_w\mathbf{a}$, the internal force vector and the tangent
stiffness matrix are

```{math}
\mathbf{f}_\mathrm{int} = \int_0^{l_0}
  \left[ N \left(\mathbf{b}_u + w'\,\mathbf{b}_w\right)^\mathrm{T}
  + Q \left(\mathbf{b}_w + \mathbf{h}_\theta\right)^\mathrm{T}
  + M\,\mathbf{b}_\theta^\mathrm{T} \right] \mathrm{d}x ,
```

```{math}
\mathbf{K} = \int_0^{l_0}
  \left[ EA \left(\mathbf{b}_u + w'\,\mathbf{b}_w\right)^\mathrm{T}
              \left(\mathbf{b}_u + w'\,\mathbf{b}_w\right)
  + \tfrac{5}{6}GA \left(\mathbf{b}_w + \mathbf{h}_\theta\right)^\mathrm{T}
              \left(\mathbf{b}_w + \mathbf{h}_\theta\right)
  + EI\,\mathbf{b}_\theta^\mathrm{T}\mathbf{b}_\theta
  + N\,\mathbf{b}_w^\mathrm{T}\mathbf{b}_w \right] \mathrm{d}x .
```

The tangent is the exact derivative of the internal force (checked
numerically).

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strains and stress resultants | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v`, `rz` | $\varepsilon$, $\gamma$, $\chi$; $N$, $Q$, $M$ | none |
| 3D | not available | – | – |

The element vector is ordered per node: $[u_1, v_1, \theta_1, u_m, v_m,
\theta_m, u_2, v_2, \theta_2]$. The degrees of freedom have different meanings
at the end nodes and at the middle node:

| Node | `u`, `v` | `rz` |
| --- | --- | --- |
| first and third (ends) | global displacements | rotation $\theta$, clockwise positive |
| second (middle) | rotated to the element axis: the axial component is the amplitude $u_m$ of the axial bubble, the transverse component is not used | amplitude $\theta_m$ of the rotation bubble |

The unused transverse component of the middle node gets a stiffness of `1.0`
and no internal force, so that the system matrix is not singular. Do not load
the middle node and do not interpret its output as a displacement or
rotation.

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 3 (end, middle, end) | straight line from the first to the third node | 2 |

The coordinates of the middle node are not used: the geometry and the length
$l_0$ follow from the end nodes only. The element defines its own two-point
rule with $\xi = \pm 0.577$ and weights 1; this is the two-point Gauss rule
with the points rounded to three digits (the exact value is
$1/\sqrt{3} = 0.57735\ldots$). It does not use `getElemShapeData`.

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` computes
  $\mathbf{K}$ and $\mathbf{f}_\mathrm{int}$ in the element system and rotates
  them to the global system. This is what the
  [NonlinearSolver](../solvers/NonlinearSolver.md) and the
  [RiksSolver](../solvers/RiksSolver.md) use.
- **Internal force only**: `getInternalForce` calls a method `getC` that the
  class does not have, so it stops with an `AttributeError`. Solvers that call
  it — the [LinearSolver](../solvers/LinearSolver.md) (after the solution)
  and the explicit and staggered solvers — cannot be used with this element.
- **External force**: none; loads are applied at the end nodes.
- **Mass**: none. The element has no `getMassMatrix`; it cannot be used in
  dynamic analyses.
- **Dissipation**: none.
- **Output**: the element writes no nodal or element output.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"TimoshenkoBeam"` |
| `E` | Young's modulus, in consistent units. | Float | Required; read at the first assembly |
| `G` | Shear modulus. The shear stiffness is $\tfrac{5}{6}GA$. | Float | Required; read at the first assembly |
| `A` | Cross-sectional area. | Float | Required; read at the first assembly |
| `I` | Second moment of area for bending in the plane of the mesh. | Float | Required; read at the first assembly |

The keys are read from the element group (`elemdat.props`) each time the
stiffness matrix is assembled; a missing key gives an `AttributeError` at the
first assembly. Other keys are accepted and ignored.

### Material

The element does not use a `material` block.

## Examples

### Example 1: hinged frame

A frame of two members (a column and a beam of length 120, connected at a
rigid corner and hinged at both supports) is loaded at the beam by a vertical
point load; the response is traced with the
[RiksSolver](../solvers/RiksSolver.md):

```text
BeamElem =
{
  type = "TimoshenkoBeam";
  E    = 7.2e6;
  A    = 6.0;
  I    = 2.0;
  G    = 5e6;
};
```

The group name `BeamElem` must match the group name in the `<Elements>` block
of the mesh file `Frame.dat`. Each element lists its nodes in the order end,
middle, end:

```text
<Elements>
  1 'BeamElem' 1 2 3 ;
  2 'BeamElem' 3 4 5 ;
  ...
```

Source:
[`examples/ch09/FrameTimoshenko.pro`](../../examples/ch09/FrameTimoshenko.pro).
The same frame is computed with [KirchhoffBeam](kirchhoffbeam.md) in
[`examples/ch09/FrameKirchhoff.pro`](../../examples/ch09/FrameKirchhoff.pro).
Since the supports leave `rz` free and no moments are applied, the different
sign convention of `rz` does not affect this comparison.

### Additional examples

No other input files use this element.

## Developer notes

### Source and classes

- Source file: `pyfem/elements/TimoshenkoBeam.py`, class `TimoshenkoBeam`,
  derived from `Element` (`pyfem/elements/Element.py`).
- Helper function: `getRotationMatrix` from `pyfem/util/transformations.py`.
- API reference: {py:class}`pyfem.elements.TimoshenkoBeam.TimoshenkoBeam`.
- `self.family = "BEAM"`; the VTK output draws a line between the end nodes.

### Hooks

| Method | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | stiffness and internal force, rotated |
| `getInternalForce` | yes, but fails | calls the missing `self.getC` |
| `getExternalForce` | no | |
| `getMassMatrix` | no | the assembled mass contribution is zero |
| `getDissipation` | no | |

### B-matrices and kinematics

- `getBu`, `getBw`, `getBt` (with arguments `l0 , xi`) return
  $\mathbf{b}_u$, $\mathbf{b}_w$ and $\mathbf{b}_\theta$, and `getHt( xi )`
  returns $\mathbf{h}_\theta$; all have length 9. `getHu` and `getHw` are
  defined but not used.
- In `getBw` the derivative of a middle-node term (`Bw[4]`) is commented out;
  the transverse displacement has no bubble of its own.
- The methods `toElementCoordinates` and `toGlobalCoordinates` of the class
  (not the functions of the same name in `pyfem/util/transformations.py`)
  build a $9\times 9$ rotation matrix with the rotation of the line from
  node 1 to node 3 in the translation blocks of all three nodes (indices 0–1,
  3–4 and 6–7).
- After the integration loop the diagonal entry 4 (transverse component of
  the middle node, in the element system) is set to `1.0`.

### History

The element is elastic and stores no history; it implements no `commit`.

### Pitfalls

- `getInternalForce` is a copy of the Kirchhoff version: besides the missing
  `getC`, it has no shear term and does not rotate the state and the force.
  A working version can follow `getTangentStiffness` without the stiffness
  terms.
- The integration points $\pm 0.577$ are not the exact Gauss points; the
  bending term, which is quadratic in $\xi$, is therefore not integrated
  exactly.
- The two-point rule integrates the shear term with the bubble $\theta_m$
  (quartic in $\xi$) inexactly, that is, with reduced integration.
- The shear correction factor $5/6$ is fixed; for other cross sections,
  adjust `G` so that $\tfrac{5}{6}GA$ is the intended shear stiffness.

## See also

- [KirchhoffBeam](kirchhoffbeam.md): the corresponding element without shear
  deformation
- [BeamNL](beamnl.md): two-node non-linear beam
- [RiksSolver](../solvers/RiksSolver.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 9.1, pp. 307–317: shallow arch, axial strain
- Section 9.2, pp. 317–321: PyFEM implementation of the Kirchhoff beam
  element, which has the same structure
