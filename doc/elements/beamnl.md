# BeamNL

The `BeamNL` element is a two-node beam element for two-dimensional,
geometrically non-linear analyses of beams, columns and frames. The rigid
rotation of the element chord is computed exactly and the deformation is
measured relative to the chord, so that large rigid-body rotations give no
internal forces. The bending deformation follows Euler–Bernoulli (Kirchhoff)
theory with a cubic deflection relative to the chord. The element has a
consistent mass matrix and an optional self-weight load, and it is used for
non-linear, buckling and vibration analyses.

The element works in 2D meshes only and has the degrees of freedom `u`, `v`
and `rz` at both nodes. The cross-section properties are element keys; the
element does not use a `material` block. For three-node beam elements see
[KirchhoffBeam](kirchhoffbeam.md) and [TimoshenkoBeam](timoshenkobeam.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

Beams and arches are treated in Chapter 9 of *Non-Linear Finite Element
Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). The element separates the rigid rotation of the
chord from the deformation, which is the idea of the corotational elements of
Section 9.3 (pp. 321–328) of the book, and it approximates the axial strain
with the shallow-arch strain of Section 9.1 (pp. 307–317) of the book. The
formulation below is taken from the code; it may differ in detail from the
book.

% TODO book reference: check whether the book describes this element (the
% strain energy in terms of chord rotation and deformation modes below), and
% give the section, pages and equation numbers

### Kinematics

The element coordinate system has its $\bar{x}$-axis along the undeformed
element, from the first to the second node, and $L$ is the undeformed length.
The nodal displacements are rotated to this system; the rotations
$\theta_1$, $\theta_2$ (`rz`, counter-clockwise positive) are not changed.
From the local displacements $\bar{u}_i$, $\bar{v}_i$ the element computes
four quantities:

```{math}
\varphi = \operatorname{atan2}\!\left(\bar{v}_2-\bar{v}_1 ,\;
          L + \bar{u}_2-\bar{u}_1\right) ,
\qquad
e = \frac{\bar{u}_2-\bar{u}_1}{L} ,
```

```{math}
\psi_\mathrm{s} = \tfrac{1}{2}\left(\theta_1-\theta_2\right) ,
\qquad
\psi_\mathrm{a} = \tfrac{1}{2}\left(\theta_1+\theta_2\right) - \varphi ,
```

where $\varphi$ is the rotation of the chord, $e$ the relative axial
displacement, and $\psi_\mathrm{s}$ and $\psi_\mathrm{a}$ the symmetric and
antisymmetric bending modes: with the nodal rotations relative to the chord,
$\theta_i - \varphi$, the deflection relative to the chord is a cubic with
end slopes $\psi_\mathrm{a} + \psi_\mathrm{s}$ and
$\psi_\mathrm{a} - \psi_\mathrm{s}$. The shortening of the chord due to this
deflection enters through

```{math}
c = 1 - \frac{\psi_\mathrm{s}^2}{6} - \frac{\psi_\mathrm{a}^2}{10}
  = 1 - \frac{1}{2L}\int_0^L \left(\frac{\mathrm{d}w}{\mathrm{d}x}\right)^2
    \mathrm{d}x ,
```

where $w$ is the cubic deflection relative to the chord (the identity was
checked numerically).

### Governing equations

The element is formulated with a strain energy. With

```{math}
\bar{\varepsilon} = 1 + e - c\cos\varphi ,
\qquad
\bar{\gamma} = (1+e)\tan\varphi - c\sin\varphi ,
```

the code uses

```{math}
U = \tfrac{1}{2} EA\,L\,\bar{\varepsilon}^2
  + \tfrac{1}{2} GA\,L\,\bar{\gamma}^2
  + \frac{EI}{L}\left( 2\,\psi_\mathrm{s}^2 + 6\,\psi_\mathrm{a}^2 \right) .
```

The last term is the exact bending energy of a cubic deflection with the
given end slopes. The internal force vector is
$\mathbf{f}_\mathrm{int} = \partial U/\partial\mathbf{a}$ and the tangent
stiffness matrix $\mathbf{K} = \partial^2 U/\partial\mathbf{a}^2$.

Two properties of this energy, both checked numerically:

- A rigid-body rotation of the element, of any size, gives
  $\bar{\varepsilon} = \bar{\gamma} = \psi_\mathrm{s} = \psi_\mathrm{a} = 0$
  and therefore no internal force.
- With $l$ the current chord length,
  $\bar{\varepsilon} = \cos\varphi\,(l/L - c)$ and
  $\bar{\gamma} = \sin\varphi\,(l/L - c)$. The first two terms of
  $U$ are therefore
  $\tfrac{1}{2} L\,(EA\cos^2\varphi + GA\sin^2\varphi)\,(l/L - c)^2$: the
  shear modulus does not describe shear deformation (the element has none),
  but it replaces part of the axial stiffness $EA$ when the chord rotates. In
  the undeformed configuration the stiffness matrix does not depend on `G`,
  so vibration analyses about the undeformed state are independent of `G`.
  In a stretched or compressed element `G` enters the stiffness through a
  term $GA\,L\,\bar{\varepsilon}^2$, which is of second order in the strain;
  in Example 1 below the first buckling load factor is 98.88 for
  `G = 50.0` and for `G = 1.0e5`, and 99.87 for `G = 1.0e8`. For large chord
  rotations the results depend on `G`; choosing `G` equal to `E` makes the
  axial stiffness independent of $\varphi$.

The functions $\tan\varphi$ in $\bar{\gamma}$ make the element singular when
the chord rotates by 90° relative to its undeformed direction.

### Discretisation

With $\mathbf{f} = [\varphi, \psi_\mathrm{s}, \psi_\mathrm{a}, e]^\mathrm{T}$
and $\mathbf{A} = \partial\mathbf{f}/\partial\mathbf{a}$ ($4\times 6$), the
internal force vector and the tangent stiffness matrix in the element system
are

```{math}
\bar{\mathbf{f}}_\mathrm{int} = \mathbf{A}^\mathrm{T}\,
  \frac{\partial U}{\partial\mathbf{f}} ,
\qquad
\bar{\mathbf{K}} = \mathbf{A}^\mathrm{T}\,
  \frac{\partial^2 U}{\partial\mathbf{f}^2}\,\mathbf{A}
  + \left(\frac{\partial U}{\partial\varphi}
        - \frac{\partial U}{\partial\psi_\mathrm{a}}\right)
    \frac{\partial^2\varphi}{\partial\mathbf{a}^2} .
```

The second term of $\bar{\mathbf{K}}$ comes from the curvature of the chord
rotation $\varphi$, the only non-linear entry of $\mathbf{f}$ in terms of the
displacements. The tangent is the exact derivative of the internal force
(checked numerically). Both are rotated to the global system with the
rotation of the undeformed element.

The consistent mass matrix in the element system is that of a linear axial
and a cubic transverse interpolation (without rotary inertia),

```{math}
\bar{\mathbf{M}} = \frac{\rho A L}{420}
\begin{bmatrix}
140 & 0 & 0 & 70 & 0 & 0 \\
0 & 156 & 22L & 0 & 54 & -13L \\
0 & 22L & 4L^2 & 0 & 13L & -3L^2 \\
70 & 0 & 0 & 140 & 0 & 0 \\
0 & 54 & 13L & 0 & 156 & -22L \\
0 & -13L & -3L^2 & 0 & -22L & 4L^2
\end{bmatrix} .
```

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Deformation quantities | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v`, `rz` | $\varphi$, $\psi_\mathrm{s}$, $\psi_\mathrm{a}$, $e$ | none |
| 3D | not available | – | – |

The element vector is ordered per node: $[u_1, v_1, \theta_1, u_2, v_2,
\theta_2]$. The element uses only the first two coordinates of the nodes; it
is not meant for 3D meshes.

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 2 | straight line | none; all integrals are evaluated in closed form |

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` computes
  $\bar{\mathbf{K}}$ and $\bar{\mathbf{f}}_\mathrm{int}$ and rotates them to
  the global system; `getInternalForce` computes only the internal force.
  Both use the total displacements, so the element needs no history.
- **External force** (self-weight): when `bodyForce` is set, `getExternalForce`
  adds $\tfrac{1}{2}\rho A L\,\mathbf{g}$ to the `u` and `v` entries of both
  nodes, with $\mathbf{g} = (0, -9.81)$ fixed in the code (gravity in the
  negative global $y$-direction, in m/s²; the other quantities must be in
  consistent units). This load is added in full to the external force vector
  of the solvers that assemble it (for example the
  [LinearSolver](../solvers/LinearSolver.md),
  [NonlinearSolver](../solvers/NonlinearSolver.md) and
  [BuckEigSolver](../solvers/BuckEigSolver.md)); it is not multiplied by the
  load factor. The [RiksSolver](../solvers/RiksSolver.md) does not assemble
  element external forces, so it ignores the self-weight.
- **Mass**: `getMassMatrix` returns the consistent mass matrix
  $\bar{\mathbf{M}}$, rotated to the global system, in `elemdat.mass`. The
  lumped mass `elemdat.lumped` is the vector of column sums of this matrix.
  For the transverse and rotational degrees of freedom these sums are not a
  valid lumped mass: they add terms of different dimensions (for $L = 1$:
  translational masses 0.521 and 0.479 times $\rho A L$ instead of 0.5, and a
  negative rotational mass at the second node). The consistent mass is used by
  the [DynEigSolver](../solvers/DynEigSolver.md); the lumped mass by the
  [ExplicitSolver](../solvers/ExplicitSolver.md), which should therefore not
  be used with this element.
- **Dissipation**: none.
- **Output**: the element writes no nodal or element output.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"BeamNL"` |
| `E` | Young's modulus, in consistent units. | Float | Required |
| `A` | Cross-sectional area. | Float | Required |
| `I` | Second moment of area for bending in the plane of the mesh. | Float | Required |
| `G` | Shear modulus; enters only the term with $\bar{\gamma}$ (see *Governing equations*). | Float | Required |
| `rho` | Mass density. | Float | Required for mass matrices and for `bodyForce` |
| `bodyForce` | Add the self-weight $\rho A g$ as an external load. | Boolean | Optional; default `false` |

The constructor computes `EA`, `EI` and `GA`, so a missing `E`, `A`, `I` or
`G` gives an `AttributeError` when the mesh is read. A missing `rho` gives an
`AttributeError` only when the mass matrix or the self-weight is computed.
Other keys are accepted and ignored.

### Material

The element does not use a `material` block; the density `rho` is an element
key.

## Examples

### Example 1: Euler buckling of a pinned column

A column of length 10, pinned at both ends and modelled with ten elements, is
loaded by an axial compressive force of 0.1 at its end. The
[BuckEigSolver](../solvers/BuckEigSolver.md) computes the critical load
factors:

```text
BeamElem =
{
  type = "BeamNL";
  
  E = 1.0e5;
  A = 0.1;
  I = 1.0e-3;
  G = 50.0;
  rho = 10.0;
};
```

The group name `BeamElem` must match the group name in the `<Elements>` block
of the mesh file `eulerBuck.dat`. The first load factor, 98.9, agrees with the
Euler load $\pi^2 EI/L^2 = 9.87$ divided by the applied force 0.1. The key
`rho` is not used in this analysis, and `G` has only a second-order effect
(see *Governing equations*). Source:
[`examples/solver/buckEigSolver/eulerBuck.pro`](../../examples/solver/buckEigSolver/eulerBuck.pro).

### Example 2: buckling of a vertical column under self-weight

The same element group with `bodyForce = True;` is used for a vertical
column of length 10, clamped at its base and loaded only by its own weight.
The [BuckEigSolver](../solvers/BuckEigSolver.md) gives the factor by which the
weight must be multiplied to buckle the column: 0.0789, close to the
analytical value $7.837\,EI/(\rho A g L^3) = 0.0799$ for a distributed
weight (the element applies the weight as nodal forces). Source:
[`examples/elements/beam/verticalColumn.pro`](../../examples/elements/beam/verticalColumn.pro).

### Example 3: natural frequencies of a cantilever

The same element group is used for a horizontal cantilever of length 10 with
the [DynEigSolver](../solvers/DynEigSolver.md), which uses the consistent mass
matrix. The first natural frequency, 0.352 rad/s, agrees with the analytical
value $1.875^2\sqrt{EI/(\rho A L^4)} = 0.352$. Source:
[`examples/solver/dynEigSolver/beamDyn.pro`](../../examples/solver/dynEigSolver/beamDyn.pro).

### Example 4: hinged frame

The frame of the [KirchhoffBeam](kirchhoffbeam.md) and
[TimoshenkoBeam](timoshenkobeam.md) examples, computed with ten two-node
`BeamNL` elements and the [RiksSolver](../solvers/RiksSolver.md):

```text
BeamElem =
{
  type = "BeamNL";
  E    = 7.2e6;
  A    = 6.0;
  I    = 2.0;
  G    = 5e6;
};
```

The mesh file `Frame2.dat` uses every second node of `Frame.dat`. The header
of this input file says that the Timoshenko beam element is used; the file
uses `BeamNL`. Source:
[`examples/ch09/Frame.pro`](../../examples/ch09/Frame.pro).

### Additional examples

No other input files use this element.

## Developer notes

### Source and classes

- Source file: `pyfem/elements/BeamNL.py`, class `BeamNL`, derived from
  `Element` (`pyfem/elements/Element.py`). It uses no helper modules; the
  rotations are done by its own methods.
- API reference: {py:class}`pyfem.elements.BeamNL.BeamNL`.
- `self.family = "BEAM"`, so the VTK output draws the element as a line.

### Hooks

| Method | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | stiffness and internal force |
| `getInternalForce` | yes | internal force only |
| `getExternalForce` | yes | self-weight when `bodyForce` is set |
| `getMassMatrix` | yes | consistent mass; lumped mass by column sums |
| `getDissipation` | no | |

### Data flow

- `getT( elemdat )` returns the length $L$ and the $2\times 2$ rotation
  matrix of the undeformed element. `glob2loc` and `loc2glob` apply it to the
  translations of both nodes (indices 0–1 and 3–4) of a vector or matrix of
  size 6.
- `getF( state , length )` returns $\mathbf{f} = [\varphi, \psi_\mathrm{s},
  \psi_\mathrm{a}, e]$.
- `getFvar( f , length )` returns $\partial U/\partial\mathbf{f}$ and
  `getSvar( f , length )` returns $\partial^2 U/\partial\mathbf{f}^2$; both
  are generated code (variables `t1`, `t2`, ...). They were checked against
  the energy $U$ above by finite differences.
- `getTransformation( u , fvar , length )` returns $\mathbf{A}$ and the second
  term of $\bar{\mathbf{K}}$ (`kt1`), built from the second derivatives of
  $\varphi$ (`b00`, `b01`, `b11`).

### History

The element stores no history; all quantities follow from the total
displacements.

### Pitfalls

- The axial stiffness in a rotated configuration is
  $EA\cos^2\varphi + GA\sin^2\varphi$ (see *Governing equations*); a change of
  `G` changes the post-buckling response.
- The lumped mass vector (`sum(elemdat.mass)`) is not a usable lumped mass
  for the transverse and rotational degrees of freedom.
- The gravitational acceleration 9.81 and its direction are fixed in
  `getExternalForce`.
- `BeamLin` contains copies of `getT`, `glob2loc`, `loc2glob`,
  `getMassMatrix` and `getExternalForce` of this class; see
  [BeamLin](beamlin.md).

## See also

- [KirchhoffBeam](kirchhoffbeam.md), [TimoshenkoBeam](timoshenkobeam.md):
  three-node non-linear beam elements
- [BuckEigSolver](../solvers/BuckEigSolver.md),
  [DynEigSolver](../solvers/DynEigSolver.md),
  [RiksSolver](../solvers/RiksSolver.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 9.1, pp. 307–317: shallow arch, axial strain
- Section 9.3, pp. 321–328: corotational elements
