# Spring

The `Spring` element is a two-node linear spring for two-dimensional
analyses. It connects two nodes with an axial stiffness `k` along the line
through the *undeformed* nodes. Use it for elastic supports and simple
connections, as in the shallow truss example of the book, where a spring
supports the loaded node of two [Truss](truss.md) elements.

The element works in 2D meshes only and has the degrees of freedom `u` and `v`
at both nodes. The stiffness is an element key; the element does not use a
`material` block.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The spring is part of the shallow truss problem in Section 3.2 (pp. 76–85) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012).

### Kinematics

The element coordinate system has its $\bar{x}$-axis along the line from the
first to the second node in the undeformed configuration. With $\bar{u}_i$ the
displacement of node $i$ along this axis, the elongation of the spring is

```{math}
\Delta = \bar{u}_2 - \bar{u}_1 .
```

The direction of the spring is not updated during the analysis: the
elongation is measured along the undeformed axis, so the element is linear
(small displacements).

### Governing equations

The spring force is

```{math}
F = k\,\Delta ,
```

and the internal virtual work is $\delta W_\mathrm{int} = F\,\delta\Delta$.

### Discretisation

In the element system, with
$\bar{\mathbf{a}} = [\bar{u}_1, \bar{v}_1, \bar{u}_2, \bar{v}_2]^\mathrm{T}$,
the code uses

```{math}
\bar{\mathbf{f}}_\mathrm{int} = \begin{bmatrix} -F & 0 & F & 0 \end{bmatrix}^\mathrm{T} ,
\qquad
\bar{\mathbf{K}} = k
  \begin{bmatrix} \mathbf{I} & -\mathbf{I} \\ -\mathbf{I} & \mathbf{I} \end{bmatrix} ,
```

with $\mathbf{I}$ the $2\times 2$ unit matrix. Both are rotated to the global
system with the rotation matrix of the undeformed spring.

Note that $\bar{\mathbf{K}}$ contains the stiffness $k$ in the axial *and* in
the transverse direction, while the internal force has only an axial
component. The matrix is therefore not the derivative of the internal force
in the transverse direction:

- in a non-linear analysis ([NonlinearSolver](../solvers/NonlinearSolver.md),
  [RiksSolver](../solvers/RiksSolver.md)) equilibrium is determined by the
  internal force, so the spring acts only along its axis; the transverse term
  only changes the iterations;
- in a linear analysis ([LinearSolver](../solvers/LinearSolver.md)) the
  displacements are solved from $\mathbf{K}$, so the spring acts with
  stiffness $k$ in both directions, while the internal force computed
  afterwards (`globdat.fint`) contains only the axial part.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Force | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v` | axial spring force $F$ | none |
| 3D | not available | – | – |

The rotation matrix (`getRotationMatrix` in `pyfem/util/transformations.py`)
raises `NotImplementedError` for nodes with three coordinates.

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 2 | line between the nodes | none |

The two nodes must not coincide: the direction of the spring is computed
from their coordinates and the length appears in a denominator. A spring
between two nodes at the same position (a zero-length spring) is therefore
not possible.

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` computes
  $\bar{\mathbf{K}}$ and $\bar{\mathbf{f}}_\mathrm{int}$ and rotates them to
  the global system; `getInternalForce` computes only the internal force.
- **External force**: none.
- **Mass**: none; the element adds nothing to the mass matrix.
- **Dissipation**: none.
- **Output**: none. The spring force is not written; it can be obtained from
  the nodal internal forces (`fint`) in the output modules.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"Spring"` |
| `k` | Spring stiffness (force per unit elongation), in consistent units. | Float | Required; read at the first assembly |

The key is read from the element group (`elemdat.props.k`). A missing key
gives an `AttributeError` when the first stiffness matrix is assembled.

### Material

The element does not use a `material` block.

## Examples

### Example 1: spring support in the shallow truss

The spring connects the fixed node 1 at $(0, 0)$ with the loaded node 4 at
$(0, 0.5)$, so it acts in the vertical direction:

```text
SpringElem =
{
  type = "Spring";
  k    = 100.0;
};
```

The group name `SpringElem` must match the group name in the `<Elements>`
block of the mesh file `ShallowtrussRiks.dat`
(`3 'SpringElem' 1 4 ;`). The two truss members are described on the
[Truss](truss.md) page. Source:
[`examples/ch04/ShallowtrussRiks.pro`](../../examples/ch04/ShallowtrussRiks.pro).

### Additional examples

- [`examples/ch03/ShallowTrussFE.py`](../../examples/ch03/ShallowTrussFE.py):
  the book's Python script of the shallow truss (Section 3.2 of the book),
  with `k = 2000.`. In the current version of PyFEM this script stops with an
  `AttributeError` (`GlobalData` has no attribute `models`); see the
  [Truss](truss.md) page.

## Developer notes

### Source and classes

- Source file: `pyfem/elements/Spring.py`, class `Spring`, derived from
  `Element` (`pyfem/elements/Element.py`).
- Helper functions: `toElementCoordinates` and `toGlobalCoordinates` from
  `pyfem/util/transformations.py`.
- API reference: {py:class}`pyfem.elements.Spring.Spring`.
- `self.family = "BEAM"`, so the VTK output draws the element as a line.

### Hooks

| Method | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | stiffness and internal force |
| `getInternalForce` | yes | internal force only |
| `getExternalForce` | no | |
| `getMassMatrix` | no | the assembled mass contribution is zero |
| `getDissipation` | no | |

### Data flow and history

The element is linear and stores no history. Both methods rotate
`elemdat.state` to the element system and use only `a[2]-a[0]`; the rotated
increment `Da` is computed but not used.

### Pitfalls

- The transverse stiffness in `elKbar` (see *Discretisation* above)
  makes the stiffness matrix inconsistent with the internal force. A spring
  that acts only axially would have `k` only in the entries of $\bar{u}_1$ and
  $\bar{u}_2$; note that such a matrix has no transverse stiffness, so a node
  held only by springs would make the system matrix singular.
- A geometrically non-linear spring (direction following the deformed nodes)
  would need the same treatment as `Truss`: the force along the current
  direction and a geometric stiffness term.

## See also

- [Truss](truss.md): the bar element of the shallow truss example
- [Interface](interface.md): distributed springs (cohesive zones) between
  surfaces
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 3.2, pp. 76–85: PyFEM implementation, the shallow truss problem with
  a spring
