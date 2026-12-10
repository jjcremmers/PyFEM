# Truss

The `Truss` element is a two-node bar element for two-dimensional,
geometrically non-linear analyses of pin-jointed structures. It carries only
an axial force; it has no bending stiffness. The strain is the Green–Lagrange
strain of the bar, so the element can undergo large displacements and
rotations, while the material response is linear elastic (small strains).

The element works in 2D meshes only and has the degrees of freedom `u` and `v`
at both nodes. The elastic properties are element keys (`E`, `Area`); the
element does not use a `material` block. For a linear spring between two nodes,
see [Spring](spring.md); for elements with bending stiffness, see
[KirchhoffBeam](kirchhoffbeam.md), [TimoshenkoBeam](timoshenkobeam.md) and
[BeamNL](beamnl.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

Truss elements are described in Section 3.1 (pp. 64–76) of *Non-Linear Finite
Element Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). Their implementation in PyFEM, with the shallow
truss as an example, is the subject of Section 3.2 (pp. 76–85) of the book.

### Kinematics

All quantities are expressed in an element coordinate system with the
$\bar{x}$-axis along the *undeformed* bar, from the first to the second node.
With $l_0$ the undeformed length and $\bar{u}_i$, $\bar{v}_i$ the
displacements of node $i$ in this system, the element uses the Green–Lagrange
strain

```{math}
\varepsilon = \frac{\bar{u}_2-\bar{u}_1}{l_0}
  + \frac{1}{2}\left(\frac{\bar{u}_2-\bar{u}_1}{l_0}\right)^2
  + \frac{1}{2}\left(\frac{\bar{v}_2-\bar{v}_1}{l_0}\right)^2
  = \frac{l^2-l_0^2}{2\,l_0^2} ,
```

where $l$ is the current length. The strain is constant along the bar and
does not change under a rigid-body rotation. The stress is linear in this
strain,

```{math}
\sigma = E\,\varepsilon ,
```

and is computed incrementally: $\sigma = \sigma_0 + E\,\Delta\varepsilon$,
with $\sigma_0$ the stress at the end of the previous load step and
$\Delta\varepsilon$ the strain increment in the current step.

### Governing equations

The internal virtual work of the bar is integrated over the undeformed volume
$A\,l_0$, with $A$ the undeformed cross-sectional area:

```{math}
\delta W_\mathrm{int} = \int_{V_0} \sigma\,\delta\varepsilon \,\mathrm{d}V
  = A\,l_0\,\sigma\,\delta\varepsilon .
```

### Discretisation

With the element displacement vector
$\bar{\mathbf{a}} = [\bar{u}_1, \bar{v}_1, \bar{u}_2, \bar{v}_2]^\mathrm{T}$,
the variation of the strain is
$\delta\varepsilon = \mathbf{B}_\mathrm{L}^\mathrm{T}\,\delta\bar{\mathbf{a}}$
with

```{math}
\mathbf{B}_\mathrm{L} = \frac{1}{l_0}
  \begin{bmatrix}
    -\left(1+\dfrac{\bar{u}_2-\bar{u}_1}{l_0}\right) &
    -\dfrac{\bar{v}_2-\bar{v}_1}{l_0} &
    1+\dfrac{\bar{u}_2-\bar{u}_1}{l_0} &
    \dfrac{\bar{v}_2-\bar{v}_1}{l_0}
  \end{bmatrix}^\mathrm{T} .
```

The internal force vector and the tangent stiffness matrix in the element
system are

```{math}
\bar{\mathbf{f}}_\mathrm{int} = A\,l_0\,\sigma\,\mathbf{B}_\mathrm{L} ,
\qquad
\bar{\mathbf{K}} = E\,A\,l_0\,\mathbf{B}_\mathrm{L}\mathbf{B}_\mathrm{L}^\mathrm{T}
  + \frac{\sigma A}{l_0}
  \begin{bmatrix} \mathbf{I} & -\mathbf{I} \\ -\mathbf{I} & \mathbf{I} \end{bmatrix} ,
```

with $\mathbf{I}$ the $2\times 2$ unit matrix. The first part of
$\bar{\mathbf{K}}$ is the material stiffness, the second part the geometric
stiffness. Both are rotated to the global system with the rotation matrix of
the undeformed bar. The tangent is the exact derivative of the internal force
(checked numerically).

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain and stress | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v` | one axial strain and stress, constant per element | none |
| 3D | not available | – | – |

The rotation matrix (`getRotationMatrix` in `pyfem/util/transformations.py`)
raises `NotImplementedError` for nodes with three coordinates.

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 2 | straight bar | none; the strain is constant, so the integral is evaluated in closed form |

The two nodes must not coincide (the length $l_0$ appears in a denominator).

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` computes
  $\bar{\mathbf{K}}$ and $\bar{\mathbf{f}}_\mathrm{int}$ as above and rotates
  them to the global system. `getInternalForce` computes only the internal
  force.
- **External force**: none; loads are applied at the nodes.
- **Mass**: none. The element has no `getMassMatrix` and adds nothing to the
  mass matrix, so it cannot be used in dynamic analyses on its own.
- **Dissipation**: none.
- **Output**: the element writes no nodal or element output. Nodal
  displacements and internal forces (`fint`) are available in the output
  modules, for example [GraphWriter](../io/GraphWriter.md).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"Truss"` |
| `E` | Young's modulus, in consistent units. | Float | Required; read at the first assembly |
| `Area` | Undeformed cross-sectional area. | Float | Required; read at the first assembly |

The keys are read from the element group (`elemdat.props.E`,
`elemdat.props.Area`). The area key is `Area`, not `A` as in the beam
elements. A missing key gives an `AttributeError` when the first stiffness
matrix is assembled. Other keys are accepted and ignored.

### Material

The element does not use a `material` block.

## Examples

### Example 1: shallow truss with a spring, solved with Riks' method

The shallow truss consists of two `Truss` elements and a vertical
[Spring](spring.md) element, loaded by a vertical point load at the top node.
Two element groups are defined, one for each element type:

```text
TrussElem  =
{
  type = "Truss";
  E    = 5e6;
  Area = 1.0;
};

SpringElem =
{
  type = "Spring";
  k    = 100.0;
};
```

The group names `TrussElem` and `SpringElem` must match the group names in
the `<Elements>` block of the mesh file `ShallowtrussRiks.dat`:

```text
<Elements>
  1 'TrussElem' 2 4 ;
  2 'TrussElem' 3 4 ;
  3 'SpringElem' 1 4 ;
</Elements>
```

The snap-through response is traced with the
[RiksSolver](../solvers/RiksSolver.md) (path-following methods are treated in
Section 4.2 of the book). Source:
[`examples/ch04/ShallowtrussRiks.pro`](../../examples/ch04/ShallowtrussRiks.pro).

### Example 2: the shallow truss in a Python script

The book's PyFEM implementation of the shallow truss (Section 3.2 of the book)
builds the same model in Python instead of an input file. The element groups
are `Properties` objects with the same keys:

```python
props = Properties()
props.TrussElem  = Properties( { 'type' : 'Truss'  , 'E' : 5e6 , 'Area' : 1.0 } )
props.SpringElem = Properties( { 'type' : 'Spring' , 'k' : 2000. } )
```

Source:
[`examples/ch03/ShallowTrussFE.py`](../../examples/ch03/ShallowTrussFE.py).
In the current version of PyFEM this script stops with an `AttributeError`
(`GlobalData` has no attribute `models`) at the first assembly, because it
builds `GlobalData` by hand; use Example 1 to run the problem.

### Additional examples

- [`examples/ch03/ShallowTrussStructure.py`](../../examples/ch03/ShallowTrussStructure.py):
  a copy of the script of Example 2, with the same problem.

## Developer notes

### Source and classes

- Source file: `pyfem/elements/Truss.py`, class `Truss`, derived from
  `Element` (`pyfem/elements/Element.py`).
- Helper functions: `toElementCoordinates` and `toGlobalCoordinates` from
  `pyfem/util/transformations.py`.
- API reference: {py:class}`pyfem.elements.Truss.Truss`.
- `self.family = "BEAM"`, so the VTK output draws the element as a line.

### Hooks

| Method | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | stiffness and internal force |
| `getInternalForce` | yes | internal force only |
| `getExternalForce` | no | |
| `getMassMatrix` | no | the assembled mass contribution is zero |
| `getDissipation` | no | |
| `commit` | no | the base class version does nothing |

### Kinematics and data flow

- `toElementCoordinates( elemdat.state , elemdat.coords )` rotates the global
  nodal displacements to the element system of the undeformed bar. The start
  of the step is `a0 = a - Da`, with `Da` the rotated `elemdat.Dstate`.
- `getStrain( a , a0 )` returns the Green–Lagrange strain $\varepsilon$ and
  the increment $\Delta\varepsilon = \varepsilon(a) - \varepsilon(a_0)$.
- `getBL( a )` returns $\mathbf{B}_\mathrm{L}$, `getKNL( sigma , A0 )` the
  geometric stiffness.
- The undeformed length is stored in `self.l0` on every call.

### History

The element stores one history value, `sigma` (the axial stress), with
`setHistoryParameter` / `getHistoryParameter`. It is initialised to `0.` and
committed in the constructor. Each call of `getTangentStiffness` or
`getInternalForce` sets the current value
`sigma = getHistoryParameter('sigma') + E * Depsilon`; the solver commits it
with `globdat.elements.commitHistory()` at the end of a converged step. Since
`E` is constant, the result equals $E\,\varepsilon$ when the history is
consistent. A non-linear stress–strain law can be added by replacing the line
`Dsigma = elemdat.props.E * Depsilon` in both methods, and the material part
of the stiffness by the tangent modulus.

### Pitfalls

- The comments in the code say that `sigma` is "multiplied with the
  undeformed cross-sectional area"; it is not, the area is applied separately
  in the force and stiffness.
- The rotation to the global system uses the undeformed coordinates; the
  geometric non-linearity is entirely contained in $\mathbf{B}_\mathrm{L}$ and
  the geometric stiffness (total Lagrangian formulation).

## See also

- [Spring](spring.md): the spring element of the shallow truss example
- [KirchhoffBeam](kirchhoffbeam.md), [BeamNL](beamnl.md): beam elements with
  bending stiffness
- [RiksSolver](../solvers/RiksSolver.md),
  [NonlinearSolver](../solvers/NonlinearSolver.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 3.1, pp. 64–76: truss elements
- Section 3.2, pp. 76–85: PyFEM implementation, the shallow truss problem
- Section 4.2, pp. 116–124: path-following (arc-length) methods, Example 1
