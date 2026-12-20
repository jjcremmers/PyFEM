# Dummy

`Dummy` is a linear-elastic traction–separation law for the
[`Interface`](../elements/interface.md) element. It multiplies every
component of the displacement jump by the same stiffness `D`. There is no
strength, no softening and no history: the interface never fails. Use it to
connect two parts of a mesh with a stiff (penalty) or a compliant layer, to
test interface meshes, or to study the stresses along an interface before a
failure law is introduced. For interfaces that can fail, use the cohesive
laws [`XuNeedleman`](xuneedleman.md) (normal and shear),
[`PowerLawModeI`](powerlawmodei.md) or [`ThoulessModeI`](thoulessmodei.md)
(normal opening only).

## Theory

Interface elements are described in Section 13.1 (pp. 428–436) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012). The cohesive-zone
models, for which `Dummy` is a linear stand-in without failure, are treated
in Section 6.5 (pp. 185–190) of the book.

### Assumptions

The material works on the displacement jump $\mathbf{v}$ that the element
passes in `deformation.strain`, and returns the traction $\mathbf{t}$ in the
same order. For the two-dimensional `Interface` element, these are the
normal and the shear component (see
[Kinematics](#interface-kinematics) on the element page):

```{math}
\mathbf{v} = \begin{bmatrix} v_n \\ v_s \end{bmatrix} , \qquad
\mathbf{t} = \begin{bmatrix} t_n \\ t_s \end{bmatrix} .
```

### Constitutive relation

The traction is linear in the jump, with the same stiffness $D$ for all
components:

```{math}
\mathbf{t} = \mathbf{T}\,\mathbf{v} , \qquad
\mathbf{T} = \frac{\partial \mathbf{t}}{\partial \mathbf{v}} = D\,\mathbf{I} ,
```

that is, $t_n = D\,v_n$ and $t_s = D\,v_s$. The relation is the same for
opening ($v_n > 0$) and for closing ($v_n < 0$): the material does not
distinguish between tension and contact. The stored energy is
$\tfrac{1}{2} D\, \mathbf{v}^{\mathrm{T}} \mathbf{v}$; nothing is dissipated.

## Implementation

### Stress update and tangent

- The matrix $\mathbf{T} = D\,\mathbf{I}$ is built once, in the constructor,
  with the size given by the rank of the mesh.
- `getStress` uses the total jump `deformation.strain` (not the increment)
  and returns $\mathbf{t} = \mathbf{T}\,\mathbf{v}$ and the constant tangent
  $\mathbf{T}$, which is exact.
- There are no history variables.
- The material does not set the dissipation `deformation.g`; with the
  `Interface` element it stays zero (see the dissipation item in the element
  computations of the [Interface](../elements/interface.md) page).

### Stress components and output

| Rank of the mesh | Jump and traction components | Output labels |
| --- | --- | --- |
| 2 | $v_n$, $v_s$ → $t_n$, $t_s$ | `Tn`, `Ts` |
| 3 | $v_n$, $v_{s1}$, $v_{s2}$ → $t_n$, $t_{s1}$, $t_{s2}$ | `Tn`, `Ts1`, `Ts2` |

The output is the traction vector. The `Interface` element is
two-dimensional, so in practice only the first row applies.

### Restrictions

- The rank must be 2 or 3; for another rank the matrix $\mathbf{T}$ is not
  created and the first call of `getStress` stops with an `AttributeError`.
- `D` is not checked. It should be positive; a negative value gives a
  negative-definite interface stiffness.
- The tractions are not bounded: `Dummy` cannot model cracking or
  delamination.
- A very large `D` is used to tie the two faces together, but makes the
  stiffness matrix badly conditioned; a small `D` lets the faces open and
  slide visibly.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"Dummy"` |
| `D` | Stiffness of the interface, for the normal and the shear components, in consistent units (traction per unit jump). | Float | Required |

The material reads no other keys. The rank is set by the element group from
the mesh. The `Interface` element reads no keys from the material block
(see [Material](#interface-material) on the element page).

## Examples

### Example 1: linear interface between two blocks

[`examples/ch13/TractionOscillations.pro`](../../examples/ch13/TractionOscillations.pro)
connects two plane-stress blocks by sixteen interface elements along the
vertical line $x = 0$ and solves the linear problem with `LinearSolver`:

```text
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

The interface stiffness $D = 10^5$ acts in the normal and in the shear
direction; the blocks have $E = 10^6$. With the `OutputWriter`
module of the file, the nodal tractions `Tn` and `Ts` are written for the
interface nodes, and `nan` for the other nodes. The group name
`InterfaceElem` must match the name in the `<Elements>` block of the mesh
file [`TractionOscillations.dat`](../../examples/ch13/TractionOscillations.dat).

### Additional examples

No other input file uses `Dummy`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/Dummy.py`, class
  {py:class}`pyfem.materials.Dummy.Dummy`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- No helper modules.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__( props )` | Copies the keys of the material block (`D`) and builds `self.H` $= D\,\mathbf{I}$ and `self.outLabels` for `props.rank` 2 or 3. |
| `getStress( deformation )` | Returns `self.H @ deformation.strain` and `self.H`; stores the traction in `self.outData`. |
| `getTangent()` | Returns `self.H`. Not called by the `Interface` element or by `MaterialManager`. |

### History and tangent

- No history variables; `commitHistory` of `BaseMaterial` copies an empty
  dictionary.
- The tangent is exact (the law is linear).
- The element must provide `deformation.strain` with as many components as
  the rank. `deformation.dstrain` is not used, and `deformation.g` and
  `deformation.dgdstrain` are not set.

### Deriving a variant

`Dummy` is the smallest possible interface material and a good starting
point for a new cohesive law: keep the component order of the element
(normal first), return the traction and the tangent from `getStress`, set
`self.outLabels`, and set `deformation.g` and `deformation.dgdstrain` when
the law dissipates energy and is to be used with
[`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md) (see
[`XuNeedleman`](xuneedleman.md)). See also
[developing material models](../develop/materials_dev.md).

## See also

- [`Interface`](../elements/interface.md): the element that uses this law
- [`XuNeedleman`](xuneedleman.md), [`PowerLawModeI`](powerlawmodei.md) and
  [`ThoulessModeI`](thoulessmodei.md): cohesive laws with failure
- [Materials overview](overview.md)
- [Developing material models](../develop/materials_dev.md)

### Textbook

- Section 13.1, pp. 428–436: interface elements
- Section 6.5, pp. 185–190: cohesive-zone models
