# DistributedLoad

The `DistributedLoad` element applies a distributed load (a traction or a
pressure) on a boundary of a continuum mesh. It is defined on the boundary
edges (2D) or faces (3D) of the mesh and adds only an external force vector:
it has no stiffness, no internal force and no material.

The dimension follows from the mesh. In 2D, the element is a line with the
degrees of freedom `u` and `v` per node; in 3D, a surface with `u`, `v` and
`w`. Loads on single nodes are given in the `<ExternalForces>` block of the
mesh file instead.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The external force vector follows from the virtual work of the boundary
tractions and the spatial discretisation, Sections 2.1 and 2.2 (pp. 31–38)
of *Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012).

% TODO book reference: equation number of the external force vector in
% Section 2.2

### Kinematics

The element has no strains. It interpolates the virtual displacements on
the boundary with the shape functions $h_k$ of the edge or face:
$\delta\mathbf{u} = \mathbf{N}\,\delta\mathbf{a}$, where $\mathbf{N}$ has
$h_k$ on the diagonal of the block of node $k$.

### Governing equations

The distributed load contributes the external virtual work

```{math}
\delta W_{\mathrm{ext}} = \int_{\Gamma} \delta\mathbf{u}^{\mathrm{T}}
\, \mathbf{t} \, \mathrm{d}\Gamma ,
```

with the traction

```{math}
\mathbf{t} = \lambda \, \hat{\mathbf{t}}
\qquad \text{or} \qquad
\mathbf{t} = \lambda \, p \, \mathbf{n} ,
```

where $\hat{\mathbf{t}}$ is the traction vector `trac`, $p$ the pressure
`pressure`, $\mathbf{n}$ the unit normal of the element and $\lambda$ the
load factor of the solver (see
[Load factor](#distributedload-load-factor)).

### Discretisation

```{math}
\mathbf{f}_{\mathrm{ext}} = \lambda \sum_i w_i \,
\mathbf{N}_i^{\mathrm{T}} \mathbf{t}_i ,
```

where $w_i$ is the Gauss weight times the length (2D) or area (3D) Jacobian
of the edge or face in the undeformed configuration. The extra factor
$\lambda$ is applied by the element after the integration, in addition to
the $\lambda$ in $\mathbf{t}$.

The normal is constant over the element. It is the cross product of two
edge vectors from node 1:

```{math}
\mathbf{n} = \frac{\mathbf{a} \times \mathbf{b}}
{\| \mathbf{a} \times \mathbf{b} \|} ,
```

with, in 2D, $\mathbf{a} = \mathbf{x}_2 - \mathbf{x}_1$ (two nodes) or
$\mathbf{a} = \mathbf{x}_3 - \mathbf{x}_1$ (three nodes) and
$\mathbf{b} = \mathbf{e}_z$, and in 3D $\mathbf{a} = \mathbf{x}_2 -
\mathbf{x}_1$ and $\mathbf{b} = \mathbf{x}_3 - \mathbf{x}_1$. When the
boundary of a 2D domain is numbered counterclockwise, or the face of a 3D
element counterclockwise seen from outside, $\mathbf{n}$ points out of the
body. A positive `pressure` then pulls on the boundary (tension); use a
negative value for a compressive pressure.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Components of `trac` | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v` | 2 | none |
| 3D | `u`, `v`, `w` | 3 | none |

### Element shapes and integration

The shape is chosen by `getShapeData` from the dimension and the number of
nodes; the integration rule is the default Gauss rule of that shape. Not
every combination accepted by the code works:

| Mesh | Nodes | Shape | Points | Status |
| --- | --- | --- | --- | --- |
| 2D | 2 | `Line2` | 2 | works with `trac`; fails with `pressure` |
| 2D | 3 | `Line3` | 3 | fails |
| 3D | 3 | (none) | – | fails |
| 3D | 4 | `Quad4` | 4 (2 × 2) | works |
| 3D | 6 | `Tria6` | 3 | works |
| 3D | 8 | `Quad8` | 9 (3 × 3) | fails |

The failures, verified by calling the element:

- **2D with `pressure`**: the normal is a vector with three components and
  cannot be multiplied with the $2 \times 4$ matrix $\mathbf{N}$
  (`ValueError`). In 2D, only `trac` can be used.
- **2D, three nodes**: `getElemShapeData` fails for `Line3` in a 2D mesh
  (`ValueError`, shapes not aligned).
- **3D, three nodes**: the shape data are never computed for this case
  (`UnboundLocalError`).
- **3D, eight nodes**: with the `Quad8` node order of PyFEM (corner,
  mid-side, corner, ...), nodes 1, 2 and 3 lie on one edge, the cross
  product is zero and the normal cannot be normalised
  (`ZeroDivisionError`). This also happens with `trac`.

Other node counts stop with a `RuntimeError`.

### Element computations

- **External force**: `getExternalForce` integrates
  $\mathbf{N}^{\mathrm{T}}\mathbf{t}$ and multiplies the result by the load
  factor once more. The result is written to `elemdat.fint`, which
  `assembleExternalForce` adds to the global external force vector.
- **Stiffness and internal force**: none; the element has no
  `getTangentStiffness` and no `getInternalForce`. The load does not follow
  the deformation (a dead load).
- **Mass and dissipation**: none.
- **Output**: none.

(distributedload-load-factor)=
### Load factor

The element takes $\lambda$ from the solver status (`solverStat.lam`) and
applies it twice: once in the traction and once after the integration. The
applied load is therefore $\lambda^2$ times the input value:

| Solver | $\lambda$ in the element | Applied load |
| --- | --- | --- |
| `LinearSolver`, `StaggeredSolver`, `DissipatedEnergySolver`, `BuckEigSolver` | 1 (not changed by the solver) | the input value (`DissipatedEnergySolver` scales it as its reference load) |
| `NonlinearSolver`, `ReducedOrderSolver` | the load factor of the step | $\lambda^2$ times the input value |
| `RiksSolver`, `ExplicitSolver` | – | none; these solvers do not call `assembleExternalForce` |

With `NonlinearSolver` and the default `loadFunc = "t"`, a traction of 1
gives a stress of 1, 4 and 9 in the first three steps (checked with the
illustration of Example 1).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"DistributedLoad"` |
| `trac` | Traction vector $\hat{\mathbf{t}}$, one component per coordinate direction, in consistent units (force per length in 2D, per area in 3D). | Array | Required if `pressure` is not given |
| `pressure` | Magnitude $p$ of a load along the element normal $\mathbf{n}$; positive along $\mathbf{n}$. | Float | Required if `trac` is not given; 3D only |

When both keys are given, `pressure` is used. When neither is given, the
element stops with `RuntimeError: Define either pressure or trac` at the
first assembly of the external force. The element has no `material` block.

## Examples

No input file in `examples/` or `exercises/` uses `DistributedLoad`. The
examples below are illustrations written for this page; they were run with
the current code.

### Example 1: traction on the top edge of a 2D block

This is an illustration; it is not an input file of the repository. A
$2 \times 1$ plane-stress block is fixed at the bottom and pulled at the
top edge with a traction of 1 in the $y$-direction. The mesh file contains
the load element `LoadElem` on the top edge, numbered from right to left
so that the boundary runs counterclockwise:

```text
<Nodes>
1 0.0 0.0 ;
2 2.0 0.0 ;
3 2.0 1.0 ;
4 0.0 1.0 ;
</Nodes>

<Elements>
1 'ContElem' 1 2 3 4 ;
2 'LoadElem' 3 4 ;
</Elements>

<NodeConstraints>
u[1] = 0.0;
v[1] = 0.0;
v[2] = 0.0;
</NodeConstraints>
```

The group names `ContElem` and `LoadElem` in the `<Elements>` block must
match the element groups of the `.pro` file:

```text
input = "block.dat";

ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStress";
    E    = 1000.0;
    nu   = 0.0;
  };
};

LoadElem =
{
  type = "DistributedLoad";
  trac = [ 0.0 , 1.0 ];
};

solver =
{
  type = "LinearSolver";
};

outputModules = ["output"];

output =
{
  type = "OutputWriter";
  onScreen = true;
};
```

The nodal forces are 1.0 at nodes 3 and 4 (half the total load of 2 each),
and the stress is $\sigma_{yy} = 1$.

### Example 2: pressure on a hexahedron face

This is an illustration; it is not an input file of the repository. In 3D,
the load element on the top face $z = 1$ of an eight-node hexahedron lists
the face nodes counterclockwise seen from above, so that $\mathbf{n} =
\mathbf{e}_z$ points out of the body:

```text
<Elements>
1 'ContElem' 1 2 3 4 5 6 7 8 ;
2 'LoadElem' 5 6 7 8 ;
</Elements>
```

```text
LoadElem =
{
  type     = "DistributedLoad";
  pressure = 1.0;
};
```

With nodes 5 to 8 at $(0,0,1)$, $(1,0,1)$, $(1,1,1)$ and $(0,1,1)$, the face
is pulled outward with $\sigma_{zz} = 1$. Use `pressure = -1.0` to push on
the face.

## Developer notes

### Source and classes

- Source: `pyfem/elements/DistributedLoad.py`, class `DistributedLoad`,
  derived from `Element` (`pyfem/elements/Element.py`).
- Helper: `getElemShapeData` from `pyfem/util/shapeFunctions.py`.
- API reference: {py:class}`pyfem.elements.DistributedLoad.DistributedLoad`.

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getExternalForce` | yes | writes the load into `elemdat.fint` |
| `getTangentStiffness` | no | the assembled `elemdat.stiff` stays zero |
| `getInternalForce` | no | |
| `getMassMatrix` | no | |
| `getDissipation` | no | |
| `commit` | no | the no-op of `Element` is used |

### Methods

- `getShapeData( elemdat )` chooses the shape from `self.rank` and the
  number of nodes, computes two direction vectors with
  `getDirection( crd , i , j )` ($\mathbf{x}_i - \mathbf{x}_j$, padded to
  three components) and stores the unit normal in every integration point
  as `iData.normal`.
- `getNmatrix( h )` builds the `rank` × (`rank` × nodes) matrix
  $\mathbf{N}$.
- `getTraction( normal )` returns `solverStat.lam * pressure * normal` or
  `solverStat.lam * trac`.
- `loadFactor()` (from `Element`) returns `solverStat.lam` again; it is
  used to scale `elemdat.fint` at the end of `getExternalForce`.

### Pitfalls

- The load is scaled by $\lambda^2$; see
  [Load factor](#distributedload-load-factor).
- `trac` is converted to a NumPy array in the constructor; its length must
  equal the dimension of the mesh.
- The constructor sets `self.family = "SURFACE"` before calling
  `Element.__init__`, which resets it to `"CONTINUUM"`. `MeshWriter`
  therefore writes the load elements as continuum cells: a line in 2D, but
  a four-node face in 3D becomes a tetrahedron. Restrict the VTK output to
  the continuum group with `elementGroup` in the `MeshWriter` block.
- The normal uses only nodes 1 to 3 and is constant over the element; it is
  exact only for straight edges and flat faces.
- The load acts on the undeformed geometry; there is no follower-load
  stiffness.

See also [developing elements](../develop/elements_dev.md).

## See also

- [`SmallStrainContinuum`](smallstraincontinuum.md): the continuum element
  that carries the load
- [`LinearSolver`](../solvers/LinearSolver.md) and
  [`NonlinearSolver`](../solvers/NonlinearSolver.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Sections 2.1 and 2.2, pp. 31–38: virtual work of the external loads and
  the external force vector
