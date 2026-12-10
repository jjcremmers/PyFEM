# FiniteStrainAxiSym

`FiniteStrainAxiSym` is a displacement-based continuum element for
geometrically non-linear analysis of axisymmetric bodies under axisymmetric
loading: large displacements and finite strains, without torsion. It uses a
total Lagrangian formulation with the Green–Lagrange strain and the second
Piola–Kirchhoff stress. The mesh is a 2D mesh of the cross-section of the
body in the $r$–$z$ plane: the first coordinate of a node is the radius
$r$, the second the axial coordinate $z$, and the $z$-axis is the axis of
symmetry. Each node has the degrees of freedom `u` (radial displacement) and
`v` (axial displacement).

The element is the axisymmetric counterpart of
[FiniteStrainContinuum](finitestraincontinuum.md). The geometrically
non-linear formulation of continuum elements is described in Section 3.4
(pp. 91–100) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012).
For small deformations, use [SmallStrainAxiSym](smallstrainaxisym.md).

% TODO book reference: whether and where the book treats axisymmetric
% kinematics (hoop stretch 1 + u/R, integration over 2 pi R)

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

### Kinematics

The deformation measures are those of Section 3.3 (pp. 85–91) of the book.
With the reference coordinates $(R, Z)$ and the displacements $u(R,Z)$ and
$v(R,Z)$, the deformation gradient in the directions $(r, z, \theta)$ is

```{math}
\mathbf{F} =
\begin{bmatrix}
1 + \partial u/\partial R & \partial u/\partial Z & 0 \\
\partial v/\partial R & 1 + \partial v/\partial Z & 0 \\
0 & 0 & 1 + u/R
\end{bmatrix} ,
\qquad
\mathbf{E} = \tfrac{1}{2} \left( \mathbf{F}^{\mathrm{T}} \mathbf{F} -
\mathbf{I} \right) .
```

The hoop stretch $F_{\theta\theta} = 1 + u/R$ is the ratio of the current to
the original radius. The element passes the Green–Lagrange strain to the
material as a 3D strain vector in the Voigt order of PyFEM, with the mesh
directions $x = r$, $y = z$ and $z = \theta$, and engineering shear
components:

```{math}
\boldsymbol{\varepsilon} =
\left[ E_{rr},\ E_{zz},\ E_{\theta\theta},\ 0,\ 0,\ 2E_{rz} \right]^{\mathrm{T}} .
```

The material must therefore be a 3D model. Its stress is interpreted as the
second Piola–Kirchhoff stress $\mathbf{S}$, and its tangent as $\mathbf{D} =
\partial\mathbf{S}/\partial\mathbf{E}$; a linear-elastic material such as
[Isotropic](../materials/isotropic.md) gives the St. Venant–Kirchhoff model.

### Governing equations

The principle of virtual work in the reference configuration, for the full
body of revolution, becomes an integral over the reference cross-section
$A_0$:

```{math}
\int_{A_0} \delta\mathbf{E} : \mathbf{S}\; 2\pi R\,\mathrm{d}A_0 =
\delta\mathbf{a}^{\mathrm{T}}\,\mathbf{f}_{\mathrm{ext}} .
```

The factor $2\pi$ is included: all nodal forces, internal and external,
are the total forces on the full ring through the node. External forces in
the mesh file must be given in the same way.

### Discretisation

With the shape functions $h_i$ and $R = \sum_i h_i R_i$, the element works
with the four components $rr$, $zz$, $\theta\theta$, $rz$. The variation of
the strain is $\delta\boldsymbol{\varepsilon} =
\mathbf{B}_{\mathrm{L}}\,\delta\mathbf{a}$ with, for node $i$
($h_{i,R} = \partial h_i/\partial R$):

```{math}
\mathbf{B}_{\mathrm{L},i} =
\begin{bmatrix}
h_{i,R} F_{11} & h_{i,R} F_{21} \\
h_{i,Z} F_{12} & h_{i,Z} F_{22} \\
h_i F_{33} / R & 0 \\
h_{i,Z} F_{11} + h_{i,R} F_{12} & h_{i,R} F_{22} + h_{i,Z} F_{21}
\end{bmatrix} .
```

The internal force vector and the tangent stiffness matrix are

```{math}
\mathbf{f}_{\mathrm{int}} = \sum_k \mathbf{B}_{\mathrm{L}}^{\mathrm{T}}
\hat{\mathbf{S}}\; 2\pi R_k\, w_k ,
\qquad
\mathbf{K} = \sum_k \left( \mathbf{B}_{\mathrm{L}}^{\mathrm{T}}
\hat{\mathbf{D}}\, \mathbf{B}_{\mathrm{L}} + \mathbf{K}_{\mathrm{g}}
\right) 2\pi R_k\, w_k ,
```

with $\hat{\mathbf{S}} = [S_{rr}, S_{zz}, S_{\theta\theta},
S_{rz}]^{\mathrm{T}}$ and $\hat{\mathbf{D}}$ the corresponding $4 \times 4$
part of the material tangent, and $w_k$ the Gauss weight times
$|\det\mathbf{J}|$ of the reference element. The geometric stiffness has,
for the nodes $i$ and $j$, the term

```{math}
g_{ij} = S_{rr}\, h_{i,R} h_{j,R} + S_{zz}\, h_{i,Z} h_{j,Z} +
S_{rz} \left( h_{i,R} h_{j,Z} + h_{i,Z} h_{j,R} \right)
```

in both the $u$–$u$ and the $v$–$v$ positions, and in addition
$S_{\theta\theta}\, h_i h_j / R^2$ in the $u$–$u$ position. $\mathbf{K}$ is
the exact linearisation of $\mathbf{f}_{\mathrm{int}}$ for a consistent
material tangent (verified with finite differences). The consistent mass
matrix is $\mathbf{M} = \sum_k \rho\,\mathbf{N}^{\mathrm{T}}\mathbf{N}\;
2\pi R_k\, w_k$, and the lumped mass vector is its row sum.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain and stress components | Output labels |
| --- | --- | --- | --- |
| 2D ($r$, $z$) | `u` (radial), `v` (axial) | 4 in the element: $rr$, $zz$, $\theta\theta$, $rz$; 6 in the material | from the material; for `Isotropic`: `S11` ($rr$), `S22` ($zz$), `S33` ($\theta\theta$), `S23` and `S13` (zero), `S12` ($rz$) |

The output stresses are components of the second Piola–Kirchhoff stress.
The element is for 2D meshes only: in a 3D mesh, the constructor prints
`Error` but does not stop the analysis.

### Element shapes and integration

| Mesh | Nodes | Shape | Integration points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 2D | 6 | `Tria6` | 3 |
| 2D | 8 | `Quad8` | 9 (3 × 3) |
| 2D | 9 | `Quad9` | 9 (3 × 3) |

The terms with $1/R$ require $R > 0$ at every integration point. Nodes on
the axis are allowed, because the Gauss points lie inside the element.

### Element computations

- **Stiffness and internal force.** At every integration point the element
  computes $\mathbf{F}$ and $\mathbf{E}$, calls the material, reduces the
  stress and the tangent to four components, and adds the material and
  geometric stiffness. The strain increment (`dstrain`) is not passed to
  the material: material models that use it (for example `Isotropic` with
  `incremental = true`, plasticity and visco-elastic models) stop with an
  `AttributeError`. Use a total-strain 3D material such as
  [Isotropic](../materials/isotropic.md) or
  [TransverseIsotropic](../materials/transverseisotropic.md).
- **External force.** Not computed by the element. Loads are nodal forces
  (total ring forces) or prescribed displacements in the mesh file.
- **Mass.** The consistent mass matrix and the lumped mass vector are
  computed in the reference configuration with the density `rho` of the
  material block, including the factor $2\pi R$.
- **Dissipation.** Not implemented; the element does not contribute to the
  dissipation in [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md).
- **Output.** The output of the material at every integration point is added
  to all nodes of the element; the nodal value is the average over all
  integration points of all elements connected to the node.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"FiniteStrainAxiSym"`. |
| `method` | Kinematic formulation: `"TL"` (total Lagrangian) or `"UL"` (updated Lagrangian). | String | Optional; default `"TL"`. Use `"TL"`; see the warning below. |
| `material` | Material model of the element group. | Block | Required; a 3D total-strain material, see [Material](#finitestrainaxisym-material). |

The name of the element group (for example `ContElem`) must be the name used
in the `<Elements>` block of the mesh file. With any other value of
`method`, the tangent stiffness routine only prints `Error` and adds no
stiffness, and the internal force routine stops with a `RuntimeError`.

```{warning}
The updated Lagrangian option (`method = "UL"`) has the same shortcomings
as in [FiniteStrainContinuum](#finitestraincontinuum-parameters): the
B-matrices, the radius and the integration weights are evaluated in the
configuration at the start of the load step, while the stress is computed
from the total Green–Lagrange strain and is used without transformation. The
tangent is not consistent with the internal force: with `"UL"`, the first
step of the example below needs seven iterations instead of four, and the
second step does not converge. No input file in `examples/` uses `"UL"`.
```

(finitestrainaxisym-material)=
### Material

The `material` block contains the `type` of the material model and its
parameters; see the [materials overview](../materials/overview.md). The
material must return six stress components and a $6 \times 6$ tangent for a
six-component strain, and must not need the strain increment. 2D models
such as `PlaneStress` and `PlaneStrain` cannot be used. The `Kinematics`
object passed to the material also contains the $3 \times 3$ tensors `F`,
`F0` (at the start of the load step), `E` and `E0`.

The element itself reads one key from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density in the reference configuration, in consistent units. | Float | Required only for analyses that need the mass matrix (for example `ExplicitSolver`, `DynEigSolver`). |

## Examples

### Example 1: hollow cylinder under large axial extension

From
[`examples/elements/axisymmetric/axisymmetric_finitestrain4.pro`](../../examples/elements/axisymmetric/axisymmetric_finitestrain4.pro):

```text
ContElem =
{
  type = "FiniteStrainAxiSym";

  material =
  {
    type = "Isotropic";
    E    = 1.e6;
    nu   = 0.25;
  };
};

solver =
{
  type = "NonlinearSolver";

  maxCycle = 20;
};
```

The mesh file `axisymmetric_finitestrain4.dat` contains a hollow cylinder
with inner radius 2, outer radius 10 and height 10, meshed with 2 × 2
four-node elements of the group `ContElem` (for example
`1 "ContElem" 0 1 4 3;`). The bottom nodes have `v = 0` and the top nodes a
prescribed `v = 1.0`. The [NonlinearSolver](../solvers/NonlinearSolver.md)
applies a prescribed value as an increment per load step (it is multiplied
by the increment of the load factor, which is 1 per step by default), so
after the 20 steps the top edge has moved by 20, three times the original
height. All steps converge with the default `"TL"` formulation.

### Additional examples

The example above is the only input file in `examples/` that uses
`FiniteStrainAxiSym`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/FiniteStrainAxiSym.py`, class
  {py:class}`pyfem.elements.FiniteStrainAxiSym.FiniteStrainAxiSym`, derived
  from {py:class}`pyfem.elements.Element.Element`.
- Helpers: `getElemShapeData` in `pyfem/util/shapeFunctions.py`,
  {py:class}`pyfem.util.kinematics.Kinematics` and
  {py:class}`pyfem.materials.MaterialManager.MaterialManager` (`self.mat`).

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | Dispatches to `getTLTangentStiffness` or `getULTangentStiffness`. |
| `getInternalForce` | yes | Dispatches to `getTLInternalForce` or `getULInternalForce`. |
| `getExternalForce` | no | |
| `getMassMatrix` | yes | Reference configuration, weight `2.0*pi*r*iData.weight`. |
| `getDissipation` | no | |
| `commit` | inherited | No-op of `Element`. |

### Kinematics and B-matrices

- `self.method = "TL"` is set before `Element.__init__`, so the input value
  overwrites it. `self.rank` is not set by this class; it is copied from the
  element properties by `Element.__init__`.
- `getKinematics( dphi , h , elemdat , r )` creates a new `Kinematics(3, 6)`
  per integration point and sets `F`, `F0`, `E`, `E0` and `strain`, but not
  `dstrain`. The local variable `dE = kin.E - kin.E0` is computed and not
  used.
- `getBmatrix( dphi , phi , F , r )` gives the $4 \times 2n$ matrix
  $\mathbf{B}_{\mathrm{L}}$; `getULBmatrix( dphi , phi , r )` the
  small-strain axisymmetric B-matrix in the configuration at the start of
  the step.
- The geometric stiffness is added node by node in a double loop in
  `getTLTangentStiffness` and `getULTangentStiffness`; there is no
  `getBNLmatrix` as in `FiniteStrainContinuum`.
- `stress6to4` and `tang6to4` select the components 0, 1, 2 and 5 of the
  material stress and tangent.

### Material history

The element stores no history itself. `MaterialManager` keeps one material
object per integration point, selected by the order of the calls to
`self.mat.getStress` after `element.mat.reset()`; every hook calls it once
per integration point.

### Pitfalls

- An invalid `method` is handled differently by the two dispatchers:
  `getTangentStiffness` prints `Error` and returns, `getInternalForce`
  raises a `RuntimeError`.
- The UL branch uses the radius and the shape-function derivatives of
  `elemdat.coords + state0`, with `state0 = elemdat.state - elemdat.Dstate`,
  and the stress of the material without push-forward. In a
  finite-difference check the UL tangent differs from the derivative of the
  UL internal force by about 10 %.

### Using the element as a base class

No class in PyFEM derives from `FiniteStrainAxiSym`. A derived class can
reuse `getKinematics`, `getBmatrix`, `stress6to4` and `tang6to4`; see
[developing elements](../develop/elements_dev.md).

## See also

- [FiniteStrainContinuum](finitestraincontinuum.md): the plane and 3D
  version.
- [SmallStrainAxiSym](smallstrainaxisym.md): the geometrically linear
  axisymmetric element.
- [Isotropic](../materials/isotropic.md),
  [TransverseIsotropic](../materials/transverseisotropic.md).
- [Elements overview](overview.md).
- [Developing elements](../develop/elements_dev.md).

### Textbook

- Section 3.3, pp. 85–91: stress and deformation measures in continua.
- Section 3.4, pp. 91–100: geometrically non-linear formulation of
  continuum elements.
