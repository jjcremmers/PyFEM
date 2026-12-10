# SmallStrainAxiSym

`SmallStrainAxiSym` is a displacement-based continuum element for
axisymmetric bodies under axisymmetric loading, with small displacements and
small strains. The mesh is a 2D mesh of the cross-section of the body in the
$r$–$z$ plane: the first coordinate of a node is the radius $r$, the second
the axial coordinate $z$, and the $z$-axis ($r = 0$) is the axis of
symmetry. Each node has the degrees of freedom `u` (radial displacement) and
`v` (axial displacement).

The element is the axisymmetric counterpart of
[SmallStrainContinuum](smallstraincontinuum.md), whose general small-strain
formulation is described in Section 2.2 (pp. 33–38) of *Non-Linear Finite
Element Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). For large deformations of axisymmetric
bodies, use [FiniteStrainAxiSym](finitestrainaxisym.md).

% TODO book reference: whether and where the book treats axisymmetric
% kinematics (hoop strain u/r, integration over 2 pi r)

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

### Kinematics

With the radial displacement $u(r,z)$ and the axial displacement $v(r,z)$,
the small-strain tensor has four non-zero components: three normal strains
and one shear strain,

```{math}
\varepsilon_{rr} = \frac{\partial u}{\partial r} , \qquad
\varepsilon_{zz} = \frac{\partial v}{\partial z} , \qquad
\varepsilon_{\theta\theta} = \frac{u}{r} , \qquad
\gamma_{rz} = \frac{\partial u}{\partial z} + \frac{\partial v}{\partial r} .
```

The hoop strain $\varepsilon_{\theta\theta}$ couples the radial displacement
to the circumferential direction. The element works internally with the
vector $[\varepsilon_{rr}, \varepsilon_{zz}, \varepsilon_{\theta\theta},
\gamma_{rz}]^{\mathrm{T}}$, but passes a 3D strain vector in the Voigt order
of PyFEM to the material, with the mesh directions $x = r$, $y = z$ and
$z = \theta$:

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{rr},\ \varepsilon_{zz},\ \varepsilon_{\theta\theta},\
0,\ 0,\ \gamma_{rz} \right]^{\mathrm{T}} .
```

The material therefore must be a 3D model (six stress components).

(smallstrainaxisym-governing-equations)=
### Governing equations

The principle of virtual work (Section 2.1, pp. 31–33, of the book) is
written for the full body of revolution. Because all quantities are
independent of $\theta$, the volume integral becomes an integral over the
cross-section $A$:

```{math}
\int_A \delta\boldsymbol{\varepsilon}^{\mathrm{T}} \boldsymbol{\sigma}\,
2\pi r\,\mathrm{d}A = \delta\mathbf{a}^{\mathrm{T}}\,\mathbf{f}_{\mathrm{ext}} .
```

The factor $2\pi$ is included: all nodal forces, internal and external,
are the total forces on the full ring ($360°$) through the node. External
forces in the mesh file must be given in the same way.

(smallstrainaxisym-discretisation)=
### Discretisation

The displacements are interpolated with the isoparametric shape functions
$h_i$ of the 2D element, and the radius at an integration point is
interpolated as $r = \sum_i h_i\,r_i$. For node $i$ the B-matrix is

```{math}
\mathbf{B}_i =
\begin{bmatrix}
\partial h_i/\partial r & 0 \\
0 & \partial h_i/\partial z \\
h_i / r & 0 \\
\partial h_i/\partial z & \partial h_i/\partial r
\end{bmatrix} ,
```

and, with the integration points $k$ and weights $w_k$ (parent weight times
$|\det\mathbf{J}|$),

```{math}
\mathbf{f}_{\mathrm{int}} = \sum_k \mathbf{B}^{\mathrm{T}}
\hat{\boldsymbol{\sigma}}\; 2\pi r_k\, w_k ,
\qquad
\mathbf{K} = \sum_k \mathbf{B}^{\mathrm{T}} \hat{\mathbf{D}}\, \mathbf{B}\;
2\pi r_k\, w_k ,
```

where $\hat{\boldsymbol{\sigma}} = [\sigma_{rr}, \sigma_{zz},
\sigma_{\theta\theta}, \sigma_{rz}]^{\mathrm{T}}$ and $\hat{\mathbf{D}}$
($4 \times 4$) are the components 1, 2, 3 and 6 of the stress vector and the
tangent of the material. $\mathbf{K}$ is the exact linearisation of
$\mathbf{f}_{\mathrm{int}}$ for a consistent material tangent (verified with
finite differences).

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain and stress components | Output labels |
| --- | --- | --- | --- |
| 2D ($r$, $z$) | `u` (radial), `v` (axial) | 4 in the element: $rr$, $zz$, $\theta\theta$, $rz$; 6 in the material | from the material; for `Isotropic`: `S11` ($rr$), `S22` ($zz$), `S33` ($\theta\theta$), `S23` and `S13` (zero), `S12` ($rz$) |

The element is for 2D meshes only. In a 3D mesh, the constructor prints
`Error` but does not stop the analysis.

### Element shapes and integration

The shape follows from the number of nodes, with the default Gauss rule:

| Mesh | Nodes | Shape | Integration points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 2D | 6 | `Tria6` | 3 |
| 2D | 8 | `Quad8` | 9 (3 × 3) |
| 2D | 9 | `Quad9` | 9 (3 × 3) |

The term $h_i / r$ requires $r > 0$ at every integration point. Nodes on
the axis ($r = 0$) are allowed, because the Gauss points lie inside the
element, but the mesh must not extend to negative $r$.

(smallstrainaxisym-element-computations)=
### Element computations

- **Stiffness and internal force.** At every integration point the element
  computes the total strain, expands it to six components, calls the
  material, and reduces the stress and the tangent to the four components
  $rr$, $zz$, $\theta\theta$, $rz$. The strain *increment* is not passed to
  the material: material models that use it (for example `Isotropic` with
  `incremental = true`, plasticity and visco-elastic models) stop with an
  `AttributeError`. Use a total-strain model such as
  [Isotropic](../materials/isotropic.md) or
  [TransverseIsotropic](../materials/transverseisotropic.md).
- **External force.** Not computed by the element. Loads are nodal forces
  (total ring forces, see [Governing equations](#smallstrainaxisym-governing-equations)) or
  prescribed displacements in the mesh file.
- **Mass.** The element has a `getMassMatrix` method, but in the current
  code it stops with a `ValueError` for every element shape (see
  [Developer notes](#smallstrainaxisym-developer-notes)). Analyses that need the mass matrix
  (`ExplicitSolver`, `DynEigSolver`) cannot be used with this element.
- **Dissipation.** Not implemented; the element does not contribute to the
  dissipation in [DissipatedEnergySolver](../solvers/DissipatedEnergySolver.md).
- **Output.** The output of the material at every integration point is added
  to all nodes of the element; the nodal value is the average over all
  integration points of all elements connected to the node.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"SmallStrainAxiSym"`. |
| `material` | Material model of the element group. | Block | Required; a 3D total-strain material, see [Material](#smallstrainaxisym-material). |

The element has no other parameters. The name of the element group (for
example `ContElem`) must be the name used in the `<Elements>` block of the
mesh file.

(smallstrainaxisym-material)=
### Material

The `material` block contains the `type` of the material model and its
parameters; see the [materials overview](../materials/overview.md). The
material must return six stress components and a $6 \times 6$ tangent for a
six-component strain, and must not need the strain increment (see
[Element computations](#smallstrainaxisym-element-computations)). 2D models such as
`PlaneStress` and `PlaneStrain` cannot be used.

The element reads `rho` from the material block in `getMassMatrix`, but that
method does not work in the current code (see above).

## Examples

### Example 1: hollow cylinder under axial extension

From
[`examples/elements/axisymmetric/axisymmetric_smallstrain4.pro`](../../examples/elements/axisymmetric/axisymmetric_smallstrain4.pro):

```text
ContElem =
{
  type = "SmallStrainAxiSym";

  material =
  {
    type = "Isotropic";
    E    = 1.e6;
    nu   = 0.25;
  };
};

solver =
{
  type = "LinearSolver";
};
```

The mesh file `axisymmetric_smallstrain4.dat` contains a hollow cylinder
with inner radius 2, outer radius 10 and height 10, meshed with 2 × 2
four-node elements of the group `ContElem` (for example
`1 "ContElem" 0 1 4 3;`). The bottom nodes have `v = 0` and the top nodes
`v = 0.1`, an axial strain of 0.01; the radial displacement is free. The
analysis gives the exact solution of this problem: a uniform axial stress
`S22` = $E \cdot 0.01$ = 1.0e4, zero `S11` and `S33`, and a radial
displacement $u = -\nu \cdot 0.01 \cdot r$ (for example `u` = −0.005 at
$r = 2$). The sum of the axial nodal forces on the top edge is
$\sigma_{zz}\,\pi\,(10^2 - 2^2) \approx 3.02 \cdot 10^6$, the force on the
full ring.

### Additional examples

The example above is the only input file in `examples/` that uses
`SmallStrainAxiSym`.

(smallstrainaxisym-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/elements/SmallStrainAxiSym.py`, class
  {py:class}`pyfem.elements.SmallStrainAxiSym.SmallStrainAxiSym`, derived
  from {py:class}`pyfem.elements.Element.Element`.
- Helpers: `getElemShapeData` in `pyfem/util/shapeFunctions.py`,
  {py:class}`pyfem.util.kinematics.Kinematics` and
  {py:class}`pyfem.materials.MaterialManager.MaterialManager` (`self.mat`).

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | Fills `elemdat.stiff` and `elemdat.fint`; writes nodal output. |
| `getInternalForce` | yes | Fills `elemdat.fint`; writes nodal output. |
| `getExternalForce` | no | |
| `getMassMatrix` | yes, broken | Stops with a `ValueError`, see below. |
| `getDissipation` | no | |
| `commit` | inherited | No-op of `Element`. |

### Kinematics and B-matrix

- The constructor creates one `Kinematics(3, 6)` object `self.kin`, reused
  for all integration points. Only `self.kin.strain` is set: the
  four-component strain `b @ elemdat.state` is copied to the positions 0, 1,
  2 and 5, and the positions 3 and 4 are set to zero. The lines that would
  set `self.kin.dstrain` are commented out, and `Kinematics` has no
  `dstrain` attribute by default, so a material that reads
  `deformation.dstrain` raises an `AttributeError`.
- `getBmatrix( dphi , phi , r )` returns the $4 \times 2n$ matrix of the
  section [Discretisation](#smallstrainaxisym-discretisation).
- `stress6to4` and `tang6to4` select the components 0, 1, 2 and 5 of the
  material stress and tangent.
- The integration weight is `2.0*pi*r*iData.weight`, with
  `r = dot( elemdat.coords[:,0] , iData.h )`.

### Material history

The element stores no history itself. `MaterialManager` keeps one material
object per integration point, selected by the order of the calls to
`self.mat.getStress` after `element.mat.reset()`; every hook calls it once
per integration point.

### Pitfalls

- `getMassMatrix` computes the radius as
  `dot( elemdat.coords[0,:] , iData.h )` (the coordinates of the first node)
  instead of `dot( elemdat.coords[:,0] , iData.h )` (the $r$-coordinates of
  all nodes). The arrays have different lengths for every 2D shape, so the
  method stops with a `ValueError`. Compare `FiniteStrainAxiSym.getMassMatrix`,
  which uses `coords[:,0]`.
- The rank check in the constructor only prints `Error`.
- `getDissipation` is missing, unlike in
  [SmallStrainContinuum](smallstraincontinuum.md).

### Using the element as a base class

No class in PyFEM derives from `SmallStrainAxiSym`
(`ThermoSmallStrainAxiSym` derives from `Element`). A derived class can
reuse `getBmatrix`, `getNmatrix`, `stress6to4` and `tang6to4`; see
[developing elements](../develop/elements_dev.md).

## See also

- [SmallStrainContinuum](smallstraincontinuum.md): the plane and 3D version.
- [FiniteStrainAxiSym](finitestrainaxisym.md): the geometrically non-linear
  axisymmetric element.
- [Isotropic](../materials/isotropic.md),
  [TransverseIsotropic](../materials/transverseisotropic.md).
- [Elements overview](overview.md).
- [Developing elements](../develop/elements_dev.md).

### Textbook

- Section 2.1, pp. 31–33: equilibrium and virtual work.
- Section 2.2, pp. 33–38: spatial discretisation (general small-strain
  formulation).
