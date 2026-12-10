# ThermoSmallStrainAxiSym

`ThermoSmallStrainAxiSym` is an axisymmetric small-strain continuum element
for thermo-mechanical analyses. Every node has the radial displacement `u`,
the axial displacement `v` and the temperature `temp`. The element solves
transient heat conduction and the mechanical equilibrium in one system; the
temperature causes a thermal strain, but the deformation does not affect the
temperature (one-way coupling). The mesh must be 2D: the first coordinate is
the radius $r$, the second the axial coordinate $z$, and the axis of symmetry
is the line $r = 0$. Geometry, material and loading must be rotationally
symmetric, without torsion.

Without temperature the element corresponds to
[SmallStrainAxiSym](smallstrainaxisym.md); without displacements to
[ThermoAxiSym](thermoaxiym.md). The planar and 3D version is
[ThermoSmallStrainContinuum](thermosmallstraincontinuum.md). Heat exchange
with the surroundings is modelled with [ThermoSurface](thermosurface.md)
with `axiSymmetric = true`.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The mechanical part follows the small-strain continuum formulation of
Section 2.2 (pp. 33–38) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012),
written in axisymmetric form, and is solved with the Newton-Raphson procedure
of Section 2.4 (pp. 41–50) of the book. The book has no chapter on heat
conduction or thermal expansion; the thermal part is the formulation of
[ThermoAxiSym](thermoaxiym.md).

% TODO book reference: equation numbers in Section 2.2 for the B-matrix, the
% stiffness matrix and the internal force vector

### Kinematics

With the radial displacement $u$ and the axial displacement $v$, the strain
vector used by the element is

```{math}
\boldsymbol{\varepsilon} =
\begin{bmatrix} \varepsilon_{rr} \\ \varepsilon_{zz} \\
\varepsilon_{\theta\theta} \\ \gamma_{rz} \end{bmatrix}
=
\begin{bmatrix} \partial u/\partial r \\ \partial v/\partial z \\
u/r \\ \partial u/\partial z + \partial v/\partial r \end{bmatrix} .
```

The material model is called with a 3D strain vector in the PyFEM order
$[\varepsilon_{11},\varepsilon_{22},\varepsilon_{33},\gamma_{23},\gamma_{13},\gamma_{12}]$,
with $1 = r$, $2 = z$, $3 = \theta$:
$[\varepsilon_{rr},\,\varepsilon_{zz},\,\varepsilon_{\theta\theta},\,0,\,0,\,\gamma_{rz}]$.
The thermal strain acts in the three normal directions,

```{math}
\boldsymbol{\varepsilon}_{\mathrm{th}} = \alpha\,T\,\mathbf{m} ,
\qquad
\mathbf{m} = [1,\,1,\,1,\,0]^{\mathrm{T}} ,
```

and the material receives the mechanical strain
$\boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{\mathrm{th}}$. The
stress-free reference temperature is $T = 0$: use the temperature change
with respect to the stress-free state as `temp`.

### Governing equations

Equilibrium without body forces and heat conduction without a heat source,
in axisymmetric form; the weak forms are integrated over the full
circumference with $\mathrm{d}V = 2\pi r\,\mathrm{d}r\,\mathrm{d}z$. There is
no coupling from the mechanical field to the heat equation.

### Discretisation

With $\boldsymbol{\varepsilon} = \mathbf{B}\mathbf{a}_e$ (the $4 \times 2n$
matrix with the rows above), $T = \mathbf{h}^{\mathrm{T}}\mathbf{T}_e$ and
$\nabla T = \mathbf{G}^{\mathrm{T}}\mathbf{T}_e$:

```{math}
\mathbf{f}_{\mathrm{int},u} = \int_{A_e} \mathbf{B}^{\mathrm{T}}\boldsymbol{\sigma}\;2\pi r\,\mathrm{d}A ,
\qquad
\mathbf{f}_{\mathrm{int},T} = \mathbf{K}_{TT}\,\mathbf{T}_{n+1}
+ \frac{1}{\Delta t}\,\mathbf{C}_e\left(\mathbf{T}_{n+1}-\mathbf{T}_n\right) ,
```

where $\boldsymbol{\sigma} = [\sigma_{rr},\sigma_{zz},\sigma_{\theta\theta},\sigma_{rz}]^{\mathrm{T}}$
and $\mathbf{K}_{TT}$, $\mathbf{C}_e$ are the matrices of
[ThermoAxiSym](thermoaxiym.md). The tangent assembled by the
element is

```{math}
\begin{bmatrix}
\mathbf{K}_{uu} & \tilde{\mathbf{K}}_{uT} \\
\mathbf{0} & \mathbf{K}_{TT} + \mathbf{C}_e/\Delta t
\end{bmatrix} ,
\qquad
\mathbf{K}_{uu} = \int_{A_e} \mathbf{B}^{\mathrm{T}}\mathbf{D}\,\mathbf{B}\;2\pi r\,\mathrm{d}A ,
\qquad
\tilde{\mathbf{K}}_{uT} = -\int_{A_e} \mathbf{B}^{\mathrm{T}}\alpha\,\mathbf{m}\,\mathbf{h}^{\mathrm{T}}\;2\pi r\,\mathrm{d}A ,
```

with $\mathbf{D}$ the $4 \times 4$ part of the material tangent. The
consistent coupling block is
$-\int \mathbf{B}^{\mathrm{T}}\mathbf{D}\,\alpha\,\mathbf{m}\,\mathbf{h}^{\mathrm{T}}\,2\pi r\,\mathrm{d}A$;
the element leaves out $\mathbf{D}$. The residual is correct, so converged
results are correct, but Newton-Raphson needs more iterations than with the
consistent tangent (for a linear elastic problem two instead of one).

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain components | Output labels |
| --- | --- | --- | --- |
| 2D ($r$, $z$) | `u` (radial), `v` (axial), `temp` | 4 ($rr$, $zz$, $\theta\theta$, $rz$) | material labels, `qr`, `qz` |

With [Isotropic](../materials/isotropic.md) the material labels are `S11`
($\sigma_{rr}$), `S22` ($\sigma_{zz}$), `S33` ($\sigma_{\theta\theta}$),
`S23`, `S13` (zero) and `S12` ($\sigma_{rz}$). A mesh with another
dimension stops with `This is an axisymmetric element. Please use an input
mesh with rank 2.`

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |

Shape and rule follow from the number of nodes (`getElemShapeData`, default
Gauss rule); the weight is multiplied by $2\pi r$. Other node counts are not
in the table that splits displacement and temperature degrees of freedom:
the element prints `Error` and stops with a `TypeError`.

### Element computations

- **Tangent and internal force**: `getTangentStiffness` computes the
  matrices and vectors above, with $\Delta t$ the time step `dtime` of the
  solver and $\mathbf{T}_n$ the temperature at the start of the step.
- **Internal force only**: `getInternalForce` does not work: it calls
  `getBmatrix` with one instead of three arguments and stops with a
  `TypeError`. Solvers that assemble the internal force separately
  ([LinearSolver](../solvers/LinearSolver.md),
  [ExplicitSolver](../solvers/ExplicitSolver.md),
  [StaggeredSolver](../solvers/StaggeredSolver.md)) cannot be used. Use
  [NonlinearSolver](../solvers/NonlinearSolver.md).
- **External force, mass matrix, dissipation**: not implemented.
- **Output**: the material output (`self.mat.outLabels()`) and $k\,\nabla T$
  under `qr`, `qz`, written to the nodes and averaged. `qr` and `qz` are the
  *negative* of the heat flux $-k\,\nabla T$.

Forces and heat supplies in `<ExternalForces>` are for the full
circumference. The initial temperature and displacement are 0.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"ThermoSmallStrainAxiSym"` |
| `material` | Material block: mechanical model and thermal properties. | Block | Required |

### Material

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Mechanical material model. | String | Required; a 3D model that accepts six strain components, for example `"Isotropic"` |
| `alpha` | Coefficient of thermal expansion $\alpha$. | Float | Required; read by the element |
| `heatConductivity` | Isotropic heat conductivity $k$. | Float | Required; read by the element |
| `heatCapacity` | Heat capacity per unit volume $c$. | Float | Required; read by the element; `0.0` gives steady-state conduction |

The other keys (`E`, `nu`, ...) belong to the material model. The element
reads `alpha`, `heatConductivity` and `heatCapacity` in its constructor; a
missing key stops the analysis when the mesh is read. The material model
receives `rank = 2` from the mesh but is called with six strain components;
2D models such as `PlaneStrain` do not work. `rho` is not used. Use
consistent units.

## Examples

### Example 1: free thermal expansion of a ring

This is an illustration, not a file in `examples/`; it was checked to run. A
mesh of 2 × 1 four-node elements covers $1 \le r \le 3$, $0 \le z \le 1$
(group `ContElem`, which must match the name in the `<Elements>` block of
the mesh file). All nodes have `temp = 100.0`, and `v` is fixed at $z = 0$;
`u` is free.

```text
ContElem =
{
  type = "ThermoSmallStrainAxiSym";

  material =
  {
    type             = "Isotropic";
    E                = 1000.0;
    nu               = 0.25;
    alpha            = 1.0e-5;
    heatConductivity = 1.0;
    heatCapacity     = 1.0;
  };
};

solver =
{
  type     = "NonlinearSolver";
  maxCycle = 1;
};
```

The ring expands freely: $u = \alpha T r$ (0.001, 0.002 and 0.003 at
$r = 1, 2, 3$) and $v = \alpha T z$, without stresses. Newton-Raphson needs
two iterations because of the incomplete coupling block.

### Additional examples

No input file in `examples/` or `exercises/` uses `ThermoSmallStrainAxiSym`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ThermoSmallStrainAxiSym.py`, class
  `ThermoSmallStrainAxiSym`, derived from `Element`
  (`pyfem/elements/Element.py`).
- Helpers: `getElemShapeData` (`pyfem/util/shapeFunctions.py`) and
  `Kinematics` (`pyfem/util/kinematics.py`).
- API reference:
  {py:class}`pyfem.elements.ThermoSmallStrainAxiSym.ThermoSmallStrainAxiSym`.

### Hooks

Only `getTangentStiffness` works. `getInternalForce` calls
`self.getBmatrix( iData.dhdx )`, while `getBmatrix( dphi , phi , r )` needs
three arguments; it also omits the factor $2\pi r$, uses the 6-component
material stress with the 4-row B-matrix and refers to `ktt0`, which is not
defined in that method. `getExternalForce`, `getMassMatrix` and
`getDissipation` are not implemented.

### Strain mapping

`getBmatrix` builds the $4 \times 2n$ matrix of the rows
$\varepsilon_{rr}$, $\varepsilon_{zz}$, $\varepsilon_{\theta\theta}$ (the
term `p*invr`, $h_i/r$), $\gamma_{rz}$. `axisymTo3D` maps the four
components to the 6-component vector of `Kinematics(3,6)`, and
`stress6to4` and `tang6to4` map the stress and tangent back (components 0,
1, 2 and 5). This is the same mapping as in
[SmallStrainAxiSym](smallstrainaxisym.md). `splitDofIDs` handles 3 and 4
nodes only; its docstring speaks of phase-field degrees of freedom, which
here are the temperatures.

### Thermal strain and coupling

`self.alpha = alpha * ones(4)` with `self.alpha[3] = 0` is
$\alpha\,\mathbf{m}$. The element subtracts `self.alpha[:3] * temp` from the
first three components of `kin.strain` (and the increment from
`kin.dstrain`). The coupling block is assembled as
`dot( B.T , outer( -self.alpha , iData.h ) ) * weight`, without the material
tangent `t4`; compare `dsdt = -dot( tang , self.alpha )` in
[ThermoSmallStrainContinuum](thermosmallstraincontinuum.md).

### Time integration and history

As in [ThermoContinuum](thermocontinuum.md) (Developer notes),
`self.transient = True` and `self.theta = 1.0` are fixed after
`Element.__init__`, and `elemdat.stiff *= self.theta` scales the whole
element matrix. The material model is called through `self.mat`
(`MaterialManager`, one instance per integration point), so path-dependent
3D models can be used.

## See also

- [ThermoAxiSym](thermoaxiym.md): axisymmetric heat conduction only
- [SmallStrainAxiSym](smallstrainaxisym.md): axisymmetric mechanical element
- [ThermoSmallStrainContinuum](thermosmallstraincontinuum.md): planar and 3D
  version
- [ThermoSurface](thermosurface.md): convection and radiation
- [Isotropic](../materials/isotropic.md),
  [materials overview](../materials/overview.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 2.2, pp. 33–38: spatial discretisation of the small-strain
  continuum (mechanical part)
- Section 2.4, pp. 41–50: incremental-iterative (Newton-Raphson) solution
- Heat conduction and thermal expansion are not treated in the book.
