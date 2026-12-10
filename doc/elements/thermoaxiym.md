# ThermoAxiSym

`ThermoAxiSym` is an axisymmetric continuum element for transient (or
steady-state) heat conduction. It has one degree of freedom per node, the
temperature `temp`, and no displacements. The mesh must be 2D: the first
coordinate is the radius $r$, the second the axial coordinate $z$, and the
axis of symmetry is the line $r = 0$. The temperature field, the geometry and
the boundary conditions must be rotationally symmetric.

The element is the axisymmetric counterpart of
[ThermoContinuum](thermocontinuum.md). Heat exchange with the surroundings is
modelled with [ThermoSurface](thermosurface.md) with
`axiSymmetric = true`. For axisymmetric thermo-mechanical problems use
[ThermoSmallStrainAxiSym](thermosmallstrainaxiym.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The textbook *Non-Linear Finite Element Analysis of Solids and Structures*
(de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012) has no
chapter on heat conduction. The element uses the isoparametric shape
functions and the PyFEM shape function utilities described in Section 2.3
(pp. 38–41) of the book, and the Newton-Raphson procedure of Section 2.4
(pp. 41–50) of the book to solve each time step.

### Governing equations

The temperature $T(r,z,t)$ satisfies the heat equation without a volumetric
heat source,

```{math}
c\,\dot{T} + \nabla \cdot \mathbf{q} = 0 ,
\qquad
\mathbf{q} = -k\,\nabla T ,
\qquad
\nabla T = \left[\frac{\partial T}{\partial r} ,\;
\frac{\partial T}{\partial z}\right]^{\mathrm{T}} ,
```

with heat conductivity $k$ and heat capacity per unit volume $c$. Because $T$
does not depend on the circumferential angle, the gradient has no
circumferential component. The weak form is the one of
[ThermoContinuum](thermocontinuum.md), with the volume element
$\mathrm{d}V = 2\pi r\,\mathrm{d}r\,\mathrm{d}z$:

```{math}
\int_A w\,c\,\dot{T}\;2\pi r\,\mathrm{d}A
+ \int_A \nabla w \cdot k\,\nabla T\;2\pi r\,\mathrm{d}A
= -\int_{\Gamma_q} w\,\bar{q}\;2\pi r\,\mathrm{d}\Gamma .
```

### Discretisation

With $T = \mathbf{h}^{\mathrm{T}}\mathbf{T}_e$ and
$\nabla T = \mathbf{G}^{\mathrm{T}}\mathbf{T}_e$, where
$\mathbf{G} = \partial\mathbf{h}/\partial(r,z)$, the element matrices are

```{math}
\mathbf{K}_e = \int_{A_e} \mathbf{G}\,k\,\mathbf{G}^{\mathrm{T}}\;2\pi r\,\mathrm{d}A ,
\qquad
\mathbf{C}_e = \int_{A_e} c\,\mathbf{h}\,\mathbf{h}^{\mathrm{T}}\;2\pi r\,\mathrm{d}A ,
```

with $r = \mathbf{h}^{\mathrm{T}}\mathbf{r}_e$ at each integration point.
Time is discretised with backward Euler; the internal vector and tangent are

```{math}
\mathbf{f}_{\mathrm{int},e} = \mathbf{K}_e\,\mathbf{T}_{n+1}
+ \frac{1}{\Delta t}\,\mathbf{C}_e\left(\mathbf{T}_{n+1}-\mathbf{T}_n\right) ,
\qquad
\frac{\partial \mathbf{f}_{\mathrm{int},e}}{\partial \mathbf{T}_{n+1}}
= \mathbf{K}_e + \frac{1}{\Delta t}\,\mathbf{C}_e .
```

All integrals are taken over the full circumference ($2\pi$ radians). Nodal
heat supplies and boundary fluxes must therefore also be given for the full
circumference.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Output labels |
| --- | --- | --- |
| 2D ($r$, $z$) | `temp` | `qr`, `qz` |

A mesh with another dimension stops with `This is an axisymmetric element.
Please use an input mesh with rank 2.`

### Element shapes and integration

The shape and the integration rule follow from the number of nodes
(`getElemShapeData` with the default Gauss rule):

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 2D | 6 | `Tria6` | 3 |
| 2D | 8 | `Quad8` | 9 (3 × 3) |
| 2D | 9 | `Quad9` | 9 (3 × 3) |

The integration weight is multiplied by $2\pi r$. There is no $1/r$ term, so
nodes on the axis ($r = 0$) are allowed.

### Element computations

- **Tangent and internal vector**: `getTangentStiffness` computes
  $\mathbf{K}_e + \mathbf{C}_e/\Delta t$ and the internal vector above, with
  $\Delta t$ the time step `dtime` of the solver and $\mathbf{T}_n$ the
  temperature at the start of the step.
- **Internal vector only**: `getInternalForce` computes the same vector.
- **External force**: not implemented; there is no volumetric heat source.
- **Mass matrix and dissipation**: not implemented.
- **Output**: at every integration point the vector $k\,\nabla T$ is
  written to the nodes of the element under the labels `qr` and `qz`
  (averaged over the integration points that contribute to a node). As in
  `ThermoContinuum`, this is the *negative* of the heat flux
  $\mathbf{q} = -k\,\nabla T$.

The element always runs in transient mode with backward Euler and needs a
solver that sets a non-zero time step, such as
[NonlinearSolver](../solvers/NonlinearSolver.md) (default `dtime = 1.0`).
With [LinearSolver](../solvers/LinearSolver.md) it stops with a
`ZeroDivisionError`. The initial temperature is 0 in all nodes.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"ThermoAxiSym"` |
| `material` | Block with the thermal properties. | Block | Required |

### Material

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `heatConductivity` | Isotropic heat conductivity $k$. | Float | Required |
| `heatCapacity` | Heat capacity per unit volume $c$. | Float | Required; `0.0` gives steady-state conduction |

Both keys are read in the constructor. The block needs no `type`. Use
consistent units.

### Solver and boundary conditions

- The time step $\Delta t$ is the key `dtime` of the solver block.
- Temperatures are prescribed in `<NodeConstraints>` (`temp[n] = value;`),
  nodal heat supplies for the full circumference in `<ExternalForces>`
  (`temp[n] = value;`); `NonlinearSolver` scales both with `loadFunc`.
- For convection and radiation use [ThermoSurface](thermosurface.md) with
  `axiSymmetric = true`. [ThermalBC](thermalbc.md) has no axisymmetric
  option: its contribution lacks the factor $2\pi r$ and does not match this
  element.

## Examples

### Example 1: radiating cylinder wall

This is an illustration, not a file in `examples/`; it was checked to run. A
mesh of 16 × 1 four-node elements covers $1 \le r \le 3$, $0 \le z \le 1$
(group `ContElem`); a two-node element of group `Surf` lies on the outer
surface $r = 3$. The temperature is 1000 on the inner surface; the outer
surface radiates to surroundings at 300 (absolute temperatures, SI units,
because `ThermoSurface` uses the Stefan-Boltzmann constant in SI units).

```text
ContElem =
{
  type = "ThermoAxiSym";

  material =
  {
    heatConductivity = 10.0;
    heatCapacity     = 0.0;
  };
};

Surf =
{
  type         = "ThermoSurface";
  emissivity   = 1.0;
  extTemp      = 300.0;
  axiSymmetric = true;
};

solver =
{
  type     = "NonlinearSolver";
  maxCycle = 1;
  iterMax  = 20;
  tol      = 1.0e-8;
};
```

The group names must match the names in the `<Elements>` block of the mesh
file. The steady state follows from the balance between conduction through
the wall, $2\pi k\,(T_1 - T_2)/\ln(r_2/r_1)$, and radiation from the outer
surface, $2\pi r_2\,\sigma\,\varepsilon\,(T_2^4 - T_\infty^4)$, per unit
height: $T_2 = 441.47$. The element computes $T_2 = 441.51$; the
Newton-Raphson iterations converge quadratically because of the radiation
term.

### Additional examples

No input file in `examples/` or `exercises/` uses `ThermoAxiSym`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ThermoAxiSym.py`, class `ThermoAxiSym`, derived
  from `Element` (`pyfem/elements/Element.py`).
- Helper: `getElemShapeData` from `pyfem/util/shapeFunctions.py`.
- API reference: {py:class}`pyfem.elements.ThermoAxiSym.ThermoAxiSym`.

### Relation to ThermoContinuum

The code is that of `ThermoContinuum` with the integration weight
`2.0*pi*r*iData.weight`, where `r = dot( elemdat.coords[:,0] , iData.h )`,
a fixed conductivity matrix `self.D = heatConductivity * eye(2)` and the
labels `qr`, `qz`. The hooks (`getTangentStiffness`, `getInternalForce`),
the $\theta$-method with the fixed values `self.transient = True` and
`self.theta = 1.0` (set after `Element.__init__`, so not input keys), and
the use of `elemdat.state - elemdat.Dstate` as $\mathbf{T}_n$ are the same;
see the [developer notes of ThermoContinuum](thermocontinuum.md).

### Unused code

The method `getBmatrix( dphi , phi , r )` is not called. It builds a
$3 \times n$ matrix whose third row (the term `p*invr`) is commented out and
set to zero; it has no role in the scalar conduction problem.

## See also

- [ThermoContinuum](thermocontinuum.md): planar and 3D version
- [ThermoSurface](thermosurface.md): convection and radiation, also
  axisymmetric
- [ThermoSmallStrainAxiSym](thermosmallstrainaxiym.md): axisymmetric
  thermo-mechanical element
- [SmallStrainAxiSym](smallstrainaxisym.md): axisymmetric mechanical element
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 2.3, pp. 38–41: shape functions in PyFEM
- Section 2.4, pp. 41–50: incremental-iterative (Newton-Raphson) solution
- Heat conduction is not treated in the book.
