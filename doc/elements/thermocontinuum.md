# ThermoContinuum

`ThermoContinuum` is a continuum element for transient (or steady-state) heat
conduction in 2D and 3D. It has one degree of freedom per node, the
temperature `temp`, and no displacements: it does not compute stresses or
strains. The dimension follows from the mesh: a mesh with two coordinates per
node gives a 2D (planar, unit thickness) analysis, a mesh with three
coordinates a 3D analysis.

Heat exchange with the surroundings is modelled with the boundary elements
[ThermalBC](thermalbc.md) (convection) and [ThermoSurface](thermosurface.md)
(convection and radiation). For rotationally symmetric problems use
[ThermoAxiSym](thermoaxiym.md); for thermo-mechanical problems with thermal
expansion use [ThermoSmallStrainContinuum](thermosmallstraincontinuum.md).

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

The temperature $T$ satisfies the heat equation without a volumetric heat
source,

```{math}
c\,\dot{T} + \nabla \cdot \mathbf{q} = 0 ,
\qquad
\mathbf{q} = -k\,\nabla T ,
```

where $k$ is the heat conductivity (isotropic) and $c$ the heat capacity
per unit volume (density times specific heat). With the temperature
prescribed on $\Gamma_T$ and the outward normal heat flux
$\bar{q} = \mathbf{q}\cdot\mathbf{n}$ on $\Gamma_q$, the weak form reads

```{math}
\int_V w\,c\,\dot{T}\,\mathrm{d}V
+ \int_V \nabla w \cdot k\,\nabla T\,\mathrm{d}V
= -\int_{\Gamma_q} w\,\bar{q}\,\mathrm{d}\Gamma .
```

### Discretisation

The temperature is interpolated with the shape functions $\mathbf{h}$ of the
element, $T = \mathbf{h}^{\mathrm{T}}\mathbf{T}_e$, and its gradient with
their spatial derivatives $\mathbf{G} = \partial\mathbf{h}/\partial\mathbf{x}$
(an $n \times \mathrm{rank}$ matrix for $n$ nodes),
$\nabla T = \mathbf{G}^{\mathrm{T}}\mathbf{T}_e$. This gives the
conductivity and capacity matrices

```{math}
\mathbf{K}_e = \int_{V_e} \mathbf{G}\,k\,\mathbf{G}^{\mathrm{T}}\,\mathrm{d}V ,
\qquad
\mathbf{C}_e = \int_{V_e} c\,\mathbf{h}\,\mathbf{h}^{\mathrm{T}}\,\mathrm{d}V .
```

Time is discretised with the backward Euler method. For a step from $t_n$ to
$t_{n+1} = t_n + \Delta t$ the element returns the internal vector and its
tangent

```{math}
\mathbf{f}_{\mathrm{int},e} = \mathbf{K}_e\,\mathbf{T}_{n+1}
+ \frac{1}{\Delta t}\,\mathbf{C}_e\left(\mathbf{T}_{n+1}-\mathbf{T}_n\right) ,
\qquad
\frac{\partial \mathbf{f}_{\mathrm{int},e}}{\partial \mathbf{T}_{n+1}}
= \mathbf{K}_e + \frac{1}{\Delta t}\,\mathbf{C}_e .
```

The right-hand side of the weak form enters as nodal heat supplies (see
the section Parameters) and through the boundary elements. The problem is
linear in $\mathbf{T}$; a Newton-Raphson solver converges in one iteration
unless nonlinear boundary elements (radiation in `ThermoSurface`) are
present. With $c = 0$ the element describes steady-state conduction.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Output labels |
| --- | --- | --- |
| 2D | `temp` | `qx`, `qy` |
| 3D | `temp` | `qx`, `qy`, `qz` |

A 1D mesh is not supported: the output labels are only defined for 2D and
3D, and the element stops with an `AttributeError`.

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
| 3D | 4 | `Tetra4` | 1 |
| 3D | 5 | `Pyramid5` | 1 |
| 3D | 6 | `Prism6` | 14 (7 × 2) |
| 3D | 8 | `Hexa8` | 8 (2 × 2 × 2) |

An 18-node wedge (`Prism18`) stops with `Element type not known`, and the
weights of the default `Pyramid5` rule add up to 4.74; check the reference
pyramid before relying on results for this shape.

### Element computations

- **Tangent and internal vector**: `getTangentStiffness` computes
  $\mathbf{K}_e + \mathbf{C}_e/\Delta t$ and the internal vector above.
  $\Delta t$ is the time step `dtime` of the solver, and $\mathbf{T}_n$ is
  the temperature at the start of the step (`state - Dstate`).
- **Internal vector only**: `getInternalForce` computes the same vector.
- **External force**: not implemented; there is no volumetric heat source.
  Heat is supplied through `<ExternalForces>` (`temp[n] = ...;`) and the
  boundary elements.
- **Mass matrix and dissipation**: not implemented; the element does not
  take part in explicit dynamics or in `DissipatedEnergySolver`.
- **Output**: at every integration point the vector $k\,\nabla T$ is
  written to the nodes of the element under the labels `qx`, `qy` (and
  `qz`); the nodal value is the average over all integration points of the
  elements that share the node. Note the sign: the output is
  $k\,\partial T/\partial x_i = -q_i$, the *negative* of the Fourier heat
  flux. The temperature itself is the nodal state `temp` (written as
  `temperature` by [MeshWriter](../io/MeshWriter.md)).

The element always runs in transient mode with backward Euler. A solver
that sets the time step is required: with [LinearSolver](../solvers/LinearSolver.md),
which leaves `dtime` at 0, the element stops with a `ZeroDivisionError`.
Use [NonlinearSolver](../solvers/NonlinearSolver.md) (default `dtime = 1.0`).
The initial temperature is 0 in all nodes.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"ThermoContinuum"` |
| `material` | Block with the thermal properties. | Block | Required |

The element has no other keys. Any other key in the group, also a misspelled
one, is accepted without a message and ignored.

### Material

The element reads both properties from the `material` block in its
constructor; a missing key stops the analysis with an `AttributeError` when
the mesh is read.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `heatConductivity` | Isotropic heat conductivity $k$. | Float | Required |
| `heatCapacity` | Heat capacity per unit volume $c$ (density times specific heat). | Float | Required; `0.0` gives steady-state conduction |

The block needs no `type`: the element does not call a material model. All
quantities are in consistent units.

### Solver and boundary conditions

- The time step $\Delta t$ is the key `dtime` of the
  [NonlinearSolver](../solvers/NonlinearSolver.md) block (default 1.0).
- Temperatures are prescribed in `<NodeConstraints>` as `temp[n] = value;`,
  heat supplies (positive into the body) in `<ExternalForces>` as
  `temp[n] = value;`. `NonlinearSolver` scales both with its load function
  `loadFunc`.

## Examples

### Example 1: conduction in a strip with convective edges

File:
[`examples/elements/thermal/thermal_test01.pro`](../../examples/elements/thermal/thermal_test01.pro)

```text
ContElem =
{
  type = "ThermoContinuum";

  material =
  {
    heatConductivity = 100.0;
    heatCapacity = 100.0;
  };
};

BoundElem =
{
  type = "ThermalBC";

  h = 5.0;
  extTemp = 25.0;
};

solver =
{
  type = "NonlinearSolver";
  loadFunc = t*(t<10)+10*(t>=10);
  maxCycle = 40;
};
```

The mesh file `thermal_test01.dat` has a strip of 9 × 2 four-node elements
of size 1 × 1. The group names `ContElem` and `BoundElem` in the `.pro` file
must match the names in the `<Elements>` block of the mesh file: the
`ContElem` elements are the quadrilaterals, the `BoundElem` elements are
two-node [ThermalBC](thermalbc.md) elements on the bottom and top edges,
which exchange heat with surroundings at 25 by convection. The
temperature is prescribed as 100 on the left edge and 0 on the right edge.
`NonlinearSolver` scales these values with the load function: the left edge
temperature rises by 100 per step to 1000 at $t = 10$ and is then held,
until step 40, with the default time step `dtime = 1.0`.

### Example 2: steady-state conduction in 3D

This is an illustration, not a file in `examples/`; it was checked to run.
A single eight-node brick of size 1 × 1 × 1 has the temperature 100 on its
bottom face and loses heat through its top face, modelled with a
[ThermoSurface](thermosurface.md) element (group `Surf`, nodes of the top
face). With `heatCapacity = 0.0` the problem is steady: the top face
reaches $T = 100\,k/(k + h) = 33.3$.

```text
ContElem =
{
  type = "ThermoContinuum";

  material =
  {
    heatConductivity = 1.0;
    heatCapacity     = 0.0;
  };
};

Surf =
{
  type       = "ThermoSurface";
  convection = 2.0;
  extTemp    = 0.0;
};

solver =
{
  type     = "NonlinearSolver";
  maxCycle = 1;
};
```

### Additional examples

No other input file in `examples/` or `exercises/` uses `ThermoContinuum`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ThermoContinuum.py`, class `ThermoContinuum`,
  derived from `Element` (`pyfem/elements/Element.py`).
- Helper: `getElemShapeData` from `pyfem/util/shapeFunctions.py`.
- API reference: {py:class}`pyfem.elements.ThermoContinuum.ThermoContinuum`.

### Hooks

The element implements `getTangentStiffness` and `getInternalForce`. The
latter sets `elemdat.stiff` to zero and calls `getTangentStiffness`, so both
return the same internal vector. `getExternalForce`, `getMassMatrix` and
`getDissipation` are not implemented; `commit` is the empty method of
`Element`.

### Time integration

The constructor sets `self.transient = True` and `self.theta = 1.0`
*after* `Element.__init__`, so values given in the input file are
overwritten; neither is an input key. The code is written for the general
$\theta$-method,

```{math}
\mathbf{f}_{\mathrm{int},e} =
\left(\theta\,\mathbf{K}_e + \frac{1}{\Delta t}\mathbf{C}_e\right)\mathbf{T}_{n+1}
- \left(\frac{1}{\Delta t}\mathbf{C}_e - (1-\theta)\,\mathbf{K}_e\right)\mathbf{T}_n ,
```

with tangent $\theta\,\mathbf{K}_e + \mathbf{C}_e/\Delta t$, which reduces to
backward Euler for $\theta = 1$. A subclass can change `theta` (or set
`transient = False`) after calling the constructor. $\mathbf{T}_n$ is taken
as `elemdat.state - elemdat.Dstate`; this is the temperature at the start of
the step because `NonlinearSolver` sets `Dstate` to zero at the start of
each step. `1.0/self.solverStat.dtime` is evaluated in every call, so
`solverStat.dtime` must be non-zero (`solverStat` is the `solverStatus`
object shared with the solver).

### Conductivity and material

`self.D = heatConductivity * eye(rank)` is the conductivity matrix and
`self.capac = heatCapacity`; both are read from `self.material`, the
`material` block (`Properties`) copied to an attribute by
`Element.__init__`. Because the block has no `type`, the `MaterialManager`
created by `Element.__init__` holds no material; the element keeps no
history. An anisotropic conductivity would only require a different
`self.D`.

### Output

`appendNodalOutput( self.labels , dot( self.D , gradTemp ) )` adds the same
vector to all nodes of the element with weight 1 per integration point. The
sign convention ($+k\nabla T$) differs from the heat flux $-k\nabla T$.

## See also

- [ThermalBC](thermalbc.md) and [ThermoSurface](thermosurface.md):
  boundary elements for convection and radiation
- [ThermoAxiSym](thermoaxiym.md): axisymmetric version of this element
- [ThermoSmallStrainContinuum](thermosmallstraincontinuum.md): coupled
  thermo-mechanical element
- [NonlinearSolver](../solvers/NonlinearSolver.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 2.3, pp. 38–41: shape functions in PyFEM
- Section 2.4, pp. 41–50: incremental-iterative (Newton-Raphson) solution
- Heat conduction is not treated in the book.
