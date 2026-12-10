# ThermoSurface

`ThermoSurface` is a boundary element for heat exchange between a body and
its surroundings by convection and radiation. It is placed on the boundary of
a mesh of thermal or thermo-mechanical continuum elements and has one degree
of freedom per node, the temperature `temp`. In a 2D mesh the element is a
line (2 or 3 nodes), in a 3D mesh a face (3, 4, 6 or 8 nodes). With
`axiSymmetric = true` it can be used with the axisymmetric elements.

It can be combined with [ThermoContinuum](thermocontinuum.md),
[ThermoAxiSym](thermoaxiym.md),
[ThermoSmallStrainContinuum](thermosmallstraincontinuum.md) and
[ThermoSmallStrainAxiSym](thermosmallstrainaxiym.md).
[ThermalBC](thermalbc.md) is a simpler boundary element with convection
only.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The textbook *Non-Linear Finite Element Analysis of Solids and Structures*
(de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012) has no
chapter on heat conduction or heat transfer. The element uses the shape
functions of Section 2.3 (pp. 38–41) of the book; the radiation term makes
the problem nonlinear, and it is solved with the Newton-Raphson procedure of
Section 2.4 (pp. 41–50) of the book.

### Governing equations

The outward heat flux through the surface is

```{math}
\bar{q} = h_c\,(T - T_\infty) + \sigma\,\varepsilon\,(T^4 - T_\infty^4) ,
```

with the convection coefficient $h_c$ (`convection`), the emissivity
$\varepsilon$ (`emissivity`), the temperature of the surroundings
$T_\infty$ (`extTemp`) and the Stefan-Boltzmann constant
$\sigma = 5.670373\times10^{-8}$ W m⁻² K⁻⁴. The flux enters the boundary
term $\int_{\Gamma_q} w\,\bar{q}\,\mathrm{d}\Gamma$ of the weak form of the
heat equation (see [ThermoContinuum](thermocontinuum.md)).

### Discretisation

With $T = \mathbf{h}^{\mathrm{T}}\mathbf{T}_e$ on the surface, the element
adds to the internal vector and the tangent

```{math}
\mathbf{f}_{\mathrm{int},e} = \int_{\Gamma_e} \mathbf{h}\,\bar{q}(T)\,\mathrm{d}\Gamma ,
\qquad
\mathbf{K}_e = \int_{\Gamma_e} \mathbf{h}\,\mathbf{h}^{\mathrm{T}}
\left(h_c + 4\,\sigma\,\varepsilon\,T^3\right)\mathrm{d}\Gamma .
```

The tangent is consistent. With `axiSymmetric = true`,
$\mathrm{d}\Gamma$ is replaced by $2\pi r\,\mathrm{d}\Gamma$, with
$r = \mathbf{h}^{\mathrm{T}}\mathbf{r}_e$ the first coordinate; the
contribution is then for the full circumference, as in the axisymmetric
continuum elements. In 2D (not axisymmetric) the contribution is per unit
thickness.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Output labels |
| --- | --- | --- |
| 2D | `temp` | none |
| 3D | `temp` | none |

### Element shapes and integration

The element chooses the shape from the dimension of the mesh and the number
of nodes and uses the default Gauss rule of that shape:

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 2 | `Line2` | 2 |
| 2D | 3 | `Line3` | 3 |
| 3D | 3 | `Tria3` | 1 |
| 3D | 4 | `Quad4` | 4 (2 × 2) |
| 3D | 6 | `Tria6` | 3 |
| 3D | 8 | `Quad8` | 9 (3 × 3) |

Other node counts stop with `The rank is 2, the number of nodes must be 2 or
3.` or `The rank is 3, the number of nodes must be 3, 4, 6 or 8.` The
integration weight is the length or area of the element in the 2D or 3D
space. The node order of a face does not matter: the element uses no
normal vector. A 3-node line has its middle node second (`Line3`).

### Element computations

- **Tangent and internal vector**: `getTangentStiffness` adds
  $\mathbf{K}_e$ and $\mathbf{f}_{\mathrm{int},e}$.
- **Internal vector only**: `getInternalForce` adds
  $\mathbf{f}_{\mathrm{int},e}$.
- **External force, mass matrix, dissipation**: not implemented.
- **Output**: none.

The element has no capacity term and no time dependence, so it does not need
a time step.

[MeshWriter](../io/MeshWriter.md) writes the element as a continuum cell.
In 2D a 2-node element becomes a line, but a 3-node element becomes a
triangle. In 3D a 4-node face is written as a tetrahedron, a 6-node face as
a wedge and an 8-node face as a hexahedron, and a 3-node face stops the
output with `NotImplementedError: Only 4, 5, 6, 8 and 16 node continuum
elements in 3D.`

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"ThermoSurface"` |
| `convection` | Convection coefficient $h_c$. | Float | Optional; default 0.0 |
| `emissivity` | Emissivity $\varepsilon$. | Float | Optional; default 0.0 (no radiation) |
| `extTemp` | Temperature of the surroundings $T_\infty$. | Float | Optional; default 0.0 |
| `axiSymmetric` | Multiply the integrand by $2\pi r$. | Boolean | Optional; default `false`; use `true` with `ThermoAxiSym` and `ThermoSmallStrainAxiSym` |

The element needs no `material` block. Convection alone works in any
consistent set of units. The Stefan-Boltzmann constant is fixed in SI units
(W m⁻² K⁻⁴), so with `emissivity` > 0 all quantities must be in SI units and
the temperatures (`temp`, `extTemp`) must be absolute temperatures in
kelvin. Note that the thermo-mechanical elements take $T = 0$ as the
stress-free temperature; with radiation this is 0 K.

## Examples

### Example 1: convection from the top face of a block

This is an illustration, not a file in `examples/`; it was checked to run. A
single eight-node [ThermoContinuum](thermocontinuum.md) brick of size
1 × 1 × 1 (group `ContElem`) has the temperature 100 on its bottom face. Its
top face is a four-node `ThermoSurface` element (group `Surf`) with the
nodes of that face:

```text
<Elements>
 1 "ContElem" 1 2 3 4 5 6 7 8;
 2 "Surf" 5 6 7 8;
</Elements>
```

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

The group names must match the names in the `<Elements>` block of the mesh
file. The steady temperature of the top face is $100\,k/(k+h_c) = 33.3$.

### Example 2: radiation in an axisymmetric analysis

This is an illustration, not a file in `examples/`; it was checked to run.
A cylinder wall $1 \le r \le 3$ is meshed with
[ThermoAxiSym](thermoaxiym.md) elements, with the temperature 1000 (K) on the
inner surface. A two-node `ThermoSurface` element on the outer surface
$r = 3$ radiates to surroundings at 300 K:

```text
Surf =
{
  type         = "ThermoSurface";
  emissivity   = 1.0;
  extTemp      = 300.0;
  axiSymmetric = true;
};
```

The full input is given in
[Example 1 of ThermoAxiSym](thermoaxiym.md).
The computed outer temperature (441.51 K with 16 elements) agrees with the
analytical value 441.47 K, and Newton-Raphson converges quadratically.

### Additional examples

No input file in `examples/` or `exercises/` uses `ThermoSurface`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ThermoSurface.py`, class `ThermoSurface`, derived
  from `Element` (`pyfem/elements/Element.py`).
- Helper: `getElemShapeData` from `pyfem/util/shapeFunctions.py`, called
  with an explicit `elemType`.
- API reference: {py:class}`pyfem.elements.ThermoSurface.ThermoSurface`.

### Input and constants

`emissivity`, `convection`, `extTemp` and `axiSymmetric` are set to their
defaults *before* `Element.__init__`, so values in the input file overwrite
them. After the base constructor the element sets `self.Boltzman =
5.670373e-8` and `self.extTemp4 = self.extTemp**4`; neither can be set from
the input file. `self.rank` is copied from the element group properties
(`props.rank`, set from the mesh by `ElementSet`).

### Shape data and weights

`getShapeData` selects `Line2`/`Line3` (2D) or `Tria3`/`Quad4`/`Tria6`/
`Quad8` (3D) and calls `getElemShapeData( elemdat.coords , elemType = ... )`.
For a line in 2D and a surface in 3D, `calcWeightandDerivatives` computes
the weight from the length of the tangent vector or the area of the cross
product of the two tangent vectors; `iData.dhdx` is not computed. The
message for other ranks, `The element must be rank 3.`, is not accurate:
ranks 2 and 3 are both accepted.

### Hooks

`getTangentStiffness` and `getInternalForce` compute the same internal
vector; the first also adds the tangent. `self.family` is not changed and
stays `"CONTINUUM"` (set by `Element`), which is why
[MeshWriter](../io/MeshWriter.md) treats the element as a continuum cell;
[ThermalBC](thermalbc.md) sets `family = "SURFACE"`.

## See also

- [ThermalBC](thermalbc.md): convection only, `family = "SURFACE"`
- [ThermoContinuum](thermocontinuum.md), [ThermoAxiSym](thermoaxiym.md):
  heat conduction
- [ThermoSmallStrainContinuum](thermosmallstraincontinuum.md),
  [ThermoSmallStrainAxiSym](thermosmallstrainaxiym.md): thermo-mechanics
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 2.3, pp. 38–41: shape functions in PyFEM
- Section 2.4, pp. 41–50: incremental-iterative (Newton-Raphson) solution
- Heat conduction, convection and radiation are not treated in the book.
