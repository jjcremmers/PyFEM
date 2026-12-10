# ThermalBC

`ThermalBC` is a boundary element for convective heat exchange between a
body and its surroundings. It is placed on the boundary of a mesh of thermal
or thermo-mechanical continuum elements and has one degree of freedom per
node, the temperature `temp`. In a 2D mesh the element is a line (2 or 3
nodes), in a 3D mesh a face (4, 6 or 8 nodes).

It is used with [ThermoContinuum](thermocontinuum.md) and
[ThermoSmallStrainContinuum](thermosmallstraincontinuum.md).
[ThermoSurface](thermosurface.md) offers the same convection term and, in
addition, radiation, an axisymmetric option and 3-node faces in 3D.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The textbook *Non-Linear Finite Element Analysis of Solids and Structures*
(de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012) has no
chapter on heat conduction or heat transfer. The element uses the shape
functions of Section 2.3 (pp. 38–41) of the book.

### Governing equations

The outward heat flux through the surface follows Newton's law of cooling,

```{math}
\bar{q} = h\,(T - T_\infty) ,
```

with the heat transfer coefficient $h$ (`h`) and the temperature of the
surroundings $T_\infty$ (`extTemp`). The flux enters the boundary term
$\int_{\Gamma_q} w\,\bar{q}\,\mathrm{d}\Gamma$ of the weak form of the heat
equation (see [ThermoContinuum](thermocontinuum.md)).

### Discretisation

With $T = \mathbf{h}^{\mathrm{T}}_N\mathbf{T}_e$ on the surface, where
$\mathbf{h}_N$ are the shape functions, the element adds

```{math}
\mathbf{f}_{\mathrm{int},e} = \int_{\Gamma_e} \mathbf{h}_N\,h\,(T - T_\infty)\,\mathrm{d}\Gamma ,
\qquad
\mathbf{K}_e = \int_{\Gamma_e} \mathbf{h}_N\,\mathbf{h}_N^{\mathrm{T}}\,h\,\mathrm{d}\Gamma .
```

The contribution is linear in $T$. In 2D it is per unit thickness; there is
no axisymmetric option.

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
| 3D | 4 | `Quad4` | 4 (2 × 2) |
| 3D | 6 | `Tria6` | 3 |
| 3D | 8 | `Quad8` | 9 (3 × 3) |

A 3-node face in 3D (`Tria3`) does not work: the element stops with
`UnboundLocalError: cannot access local variable 'sData'`. Other node counts
stop with `The rank is 2, the number of nodes must be 2 or 3.` or `The rank
is 3, the number of nodes must be 3, 4, 6 or 8.` The integration weight is
the length or area of the element in the 2D or 3D space.

### Element computations

- **Tangent and internal vector**: `getTangentStiffness` adds
  $\mathbf{K}_e$ and $\mathbf{f}_{\mathrm{int},e}$.
- **Internal vector only**: not implemented. Solvers that assemble the
  internal force separately (for example the final internal force of
  [LinearSolver](../solvers/LinearSolver.md)) do not see the element.
  [NonlinearSolver](../solvers/NonlinearSolver.md) only uses
  `getTangentStiffness` and includes it.
- **External force, mass matrix, dissipation**: not implemented.
- **Output**: none.

The element sets `family = "SURFACE"`. [MeshWriter](../io/MeshWriter.md)
writes 2-node lines (2D) and 4-node faces (3D) as surface cells; it stops
with `NotImplementedError` for 3-node lines (`Only 2 node surface elements
in 2D.`) and for 6- and 8-node faces (`Only 3 and 4 node surface elements in
3D.`).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"ThermalBC"` |
| `h` | Heat transfer (convection) coefficient $h$. | Float | Optional; default 0.0 |
| `extTemp` | Temperature of the surroundings $T_\infty$. | Float | Optional; default 0.0 |

The element needs no `material` block. Use consistent units. The class also
defines a key `epsilon` (default 0.0), but it is not used: `ThermalBC` has no
radiation term. Use [ThermoSurface](thermosurface.md) for radiation.

## Examples

### Example 1: convective edges of a strip

File:
[`examples/elements/thermal/thermal_test01.pro`](../../examples/elements/thermal/thermal_test01.pro)

```text
BoundElem =
{
  type = "ThermalBC";

  h = 5.0;
  extTemp = 25.0;
};
```

The mesh file `thermal_test01.dat` has a strip of 9 × 2 four-node
[ThermoContinuum](thermocontinuum.md) elements (group `ContElem`) and
two-node `ThermalBC` elements (group `BoundElem`) on the bottom edge
($y = 0$) and the top edge ($y = 2$), for example

```text
 21 "BoundElem"  1  2 ;
 31 "BoundElem" 21 22 ;
```

The group names in the `.pro` file must match the names in the `<Elements>`
block of the mesh file. The nodes of a `ThermalBC` element are nodes of the
continuum mesh. Heat flows from the left edge, where the temperature is
prescribed, to the right edge and is exchanged with the surroundings at
temperature 25 along the top and bottom edges. See
[Example 1 of ThermoContinuum](thermocontinuum.md)
for the complete input.

### Additional examples

No other input file in `examples/` or `exercises/` uses `ThermalBC`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ThermalBC.py`, class `ThermalBC`, derived from
  `Element` (`pyfem/elements/Element.py`).
- Helper: `getElemShapeData` from `pyfem/util/shapeFunctions.py`, called
  with an explicit `elemType`.
- API reference: {py:class}`pyfem.elements.ThermalBC.ThermalBC`.

### Input and unused attributes

`h`, `epsilon` and `extTemp` are set to 0.0 *before* `Element.__init__`, so
values in the input file overwrite them; `stefanBoltzmann = 1.0` is also
set there. Only `h` and `extTemp` are used. Note that `self.h` is the heat
transfer coefficient, while `iData.h` are the shape functions.

### Shape data

`getShapeData` selects the shape from `self.rank` (copied from the element
group properties) and the number of nodes, and calls `getElemShapeData(
elemdat.coords , elemType = ... )`. In the 3-node branch for rank 3 the
call to `getElemShapeData` is missing, so `sData` is never assigned. The
method also computes a unit normal `iData.normal` from two edge vectors
(in 2D with the out-of-plane unit vector); the normal is not used. The error
message for other ranks, `The element must be rank 3.`, is not accurate:
ranks 2 and 3 are both accepted.

### Hooks

Only `getTangentStiffness` is implemented; it adds both the matrix and the
internal vector. Without `getInternalForce` the element is skipped by
`assembleInternalForce`. `ThermoSurface` is the more complete implementation
of the same boundary condition.

## See also

- [ThermoSurface](thermosurface.md): convection and radiation, also
  axisymmetric
- [ThermoContinuum](thermocontinuum.md),
  [ThermoSmallStrainContinuum](thermosmallstraincontinuum.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 2.3, pp. 38–41: shape functions in PyFEM
- Heat conduction and convection are not treated in the book.
