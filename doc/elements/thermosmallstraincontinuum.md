# ThermoSmallStrainContinuum

`ThermoSmallStrainContinuum` is a small-strain continuum element for
thermo-mechanical analyses in 2D and 3D. Every node has displacement degrees
of freedom and a temperature `temp`. The element solves transient heat
conduction and the mechanical equilibrium in one system; the temperature
causes a thermal strain, but the deformation does not affect the temperature
(one-way coupling). The dimension follows from the mesh: two coordinates per
node give `u`, `v`, `temp` (plane stress or plane strain, depending on the
material), three coordinates give `u`, `v`, `w`, `temp`.

Without temperature the element corresponds to
[SmallStrainContinuum](smallstraincontinuum.md); without displacements to
[ThermoContinuum](thermocontinuum.md). For rotationally symmetric problems
use [ThermoSmallStrainAxiSym](thermosmallstrainaxiym.md). Heat exchange with
the surroundings is modelled with [ThermoSurface](thermosurface.md) or
[ThermalBC](thermalbc.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The mechanical part of this element is the small-strain continuum element
described in Section 2.2 (pp. 33–38) of *Non-Linear Finite Element Analysis
of Solids and Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd
edition, 2012), solved with the incremental-iterative Newton-Raphson
procedure of Section 2.4 (pp. 41–50) of the book. The book has no chapter on
heat conduction or thermal expansion; the thermal part is the formulation of
[ThermoContinuum](thermocontinuum.md).

% TODO book reference: equation numbers in Section 2.2 for the B-matrix, the
% stiffness matrix and the internal force vector

### Kinematics

The strain is the linear (small) strain in Voigt notation with engineering
shear strains,

- 2D: $\boldsymbol{\varepsilon} = [\varepsilon_{xx},\,\varepsilon_{yy},\,\gamma_{xy}]^{\mathrm{T}}$;
- 3D: $\boldsymbol{\varepsilon} = [\varepsilon_{xx},\,\varepsilon_{yy},\,\varepsilon_{zz},\,\gamma_{yz},\,\gamma_{xz},\,\gamma_{xy}]^{\mathrm{T}}$.

The thermal strain is isotropic and proportional to the temperature itself,

```{math}
\boldsymbol{\varepsilon}_{\mathrm{th}} = \alpha\,T\,\mathbf{m} ,
\qquad
\mathbf{m} = [1,\,1,\,0]^{\mathrm{T}}\ \text{(2D)} ,
\qquad
\mathbf{m} = [1,\,1,\,1,\,0,\,0,\,0]^{\mathrm{T}}\ \text{(3D)} ,
```

so the stress-free reference temperature is $T = 0$: use the temperature
change with respect to the stress-free state as `temp`. The material model
receives the mechanical strain
$\boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{\mathrm{th}}$ (and its
increment, computed with the temperature increment) and returns the stress
$\boldsymbol{\sigma}$ and the tangent $\mathbf{D}$.

In 2D the thermal strain has only the two in-plane normal components. With a
plane-stress material this is exact. With a plane-strain material the
out-of-plane thermal strain is not included: for isotropic elasticity the
thermal stresses are a factor $1/(1+\nu)$ of those of a plane-strain
analysis with thermal expansion in all three directions.

### Governing equations

Equilibrium without body forces, and heat conduction without a heat source:

```{math}
\nabla \cdot \boldsymbol{\sigma} = \mathbf{0} ,
\qquad
c\,\dot{T} - \nabla \cdot \left(k\,\nabla T\right) = 0 ,
```

with heat conductivity $k$ and heat capacity per unit volume $c$. The weak
forms are the principle of virtual work and the weak form of
[ThermoContinuum](thermocontinuum.md). There is no
coupling from the mechanical field to the heat equation (no thermoelastic or
plastic heating).

### Discretisation

The displacements are interpolated with $\mathbf{u} = \mathbf{H}\mathbf{a}_e$,
the strains with $\boldsymbol{\varepsilon} = \mathbf{B}\mathbf{a}_e$, the
temperature with $T = \mathbf{h}^{\mathrm{T}}\mathbf{T}_e$ and its gradient
with $\nabla T = \mathbf{G}^{\mathrm{T}}\mathbf{T}_e$, all with the same
shape functions. Time is discretised with backward Euler. The internal
vectors are

```{math}
\mathbf{f}_{\mathrm{int},u} = \int_{V_e} \mathbf{B}^{\mathrm{T}}\boldsymbol{\sigma}\,\mathrm{d}V ,
\qquad
\mathbf{f}_{\mathrm{int},T} = \mathbf{K}_{TT}\,\mathbf{T}_{n+1}
+ \frac{1}{\Delta t}\,\mathbf{C}_e\left(\mathbf{T}_{n+1}-\mathbf{T}_n\right) ,
```

and the tangent is

```{math}
\begin{bmatrix}
\mathbf{K}_{uu} & \mathbf{K}_{uT} \\
\mathbf{0} & \mathbf{K}_{TT} + \mathbf{C}_e/\Delta t
\end{bmatrix} ,
\quad
\begin{aligned}
\mathbf{K}_{uu} &= \int_{V_e} \mathbf{B}^{\mathrm{T}}\mathbf{D}\,\mathbf{B}\,\mathrm{d}V , &
\mathbf{K}_{uT} &= -\int_{V_e} \mathbf{B}^{\mathrm{T}}\mathbf{D}\,\alpha\,\mathbf{m}\,\mathbf{h}^{\mathrm{T}}\,\mathrm{d}V , \\
\mathbf{K}_{TT} &= \int_{V_e} \mathbf{G}\,k\,\mathbf{G}^{\mathrm{T}}\,\mathrm{d}V , &
\mathbf{C}_e &= \int_{V_e} c\,\mathbf{h}\,\mathbf{h}^{\mathrm{T}}\,\mathrm{d}V .
\end{aligned}
```

The tangent is consistent and not symmetric ($\mathbf{K}_{Tu} = \mathbf{0}$).

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain components | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v`, `temp` | 3 | material labels (for example `S11`, `S22`, `S12`), `qx`, `qy` |
| 3D | `u`, `v`, `w`, `temp` | 6 | material labels (for example `S11` ... `S12`), `qx`, `qy`, `qz` |

### Element shapes and integration

The element splits the element degrees of freedom into displacements and
temperatures with a fixed table for a few node counts only. The shape and
rule follow from the number of nodes (`getElemShapeData`, default Gauss
rule):

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 3D | 4 | `Tetra4` | 1 |
| 3D | 6 | `Prism6` | 14 (7 × 2) |
| 3D | 8 | `Hexa8` | 8 (2 × 2 × 2) |

Other elements (for example `Tria6`, `Quad8`, `Pyramid5`) stop with a
`TypeError` (`cannot unpack non-iterable NoneType object`).

### Element computations

- **Tangent and internal force**: `getTangentStiffness` computes the
  matrices and vectors above. $\Delta t$ is the time step `dtime` of the
  solver; $\mathbf{T}_n$ is the temperature at the start of the step.
- **Internal force only**: `getInternalForce` does not work: it stops with
  an `IndexError` (and would then hit an undefined variable). Solvers that
  assemble the internal force separately, such as
  [LinearSolver](../solvers/LinearSolver.md),
  [ExplicitSolver](../solvers/ExplicitSolver.md) and
  [StaggeredSolver](../solvers/StaggeredSolver.md), cannot be used. Use
  [NonlinearSolver](../solvers/NonlinearSolver.md).
- **External force**: not implemented; loads and heat supplies are given as
  nodal values in `<ExternalForces>`.
- **Mass matrix**: not implemented; no dynamic analysis.
- **Dissipation**: not implemented.
- **Output**: at every integration point the element writes the material
  output (`self.mat.outLabels()`, usually the stresses) and the vector
  $k\,\nabla T$ under `qx`, `qy` (`qz`) to the nodes; nodal values are
  averages. As in [ThermoContinuum](thermocontinuum.md), `qx` ... is the
  *negative* of the heat flux $-k\,\nabla T$.

The initial temperature and displacement are 0.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"ThermoSmallStrainContinuum"` |
| `material` | Material block: mechanical model and thermal properties. | Block | Required |

### Material

The `type` and the keys of the mechanical material are read by the material
model; see its page. The element reads three additional keys from the same
block, in its constructor (a missing key stops the analysis with an
`AttributeError` when the mesh is read):

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Mechanical material model. | String | Required; for example `"PlaneStress"`, `"PlaneStrain"` (2D) or `"Isotropic"` (3D) |
| `alpha` | Coefficient of thermal expansion $\alpha$. | Float | Required; read by the element |
| `heatConductivity` | Isotropic heat conductivity $k$. | Float | Required; read by the element |
| `heatCapacity` | Heat capacity per unit volume $c$. | Float | Required; read by the element; `0.0` gives steady-state conduction |

The material model must accept a strain vector with 3 (2D) or 6 (3D)
components. `rho` is not used. Use consistent units.

### Solver and boundary conditions

- The time step $\Delta t$ is the key `dtime` of the
  [NonlinearSolver](../solvers/NonlinearSolver.md) block (default 1.0).
- Displacements and temperatures are prescribed in `<NodeConstraints>`
  (`u[n] = ...;`, `temp[n] = ...;`), forces and heat supplies in
  `<ExternalForces>`; `NonlinearSolver` scales them with `loadFunc`.

## Examples

### Example 1: free thermal expansion of a plate

This is an illustration, not a file in `examples/`; it was checked to run.
A mesh of 2 × 1 four-node elements covers $0 \le x \le 2$,
$0 \le y \le 1$. All nodes have `temp = 100.0`; `u` is fixed at $x = 0$ and
`v` at $y = 0$.

```text
ContElem =
{
  type = "ThermoSmallStrainContinuum";

  material =
  {
    type             = "PlaneStress";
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

The group name `ContElem` must match the name in the `<Elements>` block of
the mesh file. The plate expands freely: $u = \alpha T x$ ($u = 0.002$ at
$x = 2$), $v = \alpha T y$, and the stresses are zero. Newton-Raphson
converges in one iteration because the coupling block $\mathbf{K}_{uT}$ is
consistent.

### Example 2: 3D block with a convective surface

This is an illustration, not a file in `examples/`; it was checked to run. A
single eight-node brick of size 1 × 1 × 1 has `temp = 100.0` on its bottom
face; its top face (group `Surf`) loses heat by convection. The temperature
of the top face becomes $100\,k/(k+h) = 33.3$, and the block deforms
accordingly. Rigid-body motions are suppressed with displacement constraints
in the mesh file.

```text
ContElem =
{
  type = "ThermoSmallStrainContinuum";

  material =
  {
    type             = "Isotropic";
    E                = 1000.0;
    nu               = 0.25;
    alpha            = 1.0e-5;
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
```

### Additional examples

No input file in `examples/` or `exercises/` uses
`ThermoSmallStrainContinuum`.

## Developer notes

### Source and classes

- Source: `pyfem/elements/ThermoSmallStrainContinuum.py`, class
  `ThermoSmallStrainContinuum`, derived from `Element`
  (`pyfem/elements/Element.py`).
- Helpers: `getElemShapeData` (`pyfem/util/shapeFunctions.py`) and
  `Kinematics` (`pyfem/util/kinematics.py`).
- API reference:
  {py:class}`pyfem.elements.ThermoSmallStrainContinuum.ThermoSmallStrainContinuum`.

### Hooks

`getTangentStiffness` is the only working hook. `getInternalForce` creates a
local `stiff = zeros(shape=(4,4))` and indexes it with the global temperature
positions `tDofs` (for example `[2,5,8,11]`), which gives an `IndexError`;
it also uses `ktt0`, which is not defined in that method. `getExternalForce`,
`getMassMatrix` and `getDissipation` are not implemented.

### Degrees of freedom and B-matrix

The element degrees of freedom are ordered per node (`u`, `v`, [`w`,]
`temp`). `splitDofIDs( nNodes )` returns the positions of the displacement
and temperature degrees of freedom from a hard-coded table for 3 and 4
nodes (2D) and 4, 6 and 8 nodes (3D); for other node counts it returns
`None`. The docstring of `splitDofIDs` speaks of phase-field degrees of
freedom; for this element they are the temperatures. `getBmatrix` builds
the standard small-strain B-matrix in the Voigt order above.

### Thermal strain and coupling

`self.alpha = alpha * ones(nstr)` with the shear entries set to zero is the
vector $\alpha\,\mathbf{m}$. At each integration point the element
subtracts `self.alpha * temp` from `kin.strain` and `self.alpha * dtemp`
from `kin.dstrain` before calling `self.mat.getStress( self.kin )`; total and
incremental material models both see the mechanical strain. The coupling
block is `dsdt = -dot( tang , self.alpha )`, assembled as
$\mathbf{B}^{\mathrm{T}}\,\mathtt{dsdt}\,\mathbf{h}^{\mathrm{T}}$.

### Time integration

As in [ThermoContinuum](thermocontinuum.md) (Developer notes),
`self.transient = True` and `self.theta = 1.0` are set after
`Element.__init__` and cannot be changed from the input file. Note that
`elemdat.stiff *= self.theta` scales the *whole* element matrix, including
the mechanical blocks; this has no effect for $\theta = 1$, but a subclass
that changes `theta` must take it into account.

### Material history

The material model is called through the `MaterialManager` in
`self.mat`, which keeps one material instance per integration point (the
counter is reset by the assembly before each element). History is committed
by `Element.commitHistory`, so path-dependent material models can be used.

## See also

- [ThermoContinuum](thermocontinuum.md): heat conduction only
- [SmallStrainContinuum](smallstraincontinuum.md): mechanical part only
- [ThermoSmallStrainAxiSym](thermosmallstrainaxiym.md): axisymmetric
  version
- [ThermoSurface](thermosurface.md) and [ThermalBC](thermalbc.md): thermal
  boundary elements
- [PlaneStress](../materials/planestress.md),
  [PlaneStrain](../materials/planestrain.md),
  [Isotropic](../materials/isotropic.md),
  [materials overview](../materials/overview.md)
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 2.2, pp. 33–38: spatial discretisation of the small-strain
  continuum (mechanical part)
- Section 2.4, pp. 41–50: incremental-iterative (Newton-Raphson) solution
- Heat conduction and thermal expansion are not treated in the book.
