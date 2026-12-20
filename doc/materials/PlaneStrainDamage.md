# PlaneStrainDamage

`PlaneStrainDamage` is an isotropic, elasticity-based damage model for
two-dimensional plane strain analyses. The stress is the linear-elastic plane
strain stress, reduced by a scalar damage variable $\omega$. Damage grows
with the largest equivalent strain reached so far (a modified von Mises
measure) and follows a linear softening law; unloading is elastic with the
reduced stiffness. This model is described in Section 6.2 (pp. 171–175) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012); Section 6.3
(pp. 175–179) presents the PyFEM implementation.

The model has three strain and stress components and is used with
[SmallStrainContinuum](../elements/smallstraincontinuum.md) elements in a 2D
mesh. For an undamaged plane strain material, use
[PlaneStrain](planestrain.md); for damage with a regularised crack, see the
[PhaseField](../elements/phasefield.md) element.

## Theory

### Assumptions

Displacements and strains are small. The strain vector contains the in-plane
components with the engineering shear strain,

```{math}
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{xx},\ \varepsilon_{yy},\ \gamma_{xy} \right]^{\mathrm{T}} ,
```

and the stress vector $\boldsymbol{\sigma} = [\sigma_{xx},\ \sigma_{yy},\
\sigma_{xy}]^{\mathrm{T}}$ has the same order. The stress-strain relation is
that of plane strain ($\varepsilon_{zz} = 0$); the out-of-plane stress
$\sigma_{zz}$ is not computed.

### Constitutive relation

The stress follows from the total strain (Section 6.2 of the book):

```{math}
\boldsymbol{\sigma} = (1-\omega)\,\mathbf{D}^{\mathrm{e}}\,
\boldsymbol{\varepsilon} ,
\qquad
\mathbf{D}^{\mathrm{e}} = \frac{E}{(1+\nu)(1-2\nu)}
\begin{bmatrix}
1-\nu & \nu & 0 \\
\nu & 1-\nu & 0 \\
0 & 0 & \tfrac{1}{2}(1-2\nu)
\end{bmatrix} ,
```

where $\mathbf{D}^{\mathrm{e}}$ is the elastic plane strain matrix of
[PlaneStrain](planestrain.md), with $D^{\mathrm{e}}_{33}$ equal to the shear
modulus $E/(2(1+\nu))$, and $0 \le \omega \le 1$ is the damage variable:
$\omega = 0$ is the undamaged material, $\omega = 1$ a material that carries
no stress.

### Equivalent strain

The strain state is measured by a scalar equivalent strain
$\tilde{\varepsilon}$, the modified von Mises definition:

```{math}
\tilde{\varepsilon} = \frac{k-1}{2k(1-2\nu)}\,I_1 + \frac{1}{2k}
\sqrt{ \left( \frac{k-1}{1-2\nu} \right)^2 I_1^2
       + \frac{12k}{(1+\nu)^2}\,J_2 } ,
```

with, as computed in the code,

```{math}
I_1 = \varepsilon_{xx} + \varepsilon_{yy} + \varepsilon_{zz} ,
\qquad
J_2 = \tfrac{1}{3}\left( \varepsilon_{xx}^2 + \varepsilon_{yy}^2
      + \varepsilon_{zz}^2 - \varepsilon_{xx}\varepsilon_{yy}
      - \varepsilon_{yy}\varepsilon_{zz}
      - \varepsilon_{zz}\varepsilon_{xx} \right) + \gamma_{xy}^2 ,
\qquad
\varepsilon_{zz} = -\frac{\nu}{1-\nu}\left( \varepsilon_{xx}
      + \varepsilon_{yy} \right) .
```

The parameter $k$ is the ratio of the compressive and the tensile strength:
for a uniaxial stress state, $\tilde{\varepsilon}$ equals the strain in
tension and $1/k$ times its absolute value in compression (checked
numerically with the class). For $k = 1$ the measure reduces to
$\tilde{\varepsilon} = \sqrt{3J_2}/(1+\nu)$, which does not distinguish
tension from compression.

```{note}
Two details of the code differ from the usual definition of the modified von
Mises strain in terms of the strain tensor:

- $\varepsilon_{zz}$ is the out-of-plane strain of *plane stress*, not the
  value $\varepsilon_{zz} = 0$ of plane strain used for the stress.
- $J_2$ contains $\gamma_{xy}^2$, the square of the engineering shear
  strain, instead of $\varepsilon_{xy}^2 = (\gamma_{xy}/2)^2$. In pure shear,
  $\tilde{\varepsilon}$ is therefore twice the value of the tensorial
  definition.

The formulas above are those of the code.
```

### Damage evolution

The history variable $\kappa$ is the largest equivalent strain reached so
far:

```{math}
\kappa = \max\left( \kappa_{\mathrm{old}},\ \tilde{\varepsilon} \right) ,
```

where $\kappa_{\mathrm{old}}$ is the value of the last converged step
(initially 0). The damage follows from $\kappa$ by a linear softening law:

```{math}
\omega(\kappa) =
\begin{cases}
0 & \kappa \le \kappa_0 , \\[4pt]
\dfrac{\kappa_c}{\kappa}\,\dfrac{\kappa-\kappa_0}{\kappa_c-\kappa_0}
  & \kappa_0 < \kappa < \kappa_c , \\[4pt]
1 & \kappa \ge \kappa_c .
\end{cases}
```

In a uniaxial test the stress therefore increases linearly to
$E\kappa_0$ at $\kappa = \kappa_0$ and then decreases linearly to zero at
$\kappa = \kappa_c$: $(1-\omega)\,\kappa = \kappa_0(\kappa_c-\kappa)/(\kappa_c-\kappa_0)$.
Because damage cannot decrease, unloading follows a straight line to the
origin with the reduced stiffness $(1-\omega)\,\mathbf{D}^{\mathrm{e}}$.

## Implementation

(planestraindamage-stress-update)=
### Stress update and tangent

- **Total strain.** `getStress` uses the total strain `kinematics.strain`;
  the strain increment is not used. It computes $\tilde{\varepsilon}$,
  updates $\kappa$, computes $\omega(\kappa)$ and returns
  $\boldsymbol{\sigma} = (1-\omega)\,\mathbf{D}^{\mathrm{e}}\boldsymbol{\varepsilon}$.
- **Tangent.** The returned tangent is the secant stiffness
  $(1-\omega)\,\mathbf{D}^{\mathrm{e}}$, also when damage grows. The code
  contains the damage term of the consistent tangent, but it is multiplied
  by a zero vector (see
  [Developer notes](#planestraindamage-developer-notes)). The Newton-Raphson
  iterations of a softening analysis therefore converge more slowly than with
  a consistent tangent, and the tangent never becomes negative.
- **History.** One variable per integration point: `kappa`, initially `0.`.
  It is committed only when the solver has converged, so the iterations of a
  step all start from the value of the last converged step.
- **Dissipation.** Not computed: the model does not set `g` and `dgdstrain`
  of the kinematics object.

### Stress components and output

| Component | Output label |
| --- | --- |
| $\sigma_{xx}$ | `S11` |
| $\sigma_{yy}$ | `S22` |
| $\sigma_{xy}$ | `S12` |
| $\omega$ | `damage` |

[SmallStrainContinuum](../elements/smallstraincontinuum.md) averages the
values of the integration points to the nodes, so a nodal `damage` value is
smaller than the largest value in the elements around the node.

### Restrictions

- 2D only: the elastic matrix has three rows. In a 3D mesh (six strain
  components) the stress computation fails.
- The parameters are not checked. Use $E > 0$, $-1 < \nu < 0.5$, $k > 0$ and
  $0 \le \kappa_0 < \kappa_c$. With $\kappa_c \le \kappa_0$ the damage jumps
  from 0 to 1 at $\kappa = \kappa_0$.
- The model is local: with softening, the solution depends on the mesh, and
  the damage localises in a band of one element wide (Section 6.4 of the
  book). Regularised damage models are treated in Section 6.9 of the book;
  they are not available in this class.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"PlaneStrainDamage"`. |
| `E` | Young's modulus $E$, in consistent units. | Float | Required. |
| `nu` | Poisson's ratio $\nu$. | Float | Required. |
| `k` | Ratio $k$ of compressive and tensile strength in the equivalent strain. | Float | Required; $k = 1$: no difference between tension and compression. |
| `kappa0` | Damage threshold $\kappa_0$: equivalent strain at which damage starts. | Float | Required; read at the first stress evaluation. |
| `kappac` | Equivalent strain $\kappa_c$ at which $\omega = 1$. | Float | Required; read at the first stress evaluation. |

### Parameters read by the element

[SmallStrainContinuum](../elements/smallstraincontinuum.md) reads the mass
density `rho` from the material block, only for analyses that need the mass
matrix. The material itself does not use it.

## Examples

### Example 1: bar in tension

The example of Chapter 6 that accompanies the book. From
[`examples/ch06/ContDamExample.pro`](../../examples/ch06/ContDamExample.pro):

```text
ContElem  =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrainDamage";

    E    = 100.0;
    nu   = 0.3;
    k    = 1.0;
    kappa0 = 1.0e-6;
    kappac = 1.0e-5;
  };
};

solver =
{
  type = 'NonlinearSolver';

  fixedStep = true;
  maxLam    = 100.0;
  dtime     = 1.0;
};
```

The mesh `ContDamExample.dat` is a bar of length 100 and height 10 with
eleven four-node elements; the sixth element, in the middle, is 9 high and
acts as an imperfection, and its neighbours taper towards it. The left end
is fixed and the right end is pulled with a prescribed displacement `u` of
$1.5\times 10^{-6}$ per step, until the load factor reaches `maxLam`
(`fixedStep` is not read by
[NonlinearSolver](../solvers/NonlinearSolver.md)). The
[GraphWriter](../io/GraphWriter.md) writes the displacement and the internal
force of node 12 to `ContDamExample.out`. A run of this file shows a linear
increase of the force, a peak at a displacement of about
$9.8\times10^{-5}$, and softening to zero force, with the damage
concentrated in the middle element.

Every step of this run is accepted after one iteration. Without external
forces, `NonlinearSolver` compares the absolute norm of the residual with
its default tolerance `tol = 1.0e-3`, and the forces in this example are
smaller than $10^{-3}$, so equilibrium is not enforced. With a smaller
tolerance the secant tangent (see
[Stress update and tangent](#planestraindamage-stress-update)) shows: in
test runs with `tol = 1.0e-7` or `1.0e-8` and `iterMax = 100`, the
iterations converge slowly and the analysis stops shortly after the peak
with `Newton-Raphson iterations did not converge!`.

The header of the file describes the shallow truss example of Chapter 3;
it was copied from another file and does not belong to this example.

### Example 2: damage in a representative volume element

[`examples/materials/micromodel/micro_rve.pro`](../../examples/materials/micromodel/micro_rve.pro)
is the micro-scale problem of the multiscale example of
[MicroModel](micromodel.md): a periodic [RVE](../models/rve.md) of four
elements made of `PlaneStrainDamage` material:

```text
MicroElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrainDamage";
    E = 1000.0;
    nu = 0.25;
    k = 1.0;
    kappa0 = 7.5e-4;
    kappac = 2.5e-3;
  };
};
```

This file is not run on its own; it is read by the macro-scale input file
[`examples/materials/micromodel/macro_fe2.pro`](../../examples/materials/micromodel/macro_fe2.pro).

(planestraindamage-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/materials/PlaneStrainDamage.py`, class
  {py:class}`pyfem.materials.PlaneStrainDamage.PlaneStrainDamage`, derived
  from {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Methods: the constructor (elastic matrix `self.De`, the constants `a1` to
  `a4` of the equivalent strain, the history variable), `getStress`,
  `getEquivStrain( strain )` (returns $\tilde{\varepsilon}$ and its
  derivative) and `getDamage( kappa )` (returns $\omega$ and
  $\mathrm{d}\omega/\mathrm{d}\kappa$).
- No method of `BaseMaterial` is overridden apart from the constructor;
  `getTangent` does not exist.

### History variables

| Name | Shape | Initial value | Meaning |
| --- | --- | --- | --- |
| `kappa` | scalar | `0.` | Largest equivalent strain of the converged steps. |

`getStress` reads `kappa` with `getHistoryParameter` (the committed value)
and stores the new value with `setHistoryParameter`;
`MaterialManager.commitHistory` copies it after convergence. The damage
$\omega$ is not stored; it is recomputed from `kappa`.

### Tangent

`getStress` adds the damage term of the consistent tangent when damage
grows ($\tilde{\varepsilon} > \kappa_{\mathrm{old}}$):

```{math}
\mathbf{D} = (1-\omega)\,\mathbf{D}^{\mathrm{e}}
 - \frac{\mathrm{d}\omega}{\mathrm{d}\kappa}\,
   \left( \mathbf{D}^{\mathrm{e}}\boldsymbol{\varepsilon} \right)
   \otimes \frac{\partial\tilde{\varepsilon}}{\partial\boldsymbol{\varepsilon}} .
```

However, `getEquivStrain` computes the derivative in the local variable
`detadstrain` and returns `depsdstrain`, which is `zeros(3)`:

```python
    depsdstrain = zeros(3)
    ...
    return eps , depsdstrain
```

The damage term is therefore always zero and the tangent is the secant
$(1-\omega)\,\mathbf{D}^{\mathrm{e}}$. A finite-difference check during
damage growth confirms that the returned tangent differs from the
derivative of the stress. Returning `detadstrain` is not enough to obtain
the consistent tangent: the derivative uses
$\partial\varepsilon_{xy}/\partial\gamma_{xy} = 1/2$ (`dexydstrain`), while
$J_2$ uses `exy = strain[2]` without the factor $1/2$, and the branch for
`disc < 1e-16` uses the constant vector `O4` as derivative of the square
root.

### Deformation object

The element must provide `kinematics.strain` with three components. Other
attributes of the kinematics object are not used.

### Deriving a variant

Another damage law can be obtained by overriding `getDamage( kappa )`, and
another equivalent strain by overriding `getEquivStrain( strain )`; both
return the value and its derivative, as used by `getStress`. See
[developing material models](../develop/materials_dev.md).

## See also

- [PlaneStrain](planestrain.md): the elastic plane strain model.
- [SmallStrainContinuum](../elements/smallstraincontinuum.md): the element
  used with this model.
- [PhaseField](../elements/phasefield.md): fracture with a phase field.
- [MicroModel](micromodel.md) and [RVE](../models/rve.md): multiscale
  analysis with this model on the micro scale.
- [NonlinearSolver](../solvers/NonlinearSolver.md).
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 6.2, pp. 171–175: isotropic elasticity-based damage.
- Section 6.3, pp. 175–179: the PyFEM plane strain damage model.
- Section 6.4, pp. 179–185: stability, ellipticity and mesh sensitivity.
- Section 6.9, pp. 210–215: regularised damage models.
