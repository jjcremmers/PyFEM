# ThoulessModeI

`ThoulessModeI` is a piecewise-linear (trapezoidal) mode-I cohesive law for
the [`Interface`](../elements/interface.md) element. The normal traction
rises linearly to the peak traction `Tult`, stays constant over a plateau
and then decreases linearly to zero; the area under the curve is the
fracture energy `Gc`. The shape is set by two ratios of characteristic
openings, `d1d3` and `d2d3`. The shear component carries no traction. Use it
for mode-I debonding of ductile adhesives and other interfaces with a
plateau in the traction–separation curve. For a smooth mode-I law, see
[`PowerLawModeI`](powerlawmodei.md); for a law with normal and shear
components, see [`XuNeedleman`](xuneedleman.md).

## Theory

Cohesive-zone models are described in Section 6.5 (pp. 185–190) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012), and interface elements
in Section 13.1 (pp. 428–436) of the book. The trapezoidal shape of the
traction–separation curve is that of V. Tvergaard and J.W. Hutchinson, The
relation between crack growth resistance and fracture process parameters in
elastic-plastic solids, *Journal of the Mechanics and Physics of Solids*
40 (1992) 1377–1397.

(thoulessmodei-assumptions)=
### Assumptions

The material works on the displacement jump
$\mathbf{v} = [v_n, v_s]^{\mathrm{T}}$ that the `Interface` element passes
in `deformation.strain`, with the normal opening $v_n$ first and the shear
jump $v_s$ second (see [Kinematics](#interface-kinematics) on the element
page). It returns the traction $\mathbf{t} = [t_n, t_s]^{\mathrm{T}}$ in the
same order. Only $v_n$ is used; $t_s = 0$ for every jump.

The law is a function of the current opening only: there is no damage
variable, so unloading follows the same curve back to the origin, and an
interface that has opened beyond $\delta_3$ regains its strength when it
closes again.

### Constitutive relation

With the ratios $r_1 = \delta_1/\delta_3$ (`d1d3`) and
$r_2 = \delta_2/\delta_3$ (`d2d3`), the characteristic openings are

```{math}
\delta_3 = \frac{2\,G_c}{(1 - r_1 + r_2)\,T_{\mathrm{ult}}} , \qquad
\delta_1 = r_1\,\delta_3 , \qquad
\delta_2 = r_2\,\delta_3 ,
```

and the normal traction and its derivative
$T_{nn} = \partial t_n / \partial v_n$ are

| Opening | $t_n$ | $T_{nn}$ |
| --- | --- | --- |
| $v_n < \delta_1$ | $\dfrac{T_{\mathrm{ult}}}{\delta_1}\, v_n$ | $\dfrac{T_{\mathrm{ult}}}{\delta_1}$ |
| $\delta_1 \le v_n < \delta_2$ | $T_{\mathrm{ult}}$ | 0 |
| $\delta_2 \le v_n < \delta_3$ | $T_{\mathrm{ult}} \left( 1 - \dfrac{v_n - \delta_2}{\delta_3 - \delta_2} \right)$ | $-\dfrac{T_{\mathrm{ult}}}{\delta_3 - \delta_2}$ |
| $v_n \ge \delta_3$ | 0 | 0 |

The shear traction $t_s$ and all other entries of the tangent are zero. The
first branch also holds for closing ($v_n < 0$): the interface then acts as
a linear penalty with the initial stiffness $T_{\mathrm{ult}}/\delta_1$.

The area under the trapezoid is

```{math}
\int_0^{\delta_3} t_n \,\mathrm{d}v_n
= \tfrac{1}{2} T_{\mathrm{ult}} \left( \delta_3 + \delta_2 - \delta_1 \right)
= \tfrac{1}{2} T_{\mathrm{ult}}\, \delta_3 \left( 1 - r_1 + r_2 \right)
= G_c ,
```

so $\delta_3$ is chosen such that the area equals the fracture energy. This
was checked numerically for several pairs of ratios.

## Implementation

### Stress update and tangent

- The openings $\delta_1$, $\delta_2$, $\delta_3$ and the initial stiffness
  $T_{\mathrm{ult}}/\delta_1$ are computed in the constructor.
- `getStress` uses the total jump `deformation.strain` (not the increment)
  and evaluates the branch of the table above. The tangent is the exact
  derivative on each branch (checked by finite differences); at the kinks
  it is that of the branch on the right.
- There are no history variables.
- The material does not set the dissipation `deformation.g`; with the
  `Interface` element the assembled dissipation is zero, so
  [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md) with its
  default `disstype = "Local"` does not switch to dissipation control (see
  [`PowerLawModeI`](powerlawmodei.md), which behaves the same).

### Stress components and output

| Component | Jump | Traction | Output label |
| --- | --- | --- | --- |
| 1 | $v_n$ | $t_n$ | `Tn` |
| 2 | $v_s$ | $t_s = 0$ | `Ts` |

### Restrictions

- Two-dimensional interfaces only: the traction and the tangent always have
  two components.
- Mode I only: the shear stiffness is zero, so the parts on both sides must
  be supported against sliding, otherwise the stiffness matrix is singular.
- The parameters are not checked. A meaningful trapezoid needs `Gc > 0`,
  `Tult > 0` and $0 < r_1 \le r_2 \le 1$. With `d1d3 = 0` the constructor
  stops with a `ZeroDivisionError`. With $r_1 = r_2$ there is no plateau
  (a bilinear law); with $r_2 = 1$ the traction drops from $T_{\mathrm{ult}}$
  to zero at $\delta_3$. With $r_1 > r_2$ the traction jumps down at
  $\delta_1$ and the area is no longer $G_c$.
- The zero tangent on the plateau and the kinks of the curve can make
  Newton–Raphson iterations cycle (see the
  [example](#thoulessmodei-example)).
- No irreversibility (see [Assumptions](#thoulessmodei-assumptions)).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"ThoulessModeI"` |
| `Tult` | Peak normal traction $T_{\mathrm{ult}}$ (the plateau value), in consistent units. | Float | Required |
| `Gc` | Fracture energy $G_c$: the area under the traction–opening curve, in consistent units (energy per unit area). | Float | Required |
| `d1d3` | Ratio $r_1 = \delta_1/\delta_3$: end of the linear branch. | Float | Required; $0 < r_1 \le r_2$ |
| `d2d3` | Ratio $r_2 = \delta_2/\delta_3$: end of the plateau. | Float | Required; $r_1 \le r_2 \le 1$ |

The material reads no other keys. All four values are used in the
constructor, so a missing key stops the analysis with an `AttributeError`
before the first step. The `Interface` element reads no keys from the
material block (see [Material](#interface-material) on the element page).

## Examples

(thoulessmodei-example)=
### Example 1: peel test (illustration)

No input file in `examples/` or `exercises/` uses `ThoulessModeI`. This is
an illustration: the peel test
[`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro) with its
`PowerLawModeI` block replaced by

```text
InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "ThoulessModeI";

    Tult = 1.0;
    Gc   = 0.1;
    d1d3 = 0.05;
    d2d3 = 0.5;
  };
};
```

These values give $\delta_3 = 0.2/(1.45 \cdot 1.0) = 0.138$,
$\delta_1 = 0.0069$ and $\delta_2 = 0.069$. In a trial run with the
`DissipatedEnergySolver` block of `PeelTest.pro`, the first ten steps
converged and the iterations of step 11 cycled between the same residuals
without converging; the run was stopped. No solver settings for this law
have been tested in an example file.

### Additional examples

None.

## Developer notes

### Source and classes

- Source: `pyfem/materials/ThoulessModeI.py`, class
  {py:class}`pyfem.materials.ThoulessModeI.ThoulessModeI`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- No helper modules.

### Methods and attributes

| Name | Remarks |
| --- | --- |
| `__init__( props )` | Copies `Tult`, `Gc`, `d1d3` and `d2d3`; computes `self.d3`, `self.d1`, `self.d2` and `self.dummy` $= T_{\mathrm{ult}}/\delta_1$ (the initial stiffness); sets `self.outLabels = ["Tn", "Ts"]`. |
| `getStress( deformation )` | Reads `deformation.strain[0]`; returns the traction and the tangent as arrays of size 2 and 2 × 2; stores the traction in `self.outData`. |

### History and tangent

- No history variables.
- The tangent is the exact derivative of the traction on each branch.
- The element must provide `deformation.strain` with at least one
  component. `deformation.dstrain` is not used, and `deformation.g` and
  `deformation.dgdstrain` are not set.

### Deriving a variant

For irreversible behaviour, store the maximum opening as a history variable
and unload along a secant to the origin; for dissipation control, set
`deformation.g` and `deformation.dgdstrain` as
[`XuNeedleman`](xuneedleman.md) does. A small positive slope on the plateau
instead of zero, or a smoothing of the kinks, can improve the convergence of
Newton–Raphson iterations. See also
[developing material models](../develop/materials_dev.md).

## See also

- [`Interface`](../elements/interface.md): the element that uses this law
- [`PowerLawModeI`](powerlawmodei.md): a smooth mode-I law
- [`XuNeedleman`](xuneedleman.md): a law with normal and shear components
- [`Dummy`](dummy.md): a linear interface law
- [Materials overview](overview.md)
- [Developing material models](../develop/materials_dev.md)

### Textbook

- Section 6.5, pp. 185–190: cohesive-zone models
- Section 13.1, pp. 428–436: interface elements
