# PowerLawModeI

`PowerLawModeI` is a mode-I cohesive law for the
[`Interface`](../elements/interface.md) element. The normal traction is a
smooth exponential function of the normal opening: it rises from zero to the
peak traction `Tult` and then decays to zero, and the area under the curve
is the fracture energy `Gc`. The shear component carries no traction. Use it
for peel and mode-I delamination problems along a known crack path. Despite
its name, the law is exponential, not a power law: it is the normal part of
the [`XuNeedleman`](xuneedleman.md) law without shear. For a
piecewise-linear mode-I law, see [`ThoulessModeI`](thoulessmodei.md); for a
linear interface without failure, see [`Dummy`](dummy.md).

## Theory

Cohesive-zone models are described in Section 6.5 (pp. 185–190) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012), and interface elements
in Section 13.1 (pp. 428–436) of the book.

(powerlawmodei-assumptions)=
### Assumptions

The material works on the displacement jump
$\mathbf{v} = [v_n, v_s]^{\mathrm{T}}$ that the `Interface` element passes
in `deformation.strain`, with the normal opening $v_n$ first and the shear
jump $v_s$ second (see [Kinematics](#interface-kinematics) on the element
page). It returns the traction $\mathbf{t} = [t_n, t_s]^{\mathrm{T}}$ in the
same order. Only $v_n$ is used; $t_s = 0$ for every jump.

The law is a function of the current opening only: there is no damage
variable, so unloading follows the same curve back to the origin, and an
interface that has opened beyond the peak regains its strength when it
closes again.

(powerlawmodei-law)=
### Constitutive relation

With the characteristic opening

```{math}
\delta_n = \frac{G_c}{e\,T_{\mathrm{ult}}} ,
```

where $e = \exp(1)$, the tractions are

```{math}
t_n = \frac{G_c}{\delta_n^2}\, v_n \exp\!\left( -\frac{v_n}{\delta_n} \right)
= e\, T_{\mathrm{ult}}\, \frac{v_n}{\delta_n}
  \exp\!\left( -\frac{v_n}{\delta_n} \right) ,
\qquad
t_s = 0 ,
```

and the tangent $\mathbf{T} = \partial\mathbf{t}/\partial\mathbf{v}$ has one
non-zero entry:

```{math}
\mathbf{T} =
\begin{bmatrix}
\dfrac{G_c}{\delta_n^2} \exp\!\left( -\dfrac{v_n}{\delta_n} \right)
\left( 1 - \dfrac{v_n}{\delta_n} \right) & 0 \\
0 & 0
\end{bmatrix} .
```

Properties of the law (checked numerically against the code):

- The traction is maximal at $v_n = \delta_n$, where $t_n = T_{\mathrm{ult}}$.
- The area under the curve is the fracture energy:
  $\int_0^\infty t_n \,\mathrm{d}v_n = G_c$. The tail is long: at
  $v_n = 5\,\delta_n$, 96 % of $G_c$ has been released and the traction is
  still 9.2 % of $T_{\mathrm{ult}}$; at $v_n = 10\,\delta_n$, these are
  99.95 % and 0.12 %.
- The initial stiffness is
  $T_{nn}(0) = G_c/\delta_n^2 = e^2 T_{\mathrm{ult}}^2/G_c$.
- For closing ($v_n < 0$), the same expression gives a compressive traction
  that grows exponentially with the overlap, which acts as a penalty
  against interpenetration.
- The law is equal to the normal traction of [`XuNeedleman`](xuneedleman.md)
  for $v_s = 0$.

## Implementation

(powerlawmodei-update)=
### Stress update and tangent

- `getStress` uses the total jump `deformation.strain` (not the increment)
  and evaluates $t_n$ and $T_{nn}$ of the
  [constitutive relation](#powerlawmodei-law). All other entries of the
  traction and the tangent are zero.
- The tangent is the exact derivative of the traction (checked by finite
  differences). It becomes negative beyond the peak ($v_n > \delta_n$).
- There are no history variables.
- The material does not set the dissipation `deformation.g`. With the
  `Interface` element the assembled dissipation is zero, so
  [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md) with its
  default `disstype = "Local"` never switches from arc-length control to
  dissipation control: in a run of `examples/ch13/PeelTest.pro`, all 38
  steps were arc-length controlled. With `disstype = "Classic"` the solver
  computes the dissipation from the load and the displacements instead.

### Stress components and output

| Component | Jump | Traction | Output label |
| --- | --- | --- | --- |
| 1 | $v_n$ | $t_n$ | `Tn` |
| 2 | $v_s$ | $t_s = 0$ | `Ts` |

### Restrictions

- Two-dimensional interfaces only: the traction and the tangent always have
  two components, whatever the rank of the mesh.
- Mode I only: the shear stiffness is zero, so the interface does not
  transfer shear. The parts on both sides must be supported against
  sliding by the boundary conditions, otherwise the stiffness matrix is
  singular.
- `Gc` and `Tult` are not checked; both must be positive. $\delta_n$ is
  computed in the constructor, so a missing key stops the analysis with an
  `AttributeError` before the first step.
- No irreversibility: the law is non-linear elastic (see
  [Assumptions](#powerlawmodei-assumptions)).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"PowerLawModeI"` |
| `Tult` | Peak normal traction $T_{\mathrm{ult}}$, in consistent units. | Float | Required |
| `Gc` | Fracture energy $G_c$: the area under the traction–opening curve, in consistent units (energy per unit area). | Float | Required |

The material reads no other keys. The `Interface` element reads no keys from
the material block (see [Material](#interface-material) on the element
page).

## Examples

### Example 1: peel test

[`examples/ch13/PeelTest.pro`](../../examples/ch13/PeelTest.pro) is a peel
test with two layers of plane-strain continuum elements, connected by
interface elements along the line $y = 0$, solved with
`DissipatedEnergySolver`:

```text
InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "PowerLawModeI";

    Tult = 1.0;
    Gc   = 0.1;
  };
};
```

With these values, $\delta_n = 0.1/(e \cdot 1.0) = 0.0368$. The group name
`InterfaceElem` must match the name in the `<Elements>` block of the mesh
file [`PeelTest.dat`](../../examples/ch13/PeelTest.dat). Because the
material sets no dissipation, the solver follows the whole analysis with arc
length control (see
[Stress update and tangent](#powerlawmodei-update)).

### Additional examples

- [`examples/ch13/PeelTest80.pro`](../../examples/ch13/PeelTest80.pro) and
  [`examples/ch13/PeelTest100.pro`](../../examples/ch13/PeelTest100.pro):
  the same peel test with the same material block, with the meshes
  `PeelTest80.dat` and `PeelTest100.dat`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/PowerLawModeI.py`, class
  {py:class}`pyfem.materials.PowerLawModeI.PowerLawModeI`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- No helper modules.

### Methods and attributes

| Name | Remarks |
| --- | --- |
| `__init__( props )` | Copies `Tult` and `Gc`, and computes `self.deltan` $= \delta_n$, `self.deltan2` $= \delta_n^2$ and `self.deltan3` $= \delta_n^3$ (`deltan3` is not used). Sets `self.outLabels = ["Tn", "Ts"]`. |
| `getStress( deformation )` | Reads `deformation.strain[0]`; returns the traction and the tangent as arrays of size 2 and 2 × 2; stores the traction in `self.outData`. |

### History and tangent

- No history variables.
- The tangent is the exact derivative of the traction.
- The element must provide `deformation.strain` with at least one
  component. `deformation.dstrain` is not used, and `deformation.g` and
  `deformation.dgdstrain` are not set.

### Deriving a variant

To give the law irreversibility, store the maximum opening as a history
variable (`setHistoryParameter`, `getHistoryParameter`) and unload along a
secant to the origin. To use it with dissipation control, set
`deformation.g` and `deformation.dgdstrain` as
[`XuNeedleman`](xuneedleman.md) does. A mode-II component needs a shear
traction and the coupling terms of the tangent. See also
[developing material models](../develop/materials_dev.md).

## See also

- [`Interface`](../elements/interface.md): the element that uses this law
- [`XuNeedleman`](xuneedleman.md): the same normal law, with shear and
  dissipation
- [`ThoulessModeI`](thoulessmodei.md): a piecewise-linear mode-I law
- [`Dummy`](dummy.md): a linear interface law
- [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md)
- [Materials overview](overview.md)
- [Developing material models](../develop/materials_dev.md)

### Textbook

- Section 6.5, pp. 185–190: cohesive-zone models
- Section 13.1, pp. 428–436: interface elements
