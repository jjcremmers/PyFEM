# XuNeedleman

`XuNeedleman` is an exponential cohesive law for the
[`Interface`](../elements/interface.md) element, derived from the potential
of Xu and Needleman. It couples the normal opening and the shear jump: the
normal traction reaches the peak traction `Tult` in pure opening, the shear
traction (almost exactly) `Tult` in pure shear, and the fracture energy is
`Gc` in both modes. It is the only cohesive law in PyFEM that computes the
dissipated energy, which
[`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md) needs to
follow snap-back and other unstable failure paths. Use it for
delamination, debonding and peeling along a known path. For mode-I laws
without shear, see [`PowerLawModeI`](powerlawmodei.md) (the same normal law)
and [`ThoulessModeI`](thoulessmodei.md); for a linear interface without
failure, see [`Dummy`](dummy.md).

## Theory

Cohesive-zone models are described in Section 6.5 (pp. 185–190) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012), and interface elements
in Section 13.1 (pp. 428–436) of the book. The potential is that of X.-P. Xu
and A. Needleman, Void nucleation by inclusion debonding in a crystal
matrix, *Modelling and Simulation in Materials Science and Engineering* 1
(1993) 111–132.

(xuneedleman-assumptions)=
### Assumptions

The material works on the displacement jump
$\mathbf{v} = [v_n, v_s]^{\mathrm{T}}$ that the `Interface` element passes
in `deformation.strain`, with the normal opening $v_n$ first and the shear
jump $v_s$ second (see [Kinematics](#interface-kinematics) on the element
page). It returns the traction $\mathbf{t} = [t_n, t_s]^{\mathrm{T}}$ in the
same order.

The traction is derived from a potential and depends on the current jump
only: there is no damage variable, so unloading follows the same curve back
to the origin, and a fully opened interface regains its strength when it
closes again. Only the dissipated energy is stored as a history variable
(see [Dissipation](#xuneedleman-dissipation)).

(xuneedleman-law)=
### Constitutive relation

The potential of Xu and Needleman, as implemented, is

```{math}
\Phi(\mathbf{v}) = G_c + G_c \exp\!\left( -\frac{v_n}{\delta_n} \right)
\left[ \left( 1 - r + \frac{v_n}{\delta_n} \right) \frac{1 - q}{r - 1}
- \left( q + \frac{r - q}{r - 1} \frac{v_n}{\delta_n} \right)
\exp\!\left( -\frac{v_s^2}{\delta_s^2} \right) \right] ,
```

with the shape parameters fixed in the code to $r = 0$ and $q = 1$. With
these values, and with $a = v_n/\delta_n$ and $b = v_s/\delta_s$,

```{math}
\Phi = G_c \left[ 1 - (1 + a)\, e^{-a}\, e^{-b^2} \right] ,
```

and the tractions $\mathbf{t} = \partial\Phi/\partial\mathbf{v}$ are

```{math}
t_n = \frac{G_c}{\delta_n}\, a\, e^{-a}\, e^{-b^2} , \qquad
t_s = \frac{2\,G_c}{\delta_s}\, b\, (1 + a)\, e^{-a}\, e^{-b^2} .
```

The characteristic openings follow from `Gc` and `Tult`:

```{math}
\delta_n = \frac{G_c}{e\,T_{\mathrm{ult}}} , \qquad
\delta_s = \frac{q\,G_c}{1.16580058\,T_{\mathrm{ult}}}
\approx \sqrt{\frac{2}{e}}\,\frac{G_c}{T_{\mathrm{ult}}} .
```

The tangent $\mathbf{T} = \partial\mathbf{t}/\partial\mathbf{v}$ is
symmetric:

```{math}
\mathbf{T} = e^{-a}\, e^{-b^2}
\begin{bmatrix}
\dfrac{G_c}{\delta_n^2} (1 - a) &
-\dfrac{2\,G_c}{\delta_n \delta_s}\, a\, b \\
-\dfrac{2\,G_c}{\delta_n \delta_s}\, a\, b &
\dfrac{2\,G_c}{\delta_s^2} (1 + a)(1 - 2 b^2)
\end{bmatrix} .
```

Properties of the law (checked numerically against the code):

- In pure opening ($v_s = 0$), $t_n$ has its maximum $T_{\mathrm{ult}}$ at
  $v_n = \delta_n$, and $\int_0^\infty t_n \,\mathrm{d}v_n = G_c$. This
  normal law is the law of [`PowerLawModeI`](powerlawmodei.md).
- In pure shear ($v_n = 0$), $t_s$ has its maximum at
  $v_s = \delta_s/\sqrt{2}$. Because the code uses 1.16580058 instead of
  $\sqrt{e/2} = 1.1658220$, this maximum is $0.99998\,T_{\mathrm{ult}}$.
  The area under the shear curve is $G_c$.
- The traction formulas also hold for closing ($v_n < 0$): $t_n$ becomes a
  compressive traction that grows exponentially with the overlap. The
  factor $(1 + a)$ makes the shear traction zero at $v_n = -\delta_n$, and
  of the opposite sign to the shear jump, with a negative shear stiffness
  $T_{ss}$, for $v_n < -\delta_n$.

(xuneedleman-dissipation)=
### Dissipation

For the [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md),
the material computes the energy that would be dissipated if the interface
were unloaded along a secant to the origin:

```{math}
\mathcal{D}(\mathbf{v}) = \Phi(\mathbf{v})
- \tfrac{1}{2}\, \mathbf{v}^{\mathrm{T}} \mathbf{t}(\mathbf{v}) ,
```

where $\Phi$ is set to zero for $v_n < 0$. The dissipation in the current
step and its derivative are

```{math}
g = \mathcal{D}(\mathbf{v}) - \mathcal{D}_{\mathrm{old}} , \qquad
\frac{\partial g}{\partial \mathbf{v}} =
\tfrac{1}{2} \left( \mathbf{t} - \mathbf{T}^{\mathrm{T}} \mathbf{v} \right) ,
```

where $\mathcal{D}_{\mathrm{old}}$ is the value of the last converged step.
When $g < 0$, the code sets $g = 0$ and $\partial g/\partial\mathbf{v} =
\mathbf{0}$, so the dissipation never decreases. For a fully separated
interface, $\mathcal{D} \to G_c$. Before the peak, $\mathcal{D}$ is small
but positive (of the order $v_n^3$), so the dissipation starts at the first
opening, not at the peak traction.

## Implementation

### Stress update and tangent

- `getStress` uses the total jump `deformation.strain` (not the increment)
  and evaluates the tractions and the tangent of the
  [constitutive relation](#xuneedleman-law) with the general expressions in
  $r$ and $q$. The tangent is the exact derivative of the traction (checked
  by finite differences).
- The constants are $e \approx 2.71828183$ and 1.16580058, written as
  numbers in the code.
- History variable: `dissipation`, the value $\mathcal{D}$ of the
  [dissipation](#xuneedleman-dissipation), initialised to 0 and committed
  at the end of every converged step.
- `getStress` sets `deformation.g` and `deformation.dgdstrain`, which the
  `Interface` element assembles in `getDissipation`.

### Stress components and output

| Component | Jump | Traction | Output label |
| --- | --- | --- | --- |
| 1 | $v_n$ | $t_n$ | `Tn` |
| 2 | $v_s$ | $t_s$ | `Ts` |

For rank 3, the constructor sets the labels `Tn`, `Ts1` and `Ts2`, but the
three-dimensional branch of `getStress` does not work (see
[Pitfalls](#xuneedleman-pitfalls)).

### Restrictions

- Two-dimensional interfaces only. The `Interface` element is 2D, and the
  3D branch of `getStress` stops with an `IndexError`.
- $r = 0$ and $q = 1$ are fixed; the keys `r` and `q` in the material block
  are overwritten by the constructor. With $q = 1$, the fracture energies in
  opening and in shear are both $G_c$.
- `Gc` and `Tult` are not checked; both must be positive.
- In compression, the shear response is not physical for
  $v_n < -\delta_n$ (see [Constitutive relation](#xuneedleman-law)).
- No irreversibility of the traction (see
  [Assumptions](#xuneedleman-assumptions)).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"XuNeedleman"` |
| `Tult` | Peak traction $T_{\mathrm{ult}}$ in opening and in shear, in consistent units. | Float | Required |
| `Gc` | Fracture energy $G_c$ in opening and in shear, in consistent units (energy per unit area). | Float | Required |

The material reads no other keys; both values are used in the constructor,
so a missing key stops the analysis with an `AttributeError` before the
first step. The rank is set by the element group from the mesh. The
`Interface` element reads no keys from the material block (see
[Material](#interface-material) on the element page).

## Examples

### Example 1: peel test with dissipation control

[`examples/ch13/PeelTest60.pro`](../../examples/ch13/PeelTest60.pro) is a
peel test with plane-strain continuum elements and interface elements along
the line $y = 0$:

```text
InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "XuNeedleman";

    Tult = 0.5;
    Gc   = 0.1;
  };
};

solver =
{
  type = "DissipatedEnergySolver";

  maxCycle   = 60;
  tol        = 10e-4;
  maxLam     = 50;

  disstype   = "Local";
  switchEnergy = 1.0e-3;
  maxdTau    = 0.05;
};
```

With these values, $\delta_n = 0.0736$ and $\delta_s = 0.172$. The group
name `InterfaceElem` must match the name in the `<Elements>` block of the
mesh file [`PeelTest60.dat`](../../examples/ch13/PeelTest60.dat). The solver
starts with arc-length control and switches to dissipation control when the
dissipation of a step exceeds `switchEnergy`; in a run of this file, the
first 5 steps were arc-length controlled and the remaining 23 steps
dissipation controlled.

### Example 2: delamination buckling with finite strains

[`examples/solver/dissipatedEnergySolver/delam_buckling100.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling100.pro)
uses the law between `FiniteStrainContinuum` elements, for the delamination
buckling example of Börjesson, Remmers and Fagerström (2022), cited in the
file header:

```text
InterfaceElem =
{
  type = "Interface";

  material =
  {
    type = "XuNeedleman";

    Tult = 75.0;
    Gc   = 0.2;
  };
};
```

### Additional examples

- [`examples/ch13/PeelTest60pres.pro`](../../examples/ch13/PeelTest60pres.pro):
  the peel test with `NonlinearSolver`, which does not use the dissipation.
- [`examples/elements/interface/PeelTest.pro`](../../examples/elements/interface/PeelTest.pro):
  the peel test with the same material and solver blocks as
  `PeelTest60.pro` and its own mesh file.
- [`examples/solver/dissipatedEnergySolver/delam_buckling200.pro`](../../examples/solver/dissipatedEnergySolver/delam_buckling200.pro):
  delamination buckling with a finer mesh.

## Developer notes

### Source and classes

- Source: `pyfem/materials/XuNeedleman.py`, class
  {py:class}`pyfem.materials.XuNeedleman.XuNeedleman`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- No helper modules.

### Methods and attributes

| Name | Remarks |
| --- | --- |
| `__init__( props )` | Copies `Tult` and `Gc`; sets `self.r = 0.`, `self.q = 1.`, `self.vnmax` $= \delta_n$, `self.vtmax` $= \delta_s$ and `self.outLabels`; creates and commits the history variable `dissipation`. |
| `getStress( deformation )` | Computes the traction and the tangent (code generated from the potential, with temporaries `t1`, `t3`, ...), the dissipation `deformation.g` and `deformation.dgdstrain`, and stores the traction in `self.outData`. |
| `getPhi( jump )` | Returns $\Phi$ for $v_n \ge 0$ and 0 for $v_n < 0$. |

### History and tangent

- History: `dissipation`, a float, initial value 0.0. It is read with
  `getHistoryParameter` (last converged value) and written with
  `setHistoryParameter` only when $g \ge 0$.
- The tangent is the exact (consistent) derivative of the traction; it is
  symmetric.
- The element must provide `deformation.strain` with two components (rank
  2). `deformation.dstrain` is not used. The material writes
  `deformation.g` (a float) and `deformation.dgdstrain` (an array of size
  2).
- `self.rank` must be set; it is copied from the element group
  (`matProps.rank`).

(xuneedleman-pitfalls)=
### Pitfalls

- **3D branch.** For `rank == 3`, `getStress` computes the shear norm from
  `deformation.strain[1:,1:]`, which fails with an `IndexError` on the
  one-dimensional strain array. The branch would also overwrite
  `deformation.strain[1]` with the shear norm, and `dgdstrain` has size 2.
- **History within a step.** `newHistory['dissipation']` is only written
  when $g \ge 0$. When the last iteration of a step gives $g < 0$, the value
  of an earlier iteration remains and is committed, although it is larger
  than $\mathcal{D}$ of the converged state.
- **Potential in compression.** `getPhi` returns 0 for $v_n < 0$, while the
  tractions keep their exponential form; $\mathcal{D}$ is then negative and
  $g = 0$.
- The generated expressions in `getStress` are general in $r$ and $q$; the closed forms on this page hold for $r = 0$, $q = 1$
  only.

### Deriving a variant

To make $r$ and $q$ input parameters, assign them before the call to
`BaseMaterial.__init__` (so that input values overwrite them) and check
$r \ne 1$. A material that is to be used with
[`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md) must set
`deformation.g` and `deformation.dgdstrain` in `getStress`, as this class
does. See also [developing material models](../develop/materials_dev.md);
its cohesive-zone example is not this class.

## See also

- [`Interface`](../elements/interface.md): the element that uses this law
- [`DissipatedEnergySolver`](../solvers/DissipatedEnergySolver.md): path
  following with the dissipated energy
- [`PowerLawModeI`](powerlawmodei.md): the same normal law without shear
  and dissipation
- [`ThoulessModeI`](thoulessmodei.md): a piecewise-linear mode-I law
- [`Dummy`](dummy.md): a linear interface law
- [Materials overview](overview.md)
- [Developing material models](../develop/materials_dev.md)

### Textbook

- Section 6.5, pp. 185–190: cohesive-zone models
- Section 13.1, pp. 428–436: interface elements
