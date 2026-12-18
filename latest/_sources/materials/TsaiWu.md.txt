# TsaiWu

`TsaiWu` is the Tsai–Wu failure criterion for orthotropic materials such as
unidirectional composite plies. It is a quadratic polynomial in the
stresses that accounts for interaction between the normal stresses and
distinguishes tensile and compressive strengths in the principal material
directions.

`TsaiWu` is not a material model: it is a failure criterion that is
attached to a material model with the key `failureType` in the `material`
block, for example a [TransverseIsotropic](transverseisotropic.md)
material. Criteria without interaction are [MaxStress](MaxStress.md) and
[MaxStrain](MaxStrain.md); a criterion that distinguishes failure modes is
[Larc03](larc03.md).

```{note}
In the current version of PyFEM, the failure index is computed but not used:
it is not written to any output file and does not change the stresses, the
stiffness or the course of the analysis. See
[Evaluation and output](#tsaiwu-evaluation).
```

## Theory

The book does not treat this criterion. It was proposed by Tsai and Wu
(1971) as a tensor polynomial $F_i \sigma_i + F_{ij} \sigma_i \sigma_j = 1$;
see [Literature](#tsaiwu-literature).

### Assumptions

The criterion works on the stresses in the material axes of an orthotropic
ply, with axis 1 in the fiber direction and axis 2 transverse to it, in the
plane of the ply. Only $\sigma_{11}$, $\sigma_{22}$ and $\tau_{12}$ are
used (the plane-stress form); in a 3D stress state $\sigma_{33}$,
$\tau_{23}$ and $\tau_{13}$ are ignored.

### Failure function

The implementation evaluates

```{math}
f = F_1 \sigma_{11} + F_2 \sigma_{22}
+ F_{11} \sigma_{11}^2 + F_{22} \sigma_{22}^2 + F_{66} \tau_{12}^2
+ 2 F_{12}\, \sigma_{11} \sigma_{22} ,
```

with the coefficients

```{math}
F_1 = \frac{1}{X_t} - \frac{1}{X_c} , \quad
F_2 = \frac{1}{Y_t} - \frac{1}{Y_c} , \quad
F_{11} = \frac{1}{X_t X_c} , \quad
F_{22} = \frac{1}{Y_t Y_c} , \quad
F_{66} = \frac{1}{S^2} .
```

The interaction coefficient $F_{12}$ is given in the input or, by default,

```{math}
F_{12} = -\tfrac{1}{2} \sqrt{F_{11} F_{22}} ,
```

the value proposed by Tsai and Hahn (1980). A linear shear term
$F_6 \tau_{12}$ is in the code, but $F_6 = 0$ always. The failure surface is
$f = 1$; with these coefficients $f = 1$ for uniaxial stresses equal to
$X_t$, $-X_c$, $Y_t$, $-Y_c$ and for pure shear $|\tau_{12}| = S$.

### Returned index

The criterion returns

```{math}
FI = \operatorname{sign}(f)\, \sqrt{|f|} .
```

$FI = 1$ on the failure surface and $FI > 1$ outside it. Inside the
surface, $FI$ is not a load factor: for proportional loading the stress
at failure follows from $a R^2 + b R = 1$, with $b$ the linear and $a$ the
quadratic part of $f$, and $R \neq 1/FI$ in general. Because of the linear
terms, $f$ is negative for some stress states, for example moderate
transverse compression, and the index is then negative; it is not a
monotonic measure of the distance to failure.

## Implementation

(tsaiwu-evaluation)=
### Evaluation and output

- **When.** The criterion is created once per element (more precisely, per
  material manager) when the input is read, and evaluated by
  `MaterialManager.getStress` right after every stress evaluation of the
  material: in every integration point, in every assembly of the stiffness
  matrix or the internal force vector, so in every iteration. With a
  numerical material tangent, it is evaluated once, with the unperturbed
  stress.
- **Input.** The stress vector returned by the material, in the axes in
  which the element passes the strain: the global axes for continuum
  elements such as [SmallStrainContinuum](../elements/smallstraincontinuum.md),
  the fiber frame of the layer for [SLS](../elements/sls.md). The
  `deformation` argument is not used.
- **Result.** `check` returns $FI$ as a float.
- **Output and effect.** `MaterialManager.getStress` discards the returned
  value. The index is not stored, not written by any output module and has
  no effect on the stress, the tangent or the solver. Input errors do stop
  the analysis: a missing key raises a `ValueError` when the elements are
  created.

### Stress components

| Stress vector | Components used |
| --- | --- |
| 3 components | `stress[0]` = $\sigma_{11}$, `stress[1]` = $\sigma_{22}$, `stress[2]` = $\tau_{12}$ |
| 6 components | `stress[0]` = $\sigma_{11}$, `stress[1]` = $\sigma_{22}$, `stress[5]` = $\tau_{12}$; the others are ignored |

### Simple stress states

With the strengths of [Example 1](#tsaiwu-example) and the default
$F_{12}$, `check` gives:

| Stress state | $FI$ |
| --- | --- |
| $\sigma_{11} = X_t = 1500$, $\sigma_{11} = -X_c = -1200$ | 1.000 |
| $\sigma_{22} = Y_t = 50$, $\sigma_{22} = -Y_c = -200$ | 1.000 |
| $\tau_{12} = \pm S = \pm 100$ | 1.000 |
| $\sigma_{11} = 750$ (half of $X_t$) | 0.433 |
| $\sigma_{22} = -20$ | −0.510 |
| $\sigma_{22} = -100$ (half of $-Y_c$) | −0.707 |

(tsaiwu-restrictions)=
### Restrictions

- The stress must be given in the material axes, with direction 1 the fiber
  direction. [TransverseIsotropic](transverseisotropic.md) has no
  orientation parameter, so in continuum elements direction 1 is the global
  $x$ axis. In the [SLS](../elements/sls.md) element, the stress is in the
  fiber frame of the layer, but in the order $[11, 22, 33, 12, 23, 13]$
  (see [SLS output](#sls-output)): there `stress[5]` is $\tau_{13}$, and
  the criterion uses $\tau_{13}$ instead of $\tau_{12}$.
- The stress vector must have 3 or 6 components.
- The strengths must be positive; `Xc` and `Yc` are magnitudes. The surface
  is closed (an ellipse in the $\sigma_{11}$–$\sigma_{22}$ plane) only when
  $F_{12}^2 < F_{11} F_{22}$; a given `F12` is not checked.

## Parameters

The keys are given in the `material` block, together with `failureType` and
the keys of the material model. The criterion has no block of its own.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `failureType` | Failure criterion. | String | Required; `"TsaiWu"`. |
| `Xt` | Tensile strength in direction 1. | Float | Required. |
| `Xc` | Compressive strength in direction 1 (positive). | Float | Required. |
| `Yt` | Tensile strength in direction 2. | Float | Required. |
| `Yc` | Compressive strength in direction 2 (positive). | Float | Required. |
| `S` | In-plane shear strength. | Float | Required. |
| `F12` | Interaction coefficient $F_{12}$, in 1/stress². | Float | Optional; default $-\tfrac{1}{2}\sqrt{F_{11} F_{22}}$. |

Use consistent units for stresses, strengths and `F12`.

## Examples

No input file in `examples/` or `exercises/` uses a failure criterion yet.
The examples below are illustrations.

(tsaiwu-example)=
### Example 1: a transversely isotropic solid

This is an illustration: the element group of
[`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro)
with a transversely isotropic material and the Tsai–Wu criterion. The
fibers are along the global $x$ axis:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type        = "TransverseIsotropic";
    failureType = "TsaiWu";

    E1   = 135000.0;
    E2   = 10000.0;
    G12  = 5000.0;
    nu12 = 0.30;

    Xt = 1500.0;
    Xc = 1200.0;
    Yt = 50.0;
    Yc = 200.0;
    S  = 100.0;
  };
};
```

To set the interaction coefficient, add for example `F12 = -0.5e-6;`.

### Example 2: a laminated shell

This is an illustration: in the material block of
[`exercises/composites/sls_cantilever03.pro`](../../exercises/composites/sls_cantilever03.pro),
a $0/90/0$ laminate of [SLS](../elements/sls.md) elements, the criterion is
added with

```text
    failureType = "TsaiWu";
    Xt = 1.e3; Xc = 1.e3; Yt = 1.e2; Yc = 1.e2; S = 1.e2;
```

The analysis runs; see [Restrictions](#tsaiwu-restrictions) for the shear
component that is used.

## Developer notes

### Source and classes

- Source: `pyfem/materials/TsaiWu.py`, class
  {py:class}`pyfem.materials.TsaiWu.TsaiWu`, derived from
  {py:class}`pyfem.materials.BaseFailure.BaseFailure`.
- Loaded by {py:class}`pyfem.materials.MaterialManager.MaterialManager`
  when the material block has `failureType`:
  `import_module(f"pyfem.materials.{failureType}")`, and created with the
  whole material block, `failure_cls(matProps)`.

### Methods and data flow

- `__init__` copies all keys of the material block (`BaseFailure`), raises
  a `ValueError` when one of `Xt`, `Xc`, `Yt`, `Yc`, `S` is missing, and
  computes `F1`, `F2`, `F11`, `F22`, `F66`, `F12` (when not given) and
  `F6 = 0.0`. Because `F6` is assigned after the keys are copied, an input
  key `F6` is overwritten.
- {py:meth}`~pyfem.materials.TsaiWu.TsaiWu.check` takes
  `(stress, deformation)` and returns $\operatorname{sign}(f)\sqrt{|f|}$.
- The class has no history variables and no output of its own. One instance
  is shared by all integration points of an element.
- `MaterialManager.getStress` calls `self.failure.check(result[0],kinematic)`
  after the material and ignores the return value. To use the index, for
  example as nodal output, `MaterialManager` (or a derived failure class)
  has to store it; this is not implemented.
- `MaterialManager.getStressPiezo` calls `check` with a third argument,
  which this class does not accept; no element in PyFEM calls
  `getStressPiezo`.
- In a [MultiMaterial](multimaterial.md) block, every sub-material has its
  own `MaterialManager`, so `failureType` can be given per sub-material.

A new criterion is a file `pyfem/materials/<Name>.py` with a class `<Name>`
derived from `BaseFailure` that implements `check(self, stress,
deformation)`; see [developing material models](../develop/materials_dev.md).

## See also

- [MaxStress](MaxStress.md), [MaxStrain](MaxStrain.md),
  [Larc03](larc03.md), [VonMises](vonmises.md): the other failure criteria.
- [TransverseIsotropic](transverseisotropic.md): the material for
  unidirectional plies.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

(tsaiwu-literature)=
### Literature

- S.W. Tsai and E.M. Wu, A general theory of strength for anisotropic
  materials, *Journal of Composite Materials* 5(1), 58–80, 1971.
- S.W. Tsai and H.T. Hahn, *Introduction to Composite Materials*,
  Technomic, 1980.

The book (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012)
does not treat this criterion.
