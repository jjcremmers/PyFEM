# Larc03

`Larc03` implements the LARC03 failure criterion for unidirectional composite
plies under quasi-2D stress states. It distinguishes between matrix tension,
matrix compression, fiber tension, and fiber compression, and uses a
misaligned-frame check for fiber compression. For matrix compression, the
fracture-plane angle is selected by maximizing the Mohr–Coulomb interaction
over the admissible plane angles, as in LaRC03 criterion #1.

`Larc03` is not a material model: it is a failure criterion that is attached
to a material model with the key `failureType` in the `material` block, for
example a [TransverseIsotropic](transverseisotropic.md) material. The
criterion uses the in-plane components $\sigma_{11}$, $\sigma_{22}$ and
$\tau_{12}$ of the stress that the material returns. Simpler alternatives
are [MaxStress](MaxStress.md), [MaxStrain](MaxStrain.md) and
[TsaiWu](TsaiWu.md).

```{note}
In the current version of PyFEM, the failure index is computed but not used:
it is not written to any output file and does not change the stresses, the
stiffness or the course of the analysis. See
[Evaluation and output](#larc03-evaluation).
```

## Theory

The book does not treat LaRC03. The criterion was proposed by Dávila,
Camanho and Rose (2005); see [Literature](#larc03-literature). The
numbers #1 to #5 below are the numbers of the criteria in that work, as used
in the comments of the code.

### Assumptions

The criterion works on the stresses in the material axes of a
unidirectional ply, with axis 1 in the fiber direction and axis 2
transverse to it, in the plane of the ply. Only $\sigma_{11}$,
$\sigma_{22}$ and $\tau_{12}$ are used (a plane-stress, or quasi-2D,
criterion); in a 3D stress state $\sigma_{33}$, $\tau_{23}$ and $\tau_{13}$
are ignored. The failure index $FI$ is the largest of the indices of the
failure modes; $FI \geq 1$ indicates failure initiation.

(larc03-insitu)=
### In-situ strengths and derived parameters

The criterion uses the in-situ transverse tensile strength $Y_T^{is}$ and
the in-situ longitudinal shear strength $S_L^{is}$ of a ply embedded in a
laminate. They are given directly (`YT_is`, `SL_is`), or computed from the
fracture toughnesses $G_{Ic}$, $G_{IIc}$ and the ply thickness $t$ with the
expressions for a thin ply:

```{math}
Y_T^{is} = \sqrt{\frac{8\,G_{Ic}}{\pi\,t\,\Lambda_{22}^0}} , \qquad
S_L^{is} = \sqrt{\frac{8\,G_{IIc}}{\pi\,t\,\Lambda_{44}^0}} , \qquad
\Lambda_{22}^0 = 2\left( \frac{1}{E_2} - \frac{\nu_{21}^2}{E_1} \right) , \qquad
\Lambda_{44}^0 = \frac{1}{G_{12}} ,
```

with $\nu_{21} = \nu_{12} E_2 / E_1$. The other parameters follow from the
input when they are not given:

```{math}
g = \frac{G_{Ic}}{G_{IIc}}
\quad \text{or} \quad
g = 1.12\, \frac{\Lambda_{22}^0}{\Lambda_{44}^0}
\left( \frac{Y_T^{is}}{S_L^{is}} \right)^2 ,
\qquad
\eta_L = -\frac{S_L^{is} \cos 2\alpha_0}{Y_C \cos^2 \alpha_0} ,
```

```{math}
S_T = Y_C \cos\alpha_0 \left( \sin\alpha_0 + \frac{\cos\alpha_0}{\tan 2\alpha_0} \right) ,
\qquad
\eta_T = -\frac{1}{\tan 2\alpha_0} ,
```

```{math}
\varphi_C = \arctan \frac{1 - \sqrt{\left\langle 1 - 4\,(r + \eta_L)\, r \right\rangle}}{2\,(r + \eta_L)} ,
\qquad r = \frac{S_L^{is}}{X_C} .
```

The first expression for $g$ is used when `GIc_L` and `GIIc_L` are given,
the second otherwise. $\alpha_0$ is the angle of the fracture plane in a
uniaxial transverse compression test; it is used to derive the transverse
influence coefficient $\eta_T$ and the transverse shear strength $S_T$. It
does not fix the fracture plane for general matrix-compression stress
states. $\varphi_C$ is the misalignment angle at failure in pure
longitudinal compression; $\langle x \rangle = \max(x, 0)$ is the Macaulay
bracket.

### Matrix failure

For $\sigma_{22} \geq 0$ (matrix tension, criterion #2):

```{math}
FI_M = (1 - g)\, \frac{\sigma_{22}}{Y_T^{is}}
+ g \left( \frac{\sigma_{22}}{Y_T^{is}} \right)^2
+ \left( \frac{\tau_{12}}{S_L^{is}} \right)^2 .
```

For $\sigma_{22} < 0$ (matrix compression, criterion #1), the index is
maximised over the angle $\alpha$ of the fracture plane:

```{math}
FI_M = \max_{0 \leq \alpha \leq \pi/2}
\left[ \left( \frac{\tau^T_{\mathrm{eff}}}{S_T} \right)^2
+ \left( \frac{\tau^L_{\mathrm{eff}}}{S_L^{is}} \right)^2 \right] ,
```

```{math}
\tau^T_{\mathrm{eff}} = \left\langle -\sigma_{22} \cos\alpha
\left( \sin\alpha - \eta_T \cos\alpha \right) \right\rangle , \qquad
\tau^L_{\mathrm{eff}} = \left\langle \cos\alpha
\left( |\tau_{12}| + \eta_L\, \sigma_{22} \cos\alpha \right) \right\rangle .
```

### Fiber failure

For $\sigma_{11} \geq 0$ (fiber tension, criterion #3):
$FI_F = \sigma_{11} / X_T$.

For $\sigma_{11} < 0$ (fiber compression or kinking), the stresses are
rotated to the frame of the misaligned fibers, with the misalignment angle

```{math}
\varphi = \frac{|\tau_{12}| + (G_{12} - X_C)\, \varphi_C}{G_{12} + \sigma_{11} - \sigma_{22}} ,
```

```{math}
\begin{aligned}
\sigma_{11}^m &= \cos^2\varphi\, \sigma_{11} + \sin^2\varphi\, \sigma_{22}
+ 2 \sin\varphi \cos\varphi\, \tau_{12} , \\
\sigma_{22}^m &= \sin^2\varphi\, \sigma_{11} + \cos^2\varphi\, \sigma_{22}
- 2 \sin\varphi \cos\varphi\, \tau_{12} , \\
\tau_{12}^m &= -\sin\varphi \cos\varphi\, \sigma_{11}
+ \sin\varphi \cos\varphi\, \sigma_{22}
+ (\cos^2\varphi - \sin^2\varphi)\, \tau_{12} .
\end{aligned}
```

If $\sigma_{22}^m < 0$ (criterion #4):
$FI_F = (|\tau_{12}^m| + \eta_L\, \sigma_{22}^m) / S_L^{is}$. Otherwise
(criterion #5), $FI_F$ is the matrix-tension index above with
$\sigma_{22}^m$ and $\tau_{12}^m$ instead of $\sigma_{22}$ and $\tau_{12}$.
In addition, for every $\sigma_{11} < 0$, the code evaluates the
matrix-compression expression of criterion #1 in the misaligned frame at
$\alpha = 0$:

```{math}
FI_K = \left( \frac{\langle \eta_T\, \sigma_{22}^m \rangle}{S_T} \right)^2
+ \left( \frac{\langle |\tau_{12}^m| + \eta_L\, \sigma_{22}^m \rangle}{S_L^{is}} \right)^2 .
```

% TODO literature reference: check FI_K (alpha = 0, all sigma22^m) against
% criterion #6 of Davila, Camanho and Rose (2005)

The failure index is $FI = \max(FI_M, FI_F, FI_K)$, with $FI_K = 0$ for
$\sigma_{11} \geq 0$.

## Implementation

(larc03-evaluation)=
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
- **Result.** `check` returns the failure index $FI$ as a float.
- **Output and effect.** `MaterialManager.getStress` discards the returned
  value. The index is not stored, not written by any output module and has
  no effect on the stress, the tangent or the solver. Input errors do stop
  the analysis: a missing key raises a `ValueError` when the elements are
  created.
- **Cost.** Matrix compression is maximised numerically: 181 evaluations on
  a uniform grid over $0 \leq \alpha \leq \pi/2$, refined with 40
  golden-section steps around the best grid point.

### Stress components

| Stress vector | Components used |
| --- | --- |
| 3 components | `stress[0]` = $\sigma_{11}$, `stress[1]` = $\sigma_{22}$, `stress[2]` = $\tau_{12}$ |
| 6 components | `stress[0]` = $\sigma_{11}$, `stress[1]` = $\sigma_{22}$, `stress[5]` = $\tau_{12}$; the others are ignored |

(larc03-simple)=
### Simple stress states

With the parameters of [Example 1](#larc03-example), the derived
parameters are $Y_T^{is} = 174.8$, $S_L^{is} = 302.8$, $g = 0.333$,
$\eta_L = 1.152$, $S_T = 75.36$, $\eta_T = 0.287$ and
$\varphi_C = 19.6^\circ$. Evaluating `check` gives:

| Stress state | $FI$ |
| --- | --- |
| $\sigma_{11} = X_T = 1500$ | 1.000 |
| $\sigma_{22} = Y_T^{is} = 174.8$ | 1.000 |
| $\sigma_{22} = -Y_C = -200$ | 1.000 |
| $\tau_{12} = \pm S_L^{is} = \pm 302.8$ | 1.000 |
| $\sigma_{11} = -X_C = -1200$ | 0.739 |
| $\sigma_{22} = Y_T = 45$ | 0.194 |
| $\tau_{12} = S_L = 90$ | 0.088 |

The index reaches 1 at the in-situ strengths, not at `Yt` and `S`. In pure
longitudinal compression, it reaches 1 at $-X_C$ only when
$1 - 4(r + \eta_L) r \geq 0$; with these parameters this term is negative
and is set to zero, so that the index at $-X_C$ is 0.739.

(larc03-restrictions)=
### Restrictions

- The stress must be given in the material axes of the ply, with the fiber
  in direction 1. [TransverseIsotropic](transverseisotropic.md) has no
  orientation parameter, so in continuum elements the fibers are along the
  global $x$ axis. In the [SLS](../elements/sls.md) element, the stress is
  in the fiber frame of the layer, but in the order
  $[11, 22, 33, 12, 23, 13]$ (see [SLS output](#sls-output)): there
  `stress[5]` is $\tau_{13}$, and the criterion uses $\tau_{13}$ instead of
  $\tau_{12}$.
- The stress vector must have 3 or 6 components.
- Under fiber compression, the result depends on the sign of $\tau_{12}$:
  $\varphi$ uses $|\tau_{12}|$, the rotation uses $\tau_{12}$. For
  example, $(\sigma_{11}, \sigma_{22}, \tau_{12}) = (-800, 0, \pm 30)$ gives
  $FI = 0.499$ and $0.474$.
- `check` raises a `ValueError` when $G_{12} + \sigma_{11} - \sigma_{22}$ is
  (nearly) zero.

## Parameters

The keys are given in the `material` block, together with `failureType` and
the keys of the material model. The criterion has no block of its own.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `failureType` | Failure criterion. | String | Required; `"Larc03"`. |
| `E1` | Young's modulus in the fiber direction. | Float | Required. |
| `E2` | Young's modulus transverse to the fiber. | Float | Required. |
| `G12` | In-plane shear modulus. | Float | Required. |
| `nu12` | Major Poisson's ratio. | Float | Required. |
| `Xt`, `XT`, `F1t` | Fiber tensile strength $X_T$. | Float | Required; one of the three. |
| `Xc`, `XC`, `F1c` | Fiber compressive strength $X_C$ (positive). | Float | Required; one of the three. |
| `Yt`, `YT`, `F2t` | Transverse tensile strength $Y_T$. | Float | Required; one of the three. Not used in the index. |
| `Yc`, `YC`, `F2c` | Transverse compressive strength $Y_C$ (positive). | Float | Required; one of the three. |
| `S`, `SL`, `Fs` | In-plane shear strength $S_L$. | Float | Required; one of the three. Not used in the index. |
| `YT_is` | In-situ transverse tensile strength $Y_T^{is}$. | Float | Optional; see below. |
| `SL_is` | In-situ longitudinal shear strength $S_L^{is}$. | Float | Optional; see below. |
| `GIc_L` | Mode I fracture toughness $G_{Ic}$. | Float | Optional; see below. |
| `GIIc_L` | Mode II fracture toughness $G_{IIc}$. | Float | Optional; see below. |
| `ply_thickness` | Ply thickness $t$. | Float | Optional; see below. |
| `etaL` | Longitudinal friction coefficient $\eta_L$. | Float | Optional; default computed from $\alpha_0$. |
| `g` | Mixed-mode weighting factor $g$ for matrix tension. | Float | Optional; a missing or negative value is computed. |
| `alpha0` | Fracture angle $\alpha_0$ in uniaxial transverse compression, in radians. | Float | Optional; wins over `alpha0_deg`. |
| `alpha0_deg` | The same angle in degrees. | Float | Optional; default 53. |

Notes on the keys:

- When several aliases of a strength are given, the first in the list
  wins (`Xt` before `XT` before `F1t`).
- In-situ data: give either both `YT_is` and `SL_is`, or `GIc_L`, `GIIc_L`
  and `ply_thickness`. When only one of `YT_is` and `SL_is` is given, both
  are computed from the fracture data, and the given value is ignored.
  When the fracture data is incomplete as well, a `ValueError` stops the
  analysis. See [In-situ strengths](#larc03-insitu).
- `E1`, `E2`, `G12` and `nu12` are also the keys of
  [TransverseIsotropic](transverseisotropic.md), so with that material the
  criterion uses the elastic constants of the material.

Use consistent units for moduli, strengths and fracture energies.

## Examples

No input file in `examples/` or `exercises/` uses a failure criterion yet.
The examples below are illustrations.

(larc03-example)=
### Example 1: a transversely isotropic solid

This is an illustration: the element group of
[`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro)
with the `Isotropic` material replaced by a transversely isotropic material
with the LaRC03 criterion. It runs; the fibers are along the global $x$
axis:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type        = "TransverseIsotropic";
    failureType = "Larc03";

    E1   = 135000.0;
    E2   = 10000.0;
    G12  = 5000.0;
    nu12 = 0.30;

    Xt = 1500.0;
    Xc = 1200.0;
    Yt = 45.0;
    Yc = 200.0;
    S  = 90.0;

    GIc_L         = 0.30;
    GIIc_L        = 0.90;
    ply_thickness = 0.125;
    alpha0_deg    = 53.0;
  };
};
```

The in-situ strengths are computed from `GIc_L`, `GIIc_L` and
`ply_thickness`; see [Simple stress states](#larc03-simple) for the
derived values.

### Example 2: in-situ strengths given directly

This is an illustration of the other set of in-situ data. Instead of the
fracture data, the in-situ strengths and, optionally, `g` and `etaL` are
given:

```text
    YT_is = 63.6;
    SL_is = 127.3;
    g     = 0.3;
    etaL  = 0.35;
```

### Additional examples

- Layered shells: the `material` block of the [SLS](../elements/sls.md)
  element in
  [`exercises/composites/sls_cantilever03.pro`](../../exercises/composites/sls_cantilever03.pro)
  can carry `failureType = "Larc03";` with the keys above; mind the order
  of the shear components given in [Restrictions](#larc03-restrictions).

## Developer notes

### Source and classes

- Source: `pyfem/materials/Larc03.py`, class
  {py:class}`pyfem.materials.Larc03.Larc03`, derived from
  {py:class}`pyfem.materials.BaseFailure.BaseFailure`.
- Loaded by {py:class}`pyfem.materials.MaterialManager.MaterialManager`
  when the material block has `failureType`:
  `import_module(f"pyfem.materials.{failureType}")`, and created with the
  whole material block, `failure_cls(matProps)`.

### Methods

| Method | Purpose |
| --- | --- |
| `__init__` | Copies all keys of the material block (`BaseFailure`), resolves required keys and aliases, computes the in-situ strengths and the derived parameters `g`, `etaL`, `ST`, `etaT`, `phi_c`. |
| {py:meth}`~pyfem.materials.Larc03.Larc03.check` | `check(stress, deformation)`; returns $FI$. |
| `_require_property`, `_require_any_property`, `_get_any_property` | Read a key, or the first of a list of aliases. |
| `_compute_in_situ_strengths`, `_compute_derived_parameters` | The expressions of [In-situ strengths](#larc03-insitu). |
| `_compute_matrix_tension_index`, `_compute_matrix_compression_index`, `_maximize_matrix_compression_index` | Criteria #2 and #1. |
| `_compute_misalignment_angle`, `_transform_to_misaligned_frame` | $\varphi$ and the rotation for fiber compression. |

The class has no history variables and no output of its own. One instance
is shared by all integration points of an element; `check` does not store
anything, so this is not a problem.

### Data flow

`MaterialManager.getStress` calls the material, then

```python
if self.failureFlag:
    self.failure.check(result[0],kinematic)
```

and returns `result`. The return value of `check` is lost. To use the index,
for example as nodal output, `MaterialManager` (or a derived failure class)
has to store it; this is not implemented. `MaterialManager.getStressPiezo`
calls `check` with a third argument (`elecField`), which this class does not
accept; no element in PyFEM calls `getStressPiezo`.

In a [MultiMaterial](multimaterial.md) block, every sub-material has its
own `MaterialManager`, so `failureType` can be given per sub-material.

### Deriving a variant

A new criterion is a file `pyfem/materials/<Name>.py` with a class `<Name>`
derived from `BaseFailure` that implements `check(self, stress,
deformation)`; see [developing material models](../develop/materials_dev.md).

## See also

- [MaxStress](MaxStress.md), [MaxStrain](MaxStrain.md),
  [TsaiWu](TsaiWu.md), [VonMises](vonmises.md): the other failure criteria.
- [TransverseIsotropic](transverseisotropic.md): the material for
  unidirectional plies.
- [SLS](../elements/sls.md): solid-like shell element for laminates.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

(larc03-literature)=
### Literature

- C.G. Dávila, P.P. Camanho and C.A. Rose, Failure criteria for FRP
  laminates, *Journal of Composite Materials* 39(4), 323–345, 2005.
- C.G. Dávila and P.P. Camanho, *Failure criteria for FRP laminates in
  plane stress*, NASA/TM-2003-212663, NASA Langley Research Center, 2003.

The book (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012)
does not treat this criterion.
