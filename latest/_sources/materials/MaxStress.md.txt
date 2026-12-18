# MaxStress

`MaxStress` is the maximum stress failure criterion for orthotropic
materials such as unidirectional composite plies. It compares the normal and
shear stresses in the material directions with separate tensile,
compressive, and shear strengths, without interaction between the
components.

`MaxStress` is not a material model: it is a failure criterion that is
attached to a material model with the key `failureType` in the `material`
block, for example a [TransverseIsotropic](transverseisotropic.md)
material. The strain-based counterpart is [MaxStrain](MaxStrain.md);
criteria with interaction are [TsaiWu](TsaiWu.md) and
[Larc03](larc03.md).

```{note}
In the current version of PyFEM, the failure index is computed but not used:
it is not written to any output file and does not change the stresses, the
stiffness or the course of the analysis. See
[Evaluation and output](#maxstress-evaluation).
```

## Theory

The book does not treat this criterion.

% TODO literature reference for the maximum stress criterion

### Assumptions

The criterion works on the stresses in the material axes of an orthotropic
ply, with axis 1 in the fiber direction and axis 2 transverse to it, in the
plane of the ply. Only $\sigma_{11}$, $\sigma_{22}$ and $\tau_{12}$ are
used; in a 3D stress state $\sigma_{33}$, $\tau_{23}$ and $\tau_{13}$ are
ignored.

### Failure index

Each component is divided by the strength for its sign, and the failure
index is the largest ratio:

```{math}
FI = \max\left( \frac{\sigma_{11}}{X_t} \ \text{or}\ \frac{-\sigma_{11}}{X_c} ,\
\frac{\sigma_{22}}{Y_t} \ \text{or}\ \frac{-\sigma_{22}}{Y_c} ,\
\frac{|\tau_{12}|}{S} \right) ,
```

where the tensile strength is used for a positive normal stress and the
compressive strength for a zero or negative one. $FI \geq 1$ indicates
failure. Because the components do not interact, the failure surface in
stress space is a box; the index also tells which component governs.

## Implementation

(maxstress-evaluation)=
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
  the analysis: a missing key raises an `AttributeError` when the elements
  are created.

### Stress components

| Stress vector | Components used |
| --- | --- |
| 3 components | `stress[0]` = $\sigma_{11}$, `stress[1]` = $\sigma_{22}$, `stress[2]` = $\tau_{12}$ |
| 6 components | `stress[0]` = $\sigma_{11}$, `stress[1]` = $\sigma_{22}$, `stress[5]` = $\tau_{12}$; the others are ignored |

With $X_t = X_c = 1000$, $Y_t = Y_c = 100$ and $S = 100$, `check` gives 1
for each of $\sigma_{11} = \pm 1000$, $\sigma_{22} = \pm 100$ and
$\tau_{12} = \pm 100$, and 0.5 for
$(\sigma_{11}, \sigma_{22}, \tau_{12}) = (500, 50, 50)$.

(maxstress-restrictions)=
### Restrictions

- The stress must be given in the material axes, with direction 1 the fiber
  direction. [TransverseIsotropic](transverseisotropic.md) has no
  orientation parameter, so in continuum elements direction 1 is the global
  $x$ axis. In the [SLS](../elements/sls.md) element, the stress is in the
  fiber frame of the layer, but in the order $[11, 22, 33, 12, 23, 13]$
  (see [SLS output](#sls-output)): there `stress[5]` is $\tau_{13}$, and
  the criterion uses $\tau_{13}$ instead of $\tau_{12}$.
- The stress vector must have 3 or 6 components.
- The strengths must be positive; `Xc` and `Yc` are magnitudes. There is no
  check.

## Parameters

The keys are given in the `material` block, together with `failureType` and
the keys of the material model. The criterion has no block of its own.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `failureType` | Failure criterion. | String | Required; `"MaxStress"`. |
| `Xt` | Tensile strength in direction 1. | Float | Required. |
| `Xc` | Compressive strength in direction 1 (positive). | Float | Required. |
| `Yt` | Tensile strength in direction 2. | Float | Required. |
| `Yc` | Compressive strength in direction 2 (positive). | Float | Required. |
| `S` | In-plane shear strength. | Float | Required. |

Use consistent units for stresses and strengths.

## Examples

No input file in `examples/` or `exercises/` uses a failure criterion yet.
The examples below are illustrations.

### Example 1: a transversely isotropic solid

This is an illustration: the element group of
[`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro)
with a transversely isotropic material and the maximum stress criterion.
The fibers are along the global $x$ axis:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type        = "TransverseIsotropic";
    failureType = "MaxStress";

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

### Example 2: a laminated shell

This is an illustration: the element group of
[`exercises/composites/sls_cantilever03.pro`](../../exercises/composites/sls_cantilever03.pro),
a $0/90/0$ laminate of [SLS](../elements/sls.md) elements, with the
criterion added to the material block. It runs, but see
[Restrictions](#maxstress-restrictions) for the shear component that is
used:

```text
SLSElem =
{
  type = "SLS";

  layers = [ "c0" , "c90" , "c0" ];

  c0 =
  {
    thickness = 1.0;
    theta = 0.0;
    material = 0;
  };

  c90 =
  {
    thickness = 1.0;
    theta = 90.0;
    material = 0;
  };

  material =
  {
    type = "TransverseIsotropic";
    failureType = "MaxStress";
    Xt = 1.e3; Xc = 1.e3; Yt = 1.e2; Yc = 1.e2; S = 1.e2;
    incremental = true;
    E1   = 1.e6;
    E2   = 1.e5;
    nu12 = 0.25;
    G12  = 1.e5;
    rho  = 1.23e4;
  };
};
```

## Developer notes

### Source and classes

- Source: `pyfem/materials/MaxStress.py`, class
  {py:class}`pyfem.materials.MaxStress.MaxStress`, derived from
  {py:class}`pyfem.materials.BaseFailure.BaseFailure`.
- Loaded by {py:class}`pyfem.materials.MaterialManager.MaterialManager`
  when the material block has `failureType`:
  `import_module(f"pyfem.materials.{failureType}")`, and created with the
  whole material block, `failure_cls(matProps)`.

### Methods and data flow

- `__init__` copies all keys of the material block (`BaseFailure`) and then
  reads `props.Xt`, `props.Xc`, `props.Yt`, `props.Yc` and `props.S`.
- {py:meth}`~pyfem.materials.MaxStress.MaxStress.check` takes
  `(stress, deformation)` and returns $FI$.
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

- [MaxStrain](MaxStrain.md), [TsaiWu](TsaiWu.md), [Larc03](larc03.md),
  [VonMises](vonmises.md): the other failure criteria.
- [TransverseIsotropic](transverseisotropic.md): the material for
  unidirectional plies.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Literature

The book (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012)
does not treat this criterion.

% TODO literature reference for the maximum stress criterion
