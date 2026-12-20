# MaxStrain

`MaxStrain` is the maximum strain failure criterion for orthotropic
materials such as unidirectional composite plies. It compares the normal and
shear strains in the material directions with allowable tensile,
compressive, and shear strains, without interaction between the
components.

`MaxStrain` is not a material model: it is a failure criterion that is
attached to a material model with the key `failureType` in the `material`
block, for example a [TransverseIsotropic](transverseisotropic.md)
material. The stress-based counterpart is [MaxStress](MaxStress.md);
criteria with interaction are [TsaiWu](TsaiWu.md) and [Larc03](larc03.md).

```{note}
In the current version of PyFEM, the failure index is computed but not used:
it is not written to any output file and does not change the stresses, the
stiffness or the course of the analysis. See
[Evaluation and output](#maxstrain-evaluation).
```

## Theory

The book does not treat this criterion.

% TODO literature reference for the maximum strain criterion

### Assumptions

The criterion works on the strains in the material axes of an orthotropic
ply, with axis 1 in the fiber direction and axis 2 transverse to it, in the
plane of the ply. The shear strain is the engineering shear strain
$\gamma_{12} = 2\varepsilon_{12}$. Only $\varepsilon_{11}$,
$\varepsilon_{22}$ and $\gamma_{12}$ are used; in a 3D strain state
$\varepsilon_{33}$, $\gamma_{23}$ and $\gamma_{13}$ are ignored. The
stress is not used.

### Failure index

Each component is divided by the allowable strain for its sign, and the
failure index is the largest ratio:

```{math}
FI = \max\left(
\frac{\varepsilon_{11}}{\varepsilon_{1t}} \ \text{or}\ \frac{-\varepsilon_{11}}{\varepsilon_{1c}} ,\
\frac{\varepsilon_{22}}{\varepsilon_{2t}} \ \text{or}\ \frac{-\varepsilon_{22}}{\varepsilon_{2c}} ,\
\frac{|\gamma_{12}|}{\gamma_{12u}} \right) ,
```

where the tensile limit is used for a positive normal strain and the
compressive limit for a zero or negative one. $FI \geq 1$ indicates
failure.

## Implementation

(maxstrain-evaluation)=
### Evaluation and output

- **When.** The criterion is created once per element (more precisely, per
  material manager) when the input is read, and evaluated by
  `MaterialManager.getStress` right after every stress evaluation of the
  material: in every integration point, in every assembly of the stiffness
  matrix or the internal force vector, so in every iteration.
- **Input.** The total strain vector `deformation.strain` that the element
  passes to the material (or `deformation.eps` when there is no `strain`),
  in the axes of the element: the global axes for continuum elements such
  as [SmallStrainContinuum](../elements/smallstraincontinuum.md), the fiber
  frame of the layer for [SLS](../elements/sls.md). The criterion also uses
  the total strain when the material is incremental.
- **Result.** `check` returns the failure index $FI$ as a float.
- **Output and effect.** `MaterialManager.getStress` discards the returned
  value. The index is not stored, not written by any output module and has
  no effect on the stress, the tangent or the solver. Input errors do stop
  the analysis: a missing key raises a `ValueError` when the elements are
  created.

### Strain components

| Strain vector | Components used |
| --- | --- |
| 3 components | `strain[0]` = $\varepsilon_{11}$, `strain[1]` = $\varepsilon_{22}$, `strain[2]` = $\gamma_{12}$ |
| 6 components | `strain[0]` = $\varepsilon_{11}$, `strain[1]` = $\varepsilon_{22}$, `strain[5]` = $\gamma_{12}$; the others are ignored |

With the limits of [Example 1](#maxstrain-example), `check` gives 1 for each
of $\varepsilon_{11} = 0.015$, $\varepsilon_{11} = -0.012$,
$\varepsilon_{22} = 0.005$, $\varepsilon_{22} = -0.010$ and
$\gamma_{12} = \pm 0.020$.

(maxstrain-restrictions)=
### Restrictions

- The strain must be given in the material axes, with direction 1 the fiber
  direction. [TransverseIsotropic](transverseisotropic.md) has no
  orientation parameter, so in continuum elements direction 1 is the global
  $x$ axis. In the [SLS](../elements/sls.md) element, the strain is in the
  fiber frame of the layer, but in the order $[11, 22, 33, 12, 23, 13]$
  (see [SLS output](#sls-output)): there `strain[5]` is $\gamma_{13}$, and
  the criterion uses $\gamma_{13}$ instead of $\gamma_{12}$.
- The strain vector must have 3 or 6 components.
- The limits must be positive; `eps1c` and `eps2c` are magnitudes. There is
  no check.

## Parameters

The keys are given in the `material` block, together with `failureType` and
the keys of the material model. The criterion has no block of its own.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `failureType` | Failure criterion. | String | Required; `"MaxStrain"`. |
| `eps1t` | Allowable tensile strain in direction 1. | Float | Required. |
| `eps1c` | Allowable compressive strain in direction 1 (positive). | Float | Required. |
| `eps2t` | Allowable tensile strain in direction 2. | Float | Required. |
| `eps2c` | Allowable compressive strain in direction 2 (positive). | Float | Required. |
| `gamma12u` | Allowable engineering shear strain $\gamma_{12}$. | Float | Required. |

## Examples

No input file in `examples/` or `exercises/` uses a failure criterion yet.
The examples below are illustrations.

(maxstrain-example)=
### Example 1: a transversely isotropic solid

This is an illustration: the element group of
[`examples/ch02/PatchTest8_3D.pro`](../../examples/ch02/PatchTest8_3D.pro)
with a transversely isotropic material and the maximum strain criterion.
The fibers are along the global $x$ axis:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type        = "TransverseIsotropic";
    failureType = "MaxStrain";

    E1   = 135000.0;
    E2   = 10000.0;
    G12  = 5000.0;
    nu12 = 0.30;

    eps1t    = 0.015;
    eps1c    = 0.012;
    eps2t    = 0.005;
    eps2c    = 0.010;
    gamma12u = 0.020;
  };
};
```

### Example 2: a laminated shell

This is an illustration: in the material block of
[`exercises/composites/sls_cantilever03.pro`](../../exercises/composites/sls_cantilever03.pro),
a $0/90/0$ laminate of [SLS](../elements/sls.md) elements, the criterion is
added with

```text
    failureType = "MaxStrain";
    eps1t = 0.015; eps1c = 0.012; eps2t = 0.005; eps2c = 0.01; gamma12u = 0.02;
```

The analysis runs; see [Restrictions](#maxstrain-restrictions) for the shear
component that is used.

## Developer notes

### Source and classes

- Source: `pyfem/materials/MaxStrain.py`, class
  {py:class}`pyfem.materials.MaxStrain.MaxStrain`, derived from
  {py:class}`pyfem.materials.BaseFailure.BaseFailure`.
- Loaded by {py:class}`pyfem.materials.MaterialManager.MaterialManager`
  when the material block has `failureType`:
  `import_module(f"pyfem.materials.{failureType}")`, and created with the
  whole material block, `failure_cls(matProps)`.

### Methods and data flow

- `__init__` copies all keys of the material block (`BaseFailure`) and
  raises a `ValueError` when one of `eps1t`, `eps1c`, `eps2t`, `eps2c`,
  `gamma12u` is missing.
- {py:meth}`~pyfem.materials.MaxStrain.MaxStrain.check` takes
  `(stress, deformation)`, ignores `stress`, reads `deformation.strain`
  (else `deformation.eps`, else an `AttributeError`) and returns $FI$.
  {py:class}`pyfem.util.kinematics.Kinematics` always has `strain`.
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

- [MaxStress](MaxStress.md), [TsaiWu](TsaiWu.md), [Larc03](larc03.md),
  [VonMises](vonmises.md): the other failure criteria.
- [TransverseIsotropic](transverseisotropic.md): the material for
  unidirectional plies.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Literature

The book (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012)
does not treat this criterion.

% TODO literature reference for the maximum strain criterion
