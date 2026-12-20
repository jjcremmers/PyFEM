# VonMises

`VonMises` is a failure criterion that compares the von Mises equivalent
stress with an allowable stress `smax`. It is suited to isotropic, ductile
materials, for example to check where an elastic analysis exceeds the yield
stress.

`VonMises` is not a material model: it is a failure criterion that is
attached to a material model with the key `failureType` in the `material`
block. To model plastic flow with a von Mises yield surface, use a
plasticity model such as
[IsotropicHardeningPlasticity](isotropichardeningplasticity.md) instead.
Criteria for orthotropic composites are [MaxStress](MaxStress.md),
[MaxStrain](MaxStrain.md), [TsaiWu](TsaiWu.md) and [Larc03](larc03.md).

```{note}
In the current version of PyFEM, the failure index is computed but not used:
it is not written to any output file and does not change the stresses, the
stiffness or the course of the analysis. See
[Evaluation and output](#vonmises-evaluation).
```

## Theory

The von Mises equivalent stress is the basis of the $J_2$ plasticity models
treated in Section 7.2 (pp. 223–239) of *Non-Linear Finite Element Analysis
of Solids and Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd
edition, 2012). The criterion goes back to von Mises (1913); see
[Literature](#vonmises-literature).

% TODO book reference: equation number of the von Mises yield function in Section 7.2

### Assumptions

The criterion is isotropic: it does not depend on the orientation of the
axes, and it does not distinguish tension and compression. The stress
vector uses the Voigt order of the element, with the shear stresses last.

### Failure index

For a stress vector with six components, the equivalent stress is

```{math}
\sigma_{\mathrm{eq}} = \sqrt{ \tfrac{1}{2} \left[
(\sigma_{xx} - \sigma_{yy})^2 + (\sigma_{yy} - \sigma_{zz})^2
+ (\sigma_{zz} - \sigma_{xx})^2 \right]
+ 3 \left( \tau_{yz}^2 + \tau_{xz}^2 + \tau_{xy}^2 \right) } ,
```

and for a stress vector with three components $[\sigma_{xx}, \sigma_{yy},
\tau_{xy}]$ it is the plane-stress form

```{math}
\sigma_{\mathrm{eq}} = \sqrt{ \sigma_{xx}^2 + \sigma_{yy}^2
- \sigma_{xx} \sigma_{yy} + 3 \tau_{xy}^2 } .
```

The failure index is

```{math}
FI = \frac{\sigma_{\mathrm{eq}}}{s_{\max}} ,
```

and $FI \geq 1$ indicates failure. The index is proportional to the stress,
so under proportional loading $1/FI$ is the load factor at failure.

## Implementation

(vonmises-evaluation)=
### Evaluation and output

- **When.** The criterion is created once per element (more precisely, per
  material manager) when the input is read, and evaluated by
  `MaterialManager.getStress` right after every stress evaluation of the
  material: in every integration point, in every assembly of the stiffness
  matrix or the internal force vector, so in every iteration. With a
  numerical material tangent, it is evaluated once, with the unperturbed
  stress.
- **Input.** The stress vector returned by the material. The `deformation`
  argument is not used.
- **Result.** `check` returns the failure index $FI$ as a float.
- **Output and effect.** `MaterialManager.getStress` discards the returned
  value. The index is not stored, not written by any output module and has
  no effect on the stress, the tangent or the solver. Input errors do stop
  the analysis: a missing `smax` raises an `AttributeError` when the
  elements are created.

### Stress components

| Stress vector | Components | Equivalent stress |
| --- | --- | --- |
| 3 components | $\sigma_{xx}$, $\sigma_{yy}$, $\tau_{xy}$ | plane-stress form |
| 6 components | $\sigma_{xx}$, $\sigma_{yy}$, $\sigma_{zz}$ and three shear stresses | full form; the order of the shear stresses does not matter |

With `smax = 100`, `check` gives 1 for uniaxial stress $\sigma_{xx} = 100$,
for equibiaxial stress $\sigma_{xx} = \sigma_{yy} = 100$ and for pure shear
$\tau_{xy} = 100/\sqrt{3}$, with both three and six components.

### Restrictions

- With three components, $\sigma_{zz}$ is taken as zero. This is correct
  for [PlaneStress](planestress.md), but [PlaneStrain](planestrain.md) also
  returns three components, so in plane strain the out-of-plane stress
  $\sigma_{zz} = \nu(\sigma_{xx} + \sigma_{yy})$ is ignored and the index is
  not the plane-strain von Mises stress.
- A stress vector with another number of components (not 3 or 6) stops the
  analysis with a `TypeError`.
- `smax` must be positive. There is no check.

## Parameters

The key is given in the `material` block, together with `failureType` and
the keys of the material model. The criterion has no block of its own.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `failureType` | Failure criterion. | String | Required; `"VonMises"`. |
| `smax` | Allowable von Mises stress $s_{\max}$. | Float | Required. |

Use consistent units for stresses and `smax`.

## Examples

No input file in `examples/` or `exercises/` uses a failure criterion yet.

### Example 1: patch test in plane stress

This is an illustration: the element group of
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro), the
patch test of Section 2.6 of the book, with the criterion added. It runs:

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStress";
    failureType = "VonMises";
    smax = 1.0;
    E    = 1.e6;
    nu   = 0.25;
  };
};
```

## Developer notes

### Source and classes

- Source: `pyfem/materials/VonMises.py`, class
  {py:class}`pyfem.materials.VonMises.VonMises`, derived from
  {py:class}`pyfem.materials.BaseFailure.BaseFailure`. The equivalent
  stress is computed by `vonMisesStress` in `pyfem/materials/MatUtils.py`,
  which the plasticity models also use.
- Loaded by {py:class}`pyfem.materials.MaterialManager.MaterialManager`
  when the material block has `failureType`:
  `import_module(f"pyfem.materials.{failureType}")`, and created with the
  whole material block, `failure_cls(matProps)`.

### Methods and data flow

- `__init__` copies all keys of the material block (`BaseFailure`) and
  reads `props.smax`.
- {py:meth}`~pyfem.materials.VonMises.VonMises.check` takes
  `(stress, deformation)` and returns `vonMisesStress(stress) / smax`.
  `vonMisesStress` returns `None` for a vector that does not have 3 or 6
  components, hence the `TypeError`.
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
  [TsaiWu](TsaiWu.md), [Larc03](larc03.md): the other failure criteria.
- [IsotropicHardeningPlasticity](isotropichardeningplasticity.md): plasticity
  with a von Mises yield surface.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 2.6, pp. 53–62: the patch test of Example 1.
- Section 7.2, pp. 223–239: flow theory of plasticity and the von Mises
  yield function.

(vonmises-literature)=
### Literature

- R. von Mises, Mechanik der festen Körper im plastisch-deformablen
  Zustand, *Nachrichten von der Gesellschaft der Wissenschaften zu
  Göttingen, Mathematisch-Physikalische Klasse*, 582–592, 1913.
