# HookesLaw

`HookesLaw` is a one-dimensional linear-elastic material model,
$\sigma = E\,\varepsilon$. It is a minimal template for a material model
rather than a model for analyses: **no element in PyFEM can use it**, because
it reads the strain from an attribute `eps` that none of the elements
provides (see [Restrictions](#hookeslaw-restrictions)). The
[Truss](../elements/truss.md) and [Spring](../elements/spring.md) elements
do not use a material model at all; they read their stiffness from the
element group. For continuum elements, use [PlaneStress](planestress.md),
[PlaneStrain](planestrain.md) or [Isotropic](isotropic.md).

## Theory

Linear elasticity is treated in Section 1.5 (pp. 23–25) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012).

### Assumptions

The stress state is uniaxial, with one strain component $\varepsilon$ and
one stress component $\sigma$. The material is linear elastic.

### Constitutive relation

```{math}
\sigma = E\,\varepsilon ,
\qquad
\frac{\partial\sigma}{\partial\varepsilon} = E ,
```

with Young's modulus $E$. The tangent is returned as a $1 \times 1$ matrix
$[E]$.

## Implementation

### Stress update and tangent

- `getStress` computes $\sigma = E\,\varepsilon$ from the **total** strain
  `deformation.eps` and returns the tangent `[[E]]`. When `eps` is a float,
  the stress is a float, not an array.
- There are no history variables and no dissipation.

### Stress components and output

The model defines no output: `outLabels` is the empty list of
`BaseMaterial`, and `outData` is never set. An element that writes the
material output (`self.mat.outData()`) stops with an `AttributeError`.

(hookeslaw-restrictions)=
### Restrictions

- **No element provides `eps`.** All elements pass a
  {py:class}`pyfem.util.kinematics.Kinematics` object, which has the
  attribute `strain` but no attribute `eps`. With, for example,
  `SmallStrainContinuum`, the first call of `getStress` stops with
  `AttributeError: 'Kinematics' object has no attribute 'eps'`.
- The model can only be used from Python code (for example a user-written
  element or a test) that passes an object with an attribute `eps`.
- There is no check on the value of `E`.

## Parameters

```{pyfem-parameters} pyfem.materials.HookesLaw
```

The value is in consistent units. The range is that of a physically
admissible material; the code does not check it (see
[Restrictions](#hookeslaw-restrictions)).

## Examples

No input file in `examples/` or `exercises/` uses `HookesLaw`. This is an
illustration of the material block; as explained above, it cannot be used
with the elements of PyFEM:

```text
material =
{
  type = "HookesLaw";
  E    = 200.0;
};
```

From Python, the model works through
{py:class}`pyfem.materials.MaterialManager.MaterialManager` with an object
that has the attribute `eps`. This is also an illustration (it was run with
the current code and returns `2.0` and `[[200.]]`):

```python
from pyfem.util.dataStructures import Properties
from pyfem.materials.MaterialManager import MaterialManager
from pyfem.util.kinematics import Kinematics

props = Properties( { "type" : "HookesLaw" , "E" : 200.0 ,
                      "solverStat" : None , "rank" : 2 } )
mat   = MaterialManager( props )

kin     = Kinematics( 2 , 3 )
kin.eps = 0.01

sigma , tang = mat.getStress( kin )
```

## Developer notes

### Source and classes

- Source: `pyfem/materials/HookesLaw.py`, class
  {py:class}`pyfem.materials.HookesLaw.HookesLaw`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.

### Methods

| Method | Remarks |
| --- | --- |
| `__init__` | Calls `BaseMaterial.__init__` (which copies `E` to an attribute) and builds `self.H = [[E]]`. Sets no output labels. |
| `getStress( deformation )` | Returns `( self.E * deformation.eps , self.H )`; does not set `self.outData`. |
| `getTangent( deformation )` | Returns `self.H`. Unlike the other elastic models, it takes a `deformation` argument; it is not called by the elements or `MaterialManager`. |

The model has no history variables. The tangent is exact.

### Making the model usable

To use the model with an element that passes a `Kinematics` object, read
`deformation.strain` instead of `deformation.eps`, return the stress as an
array, and set `self.outLabels` (for example `[ "S11" ]`) and
`self.outData`; compare [PlaneStress](planestress.md). This is a change of
the code and is not done in the current version. See
[developing material models](../develop/materials_dev.md) for the general
procedure.

## See also

- [Isotropic](isotropic.md), [PlaneStress](planestress.md),
  [PlaneStrain](planestrain.md): linear-elastic models for the continuum
  elements.
- [Truss](../elements/truss.md), [Spring](../elements/spring.md):
  one-dimensional elements with their own elastic constants.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 1.5, pp. 23–25: elasticity.
