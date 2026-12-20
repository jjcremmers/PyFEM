# Materials

PyFEM provides material models for linear and nonlinear analysis, including
elastic, elastoplastic, anisotropic, cohesive-zone, and failure models. A
material model defines the constitutive behavior that relates stress to strain,
or traction to displacement jump for cohesive elements. Materials are
configured in a `material` block inside an element group of the `.pro` input
file, so each element group has its own material definition.

## Basic syntax

The material block is nested inside an element definition:
```text
ElementGroup = {
  type = "SmallStrainContinuum";
  material = {
    type = "PlaneStress";
    E    = 100.0;
    nu   = 0.3;
  };
};
```

The `type` parameter selects the material model. The remaining parameters
define its material properties, such as Young's modulus `E` and Poisson's
ratio `nu`. Refer to the individual material pages for required parameters,
units, assumptions, and examples.

The value of `type` is the name of a class in `pyfem/materials/` (the file
`pyfem/materials/<type>.py`). Every other key in the block is passed to that
class without a check: a misspelled or unused key is silently ignored, so
check the parameter table of the material page. Some elements also read keys
from the material block themselves, such as the density `rho` for the mass
matrix.

(materials-common-keys)=
## Keys of every material

Every material block, whatever its type, also accepts these keys:

```{pyfem-parameters} pyfem.materials.BaseMaterial
:no-type:
```

(materials-failure-criteria)=
## Failure criteria

A failure criterion is not a material model. It is attached to a material by
adding `failureType = "<Name>";` to the `material` block, with the keys of the
criterion in the same block:

```text
material = {
  type        = "TransverseIsotropic";
  failureType = "MaxStress";
  ...
};
```

The criterion is loaded from `pyfem/materials/<Name>.py` and evaluated after
every stress evaluation, at every integration point. In the current version
the returned failure index is discarded: it is not written to the output and
does not affect the analysis. Missing keys of the criterion still stop the run
when the elements are created. See [Failure Models](#materials-failure-models).

## Continuum Constitutive Models

These models describe the constitutive response of bulk materials under
elastic, plastic, anisotropic, thermal, and multiscale assumptions. They cover
linear elasticity, isotropic and kinematic hardening, finite-strain behavior,
damage, viscoelasticity, viscoplasticity, composite and sandwich materials,
and specialized crystal or micromechanical models. Select a model according
to the material behavior, strain regime, internal variables, and element
formulation used in the analysis. The individual pages document the supported
parameters and their physical interpretation.

```{toctree}
:maxdepth: 1
:titlesonly:

crystal.md
hookeslaw.md
isokinematichardening.md
isotropic.md
isotropichardeningplasticity.md
micromodel.md
multimaterial.md
planestrain.md
planestress.md
PlaneStrainDamage.md
sandwichcore.md
transverseisotropic.md
ViscoElasticity.md
ViscoPlasticity.md
SOVS.md
```

## Cohesive Zone Models

Cohesive constitutive models describe the local relation between the
displacement jump across two adjoining surfaces and the tractions transferred
between them. `Dummy` is a linear law without failure. `PowerLawModeI`
(exponential) and `ThoulessModeI` (trapezoidal) are mode-I laws without shear
stiffness, and `XuNeedleman` couples an exponential normal and shear response.
Parameters such as the peak traction and fracture energy control the
softening. None of the laws has irreversible damage: unloading follows the
loading curve back. Only `XuNeedleman` provides the dissipation that
`DissipatedEnergySolver` needs. These models are
used for delamination, adhesive failure, peeling, and other debonding
processes. They must be assigned within the material block of the
[`Interface` element](../elements/interface.md), which supplies the interface
kinematics and transfers the resulting normal and tangential tractions to the
adjacent continuum parts.

```{toctree}
:maxdepth: 1
:titlesonly:

dummy.md
powerlawmodei.md
thoulessmodei.md
xuneedleman.md
```

(materials-failure-models)=
## Failure Models

These models evaluate stress-based or composite-specific failure criteria.
They identify the onset of failure by comparing computed stresses or strains
with material limits, and can distinguish common modes such as tension,
compression, shear, or interaction between them. The collection includes
general stress and strain limits, von Mises yielding, and composite criteria
such as Tsai–Wu and LaRC03. Failure models are used to assess a simulation's
state and should be selected consistently with the material orientation,
loading conditions, and intended failure definition. They are attached to a
material with `failureType`; see
[Failure criteria](#materials-failure-criteria) above.

```{toctree}
:maxdepth: 1
:titlesonly:

larc03.md
MaxStrain.md
MaxStress.md
TsaiWu.md
vonmises.md
```

