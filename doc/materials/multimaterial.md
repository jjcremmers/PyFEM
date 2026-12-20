# MultiMaterial

`MultiMaterial` combines several material models in one `material` block, so
that one element can use a different material in different parts, for
example a different material per layer of a laminate. It has no
constitutive law of its own: at every call it passes the strain to the
sub-material that the element selects, and returns the stress and tangent of
that sub-material.

The element selects the sub-material by setting the attribute `iMat` of the
kinematics object. In PyFEM only the solid-like shell element
([SLS](../elements/sls.md), also available as
[SolidLikeShell](../elements/solidlikeshell.md)) does this, with one
sub-material per layer. With other elements the material stops with an
`AttributeError`.

## Theory

### Constitutive relation

With sub-materials $1, \ldots, n$ and the index $m$ chosen by the element
for an integration point,

```{math}
\boldsymbol{\sigma} = \boldsymbol{\sigma}_m(\boldsymbol{\varepsilon}) ,
\qquad
\mathbf{D} = \mathbf{D}_m ,
```

where $\boldsymbol{\sigma}_m$ and $\mathbf{D}_m$ are the stress and tangent
of sub-material $m$. The assumptions (strain measure, number of components,
Voigt order) are those of the sub-materials, which must suit the element.
The book does not treat a material of this kind; layered solid-like shell
elements are the subject of Section 10.3 (pp. 356–357) of *Non-Linear
Finite Element Analysis of Solids and Structures* (de Borst, Crisfield,
Remmers and Verhoosel, 2nd edition, 2012).

## Implementation

### Stress update and tangent

- **Set-up.** The constructor creates one
  {py:class}`pyfem.materials.MaterialManager.MaterialManager` for each name
  in `materials`, in that order, from the block of that name. The dimension
  (`rank`) of the element is passed on to each sub-material.
- **Stress.** `getStress` uses the index `iMat` of the kinematics object:
  the sub-material at position `iMat` of the `materials` list (counted from
  0) computes the stress and the tangent. Both are returned unchanged, so
  the tangent is consistent, secant or numerical when that of the
  sub-material is.
- **History.** Not preserved for the sub-materials. Every call of
  `getStress` creates a new instance of the sub-material, in its initial
  state, and `commitHistory` is not passed on to the sub-materials (see
  [Developer notes](#multimaterial-developer-notes)). A sub-material with
  history variables (plasticity, damage, visco-elasticity, ...) therefore
  behaves as if it is loaded for the first time at every call: a test with
  `PlaneStrainDamage` as sub-material gives an undamaged elastic response
  after unloading from a damaged state. Use only sub-materials without
  history, such as the elastic models.
- **Dissipation.** Not computed by `MultiMaterial`.

### Stress components and output

`MultiMaterial` copies the output values (`outData`) of the sub-material
that was called last, but it has no output labels: `outLabels` is an empty
list. Elements write output per label, so a `MultiMaterial` block produces
no stress output. See also the output section of the
[SLS](../elements/sls.md) page.

### Restrictions

- Only elements that set `iMat` on the kinematics object before they call
  the material: [SLS](../elements/sls.md) and
  [SolidLikeShell](../elements/solidlikeshell.md).
- Only sub-materials without history variables give correct results (see
  above).
- All sub-materials must work with the strain vector of the element: six
  components for the solid-like shell, for example
  [Isotropic](isotropic.md) or
  [TransverseIsotropic](transverseisotropic.md).
- The names in `materials` are not checked against the blocks: a missing
  block gives an `AttributeError` when the element group is created.

## Parameters

```{pyfem-parameters} pyfem.materials.MultiMaterial
```

The index of a sub-material is its position in `materials` (0, 1, ...).
For each name in `materials`, the block has a sub-block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| *material name* | One block for each name in `materials`, with the `type` of the sub-material and its parameters. | Block | Required for each name in `materials`; see the page of that material. |

The names are free labels; they are not material types. The layer blocks of
the [SLS](../elements/sls.md) element refer to them with their `material`
key; the element converts the name to the index in `materials`.

### Parameters read by the element

The [SLS](../elements/sls.md) element reads the mass density `rho` from each
sub-material block that a layer uses; with layers, it is required, also in a
static analysis. See [Material](#sls-material) on the SLS page.

## Examples

### Example 1: laminate with two materials

From
[`examples/elements/sls/sls_cantilever04.pro`](../../examples/elements/sls/sls_cantilever04.pro),
a cantilever of [SLS](../elements/sls.md) elements with three layers; the
layers `c0` use the sub-material `AA` and the layer `c90` uses `BB`:

```text
SLSElem =
{
  type = "SLS";

  layers = [ "c0" , "c90" , "c0" ];

  c0 =
  {
    thickness = 1.0;
    theta = 0.0;
    material = "AA";
  };

  c90 =
  {
    thickness = 1.0;
    theta = 90.0;
    material = "BB";
  };

  material =
  {
    type = "MultiMaterial";

    materials = ["AA","BB"];

    AA =
    {
      type = "TransverseIsotropic";
      incremental = true;
      E1   = 1.e6;
      E2   = 1.e5;
      nu12 = 0.25;
      G12  = 1.e5;
      rho  = 1.23e4;
    };

    BB =
    {
      type = "TransverseIsotropic";
      incremental = true;
      E1   = 1.e6;
      E2   = 1.e5;
      nu12 = 0.25;
      G12  = 1.e5;
      rho  = 2.23e4;
    };
  };
};
```

`AA` has index 0 and `BB` index 1. The two sub-materials differ only in
their density. The file uses the
[LinearSolver](../solvers/LinearSolver.md), with one step, so the missing
history of the sub-materials does not matter. A run of this file writes no
stress output.

(multimaterial-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/materials/MultiMaterial.py`, class
  {py:class}`pyfem.materials.MultiMaterial.MultiMaterial`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Helper: {py:class}`pyfem.materials.MaterialManager.MaterialManager`, used
  both by the element (for the `MultiMaterial` itself) and by
  `MultiMaterial` (one per sub-material, in `self.matmodels`).
- Overrides the constructor and `getStress`; `commitHistory`,
  `setHistoryParameter` and `getHistoryParameter` are those of
  `BaseMaterial` and act on the (empty) history of `MultiMaterial` itself.
- The element side: `LayerData` in `pyfem/elements/SLSutils.py` sets
  `layer.matID = props.material.materials.index( layprops.material )`, and
  `SolidLikeShell.getTangentStiffness` sets `self.kin.iMat = ldat.matID`
  before every call of `self.mat.getStress`.

### Integration-point samples in MaterialManager

Every element creates one `MaterialManager` from its `material` block
(`Element.__init__`). The manager keeps a list `matlist` of material
objects, one per *sample*, normally one per integration point:

- `getStress( kinematic, iSam = -1 )`: with the default `iSam = -1` the
  counter `self.iSam` is incremented by one; with an explicit `iSam` the
  counter is set to that value. When `self.iSam` is beyond the end of
  `matlist`, new instances of the material class are created and their
  attribute `sampleID` is set to their position in the list. The call is
  passed to `matlist[self.iSam]`.
- `reset()` sets the counter back to $-1$. The assembly routines in
  `pyfem/fem/Assembly.py` call `element.mat.reset()` before each element, so
  the $k$-th call of `getStress` within an element always reaches the same
  sample. No element in PyFEM passes an explicit `iSam`.
- `commitHistory()` calls `commitHistory()` of every sample;
  `outLabels()` and `outData()` return those of the sample called last.
- When a material sets `numericalTangent = True`, the manager computes the
  tangent by forward differences with a strain perturbation of $10^{-9}$
  and restores the history of the unperturbed call. Note that it stores
  $\partial\sigma_j/\partial\varepsilon_i$ in row $i$, the transpose of the
  usual layout; for a symmetric tangent this makes no difference.
- `failureType` in a material block makes the manager create the failure
  criterion and call its `check` after every stress evaluation.
- The constructor creates one extra instance, `self.material`, that is
  never used for stress evaluations.

### Pitfalls

- The managers in `self.matmodels` are never reset: only the element's own
  manager is reset by the assembly routines. Their counter `iSam` therefore
  grows by one at every call, and every call creates and uses a new
  sub-material instance. This is why the history of the sub-materials is
  lost, and why the number of sub-material objects grows with the number of
  iterations of an analysis.
- `MultiMaterial` does not override `commitHistory`, so the sub-material
  managers are never committed. Each `MultiMaterial` object belongs to
  one integration point, so a fix needs both: always use sample 0 of the
  sub-material manager (call its `reset()` before `getStress`, or pass
  `iSam = 0`), and forward `commitHistory` to every manager in
  `self.matmodels`.
- `self.outLabels` is the empty list of `BaseMaterial`; set it, for example
  to the labels of the first sub-material, to obtain output.
- `MultiMaterial` reads `deformation.iMat` without a default; elements that
  do not set it give an `AttributeError`.

### Using MultiMaterial in an element

An element that supports several materials sets `iMat` on its kinematics
object before every call of `self.mat.getStress`, and must call
`getStress` once per integration point in a fixed order, as every element
does. See [developing material models](../develop/materials_dev.md) and
[developing elements](../develop/elements_dev.md).

## See also

- [SLS](../elements/sls.md) and
  [SolidLikeShell](../elements/solidlikeshell.md): the element that uses
  this material.
- [TransverseIsotropic](transverseisotropic.md) and
  [Isotropic](isotropic.md): typical sub-materials.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 10.3, pp. 356–357: solid-like shell elements.
