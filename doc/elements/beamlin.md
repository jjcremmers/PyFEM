# BeamLin

`BeamLin` is a two-node beam element class that is not finished: **in the
current version of PyFEM it cannot be used in an analysis.** The class has the
layout of a linear (small-displacement) beam element for frames, with
stiffness terms for axial deformation, bending about two axes and torsion,
but the stiffness computation stops with an error, and other parts are copies
of the two-dimensional element [BeamNL](beamnl.md) that do not match its
degrees of freedom. This page documents the state of the code, so that users
can choose another element and developers can complete it.

For beam analyses use [BeamNL](beamnl.md), [KirchhoffBeam](kirchhoffbeam.md)
or [TimoshenkoBeam](timoshenkobeam.md) in 2D, and [Beam3D](beam3d.md) in 3D.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

The book does not treat a linear three-dimensional frame element as such;
general beam theory is the subject of Chapter 9 of *Non-Linear Finite Element
Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012).

% TODO book reference: none found in the table of contents for a linear
% (small-displacement) frame element

The constructor computes the section stiffnesses

```{math}
EA , \quad EI_3 , \quad EI_2 , \quad GA , \quad GJ ,
```

from the keys `E`, `G`, `A`, `I3`, `I2` and `J`, with $I_3$ and $I_2$ the
second moments of area for bending about the local 3- and 2-axes and $J$ the
torsion constant. The stiffness matrix that `getTangentStiffness` tries to
assemble is a $12\times 12$ matrix in the order
$[u, v, w, \theta_x, \theta_y, \theta_z]$ per node, with axial terms
$EA/L$, bending terms of the form $12EI/L^3$, $6EI/L^2$, $4EI/L$ and torsion
terms $GJ/L$. Shear deformation ($GA$) is computed but not used. Because the
method fails before the matrix is complete, and several entries contain
errors (see *Developer notes*), the matrix is not given here.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Status |
| --- | --- | --- |
| 2D or 3D | `u`, `v`, `w`, `rz`, `ry`, `rz` (as listed in `dofTypes`) | not usable |

`dofTypes` lists `rz` twice and has no `rx`. The element vector therefore has
12 entries, but the third and the sixth entry of each node refer to the same
global degree of freedom.

### Element shapes and integration

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D or 3D | 2 | straight line | none (closed-form matrices) |

### Element computations

What happens when the element is used, verified with a small model:

- **Constructor**: needs `E`, `A`, `I3`, `I2`, `G` and `J`; a missing key
  gives an `AttributeError` when the mesh is read.
- **Stiffness**: `getTangentStiffness` uses the attributes `self.EJ3` and
  `self.EJ2`, but the constructor defines `self.EI3` and `self.EI2`. The first
  assembly therefore stops with
  `AttributeError: 'BeamLin' object has no attribute 'EJ3'`. Every solver
  assembles the stiffness matrix, so no analysis can run.
- **Internal force**: `getInternalForce` calls `getF`, `getFvar` and
  `getTransformation`, which `BeamLin` does not have (they exist in
  [BeamNL](beamnl.md)).
- **External force and mass**: `getExternalForce` (self-weight with
  `bodyForce` and `rho`) and `getMassMatrix` are copies of the 2D versions of
  [BeamNL](beamnl.md): they work with 6 entries per element (three per node),
  while `BeamLin` has 12.
- **Rotation**: `getT`, `glob2loc` and `loc2glob` are also the 2D versions
  of `BeamNL` (a $2\times 2$ rotation in the plane of the first two
  coordinates).
- **Output**: none.

## Parameters

These are the keys the code reads. Since the element cannot run, the table
only shows what a model needs to get past the constructor.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"BeamLin"` |
| `E` | Young's modulus. | Float | Required (constructor) |
| `G` | Shear modulus. | Float | Required (constructor) |
| `A` | Cross-sectional area. | Float | Required (constructor) |
| `I3` | Second moment of area about the local 3-axis. | Float | Required (constructor) |
| `I2` | Second moment of area about the local 2-axis. | Float | Required (constructor) |
| `J` | Torsion constant. | Float | Required (constructor) |
| `rho` | Mass density. | Float | Read by `getMassMatrix` and by `getExternalForce` with `bodyForce` |
| `bodyForce` | Add the self-weight as an external load. | Boolean | Optional; default `false` |

### Material

The element does not use a `material` block.

## Examples

No input file in `examples/` or `exercises/` uses `BeamLin`.

## Developer notes

### Source and classes

- Source file: `pyfem/elements/BeamLin.py`, class `BeamLin`, derived from
  `Element` (`pyfem/elements/Element.py`).
- `BeamLin` does not import `pyfem/elements/BeamUtil.py`. That module
  (`BeamRotation`, `glob2loc`, `loc2glob` for $12$-entry vectors) is used by
  [Beam3D](beam3d.md) only.
- API reference: {py:class}`pyfem.elements.BeamLin.BeamLin`.
- `self.family = "BEAM"`.

### Hooks

| Method | Implemented | Status |
| --- | --- | --- |
| `getTangentStiffness` | yes | fails: `self.EJ3`, `self.EJ2` are not defined |
| `getInternalForce` | yes | fails: calls methods that do not exist |
| `getExternalForce` | yes | 2D copy of `BeamNL`, wrong size |
| `getMassMatrix` | yes | 2D copy of `BeamNL`, $6\times 6$ instead of $12\times 12$ |
| `getDissipation` | no | |

### Defects to fix

A developer who completes the element should at least:

1. Correct `dofTypes`, for example to
   `[ 'u' , 'v' , 'w' , 'rx' , 'ry' , 'rz' ]` for a 3D element.
2. Use one name for the bending stiffnesses (`EI3`/`EI2` in the constructor,
   `EJ3`/`EJ2` in `getTangentStiffness`).
3. Correct rows 8–11 of the stiffness matrix (rows 0–7 have the entries of
   the standard linear frame element):
   - `stiff[8,4]` is `-6*EJ2/l3`, where $+6EI_2/L^2$ is expected, and
     `stiff[8,10]` copies it;
   - `stiff[9,3]` and `stiff[9,9]` have the wrong sign;
   - `stiff[10,2]` and `stiff[10,4]` are `12*EJ2/l3` and `-6*EJ2/l3`, where
     $-6EI_2/L^2$ and $2EI_2/L$ are expected;
   - row 11 (rotation about the 3-axis at the second node) has entries in the
     columns of `w` and the rotation about the 2-axis, computed with `EJ2`,
     and `stiff[11,8] = -stiff[5,2]` and `stiff[11,10] = stiff[5,4]` copy
     entries that are zero.
4. Replace `getT`, `glob2loc` and `loc2glob` by a 3D rotation, for example
   with the helpers in `BeamUtil.py`, and write `getInternalForce` as
   $\mathbf{K}\mathbf{a}$ for a linear element.
5. Extend `getMassMatrix` and `getExternalForce` to 12 entries.

[Beam3D](beam3d.md) is a working three-dimensional beam element and can serve
as a reference for the rotations.

## See also

- [BeamNL](beamnl.md), [KirchhoffBeam](kirchhoffbeam.md),
  [TimoshenkoBeam](timoshenkobeam.md): working 2D beam elements
- [Beam3D](beam3d.md): working 3D beam element
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Chapter 9: beams and arches (general background; no section on this
  element)
