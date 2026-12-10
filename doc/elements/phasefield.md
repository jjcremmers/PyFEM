# PhaseField

The `PhaseField` element models brittle fracture with a phase field: a
continuous damage-like variable $d$ that is 0 in intact material and tends to
1 in a fully broken zone. The crack is smeared over a band whose width is
set by the length scale `l0`. The element couples the small-strain
displacement field with the phase field, and degrades the stress of an
arbitrary continuum material with the factor $(1-d)^2 + k$.

The dimension follows from the mesh. In 2D, each node has the degrees of
freedom `u`, `v` and `phase`; in 3D, `u`, `v`, `w` and `phase`. The phase
field is usually solved in a staggered way with
[`StaggeredSolver`](../solvers/StaggeredSolver.md). For cracks along a
predefined path, see [`Interface`](interface.md); for continuum damage
without a phase field, see
[`PlaneStrainDamage`](../materials/PlaneStrainDamage.md) with
[`SmallStrainContinuum`](smallstraincontinuum.md).

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

## Theory

Phase-field models of fracture are not treated in *Non-Linear Finite Element
Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). The related regularised damage models are
the subject of Section 6.9 (pp. 210–215) of the book. The code does not cite
the source of its formulation.

% TODO literature reference: the code and its comments do not name the
% paper it follows. The phase equation with the history field H = max psi+
% and the spectral split of the strain matches Miehe, Hofacker and
% Welschinger (2010), Comput. Methods Appl. Mech. Engrg. 199:2765-2778;
% degrading the full stress while driving the crack with psi+ matches the
% "hybrid" formulation of Ambati, Gerasimov and De Lorenzis (2015), Comput.
% Mech. 55:383-405. Confirm with the author before citing.

(phasefield-kinematics)=
### Kinematics

The element uses small strains, $\boldsymbol{\varepsilon} = \mathbf{B}\,
\mathbf{a}_u$, in Voigt notation with engineering shear strains:

| Mesh | Strain components |
| --- | --- |
| 2D | $\varepsilon_{xx}$, $\varepsilon_{yy}$, $\gamma_{xy}$ |
| 3D | $\varepsilon_{xx}$, $\varepsilon_{yy}$, $\varepsilon_{zz}$, $\gamma_{yz}$, $\gamma_{xz}$, $\gamma_{xy}$ |

In 2D, the strain is passed to the material model, which decides between
plane stress and plane strain.

### Governing equations

The stress $\boldsymbol{\sigma}$ and the tangent $\mathbf{D}$ come from the
material block. The element degrades the full stress with

```{math}
g(d) = (1-d)^2 + k , \qquad k = 10^{-6} ,
```

so the momentum balance reads

```{math}
\int_{\Omega} \delta\boldsymbol{\varepsilon}^{\mathrm{T}} \, g(d) \,
\boldsymbol{\sigma} \, \mathrm{d}\Omega = \delta W_{\mathrm{ext}} .
```

The phase field follows from

```{math}
\int_{\Omega} \left[ G_c \, l_0 \, \nabla\delta d \cdot \nabla d
+ \frac{G_c}{l_0} \, \delta d \, d
- 2 (1-d) \, \delta d \, \mathcal{H} \right] \mathrm{d}\Omega = 0 ,
```

which is the stationarity condition of
$\int_{\Omega} \left[ (1-d)^2 \mathcal{H} + G_c \left( d^2 / (2 l_0) +
l_0 |\nabla d|^2 / 2 \right) \right] \mathrm{d}\Omega$ with respect to $d$.
Here $G_c$ is the fracture energy (`Gc`), $l_0$ the length scale (`l0`), and
$\mathcal{H}$ the history field: the largest value of the tensile strain
energy density $\psi^{+}$ reached so far at the integration point,

```{math}
\mathcal{H} = \max_{\tau \le t} \psi^{+}\!\left( \boldsymbol{\varepsilon}(\tau)
\right) .
```

The irreversibility of the crack is enforced only through $\mathcal{H}$;
there is no bound on $d$ itself.

(phasefield-energy)=
### Tensile strain energy

$\psi^{+}$ is computed with the spectral split of the strain tensor into a
tensile and a compressive part,
$\boldsymbol{\varepsilon}_{\pm} = \sum_a \langle \varepsilon_a \rangle_{\pm}
\, \mathbf{n}_a \otimes \mathbf{n}_a$, with the eigenvalues
$\varepsilon_a$ and eigenvectors $\mathbf{n}_a$, and
$\langle x \rangle_{\pm} = (x \pm |x|)/2$. The intended energy is

```{math}
\psi^{+} = \tfrac{1}{2} \lambda \langle \operatorname{tr}
\boldsymbol{\varepsilon} \rangle_{+}^{2}
+ \mu \operatorname{tr}\left( \boldsymbol{\varepsilon}_{+}^{2} \right) ,
\qquad
\lambda = \frac{E \nu}{(1+\nu)(1-2\nu)} , \quad
\mu = \frac{E}{2(1+\nu)} ,
```

with `E` and `nu` read from the material block. In 2D, the $2 \times 2$
in-plane tensor is used, so the out-of-plane strain is taken as zero, also
when the material is `PlaneStress`.

```{important}
The code differs from this formula when the strain has shear components
in the global axes:

- the tensor is built from the Voigt vector with the engineering shear
  strain $\gamma$ on the off-diagonal, instead of $\gamma/2$;
- $\operatorname{tr}(\boldsymbol{\varepsilon}_{+}^{2})$ is computed as the
  trace of the element-wise product, $\sum_i (\varepsilon_{+})_{ii}^{2}$,
  which leaves out the off-diagonal entries.

The result is exact for strains without shear in the global axes. For pure
shear, the computed $\psi^{+}$ is twice the value of the formula; for
uniaxial tension at an angle of about 29° to the $x$-axis, it is 3 % too
large ($\nu = 0.25$).
```

The other part, $\psi^{-}$, is computed but not used.

### Discretisation

The displacements and the phase field are interpolated with the same shape
functions $\mathbf{h}$: $\mathbf{u} = \mathbf{N}\,\mathbf{a}_u$,
$d = \mathbf{h}^{\mathrm{T}} \mathbf{a}_d$. At each integration point $i$
with weight $w_i$, the element adds

```{math}
\mathbf{f}_u = \sum_i w_i \, g(d) \, \mathbf{B}^{\mathrm{T}}
\boldsymbol{\sigma} ,
\qquad
\mathbf{f}_d = \sum_i w_i \left[ G_c l_0 \, \frac{\partial
\mathbf{h}}{\partial \mathbf{x}} \nabla d + \frac{G_c}{l_0} \, \mathbf{h}
\, d + 2 (d-1) \, \mathbf{h} \, \mathcal{H} \right] ,
```

```{math}
\mathbf{K}_{uu} = \sum_i w_i \, g(d) \, \mathbf{B}^{\mathrm{T}} \mathbf{D}
\mathbf{B} ,
\qquad
\mathbf{K}_{dd} = \sum_i w_i \left[ \left( \frac{G_c}{l_0} + 2 \mathcal{H}
\right) \mathbf{h} \mathbf{h}^{\mathrm{T}} + G_c l_0 \, \frac{\partial
\mathbf{h}}{\partial \mathbf{x}} \left( \frac{\partial \mathbf{h}}{\partial
\mathbf{x}} \right)^{\mathrm{T}} \right] ,
```

```{math}
\mathbf{K}_{ud} = - \sum_i w_i \, 2 (1-d) \, \mathbf{B}^{\mathrm{T}}
\boldsymbol{\sigma} \, \mathbf{h}^{\mathrm{T}} ,
\qquad
\mathbf{K}_{du} = \mathbf{K}_{ud}^{\mathrm{T}} .
```

$\mathbf{K}_{uu}$, $\mathbf{K}_{dd}$ and $\mathbf{K}_{ud}$ are the
derivatives of the force vectors. $\mathbf{K}_{du}$ is not: the derivative
of $\mathbf{f}_d$ with respect to $\mathbf{a}_u$ would contain
$\partial\mathcal{H}/\partial\boldsymbol{\varepsilon}$, which is zero when
$\mathcal{H}$ does not grow and $\partial\psi^{+}/\partial
\boldsymbol{\varepsilon}$ when it does. The coupling blocks only matter
when both fields are solved together, as with `NonlinearSolver`.

## Implementation

### Dimensions and degrees of freedom

| Mesh | DOFs per node | Strain components | Output labels |
| --- | --- | --- | --- |
| 2D | `u`, `v`, `phase` | 3 | from the material, for example `S11`, `S22`, `S12` |
| 3D | `u`, `v`, `w`, `phase` | 6 | from the material, for example `S11`, `S22`, `S33`, `S23`, `S13`, `S12` |

### Element shapes and integration

The element uses the default shape and Gauss rule of `getElemShapeData`. It
supports only the node counts for which `splitDofIDs` returns the DOF
indices, and at most 8 integration points (the size of the history arrays):

| Mesh | Nodes | Shape | Points |
| --- | --- | --- | --- |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 3D | 4 | `Tetra4` | 1 |
| 3D | 8 | `Hexa8` | 8 (2 × 2 × 2) |

Other shapes stop with an error: 6-, 8- and 9-node elements in 2D and the
5-node pyramid in 3D are not in `splitDofIDs`, and the 6-node prism has 14
integration points.

### Element computations

- **Stiffness and internal force**: `getTangentStiffness` assembles all
  blocks of $\mathbf{K}$ and both force vectors; `getInternalForce` only the
  force vectors. Both use the total displacements and phase field and update
  the history field $\mathcal{H}$.
- **External force**: none; loads come from the mesh file (prescribed
  displacements or `<ExternalForces>`).
- **Mass**: none; the element has no `getMassMatrix`.
- **Dissipation**: none; the element has no `getDissipation`.
- **Output**: the material output at each integration point, for example
  the stresses `S11`, `S22`, `S12`, is added to the nodes. This is the stress
  of the material, **not** the degraded stress $g(d)\,\boldsymbol{\sigma}$.
  The phase field is the DOF `phase`; it appears in the `OutputWriter`
  table and can be written to VTK files with `MeshWriter`.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Element type. | String | Required; `"PhaseField"` |
| `Gc` | Fracture energy $G_c$, in consistent units. | Float | Required |
| `l0` | Length scale $l_0$ of the phase field. | Float | Required |
| `material` | Continuum material, see [Material](#phasefield-material). | Block | Required |

`Gc` and `l0` are read at the first assembly. The residual stiffness
$k = 10^{-6}$ is fixed in the constructor, after the input keys have been
read; a key `k` in the input has no effect.

(phasefield-material)=
### Material

Any continuum material with the strain components of the table in
[Kinematics](#phasefield-kinematics) can be used, for example
[`PlaneStress`](../materials/planestress.md) or
[`PlaneStrain`](../materials/planestrain.md) in 2D and
[`Isotropic`](../materials/isotropic.md) in 3D. Besides the keys of the
material model, the element reads these keys from the material block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `E` | Young's modulus for $\psi^{+}$. | Float | Required |
| `nu` | Poisson's ratio for $\psi^{+}$. | Float | Required |

The element needs `E` and `nu` also when the material model uses other
names for its elastic constants.

## Examples

### Example 1: patch test with a staggered solver

[`examples/elements/phasefield/PhaseFieldPatch4.pro`](../../examples/elements/phasefield/PhaseFieldPatch4.pro)
pulls a single four-node element in the $y$-direction. The element group
`ContElem` must match the group name in the `<Elements>` block of the mesh
file
[`PhaseFieldPatch4.dat`](../../examples/elements/phasefield/PhaseFieldPatch4.dat).
`StaggeredSolver` first solves the phase field (`dofTypes = ["phase"]`) and
then the displacements (`dofTypes = ["u","v"]`) in each cycle:

```text
ContElem =
{
  type = "PhaseField";

  material =
  {
    type = "PlaneStress";
    E    = 2.e6;
    nu   = 0.3;
  };

  Gc = 1.0;
  l0 = 1.0;
};

solver =
{
  type = "StaggeredSolver";

  solver1 =
  {
    name     = "PhaseField";
    type     = "Linear";
    dofTypes = ["phase"];
  };

  solver2 =
  {
    name     = "Displacement";
    type     = "Linear";
    dofTypes = ["u","v"];
  };

  maxCycle = 50;
};
```

The `MeshWriter` block of the file contains `extraFields = "phase"`.

### Example 2: dogbone with Newton iterations per field

[`examples/elements/phasefield/dogbone/Dogbone9.pro`](../../examples/elements/phasefield/dogbone/Dogbone9.pro)
uses the same element group on a strip of four-node elements and solves both
fields with Newton–Raphson iterations (`type = "Nonlinear"`):

```text
solver =
{
  type = "StaggeredSolver";

  solver1 =
  {
    name     = "PhaseField";
    type     = "Nonlinear";
    dofTypes = ["phase"];
  };

  solver2 =
  {
    name     = "Displacement";
    type     = "Nonlinear";
    dofTypes = ["u","v"];
  };

  maxCycle = 4;
};
```

### Example 3: 3D dogbone

[`examples/elements/phasefield/dogbone/dogbone3D.pro`](../../examples/elements/phasefield/dogbone/dogbone3D.pro)
uses eight-node hexahedra with the `Isotropic` material:

```text
ContElem =
{
  type = "PhaseField";

  material =
  {
    type = "Isotropic";
    E    = 2.e6;
    nu   = 0.3;
  };

  Gc = 1.0;
  l0 = 1.0;
};
```

This file uses `NonlinearSolver`, which solves both fields together; it
does not read the blocks `solver1` and `solver2` that the file also
contains.

### Additional examples

- [`examples/elements/phasefield/dogbone/Dogbone9new.pro`](../../examples/elements/phasefield/dogbone/Dogbone9new.pro):
  the dogbone with linear sub-solvers and a load case
  (`loadCases`, `loadFunc = "0.25*t"`).

## Developer notes

### Source and classes

- Source: `pyfem/elements/PhaseField.py`, class `PhaseField`, derived from
  `Element` (`pyfem/elements/Element.py`).
- Helpers: `getElemShapeData` from `pyfem/util/shapeFunctions.py` and
  `Kinematics` from `pyfem/util/kinematics.py`.
- API reference: {py:class}`pyfem.elements.PhaseField.PhaseField`.

### Assembly hooks

| Hook | Implemented | Remarks |
| --- | --- | --- |
| `getTangentStiffness` | yes | all four blocks, both force vectors, nodal output |
| `getInternalForce` | yes | both force vectors, nodal output |
| `commit` | yes | stores the history field |
| `getExternalForce` | no | |
| `getMassMatrix` | no | |
| `getDissipation` | no | |

### DOFs and B-matrix

- `dofTypes` is set in the constructor from `props.rank`. Because
  `DofSpace.getForTypes` orders the element DOFs node by node, the
  displacement and phase DOFs alternate; `splitDofIDs( n )` returns the two
  index lists for $n$ nodes. The lists are written out for 3 and 4 nodes in
  2D and 4, 6 and 8 nodes in 3D; for other node counts it returns `None`
  and the element fails at the first assembly.
- `getBmatrix( dphi )` builds the strain-displacement matrix with the Voigt
  order of [Kinematics](#phasefield-kinematics) (`nstr` = 3 or 6).
- One `Kinematics` object, `self.kin`, is reused for all integration points;
  `strain` and `dstrain` are set before `self.mat.getStress`.
- `strain2matrix` turns the Voigt vector into a tensor (with $\gamma$ on the
  off-diagonal) and `getDecompEnergy` returns $\psi^{+}$ and $\psi^{-}$; see
  the note in [Tensile strain energy](#phasefield-energy).

### History

- The history field is stored in the element, not in the material:
  `self.hisOld` and `self.hisNew`, NumPy arrays of length 8 (one entry per
  integration point), initialised to zero.
- Each assembly sets `hisNew[i] = max( psi+ , hisOld[i] )`; `commit` sets
  `self.hisOld = self.hisNew`. This binds both names to the same array, so
  after the first commit, every assembly, also in iterations that are later
  rejected, raises the stored history directly.
- `commit` is called by `Assembly.commit` at the end of each step of
  `LinearSolver`, `NonlinearSolver` and `StaggeredSolver`. The material
  history is committed separately through `Element.commitHistory`.

### Other remarks

- `energyNeg` and the total energy `energy` are computed but not used.
- `self.k` is set after `Element.__init__`, so it cannot be changed from
  the input file.
- The energy split uses `E` and `nu` from `self.matProps` directly, not
  the tangent of the material, so it assumes isotropic elasticity whatever
  the material model is.

See also [developing elements](../develop/elements_dev.md).

## See also

- [`StaggeredSolver`](../solvers/StaggeredSolver.md): solves the phase
  field and the displacements one after the other
- [`NonlinearSolver`](../solvers/NonlinearSolver.md)
- [`PlaneStress`](../materials/planestress.md),
  [`PlaneStrain`](../materials/planestrain.md),
  [`Isotropic`](../materials/isotropic.md)
- [`Interface`](interface.md): cohesive cracks along a predefined path
- [Elements overview](overview.md)
- [Developing elements](../develop/elements_dev.md)

### Textbook

- Section 6.9, pp. 210–215: regularised damage models (phase-field fracture
  itself is not treated in the book)
