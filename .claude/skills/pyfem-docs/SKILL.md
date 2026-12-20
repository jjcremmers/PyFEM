---
name: pyfem-docs
description: Write, rewrite or update a page of the PyFEM manual (doc/) for an element, material model, failure criterion, solver, I/O module or model, such as SmallStrainContinuum, PlaneStress, Larc03, NonlinearSolver, GraphWriter or RVE. Use whenever a task asks to document a class in pyfem/elements, pyfem/materials, pyfem/solvers, pyfem/io or pyfem/models, to fill in a short or "under construction" page, to add developer notes to a page, or to port a page from Dawn to PyFEM.
---

# Writing a page for the PyFEM manual

PyFEM has **one** manual, a single Sphinx project in `doc/` written in MyST
Markdown. It serves two readers:

- **users**, who write `.pro` input files and run analyses;
- **developers**, who read, change or extend the Python code in `pyfem/`.

Unlike Dawn, there is no separate developer manual. Every page about a class
(an element, material, solver, I/O module or model) covers both readers: the
user part comes first, and a final `## Developer notes` section covers the
code. A user can stop reading before that section, and a developer finds
everything about one class on one page.

## Where content belongs

| Content | Place |
| --- | --- |
| Theory, input keys, behaviour, output, examples of one class | the user sections of that class's page |
| Source files, class hierarchy, methods, history variables, data flow, pitfalls of one class | `## Developer notes` of that class's page |
| How to add a new element, material, solver or I/O module in general; architecture; code style; testing | the Development chapter, `doc/develop/` |
| Class and method signatures, docstrings | the API chapter, generated from the code (`doc/api.md`, `doc/_api/`) |

As a rule: if the reader needs it to write an input file, it goes in the user
sections. If the reader needs it to write Python code and it is about one
class, it goes in the Developer notes of that class. If it is about several
classes, it goes in `doc/develop/`, with links to the pages of the classes.
Do not copy docstrings into a page: link to the API reference instead.

## Page kinds

| Page | Location | Source | Reference page |
| --- | --- | --- | --- |
| Element | `doc/elements/<name>.md` | `pyfem/elements/<Type>.py` | `doc/elements/smallstraincontinuum.md` |
| Material model | `doc/materials/<name>.md` | `pyfem/materials/<Type>.py` | `doc/materials/planestress.md` |
| Failure criterion | `doc/materials/<name>.md` | `pyfem/materials/<Type>.py` | `doc/materials/larc03.md` |
| Solver | `doc/solvers/<Type>.md` | `pyfem/solvers/<Type>.py` | `doc/solvers/DissipatedEnergySolver.md` |
| I/O module | `doc/io/<Type>.md` | `pyfem/io/<Type>.py` | `doc/io/ROMSnapshotWriter.md` |
| Model | `doc/models/<name>.md` | `pyfem/models/<Type>.py` | `doc/models/rve.md` |

The element pages in `doc/elements/` have the full structure of Step 4;
`smallstraincontinuum.md` is the model for every page kind. The reference
pages of the other kinds show the current tone, but do not have the full
structure yet and may contain errors. Use all of them for style, not for
facts.

The ground rules and the conventions of Step 4 hold for every kind of page.

## Ground rules

- **Every fact comes from the code.** Input keys, defaults, degrees of
  freedom, element shapes, integration rules, output labels and behaviour are
  verified in `pyfem/`. Existing pages, docstrings, `doc/develop/` and Dawn
  pages are useful for wording and structure, but they contain errors and must
  not be trusted for facts.
- **Dawn input syntax is different.** A Dawn page used as a base has
  `Material = "Name";` with a block called `Name`, and `Emod`/`Pois`. PyFEM
  nests a `material = { type = "..."; E = ...; nu = ...; };` block in the
  element group. Always take the input syntax from PyFEM example files.
- **Check derived formulas.** When the page gives a formula that is not
  literally in the code (a matrix written with Lamé constants, an inverse
  relation, an equivalence with another model), verify it against the code,
  by hand or numerically (a short NumPy script in the scratchpad), before
  writing it down.
- **Document what the code does, not what it was meant to do.** Commented-out
  code, an attribute that is set and then overwritten, or a branch that can
  never be reached means the feature is not available; leave it out of the
  page.
- **Do not change Python code** while documenting, docstrings included,
  unless the task asks for it. When the code behaves in a way that looks
  unintended, document the actual behaviour and list it in your report.
- **Examples come from real input files** in `examples/` (or `exercises/`).
  Check that every `type` in an example exists as a class: example files
  outlive the classes they use. An example written for the page must say so
  in the text ("This is an illustration; ...").
- Only edit the page you were asked to write. Report other problems you find
  (duplicate pages, pages missing from a toctree, broken links) instead of
  fixing them.

## How PyFEM reads input

These facts hold for every page kind; they are needed to read the input keys
from the code correctly.

- **Type strings.** `type = "X"` loads class `X` from module
  `pyfem/<package>/X.py` (`import_module(f"pyfem.<package>.{X}")`), where
  `<package>` is `elements` (`pyfem/fem/ElementSet.py`), `materials`
  (`pyfem/materials/MaterialManager.py`, also for `failureType`), `solvers`
  (`pyfem/solvers/Solver.py`), `io` (`pyfem/io/OutputManager.py`) or `models`
  (`pyfem/models/ModelManager.py`). So the documented type is exactly the
  file and class name.
- **Keys become attributes.** The base classes copy every key of the input
  block to an attribute: `for name, val in props: setattr(self, name, val)`
  (`Element.__init__`, `BaseMaterial.__init__`, `BaseModule.__init__`,
  `BaseModel.__init__`). Consequences:
  - A key is **required** when the class uses `self.<key>` without a default.
    A missing key gives an `AttributeError` at the first use, which may be
    late (for example only in `getMassMatrix`); say when it is needed.
  - A key is **optional** when it has a default. There are three patterns:
    the attribute is assigned *before* the call to the base class
    `__init__` (the input value then overwrites it; see `NonlinearSolver`),
    `getattr(self, "key", default)`, or a branch on `hasattr(self, "key")`.
  - **Any key is accepted**, also a misspelled or unused one: there is no
    check. A key that appears in an example file is therefore not proof that
    the class uses it. Document only keys the code reads.
  - Some classes accept **aliases** for one quantity (for example `Xt`, `XT`
    or `F1t` in `Larc03.py`). List them in one table row and say which one
    wins when several are given.
- **Element keys.** Element-level keys are read as `self.<key>` or
  `elemdat.props.<key>` (for example `A`, `E`, `I`, `k` in the structural
  elements). Keys in the `material` block that the *element* reads are read
  as `elemdat.matprops.<key>`; for the continuum elements this is `rho`, used
  only in `getMassMatrix`.
- **Module blocks.** A solver is the block `solver = { type = "..."; };`.
  Output modules are listed in `outputModules = ["a", "b"];`, and models in
  `models = ["a"];`, each with a block of that name containing `type`.

## References to the textbook

PyFEM accompanies the textbook *Non-Linear Finite Element Analysis of Solids
and Structures* by R. de Borst, M.A. Crisfield, J.J.C. Remmers and C.V.
Verhoosel, John Wiley & Sons, 2nd edition, 2012 (ISBN 978-0-470-66644-9).
Wherever the book treats the theory of a page, the page refers to it, as
precisely as can be verified: chapter, section, and page numbers (and
equation or box numbers when the page follows one).

**Never guess a section, page or equation number.** Use only these sources,
in this order:

1. numbers given by the user, or a copy of the book that the user points
   to;
2. the table of contents below, for chapter and section numbers, titles and
   page ranges;
3. the header of an *original* book example, which the authors wrote with
   the book at hand (`Description: ... presented in section 2.6 of the book,
   pages 53--62`). These are reliable:

   | File | Reference |
   | --- | --- |
   | `examples/ch02/PatchTest*.pro` | Section 2.6, pp. 53–62 |
   | `examples/ch03/cantilever8*.pro` | Section 3.6, pp. 103–105 |
   | `examples/ch05/StressWave_20x20.pro` | Section 5.3, pp. 149–152 |
   | `examples/ch09/KirchhoffEuler*.pro` | Section 9.2, pp. 317–321 |
   | `examples/ch15/beziertest.py` | Section 15.3, pp. 487–490 |

   Many other files (in `examples/plate/`, `examples/elements/`,
   `examples/solver/`, and `examples/ch13/TractionOscillations.pro`) carry a
   copied header "section 2.6 of the book, pages 53--62" (or "13.2 ...,
   pages 53--62") that does not belong to them. Do not use these.
4. Nothing else. References in docstrings, comments, existing pages
   (including `doc/develop/`) and Dawn pages are not reliable: several give
   wrong chapter numbers or titles. Report the wrong ones you find.

### Table of contents of the book

Taken from the publisher's contents listing
(<https://www.wiley-vch.de/en/areas-interest/engineering/nonlinear-finite-element-analysis-of-solids-and-structures-978-0-470-66644-9>).
It agrees with every original example header above. The number after a title
is the page on which the entry starts. A section runs from its start page
to the start page of the next entry (the next section or the chapter's
references), inclusive; this is the convention of the example headers
(Section 2.6: pp. 53–62). The listing has subsections only for 6.8; for
other subsections, equations and boxes, use source 1.

```text
1  Preliminaries 3                                    Part I
   1.1 A Simple Example of Non-linear Behaviour 3
   1.2 A Review of Concepts from Linear Algebra 5
   1.3 Vectors and Tensors 12
   1.4 Stress and Strain Tensors 17
   1.5 Elasticity 23
   1.6 The PyFEM Finite Element Library 25
   References 29
2  Non-linear Finite Element Analysis 31
   2.1 Equilibrium and Virtual Work 31
   2.2 Spatial Discretisation by Finite Elements 33
   2.3 PyFEM: Shape Function Utilities 38
   2.4 Incremental-iterative Analysis 41
   2.5 Load versus Displacement Control 50
   2.6 PyFEM: A Linear Finite Element Code with Displacement Control 53
   References 62
3  Geometrically Non-linear Analysis 63
   3.1 Truss Elements 64
   3.2 PyFEM: The Shallow Truss Problem 76
   3.3 Stress and Deformation Measures in Continua 85
   3.4 Geometrically Non-linear Formulation of Continuum Elements 91
   3.5 Linear Buckling Analysis 100
   3.6 PyFEM: A Geometrically Non-linear Continuum Element 103
   References 110
4  Solution Techniques in Quasi-static Analysis 113
   4.1 Line Searches 113
   4.2 Path-following or Arc-length Methods 116
   4.3 PyFEM: Implementation of Riks' Arc-length Solver 124
   4.4 Stability and Uniqueness in Discretised Systems 129
   4.5 Load Stepping and Convergence Criteria 134
   4.6 Quasi-Newton Methods 138
   References 141
5  Solution Techniques for Non-linear Dynamics 143
   5.1 The Semi-discrete Equations 143
   5.2 Explicit Time Integration 144
   5.3 PyFEM: Implementation of an Explicit Solver 149
   5.4 Implicit Time Integration 152
   5.5 Stability and Accuracy in the Presence of Non-linearities 156
   5.6 Energy-conserving Algorithms 161
   5.7 Time Step Size Control and Element Technology 164
   References 165
6  Damage Mechanics 169                               Part II
   6.1 The Concept of Damage 169
   6.2 Isotropic Elasticity-based Damage 171
   6.3 PyFEM: A Plane-strain Damage Model 175
   6.4 Stability, Ellipticity and Mesh Sensitivity 179
   6.5 Cohesive-zone Models 185
   6.6 Element Technology: Embedded Discontinuities 190
   6.7 Complex Damage Models 198
   6.8 Crack Models for Concrete and Other Quasi-brittle Materials 201
       6.8.1 Elasticity-based Smeared Crack Models 201
       6.8.2 Reinforcement and Tension Stiffening 206
   6.9 Regularised Damage Models 210
   References 215
7  Plasticity 219
   7.1 A Simple Slip Model 219
   7.2 Flow Theory of Plasticity 223
   7.3 Integration of the Stress-strain Relation 239
   7.4 Tangent Stiffness Operators 249
   7.5 Multi-surface Plasticity 252
   7.6 Soil Plasticity: Cam-clay Model 267
   7.7 Coupled Damage-Plasticity Models 270
   7.8 Element Technology: Volumetric Locking 271
   References 277
8  Time-dependent Material Models 281
   8.1 Linear Visco-elasticity 281
   8.2 Creep Models 287
   8.3 Visco-plasticity 289
   References 303
9  Beams and Arches 307                              Part III
   9.1 A Shallow Arch 307
   9.2 PyFEM: A Kirchhoff Beam Element 317
   9.3 Corotational Elements 321
   9.4 A Two-dimensional Isoparametric Degenerate Continuum Beam Element 328
   9.5 A Three-dimensional Isoparametric Degenerate Continuum Beam Element 333
   References 341
10 Plates and Shells 343
   10.1 Shallow-shell Formulations 344
   10.2 An Isoparametric Degenerate Continuum Shell Element 351
   10.3 Solid-like Shell Elements 356
   10.4 Shell Plasticity: Ilyushin's Criterion 357
   References 361
11 Hyperelasticity 365                                Part IV
   11.1 More Continuum Mechanics 365
   11.2 Strain Energy Functions 374
   11.3 Element Technology 389
   References 398
12 Large-strain Elasto-plasticity 401
   12.1 Eulerian Formulations 402
   12.2 Multiplicative Elasto-plasticity 407
   12.3 Multiplicative Elasto-plasticity versus Rate Formulations 411
   12.4 Integration of the Rate Equations 414
   12.5 Exponential Return-mapping Algorithms 418
   References 422
13 Interfaces and Discontinuities 427                 Part V
   13.1 Interface Elements 428
   13.2 Discontinuous Galerkin Methods 436
   References 439
14 Meshless and Partition-of-unity Methods 441
   14.1 Meshless Methods 442
   14.2 Partition-of-unity Approaches 451
   References 470
15 Isogeometric Finite Element Analysis 473
   15.1 Basis Functions in Computer Aided Geometric Design 473
   15.2 Isogeometric Finite Elements 483
   15.3 PyFEM: Shape Functions for Isogeometric Analysis 487
   15.4 Isogeometric Analysis in Non-linear Solid Mechanics 490
   References 506
```

Choose the section from what the code implements, after reading it, not
from the class name alone. Starting points:

| PyFEM | Sections |
| --- | --- |
| Small-strain continuum elements, `shapeFunctions.py`, `LinearSolver`, `NonlinearSolver` | 2.2, 2.3, 2.4, 2.6 |
| `Truss`, shallow truss examples | 3.1, 3.2 |
| `FiniteStrainContinuum` | 3.3, 3.4, 3.6 |
| `BuckEigSolver` | 3.5 |
| `RiksSolver`, `DissipatedEnergySolver` (path following) | 4.2, 4.3 |
| `ExplicitSolver`, mass matrices | 5.1–5.3 |
| `PlaneStrainDamage` | 6.2, 6.3 |
| Cohesive laws (`PowerLawModeI`, `ThoulessModeI`, `XuNeedleman`) | 6.5 |
| Plasticity (`IsotropicHardeningPlasticity`, `IsotropicKinematicHardening`) | 7.2–7.4 |
| `ViscoElasticity`, `ViscoPlasticity` | 8.1, 8.3 |
| `KirchhoffBeam`, `BeamNL` | 9.1, 9.2 |
| `SolidLikeShell`, `SLS` | 10.3 |
| `Interface` | 13.1 |
| `BezierShapeFunctions.py` | 15.1–15.3 |

When the code follows a section only in part, or follows a method the book
does not treat (for example phase-field fracture, LaRC03, Tsai-Wu), say so
and cite the original paper instead of the book.

When only part of a reference can be verified, give that part (for example
the chapter) and mark the rest with a MyST comment, which is not rendered:

```text
% TODO book reference: section and pages for the return mapping
```

List every such TODO in the report, so that the user can fill in the
numbers.

Format:

- First reference on a page, in the introduction or at the start of
  `## Theory`: the full form, "This element is described in Section 2.6
  (pp. 53–62) of *Non-Linear Finite Element Analysis of Solids and
  Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition,
  2012)."
- Later references on the same page: the short form "Section 2.6 of the
  book", "Equation (6.32) of the book", "Box 2.3 of the book".
- Page ranges with an en dash and `pp.` (`pp. 53–62`), a single page with
  `p.` (`p. 104`).
- Always the 2nd edition (2012). The 1st edition (Crisfield, two volumes) has
  a different numbering; do not cite it.
- A short `### Textbook` list in `## See also` repeats the references of the
  page, one per line, with the topic: "Section 6.2, pp. ...: return
  mapping".

# Element pages

## Step E1: find the page

- The page is listed in the `toctree` of `doc/elements/overview.md`; check
  with `grep -n "<name>" doc/elements/overview.md`. Element file names in
  this directory are lowercase (`smallstraincontinuum.md`); keep the existing
  name, and use the lowercase class name for a new page.
- A new page must be added to the toctree of the right section (Continuum,
  Structural or Special) of `overview.md`.
- A page must be in exactly one toctree. A second toctree that lists it
  (for example on an old overview page) breaks the menu: Sphinx then takes
  the wrong parent, and the sidebar no longer opens the page's chapter.
  Report such pages instead of adding them to a second toctree.

## Step E2: read the source

Read the constructor and every method of `pyfem/elements/<Type>.py`, and the
helper modules it imports (for example `SLSkinematic.py`, `BeamUtil.py`).
Collect:

| What | Where to look |
| --- | --- |
| Input keys of the element | `self.<key>`, `elemdat.props.<key>`, `getattr`/`hasattr` in the class; see *How PyFEM reads input*. |
| Keys read from the material block | `elemdat.matprops.<key>` (for example `rho`). |
| Degrees of freedom | `self.dofTypes` in the constructor (for example `['u', 'v']` in 2D, `['u', 'v', 'w']` in 3D). |
| Dimension | `props.rank`, and the branches on `self.rank`. |
| Strain and stress components | `self.nstr`, the `getBmatrix` function and `pyfem/util/kinematics.py`. |
| Shapes and integration | `getElemShapeData( elemdat.coords , order , method , elemType )` from `pyfem/util/shapeFunctions.py`; see the table below. An element that passes a non-zero `order` or its own `elemType` changes the default. |
| Assembly hooks | The methods `pyfem/fem/Assembly.py` calls when the element has them: `getTangentStiffness`, `getInternalForce`, `getExternalForce`, `getMassMatrix`, `getDissipation`. A missing method means the element does not take part in that analysis (for example no dynamics without `getMassMatrix`). |
| Mass matrix | `getMassMatrix`: consistent mass in `elemdat.mass`, lumped mass in `elemdat.lumped`. |
| Output | `appendNodalOutput( labels , data )` and `appendElementOutput`; the labels usually come from the material (`self.mat.outLabels()`). |
| History | `setHistoryParameter`, `getHistoryParameter`, `commitHistory`, `commit`. |

### Default shapes and integration rules

`getElemType` in `pyfem/util/shapeFunctions.py` chooses the shape from the
dimension and the number of nodes, and `getIntegrationPoints( elemType , 0 ,
"Gauss" )` gives the default rule. Verified by calling the function:

| Mesh | Nodes | Shape (`elemType`) | Points |
| --- | --- | --- | --- |
| 1D | 2 | `Line2` | 2 |
| 1D | 3 | `Line3` | 3 |
| 2D | 3 | `Tria3` | 1 |
| 2D | 4 | `Quad4` | 4 (2 × 2) |
| 2D | 6 | `Tria6` | 3 |
| 2D | 8 | `Quad8` | 9 (3 × 3) |
| 2D | 9 | `Quad9` | 9 (3 × 3) |
| 3D | 4 | `Tetra4` | 1 |
| 3D | 5 | `Pyramid5` | 1 |
| 3D | 6 | `Prism6` | 14 (7 × 2) |
| 3D | 8 | `Hexa8` | 8 (2 × 2 × 2) |
| 3D | 18 | `Prism18` | not available |

Known issues to mention when the element supports these shapes:

- `getElemType` returns `Prism18`, but `getIntegrationPoints` tests
  `elemType[:-1] == "Prism"`, which is false for `"Prism18"`; an 18-node
  wedge stops with `Element type not known`.
- The default `Pyramid5` weights add up to 4.74; check the reference
  pyramid before documenting results for this shape.

Structural elements (beams, plates, shells, `SLS`) usually do their own
integration; read it from the element code instead of this table.

## Step E3: find the input syntax and examples

```bash
grep -rlE 'type *= *"<Type>"' examples exercises --include=*.pro
grep -nE 'type *= *"<Type>"' -B4 -A14 FILE           # the element group block
```

Pick examples that show different uses: the basic case in 2D and 3D, a
nonlinear material, a dynamic analysis (with `rho`), a coupling with other
elements. Copy the element group as it is in the file and link the file.
The element group name in the `.pro` file (for example `ContElem`) must match
the group name in the `<Elements>` block of the mesh file; mention this in
the first example.

## Step E4: write the page

Use the page layout of Step 4 with these sections:

```text
## Theory
### Kinematics            strain measure, Voigt order, 2D assumptions
### Governing equations   balance equation and weak form
### Discretisation        interpolation, B-matrix, element vectors and
                          matrices, linearisation
## Implementation
### Dimensions and degrees of freedom   table: mesh, DOFs, components,
                                        output labels
### Element shapes and integration      table: mesh, nodes, shape, points
### Element computations                bullets: stiffness and internal
                                        force, external force, mass,
                                        dissipation, output
## Parameters
The generated table of the element group (see *Parameter tables*); it also
lists the keys the element reads from its material block (rho). Then
### Material for the material block, and a hand table per nested block
whose name the user chooses (layers).
```

Developer notes for an element: the hooks it implements and the ones it
does not; how the B-matrix and kinematics are built; how material history is
stored per integration point; condensation or other element-level internal
variables; how it can be used as a base class.

# Material pages

## Step M1: find the page

- The page is listed in the `toctree` of `doc/materials/overview.md`, in the
  section *Continuum Constitutive Models*, *Cohesive Zone Models* or *Failure
  Models*. File names are mostly lowercase (`planestress.md`), a few are the
  class name (`ViscoElasticity.md`); keep the existing name, and use the
  lowercase class name for a new page.

## Step M2: read the source

Read the constructor, `getStress`, `getTangent` and every other method of
`pyfem/materials/<Type>.py`, and of its base class when it is not
`BaseMaterial`. Collect:

| What | Where to look |
| --- | --- |
| Input keys | See *How PyFEM reads input*; also helper methods that read keys by name, often with aliases (for example `_get_any_property` and `_require_any_property` in `Larc03.py`). |
| Dimension and components | The size of the constitutive matrix and of `outLabels`; branches on `self.rank` (set by the element: `matProps.rank = props.rank`). |
| Stress update | `getStress( deformation )`: whether it uses the total strain `deformation.strain` or the increment `deformation.dstrain`, and what it returns as tangent. |
| History variables | `setHistoryParameter`, `getHistoryParameter`, `commitHistory`; the initial values in the constructor. |
| Dissipation | `deformation.g` and `deformation.dgdstrain`, used by `getDissipation` of the element and by `DissipatedEnergySolver`. |
| Output | `self.outLabels` / `setOutputLabels`, `self.outData` / `storeOutputs`. |
| Material orientation, layers | Keys such as angles or layer lists, and the transformations in `pyfem/util/transformations.py`. |
| Failure criterion | `failureType` in the material block loads a second class (`MaterialManager`); read its `__init__` and its check method. Document a failure criterion on its own page, and give the keys it reads from the material block. |
| Multiple materials | `MultiMaterial.py` and the `iSam` argument of `MaterialManager.getStress`. |

Cohesive laws (for the `Interface` element) work on a displacement jump and
return a traction; document the order of the components (normal first or
shear first) as the code uses it.

## Step M3: find the input syntax and examples

Search for the type string *with its quotes*, so that similar names
(`PlaneStrain`, `PlaneStrainDamage`) do not match:

```bash
grep -rlE '(type|failureType) *= *"<Type>"' examples exercises --include=*.pro
grep -nE 'type *= *"<Type>"' -B12 -A10 FILE          # the surrounding blocks
```

Show the material block inside its element group (the element `type` makes
clear which element uses the material), as it is in the file, and link the
file.

## Step M4: write the page

Use the page layout of Step 4 with these sections:

```text
## Theory
### Assumptions         strain measure, Voigt order, 2D assumption
### Constitutive relation   stress-strain (or traction-separation) law and
                            tangent; equivalent forms
### ...                 evolution laws, yield, damage or failure functions
## Implementation
### Stress update and tangent      total or incremental, return mapping,
                                   tangent, history variables, dissipation
### Stress components and output   table: components, output labels
### Restrictions                   parameter ranges, dimension, elements it
                                   can be used with
## Parameters
The generated table of the material keys (see *Parameter tables*); rho is
not a material key: refer to the Material section of the element. A
subsection per nested block whose name the user chooses.
```

Developer notes for a material: the base class and the methods it overrides;
the history variables with their names, shapes and initial values; whether
the tangent is consistent, secant or numerical; what an element must provide
in the `deformation` object; how to derive a variant.

# Solver, I/O module and model pages

## Step S1: find the page

- Solvers: the toctree in `doc/modules.md` (section *Solvers*); pages in
  `doc/solvers/<Type>.md`.
- I/O modules: the toctrees in `doc/modules.md` (section *Output writers*
  or *Input and restart*); pages in `doc/io/<Type>.md`. The toctrees in
  `doc/modules.md` are hidden: a new module also needs a row in the table
  of its section, with its name linked to its page.
- Models: the toctree in `doc/models/overview.md`; pages in
  `doc/models/<name>.md`.
- Link to the Solvers section of the chapter as
  `[Solvers](#modules-solvers)`; the labels of the other two
  sections are `modules-output-writers` and `modules-input`.

## Step S2: read the source

Read the constructor and `run` (and, for models, every method that
`ModelManager.takeAction` can call: `getTangentStiffness`,
`getInternalForce`, `getExternalForce`, `getMassMatrix`, `getDissipation`).
Collect:

| What | Where to look |
| --- | --- |
| Input keys and defaults | Attributes set before `BaseModule.__init__` (defaults), `getattr`/`hasattr` after it; see *How PyFEM reads input*. Keys that are evaluated as expressions (for example `loadFunc` through `eval( "lambda t : " + ... )`) must be documented with the variables they may use. |
| Interactions between keys | Branches that change one key from another (for example `NonlinearSolver` sets `maxCycle = 5` when neither `maxCycle` nor `maxLam` is given, and `loadTable` overrides `maxCycle`). |
| Algorithm | `run`: what is assembled, how the system is solved, the convergence check and its norm, what happens when it does not converge. |
| Termination | When the analysis stops: `globdat.active = False`, `maxCycle`, `maxLam`, other criteria. |
| Data used and produced | `globdat` attributes read and written (`state`, `Dstate`, `fint`, `fhat`, `lam`, `solverStatus`, output arrays). |
| Files written (I/O) | File names and their format; when they are written (each cycle, at the end). |
| Log output | `writeHeader`, `writeFooter` and `logger` calls. |

## Step S3: find the input syntax and examples

```bash
grep -rlE 'type *= *"<Type>"' examples exercises --include=*.pro
grep -nE 'type *= *"<Type>"' -B3 -A15 FILE
```

Show the module block, and for I/O modules and models also the
`outputModules` or `models` line that activates it.

## Step S4: write the page

Use the page layout of Step 4 with these sections:

```text
## Theory          the method (Newton-Raphson, arc-length, eigenvalue
                   problem, ...), with equations; leave out for pure
                   I/O modules
## Implementation
### Algorithm      numbered steps of one cycle
### Convergence and termination
### Output         files, log, data stored in globdat
## Parameters
The generated table of the module block (see *Parameter tables*);
subsections with hand tables for nested blocks whose name the user chooses
(GraphWriter columns, load cases).
```

Developer notes for a module: the `globdat` attributes it reads and writes,
the order in which it calls the assembly routines, and how it can be
combined with other modules or derived from.

# Page layout and conventions

## Step 4: the page layout

Every page has this order of sections. The sections specific to the page
kind are given in Steps E4, M4 and S4.

```text
# <Type>

Introduction (no heading): what the class is, when to use it, how the
dimension and the degrees of freedom follow from the mesh (elements), and
links to the alternatives.

## Theory                 starts with the reference to the textbook
                          (chapter, section, pages), when it treats the
                          topic
## Implementation
## Parameters
## Examples
### Example 1: ...       one subsection per example, each with a source file
### Additional examples  list of other input files using the class
## Developer notes
### Source and classes   files, class, base class, helper modules, a link
                         to the API reference
### ...                 the topics listed for the page kind
## See also
Links to related pages, the overview page of the chapter and, when it
exists, the matching guide in doc/develop/.
### Textbook             the book references of the page, one per line
```

Leave out a subsection that does not apply. Use the type name as the title,
exactly as it is written in the input file.

Do not add a warning that the page was written with the assistance of AI;
the user reviews the pages and removed these warnings. Use `{warning}` only
for facts about the code, such as a model that cannot be used.

## Conventions

- MyST Markdown, about 79 characters per line.
- Sphinx numbers chapters and headings (the root toctree in `doc/index.md`
  is `:numbered:`), so headings carry no numbers of their own: write
  `## Theory`, not `## 2. Theory`. Toctrees on chapter pages use
  `:maxdepth: 1` and `:titlesonly:`.
- Display math in a `{math}` block. Inline math as `$...$` (the `dollarmath`
  extension is enabled in `doc/conf.py`) or with the `{math}` role; be
  consistent within a page.

  ````text
  ```{math}
  \boldsymbol{\sigma} = \mathbf{D}\,\boldsymbol{\varepsilon}
  ```
  ````

- Use the notation of the textbook and refer to it as described in
  *References to the textbook*.
- Parameter tables: see *Parameter tables* below. Never write the table of
  a class by hand.
- Write "consistent units" instead of units such as MPa: PyFEM does not
  convert units.
- Input file blocks use a `text` code block; Python code uses `python`.
- Admonitions use backtick fences (```` ```{warning} ````, ```` ```{note} ````).
  The `colon_fence` extension is not enabled, so `:::{warning}` is not
  rendered.
- Write input keys (`E`, `nu`, `rho`) and Python names (`getStress`,
  `self.dofTypes`) in backticks, exactly as in the file.
- Links, relative to the page (`doc/<dir>/`):
  - pages in the same directory: `[PlaneStrain](planestrain.md)`
  - other chapters: `[Interface element](../elements/interface.md)`,
    `[materials overview](../materials/overview.md)`,
    `[developing material models](../develop/materials_dev.md)`
  - example files:
    ``[`examples/ch02/PatchTest3.pro`](../../examples/ch02/PatchTest3.pro)``;
    Sphinx turns these into downloads
  - source files: `` `pyfem/materials/PlaneStress.py` `` as code, not as a
    link
  - sections: `doc/conf.py` does not set `myst_heading_anchors`, so a
    heading has no target of its own and `[Parameters](#parameters)` gives
    `myst.xref_missing`. Put an explicit label, named `<page>-<section>`,
    on the line before the heading, and link to it with `#label`, from the
    same page or from another page:

    ```text
    (smallstraincontinuum-material)=
    ### Material

    see [Material](#smallstraincontinuum-material)
    ```

    Only add labels that are linked to.
  - the API reference: ``{py:class}`pyfem.materials.PlaneStress.PlaneStress` ``
    for the class, ``{py:meth}`...PlaneStress.getStress` `` for a method.


## Parameter tables

The parameter table of a class is generated from its declaration, the
`summary` and `parameters` at the end of the class (see
`pyfem/util/parameters.py`), by the `pyfem-parameters` directive
(`doc/_ext/pyfem_parameters.py`):

````text
```{pyfem-parameters} pyfem.materials.PlaneStress
```
````

- The table has the columns Parameter, Description, Type and Default, with
  `type` as the first row. The keys of every material (`failureType`,
  `numericalTangent`, declared on `BaseMaterial`) are left out, with a link
  to their table in `materials/overview.md`. Keys that an element reads
  from its material block (`fields`) get a second table.
- To change a row, change the declaration: its kind, default, range and
  one-line description. Descriptions are plain text without Markdown or
  math, because the GUI shows them too. `test/testParameters.py` checks
  every declaration against the code and the examples.
- A computed or conditional default goes in `default_text`. Start it with
  a plain word for a sentence ("required unless E1 is given", "the name of
  the input file"); text that starts with a key name or a formula ("nu",
  "rho*A", "5/6") is shown as "Default `nu`", keeping its spelling.
- What the table cannot say goes in a short paragraph below it: units,
  conditions between keys, formulas, links to other pages.
- Nested blocks whose name the user chooses (layers, GraphWriter columns,
  load cases) are not declared: describe their keys in a hand table with
  the columns `| Parameter | Description | Type | Remarks |`, with remarks
  such as `Required` or `Optional; default 1.0`.

# Build, check and report


## Step 5: build and check

The manual needs the packages in `doc/requirements.txt` and the PyFEM
dependencies (NumPy, SciPy, ...), because autodoc imports `pyfem`. The API
pages in `doc/_api/` are generated and not committed; create them once with
`make -C doc apidoc`, otherwise `{py:class}` links do not resolve.

Build into a scratch directory, never into `doc/_build` (the user or other
agents may build at the same time):

```bash
sphinx-build -q -b html doc <scratch>/build > <scratch>/build.log 2>&1
grep -c WARNING <scratch>/build.log          # compare with a build before your change
grep "<dir>/<page>" <scratch>/build.log      # must print nothing from your page
```

The build takes about 20 seconds. Run it once before you change anything to
get the baseline number of warnings. Broken links to pages, files and
sections are reported as `myst.xref_missing` warnings; pages missing from a
toctree as `toc.not_included`.

Then check the generated page `<scratch>/build/<dir>/<page>.html`:

- math is rendered: `grep -c 'class="math' <page>.html`;
- links to other pages and sections point to `.html` pages:
  `grep -o 'href="[^"]*#[^"]*"' <page>.html | sort -u`;
- example files point to `_downloads/`;
- API links point to `_api/`: `grep -o 'href="[^"]*_api[^"]*"' <page>.html`.

## Step 6: report

Tell the user:

- what the page now contains, and which examples are illustrations rather
  than real input files;
- the textbook references on the page with their source (user, book,
  original example header), and every `TODO book reference` comment that
  still needs a section, page or equation number;
- code behaviour you documented that may be unintended (required keys that
  are not used, keys that are silently ignored, features disabled in code,
  two keys for the same quantity, defaults that differ between the code and
  the docstring, ranges that admit invalid values, physics that is
  approximated, ...);
- problems outside the page: old copies of the page, pages missing from a
  toctree, example files that use classes that do not exist, other pages and
  docstrings that contradict the code, and broken links to the page, found
  with `grep -rn "<page>.md" doc --include=*.md`.

Do not commit; the user reviews the page first.
