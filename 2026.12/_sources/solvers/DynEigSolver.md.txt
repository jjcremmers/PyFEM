# DynEigSolver

`DynEigSolver` computes the lowest natural frequencies and the vibration
modes of a structure. It assembles the tangent stiffness matrix and the
consistent mass matrix once, solves the generalised eigenvalue problem for a
given number of modes, prints the frequencies and stores the modes for the
output modules. The analysis has a single step.

The elements must provide a mass matrix, which for the continuum elements
requires the density `rho` in the material block (see
[SmallStrainContinuum](../elements/smallstraincontinuum.md)). The structure
must be supported so that it has no rigid-body modes. For a time history of
the dynamic response, use [ExplicitSolver](ExplicitSolver.md); for buckling
loads, use [BuckEigSolver](BuckEigSolver.md). [ModalSolver](ModalSolver.md)
was meant for the same problem, but cannot be used in the current code.

(dyneigsolver-theory)=
## Theory

The semi-discrete equations of motion are treated in Section 5.1 (pp.
143–144) of *Non-Linear Finite Element Analysis of Solids and Structures*
(de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012). For free,
undamped vibrations of a linear (or linearised) system they read
$\mathbf{M}\,\ddot{\mathbf{a}} + \mathbf{K}\,\mathbf{a} = \mathbf{0}$. A
harmonic solution $\mathbf{a} = \boldsymbol{\phi}\sin\omega t$ gives the
generalised eigenvalue problem

```{math}
\mathbf{K}\,\boldsymbol{\phi}_i = \omega_i^2\,\mathbf{M}\,\boldsymbol{\phi}_i ,
\qquad i = 1, 2, \ldots
```

with the natural (angular) frequencies $\omega_i$ and the modes
$\boldsymbol{\phi}_i$. The solver uses the consistent mass matrix
$\mathbf{M}$ of the elements, not the lumped mass. The modes are normalised
with respect to the mass matrix, $\boldsymbol{\phi}_i^{\mathrm{T}}
\mathbf{M}\,\boldsymbol{\phi}_j = \delta_{ij}$ (checked for
Example 1).

$\mathbf{K}$ is the tangent stiffness at the current displacements. When
`DynEigSolver` is the only solver, these are zero, so $\mathbf{K}$ is the
stiffness of the undeformed, unloaded structure.

## Implementation

### Algorithm

The analysis has one step:

1. Assemble the tangent stiffness matrix $\mathbf{K}$
   (`assembleTangentStiffness`) and the consistent mass matrix $\mathbf{M}$
   (`assembleMassMatrix`).
2. Reduce both matrices to the free degrees of freedom and compute the
   `eigenCount` eigenvalues $\omega_i^2$ closest to zero, with the
   eigenvectors (`globdat.dofs.eigensolve`, which uses the shift-invert mode
   of SciPy's `eigsh` with shift 0).
3. Take the square root of the eigenvalues, store the frequencies and
   modes in `globdat`, commit the element history and stop the analysis.
4. Print the frequencies.

### Convergence and termination

There are no iterations. The analysis stops after the single step
(`globdat.active = False`); the cycle counter stays 0.

Known failures:

- When the supports do not suppress all rigid-body modes, $\mathbf{K}$ is
  singular and the shift-invert solve stops with
  `RuntimeError: Factor is exactly singular`.
- `eigenCount` must be smaller than the number of free degrees of freedom.
- A negative eigenvalue (for example from a tangent stiffness that is not
  positive definite) gives a frequency `nan`.

### Output

- **Log.** A table with, per mode, the angular frequency $\omega_i$ in the
  column *Eigenvalue* (with the unit rad/s) and the frequency
  $\omega_i / 2\pi$ in Hz. Despite the column title, the first value is
  $\omega_i$, not the eigenvalue $\omega_i^2$; the unit holds when the input
  is in SI units.
- **Global data.** `globdat.eigenvals` contains the angular frequencies
  $\omega_i$ (not $\omega_i^2$), and `globdat.eigenvecs` the modes as columns
  of a matrix with one row per degree of freedom (zero at the prescribed
  degrees of freedom).
- **Output modules.** [MeshWriter](../io/MeshWriter.md) writes one file
  (`<name>_t0.vtu`) with the vector fields `mode0`, `mode1`, ... (the `u`,
  `v` and `w` components of the modes) next to the zero displacements.
  [HDF5Writer](../io/HDF5Writer.md) writes the datasets `modes` and
  `eigenvals`.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"DynEigSolver"`. |
| `eigenCount` | Number of modes to compute. | Integer | Optional; default 5. |

The constructor also sets `tol = 1.0e-3`, but this value is not used; a
`tol` key in the input has no effect.

## Examples

### Example 1: natural frequencies of a cantilever beam

A cantilever of length 10, clamped at $x = 0$ and modelled with ten
[BeamNL](../elements/beamnl.md) elements. The element reads the density `rho`
as an element key. From
[`examples/solver/dynEigSolver/beamDyn.pro`](../../examples/solver/dynEigSolver/beamDyn.pro):

```text
BeamElem =
{
  type = "BeamNL";
  
  E = 1.0e5;
  A = 0.1;
  I = 1.0e-3;
  G = 50.0;
  rho = 10.0;
};

solver =
{
  type = "DynEigSolver";
  
  eigenCount = 5;
};

outputModules = ["vtk","h5"];
```

The computed frequencies agree with the analytical values of a clamped-free
Euler–Bernoulli beam, $\omega_i = \beta_i^2\sqrt{EI/(\rho A L^4)}$ with
$\cos\beta_i\cosh\beta_i = -1$, and the fifth mode is the first axial mode,
$\omega = (\pi/2)\sqrt{E/\rho}/L$:

| Mode | Computed $\omega$ | Analytical $\omega$ |
| --- | --- | --- |
| 1 (bending) | 0.3516 | 0.3516 |
| 2 (bending) | 2.2035 | 2.2034 |
| 3 (bending) | 6.1713 | 6.1697 |
| 4 (bending) | 12.102 | 12.090 |
| 5 (axial) | 15.724 | 15.708 |

The modes are written by a [MeshWriter](../io/MeshWriter.md) (`vtk`) and an
[HDF5Writer](../io/HDF5Writer.md) (`h5`).

### Example 2: a cantilever of continuum elements

A beam of length 10 and height 0.5, clamped at $x = 0$ and meshed with 60 × 2
four-node [SmallStrainContinuum](../elements/smallstraincontinuum.md)
elements. The density `rho` is given in the material block. From
[`examples/rom/clamped_beam.pro`](../../examples/rom/clamped_beam.pro):

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "PlaneStrain";
    E    = 100.0;
    nu   = 0.3;
    rho  = 1.0;
  };
};

solver =
{
  type = "DynEigSolver";
};
```

The first frequency is 0.0557, 4.6 % above the Euler–Bernoulli value
0.0532 (with the plane-strain modulus $E/(1-\nu^2)$): fully integrated
four-node elements are too stiff in bending.

### Additional examples

- Plates and shells:
  [`examples/plate/platedyn.pro`](../../examples/plate/platedyn.pro),
  [`examples/plate/platedynSS.pro`](../../examples/plate/platedynSS.pro)
  (`eigenCount = 10`; see [Plate](../elements/plate.md) for the mass matrix
  of this element),
  [`examples/elements/reissnermindlin/dynamic/panel_eigenfrequencies.pro`](../../examples/elements/reissnermindlin/dynamic/panel_eigenfrequencies.pro)
  ([ReissnerMindlinShell](../elements/reissnermindlinshell.md)).
- [`examples/elements/sls/sls_cantilever_dyn.pro`](../../examples/elements/sls/sls_cantilever_dyn.pro)
  stops in `getMassMatrix` with `AttributeError: 'layData' object has no
  attribute 'rho'` (see [SLS](../elements/sls.md)).

## Developer notes

### Source and classes

- Source: `pyfem/solvers/DynEigSolver.py`, class
  {py:class}`pyfem.solvers.DynEigSolver.DynEigSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Assembly: `assembleTangentStiffness` and `assembleMassMatrix` from
  `pyfem/fem/Assembly.py`; only the consistent mass matrix is used, the
  lumped mass vector is discarded.
- Eigenvalue solver: {py:meth}`pyfem.fem.DofSpace.DofSpace.eigensolve`. It
  forms $\mathbf{C}^{\mathrm{T}}\mathbf{K}\mathbf{C}$ and
  $\mathbf{C}^{\mathrm{T}}\mathbf{M}\mathbf{C}$ with the constraint matrix
  $\mathbf{C}$ of the constrainer, calls
  `eigsh( A , count , B , sigma=0.0 , which="LM" )` and expands the
  eigenvectors with $\mathbf{C}$. Prescribed values in the
  `<NodeConstraints>` block are ignored; only which degrees of freedom are
  constrained (and ties) matter.

### Data in globdat

| Attribute | Read | Written | Remarks |
| --- | --- | --- | --- |
| `state` | yes | no | Through the assembly: the tangent is evaluated at these displacements. |
| `eigenvals` | no | yes | Angular frequencies $\omega_i$. |
| `eigenvecs` | no | yes | Mass-normalised modes, shape (number of DOFs, `eigenCount`). |
| `active` | no | yes | Set to `False`. |

The output modules detect an eigenvalue analysis by the attribute
`eigenvecs` (`MeshWriter`, `HDF5Writer`).

### Combination with other solvers

In a [MultiSolver](MultiSolver.md), `DynEigSolver` after a static solver
computes the frequencies with the tangent stiffness of the deformed and
loaded state, for example of a pre-stressed structure. `DynEigSolver` sets
`globdat.active = False`, which makes `MultiSolver` start the next solver.

### Pitfalls

- `writeHeader` is called, `writeFooter` is not.
- The square root is taken without a check, so negative eigenvalues give
  `nan` with a NumPy warning.

## See also

- [ExplicitSolver](ExplicitSolver.md): explicit time integration.
- [BuckEigSolver](BuckEigSolver.md): the eigenvalue problem of linear
  buckling.
- [ModalSolver](ModalSolver.md): an older, not working version of this
  solver.
- [MeshWriter](../io/MeshWriter.md), [HDF5Writer](../io/HDF5Writer.md):
  output of the modes.
- [Solvers overview](overview.md).
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 5.1, pp. 143–144: semi-discrete equations of motion.
