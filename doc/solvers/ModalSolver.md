# ModalSolver

`ModalSolver` was meant to compute the natural frequencies and vibration
modes of a structure from the stiffness and mass matrices. In the current
code it cannot be used. Use [DynEigSolver](DynEigSolver.md) instead, which
solves the same eigenvalue problem, prints the frequencies and writes the
modes.

```{warning}
`pyfem/solvers/ModalSolver.py` imports `assembleMass` from
`pyfem/fem/Assembly.py`, which does not exist (the function is called
`assembleMassMatrix`). An input file with `type = "ModalSolver";` therefore
stops before the analysis starts, with
`ImportError: cannot import name 'assembleMass' from 'pyfem.fem.Assembly'`.
For the same reason, the class has no entry in the API reference.
```

## Theory

The intended problem is the generalised eigenvalue problem of free, undamped
vibrations,
$\mathbf{K}\,\boldsymbol{\phi}_i = \omega_i^2\,\mathbf{M}\,\boldsymbol{\phi}_i$;
see the [Theory](#dyneigsolver-theory) of `DynEigSolver`.

## Implementation

The code of `run` assembles the tangent stiffness and the mass matrix and
calls `globdat.dofs.eigensolve( K, M )`, which computes five eigenpairs, and
then stops the analysis (`globdat.active = False`). Apart from the failing
import, this code has further defects, listed in the
[Developer notes](#modalsolver-developer-notes); it does not print or write
any results.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | `"ModalSolver"`; stops with an `ImportError`. |

The constructor sets `tol = 1.0e-3` and `iterMax = 10`, but neither value is
used. The number of modes cannot be chosen.

## Examples

There are no input files with `ModalSolver` in `examples/` or `exercises/`.
For examples of eigenfrequency analyses, see [DynEigSolver](DynEigSolver.md).

(modalsolver-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/solvers/ModalSolver.py`, class `ModalSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`. The API reference cannot
  document the class, because the module cannot be imported.
- Intended assembly: `assembleTangentStiffness` and `assembleMass` (does not
  exist; `assembleMassMatrix` returns the consistent mass matrix and the
  lumped mass vector).

### Defects

Besides the import error, the code would fail or give wrong results in these
places:

- The constructor sets `self.fext = zeros( len(globdat.dofs) )` and then
  `self.fext[23] = 1000.`: a model with fewer than 24 degrees of freedom
  stops with an `IndexError`. The vector is not used.
- `eigensolve` returns `(eigenvalues, eigenvectors)`, but the result is
  stored as `globdat.vecs , globdat.vals`, so `globdat.vecs` would contain
  the eigenvalues and `globdat.vals` the eigenvectors. The output modules
  look for `globdat.eigenvecs`, so no modes would be written.
- The eigenvalues are $\omega_i^2$; no square root is taken.
- `globdat.cycle = 1` sets an unused attribute; the cycle counter is
  `globdat.solverStatus.cycle`.
- `writeHeader` and `writeFooter` are not called, and nothing is logged.

### Relation to DynEigSolver

[DynEigSolver](DynEigSolver.md) implements the same analysis without these
defects (`pyfem/solvers/DynEigSolver.py`): it uses `assembleMassMatrix`,
reads `eigenCount`, stores $\omega_i$ in `globdat.eigenvals` and the modes in
`globdat.eigenvecs`, and prints the frequencies. To repair `ModalSolver`,
the simplest change is to derive it from `DynEigSolver` or to remove it.

## See also

- [DynEigSolver](DynEigSolver.md): the working eigenfrequency solver.
- [Solvers overview](overview.md).
- [Developing solvers](../develop/solvers_dev.md).
