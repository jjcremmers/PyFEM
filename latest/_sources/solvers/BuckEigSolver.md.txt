# BuckEigSolver

`BuckEigSolver` performs a linear buckling analysis. It computes the linear
response to a reference load, evaluates the tangent stiffness in this
prebuckling state, and solves an eigenvalue problem for the factors by which
the reference load must be multiplied to make the structure buckle, with the
corresponding buckling modes. The analysis has a single step.

The elements must have a geometrically non-linear tangent stiffness that
depends on the stresses (a geometric stiffness), for example
[BeamNL](../elements/beamnl.md),
[ReissnerMindlinShell](../elements/reissnermindlinshell.md) or
[FiniteStrainContinuum](../elements/finitestraincontinuum.md). With
geometrically linear elements such as
[SmallStrainContinuum](../elements/smallstraincontinuum.md) the analysis
stops (see [Convergence and termination](#buckeigsolver-termination)). To
follow the non-linear response through a limit point, use
[RiksSolver](RiksSolver.md); for natural frequencies, use
[DynEigSolver](DynEigSolver.md).

## Theory

Linear buckling analysis is described in Section 3.5 (pp. 100–103) of
*Non-Linear Finite Element Analysis of Solids and Structures* (de Borst,
Crisfield, Remmers and Verhoosel, 2nd edition, 2012).
% TODO book reference: equation numbers of the linear buckling eigenvalue problem in Section 3.5

The load is $\lambda\,\hat{\mathbf{f}}$, with a reference load
$\hat{\mathbf{f}}$ and a load factor $\lambda$. Before buckling, the response
is assumed to be linear, so the displacements are $\lambda\,\hat{\mathbf{a}}$
with

```{math}
\mathbf{K}_0\,\hat{\mathbf{a}} = \hat{\mathbf{f}} ,
```

where $\mathbf{K}_0$ is the tangent stiffness of the undeformed structure.
The tangent stiffness in the prebuckling state is approximated as
$\mathbf{K}_0 + \lambda\,\mathbf{K}_\sigma$, where the geometric stiffness
$\mathbf{K}_\sigma$ follows from the stresses of the reference solution.
Buckling occurs when this matrix becomes singular:

```{math}
\left( \mathbf{K}_0 + \lambda_i\,\mathbf{K}_\sigma \right)
\boldsymbol{\phi}_i = \mathbf{0} ,
```

with the critical load factors $\lambda_i$ and the buckling modes
$\boldsymbol{\phi}_i$.

The solver does not compute $\mathbf{K}_\sigma$ separately. It assembles the
full tangent stiffness $\mathbf{K}(\hat{\mathbf{a}})$ at the reference
solution and uses $\mathbf{K}_\sigma \approx \mathbf{K}(\hat{\mathbf{a}}) -
\mathbf{K}_0$, which gives the generalised eigenvalue problem

```{math}
\mathbf{K}_0\,\boldsymbol{\phi}_i =
\lambda_i \left( \mathbf{K}_0 - \mathbf{K}(\hat{\mathbf{a}}) \right)
\boldsymbol{\phi}_i .
```

The difference $\mathbf{K}(\hat{\mathbf{a}}) - \mathbf{K}_0$ contains all
terms of the tangent that change with the displacements: the geometric
stiffness and, for elements that have them, terms that depend on the
displacements themselves. These are small when the prebuckling deformations
are small, as for the straight column of Example 1, where the first load
factor is 0.2 % above the Euler load.

## Implementation

### Algorithm

The analysis has one step:

1. Assemble the tangent stiffness $\mathbf{K}_0$ at the current
   displacements (zero when `BuckEigSolver` is the only solver).
2. Assemble the reference load $\hat{\mathbf{f}}$ (`assembleExternalForce`):
   the element loads plus the forces of the `<ExternalForces>` block of the
   mesh file.
3. Solve $\mathbf{K}_0\,\hat{\mathbf{a}} = \hat{\mathbf{f}}$ with the
   constraints of the `<NodeConstraints>` block, and store
   $\hat{\mathbf{a}}$ as the displacements in `globdat.state`.
4. Assemble the tangent stiffness $\mathbf{K}(\hat{\mathbf{a}})$.
5. Compute five eigenvalues $\lambda_i$ closest to zero and the
   eigenvectors of the problem above (`globdat.dofs.eigensolve`).
6. Commit the element history, stop the analysis and print the load
   factors.

All loads are part of the reference load and are multiplied by $\lambda_i$:
the forces in the mesh file, element loads such as the self-weight of
[BeamNL](../elements/beamnl.md) elements with `bodyForce` (Example 2), and
non-zero prescribed displacements in the `<NodeConstraints>` block, which
are imposed in the linear solve of step 3.

(buckeigsolver-termination)=
### Convergence and termination

There are no iterations. The analysis stops after the single step
(`globdat.active = False`); the cycle counter stays 0.

- The number of buckling modes is always five; see
  [Parameters](#buckeigsolver-parameters).
- The five eigenvalues closest to zero are returned, sorted from low to
  high. A negative load factor belongs to a buckling mode under the reversed
  load, so the first line of the table is not always the critical load
  factor. For example, a cantilever of 60 × 2 `FiniteStrainContinuum`
  elements under an axial compressive end load (a test, not an input file in
  `examples/`) gives −58.4 as the first value and the critical factor 10.3
  as the second.
- When $\mathbf{K}(\hat{\mathbf{a}}) = \mathbf{K}_0$, the right-hand side
  matrix is zero and SciPy stops with
  `ArpackError: ARPACK error -9: Starting vector is zero`. This happens with
  geometrically linear elements (checked with `SmallStrainContinuum`) and
  when the reference load is zero.
- When the supports do not suppress all rigid-body modes, $\mathbf{K}_0$ is
  singular: the solve of step 3 gives a `MatrixRankWarning` and the
  eigenvalue solver stops with `RuntimeError: Factor is exactly singular`.

### Output

- **Log.** A table *Eigen modes* with the mode number and the load factor
  $\lambda_i$ (column *Load*). The critical load is $\lambda_i$ times the
  reference load.
- **Global data.** `globdat.eigenvals` contains the load factors,
  `globdat.eigenvecs` the buckling modes as columns of a matrix with one row
  per degree of freedom, and `globdat.state` the prebuckling displacements
  $\hat{\mathbf{a}}$ for the reference load.
- **Output modules.** [MeshWriter](../io/MeshWriter.md) writes one file
  (`<name>_t0.vtu`) with the prebuckling displacements and the vector fields
  `mode0` to `mode4` (the `u`, `v` and `w` components of the modes).
  [HDF5Writer](../io/HDF5Writer.md) writes the datasets `modes` and
  `eigenvals`.

(buckeigsolver-parameters)=
## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"BuckEigSolver"`. |

The solver reads no other keys. In particular, `eigenCount` (used in the
examples) is ignored: `eigensolve` is called without a count, so five modes
are always computed. The constructor sets `tol = 1.0e-3` and `iterMax = 10`,
but these values are not used.

## Examples

### Example 1: Euler buckling of a pinned column

A column of length 10 along the $x$-axis, pinned at both ends ($u = v = 0$
at node 0, $v = 0$ at node 10) and modelled with ten
[BeamNL](../elements/beamnl.md) elements, loaded by an axial compressive force
of 0.1 at node 10 (`u[10] = -0.1;` in the `<ExternalForces>` block). From
[`examples/solver/buckEigSolver/eulerBuck.pro`](../../examples/solver/buckEigSolver/eulerBuck.pro):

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
  type = "BuckEigSolver";
  
  eigenCount = 5;
};

outputModules = ["vtk","h5"];
```

The load factors agree with the Euler loads $n^2\pi^2 EI/L^2$ divided by the
reference force 0.1, that is $98.70\,n^2$:

| Mode | Computed $\lambda$ | Analytical $\lambda$ |
| --- | --- | --- |
| 1 | 98.88 | 98.70 |
| 2 | 397.7 | 394.8 |
| 3 | 903.5 | 888.3 |
| 4 | 1628 | 1579 |
| 5 | 2590 | 2467 |

The difference grows with the mode number, because ten elements describe
the higher modes less accurately. `eigenCount = 5` happens to equal the
fixed number of modes; `rho` is not used in this analysis.

### Example 2: vertical column under self-weight

A vertical column of length 10, clamped at its base and loaded only by its
own weight: the same element group with `bodyForce = True;`, so that the
reference load is the self-weight $\rho A g$ per unit length with
$g = 9.81$. From
[`examples/elements/beam/verticalColumn.pro`](../../examples/elements/beam/verticalColumn.pro):

```text
BeamElem =
{
  type = "BeamNL";
  
  E   = 1.0e5;
  A   = 0.1;
  I   = 1.0e-3;
  G   = 50.0;
  rho = 10.0;
  
  bodyForce = True;
};

solver =
{
  type = "BuckEigSolver";
  
  eigenCount = 5;
};
```

The first load factor is 0.0789, close to the analytical value
$7.837\,EI/(\rho A g L^3) = 0.0799$ for a distributed weight (the element
applies the weight as nodal forces).

### Additional examples

- [`examples/elements/reissnermindlin/buckling/panel_buckling.pro`](../../examples/elements/reissnermindlin/buckling/panel_buckling.pro):
  buckling of a panel of
  [ReissnerMindlinShell](../elements/reissnermindlinshell.md) elements.

## Developer notes

### Source and classes

- Source: `pyfem/solvers/BuckEigSolver.py`, class
  {py:class}`pyfem.solvers.BuckEigSolver.BuckEigSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Assembly: `assembleTangentStiffness` (twice) and `assembleExternalForce`
  from `pyfem/fem/Assembly.py`. `assembleExternalForce` returns the element
  contributions plus `globdat.fhat * globdat.solverStatus.lam`; the solver
  does not change `lam`, so its initial value 1.0 is used.
- Solves: {py:meth}`pyfem.fem.DofSpace.DofSpace.solve` for the prebuckling
  state (which adds the prescribed values of the constraints) and
  {py:meth}`pyfem.fem.DofSpace.DofSpace.eigensolve` with
  $\mathbf{A} = \mathbf{K}_0$ and $\mathbf{B} = \mathbf{K}_0 - \mathbf{K}$.
  `eigensolve` reduces both matrices to the free degrees of freedom and
  calls `eigsh( A , 5 , B , sigma=0.0 , which="LM" )`.

### Data in globdat

| Attribute | Read | Written | Remarks |
| --- | --- | --- | --- |
| `state` | yes | yes | Read by the first assembly; replaced by the prebuckling solution $\hat{\mathbf{a}}$. |
| `fhat`, `solverStatus.lam` | yes | no | Through `assembleExternalForce`. |
| `eigenvals` | no | yes | Load factors $\lambda_i$. |
| `eigenvecs` | no | yes | Buckling modes, shape (number of DOFs, 5). |
| `active` | no | yes | Set to `False`. |

`globdat.Dstate` is not changed; elements that use it see a zero
increment.

### Pitfalls

- `eigenCount` is not passed to `eigensolve`, see
  [Parameters](#buckeigsolver-parameters).
- `globdat.state` is replaced by a new array, not updated in place.
- The element history is committed in the prebuckling state, after the
  second assembly.
- `writeHeader` is called, `writeFooter` is not.
- In a [MultiSolver](MultiSolver.md) after a static solver, $\mathbf{K}_0$
  is the tangent at the current state, but the prebuckling solution
  $\mathbf{K}_0^{-1}\hat{\mathbf{f}}$ replaces the current displacements
  instead of being added to them.

## See also

- [DynEigSolver](DynEigSolver.md): the eigenvalue problem of free
  vibrations.
- [RiksSolver](RiksSolver.md): non-linear analysis through limit points.
- [BeamNL](../elements/beamnl.md),
  [ReissnerMindlinShell](../elements/reissnermindlinshell.md): elements
  used in the examples.
- [Solvers overview](overview.md).
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 3.5, pp. 100–103: linear buckling analysis.
