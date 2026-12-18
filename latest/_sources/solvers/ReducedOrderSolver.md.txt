# ReducedOrderSolver

`ReducedOrderSolver` is a load-controlled Newton–Raphson solver that
searches the solution in a reduced basis: the displacement increments are
restricted to a linear combination of a small number of modes, which are
read from an HDF5 file. It is the online stage of the reduced-order workflow
of PyFEM: the snapshots are collected with
[`ROMSnapshotWriter`](../io/ROMSnapshotWriter.md) and the modes are computed
with [`ROMBasisBuilder`](ROMBasisBuilder.md) (see
[Reduced-order workflow](#reducedordersolver-workflow)).

The full model is still assembled in every iteration; only the linear system
is reduced. For the full-order solution of the same problem, use
[`NonlinearSolver`](NonlinearSolver.md).

```{warning}
The solver does not apply prescribed values or other constraints of the
mesh file. The solution satisfies the boundary conditions only as far as the
modes do. It can therefore be used only for problems that are loaded by
forces and whose constraints are zero displacements, like the snapshots from
which the modes were built.
```

## Theory

The solver follows the load-controlled Newton–Raphson method of Section 2.4
(pp. 41–50) of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012),
applied to a projected system of equations. The book does not treat
reduced-order models.

% TODO literature reference: Galerkin projection onto a POD basis; the code
% does not name a source.

The nodal degrees of freedom $\mathbf{a}$ (length $n$) are approximated in
the span of the columns of the basis matrix $\mathbf{V}$ ($n \times k$,
$k \ll n$):

```{math}
\mathbf{a} = \mathbf{V}\,\mathbf{q} ,
```

with the reduced coordinates $\mathbf{q}$ (length $k$). Equilibrium is
imposed in the Galerkin sense: the residual must be orthogonal to the
basis,

```{math}
\mathbf{V}^{\mathrm{T}} \left( \lambda\,\hat{\mathbf{f}} -
\mathbf{f}_{\mathrm{int}}(\mathbf{V}\mathbf{q}) \right) = \mathbf{0} ,
```

where $\lambda$ is the load factor and $\hat{\mathbf{f}}$ the reference
load. Linearisation gives the reduced Newton–Raphson iteration

```{math}
\mathbf{K}_{\mathrm{r}}\,\delta\mathbf{q} = \mathbf{V}^{\mathrm{T}}
\left( \mathbf{f}_{\mathrm{ext}} - \mathbf{f}_{\mathrm{int}} \right) ,
\qquad
\mathbf{K}_{\mathrm{r}} = \mathbf{V}^{\mathrm{T}} \mathbf{K}\,\mathbf{V} ,
\qquad
\mathbf{a} \leftarrow \mathbf{a} + \mathbf{V}\,\delta\mathbf{q} ,
```

a dense $k \times k$ system instead of the sparse $n \times n$ system of
the full model. With a basis from proper orthogonal decomposition
([`ROMBasisBuilder`](ROMBasisBuilder.md)), the columns of $\mathbf{V}$ are
orthonormal.

## Implementation

(reducedordersolver-workflow)=
### Reduced-order workflow

A reduced-order analysis in PyFEM consists of three separate runs, which
exchange one HDF5 file (`clamped.h5` in the examples in `examples/rom/`):

| Stage | Module | Example input files | Reads from the HDF5 file | Writes to the HDF5 file |
| --- | --- | --- | --- | --- |
| 1. Collect snapshots | [`ROMSnapshotWriter`](../io/ROMSnapshotWriter.md): output module, next to a full-order solver such as `NonlinearSolver` | `clamped_beam_training1.pro`, `clamped_beam_training2.pro`, `clamped_beam_training3.pro` | – | `state` (one row per step), `elements`, `nodes`, `dofs` |
| 2. Build the basis | [`ROMBasisBuilder`](ROMBasisBuilder.md): solver | `clamped_beam_prepare.pro` | `state` | `modes`, `eigenvals` |
| 3. Reduced solve | [`ReducedOrderSolver`](ReducedOrderSolver.md): solver | `clamped_beam_ROM.pro`, `clamped_beam_online.pro` | `modes` | – |

The file is given by the key `filename` in stages 1 and 2 and by `modes` in
stage 3. All runs must use the same mesh and degree-of-freedom types, so
that the rows of `state` and `modes` refer to the same degrees of freedom;
only the loads may differ. The datasets are described in
[HDF5 file](#romsnapshotwriter-file). The snapshot writer appends to an
existing file: delete the file before collecting a new set of snapshots.

### Algorithm

At construction, the solver reads the first `modeCount` columns of the
dataset `modes` as $\mathbf{V}$ and checks that $\mathbf{V}$ has as many
rows as the model has degrees of freedom. Then, in every step:

1. Increase the step number and the time, $t \leftarrow t + \Delta t$, and
   set the load factor $\lambda$ from `loadTable` or `loadFunc`.
2. Assemble $\mathbf{K}$ and $\mathbf{f}_{\mathrm{int}}$ at the current
   state and the external force $\mathbf{f}_{\mathrm{ext}} =
   \lambda\,\hat{\mathbf{f}}$ (plus element loads).
3. Iterate:
   1. compute $\mathbf{K}_{\mathrm{r}} = \mathbf{V}^{\mathrm{T}}
      \mathbf{K}\,\mathbf{V}$ and the reduced residual
      $\mathbf{V}^{\mathrm{T}} (\mathbf{f}_{\mathrm{ext}} -
      \mathbf{f}_{\mathrm{int}})$;
   2. solve for $\delta\mathbf{q}$ (dense solve, `numpy.linalg.solve`);
   3. add $\mathbf{V}\,\delta\mathbf{q}$ to the state and to the step
      increment;
   4. assemble $\mathbf{K}$ and $\mathbf{f}_{\mathrm{int}}$ at the new
      state;
   5. stop when $\delta\mathbf{q}^{\mathrm{T}}\delta\mathbf{q} \le$ `tol`.
4. Commit the material history and store $\mathbf{f}_{\mathrm{int}}$.

The external force is not reassembled during the iterations.

### Convergence and termination

- **Convergence**: the error is $\delta\mathbf{q}^{\mathrm{T}}
  \delta\mathbf{q}$, the *squared* Euclidean norm of the reduced increment;
  the log calls it `L2-norm residual`. It has the units of the degrees of
  freedom squared, so `tol` depends on the scale of the problem. The
  residual itself is not checked.
- **No convergence**: when the iteration counter reaches `iterMax`, the
  analysis stops with
  `RuntimeError: Newton-Raphson iterations did not converge!`, also when
  the error of that last iteration is below `tol`.
- **End of the analysis**: after step `maxCycle`, or after the step in
  which $\lambda$ > `maxLam`. When neither `maxCycle` nor `maxLam` is
  given, `maxCycle` is 5; a `loadTable` sets `maxCycle` to its length.

(reducedordersolver-loads)=
### Loads and constraints

- **Load factor**: $\lambda$ is `loadFunc` evaluated at the time $t$, or
  the entry of `loadTable` for the step. The nodal forces of the mesh file
  ($\hat{\mathbf{f}}$) are multiplied by $\lambda$.
- **Constraints are not applied.** The solver sets the factor of the
  prescribed values, but never uses the constrainer: the state changes only
  by $\mathbf{V}\,\delta\mathbf{q}$. A degree of freedom that is zero in
  all snapshots is (close to) zero in the leading modes, so homogeneous
  constraints are reproduced approximately; the modes are stored in single
  precision, and in the clamped-beam example the clamped nodes move by about
  $10^{-6}$. Non-zero prescribed values, tyings and the `loadCases` have no
  effect.
- **Modes beyond the snapshots**: `ROMBasisBuilder` stores a square
  matrix of modes ($n \times n$), of which at most the first $m$ ($m$ the
  number of snapshots) are determined by the data. With `modeCount` > $m$,
  the extra columns are an arbitrary orthonormal completion that does not
  vanish at the constrained degrees of freedom (see the table in
  [Example 1](#reducedordersolver-example1)).

### Output

- **Log**: at construction the file, the size of the basis and the
  parameters; per step the load factor and its increment, the norm of the
  initial reduced residual, and per iteration the error, $|\delta\mathbf{q}|$
  and $|\mathbf{V}\delta\mathbf{q}|$.
- **Data**: `globdat.state` (the full state vector, reconstructed from the
  reduced coordinates), `globdat.fint`, `globdat.lam`; the normal output
  modules, for example [`MeshWriter`](../io/MeshWriter.md), write them.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"ReducedOrderSolver"`. |
| `modes` | Name of the HDF5 file with the dataset `modes`. | String | Required; relative to the working directory. |
| `modeCount` | Number of modes $k$ used: the first `modeCount` columns of `modes`. | Integer | Optional; default 5. A larger value than the number of columns uses all columns. |
| `maxCycle` | Number of steps. | Integer | Optional; default 5 when neither `maxCycle` nor `maxLam` is given. Replaced by the length of `loadTable`. |
| `maxLam` | Stop after the step in which $\lambda$ exceeds this value. | Float | Optional; default 1.0e20 (no limit). |
| `loadFunc` | Load factor $\lambda$ as a function of the time `t`. | Expression | Optional; default `"t"`. A Python expression in `t`; NumPy is available as `np`. Not used with `loadTable`. |
| `loadTable` | Load factor of each step. | Array | Optional. Sets `maxCycle` to its length. |
| `dtime` | Time increment per step. | Float | Optional; default 1.0. |
| `tol` | Tolerance on $\delta\mathbf{q}^{\mathrm{T}}\delta\mathbf{q}$. | Float | Optional; default 1.0e-3. |
| `iterMax` | Maximum number of iterations per step. | Integer | Optional; default 10. |
| `loadCases` | Names of load-case blocks (`nodeTable`, `loadFunc`), as in `NonlinearSolver`. | Array | Optional; default `[]`. Read, but without effect: load cases scale prescribed values, which this solver does not apply. |

(reducedordersolver-examples)=
## Examples

The examples are in `examples/rom/`. Run them from that directory, in the
order of the [workflow](#reducedordersolver-workflow):

```text
pyfem clamped_beam_training1.pro
pyfem clamped_beam_training2.pro
pyfem clamped_beam_training3.pro
pyfem clamped_beam_prepare.pro
pyfem clamped_beam_ROM.pro
```

The model is a plane-strain beam of 10 × 0.5, clamped at $x = 0$ and
meshed with 120 four-node
[`SmallStrainContinuum`](../elements/smallstraincontinuum.md) elements. The
training runs differ only in the nodal forces of their mesh files: a
vertical force at the free end (`clamped_beam1.dat`), the same force and an
opposite one at $x \approx 7.8$ (`clamped_beam2.dat`), and a horizontal
force at the free end (`clamped_beam3.dat`). Each runs five steps of
`NonlinearSolver`, so the snapshot file gets 15 snapshots. The reduced run
uses `clamped_beam.dat`, with the vertical force at the free end.

```{note}
`clamped_beam1.dat` also lists a horizontal force at the free end, but its
line `u[183] =  1.0e-2` has no closing `;` and is not read. The first
training run therefore has the same load as the reduced run, which then
reproduces a training case.
```

(reducedordersolver-example1)=
### Example 1: reduced solve with three modes

From
[`examples/rom/clamped_beam_ROM.pro`](../../examples/rom/clamped_beam_ROM.pro):

```text
solver =
{
  type = "ReducedOrderSolver";

  modes = "clamped.h5";

  modeCount = 3;
};

outputModules = ["vtk"];

vtk =
{
  type = "MeshWriter";
};
```

With the default `loadFunc` and `maxCycle`, the solver makes five steps
with $\lambda = 1, \ldots, 5$. The problem is linear, so each step converges
in two iterations. The same model with `NonlinearSolver` is
[`examples/rom/clamped_beam_FOM.pro`](../../examples/rom/clamped_beam_FOM.pro).
The relative difference $|\mathbf{a}_{\mathrm{ROM}} -
\mathbf{a}_{\mathrm{FOM}}| / |\mathbf{a}_{\mathrm{FOM}}|$ of the final
state, in a run of the workflow above with `modeCount` changed for the
rows marked "variation":

| `modeCount` | Relative difference | |
| --- | --- | --- |
| 1 | 2.9e-2 | variation |
| 2 | 5.3e-4 | `clamped_beam_online.pro` |
| 3 | 3.4e-5 | `clamped_beam_ROM.pro` |
| 20 | 2.4e-2 | variation; more modes than snapshots (15) |

### Example 2: reduced solve with two modes

[`examples/rom/clamped_beam_online.pro`](../../examples/rom/clamped_beam_online.pro)
is the same input file with `modeCount = 2`. See
[`ROMBasisBuilder`](ROMBasisBuilder.md) for how the singular values help to
choose `modeCount`.

## Developer notes

### Source and classes

- Source: `pyfem/solvers/ReducedOrderSolver.py`, class
  {py:class}`pyfem.solvers.ReducedOrderSolver.ReducedOrderSolver`, derived
  from {py:class}`pyfem.util.BaseModule.BaseModule`.
- Helpers: `assembleTangentStiffness` and `assembleExternalForce` from
  `pyfem/fem/Assembly.py`; `h5py` to read the basis; `scipy.sparse` and
  `numpy.linalg.solve` for the projection and the reduced solve.

### globdat

| Attribute | Use |
| --- | --- |
| `globdat.state` | Updated in place with $\mathbf{V}\delta\mathbf{q}$. |
| `globdat.Dstate` | Set to zero at the start of a step, accumulates the increments of the step (used by incremental materials), set to zero again after `commitHistory`. |
| `globdat.fint` | Internal force of the last iteration. |
| `globdat.lam`, `globdat.dlam`, `globdat.solverStatus.lam` | Set by `setLoadAndConstraints`; `solverStatus.lam` scales `globdat.fhat` in `assembleExternalForce`. |
| `globdat.dofs` | Only `len(globdat.dofs)` and `setConstrainFactor`; `solve` is not used. |
| `globdat.active` | Set to `False` at the end. |

### Order of assembly calls

Per step: `setLoadAndConstraints`, `assembleTangentStiffness`,
`setLoadAndConstraints` again (the second call gives the same values),
`assembleExternalForce`; then per iteration one `assembleTangentStiffness`
after the update; finally `globdat.elements.commitHistory()`. Unlike
`NonlinearSolver`, the solver does not call `Assembly.commit`, so elements
with a `commit` method (for example `PhaseField`, `SolidLikeShell`,
`Beam3D`) do not update their own history.

### Pitfalls

- Constraints are not imposed (see
  [Loads and constraints](#reducedordersolver-loads)). Imposing them would
  need a basis built from the free degrees of freedom only (for example
  $\mathbf{C}^{\mathrm{T}}\mathbf{V}$ with the constraint matrix
  $\mathbf{C}$ of `Constrainer`) and a particular solution for the
  prescribed values.
- Only the number of rows of `modes` is checked, not the numbering of the
  degrees of freedom; a basis from a different mesh with the same number
  of degrees of freedom is accepted silently.
- The basis is read in the constructor. Inside a
  [`MultiSolver`](MultiSolver.md), all solvers are constructed at the start,
  so a `ROMBasisBuilder` stage before a `ReducedOrderSolver` stage in the
  same run would not provide the modes in time; use separate runs.
- The `iterMax` check comes after the error is computed, so the solver
  stops with an error when convergence is reached exactly in iteration
  `iterMax`.

### Deriving from the solver

The solver accepts any basis: it needs only an HDF5 dataset `modes` with
one row per degree of freedom (in the numbering of `globdat.dofs`) and one
column per mode. A hyper-reduction method, which avoids the full assembly in
every iteration, would replace the assembly calls in `run`. See
[developing solvers](../develop/solvers_dev.md) for the general procedure.

## See also

- [`ROMSnapshotWriter`](../io/ROMSnapshotWriter.md): collects the
  snapshots (stage 1).
- [`ROMBasisBuilder`](ROMBasisBuilder.md): computes the modes (stage 2).
- [`NonlinearSolver`](NonlinearSolver.md): the full-order solver.
- [Modules](../modules.md).
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 2.4, pp. 41–50: incremental-iterative analysis and the
  Newton–Raphson method.
