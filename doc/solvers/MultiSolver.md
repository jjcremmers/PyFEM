# MultiSolver

`MultiSolver` runs several solvers one after the other in one analysis. Each
solver is defined in a block of its own inside the `solver` block; when one
solver ends, the next one continues from the state it left. Use it to combine
analyses with different settings, for example a loading phase and an
unloading phase with different load functions, or a linear step followed by
a non-linear analysis.

`MultiSolver` has no method of its own: the solution algorithm, the
convergence check and the textbook background are those of the solvers it
runs, such as [LinearSolver](LinearSolver.md) and
[NonlinearSolver](NonlinearSolver.md). How PyFEM selects a solver and how
loads and prescribed displacements are applied is described on the
[NonlinearSolver](#nonlinearsolver-selection) page.

## Implementation

### Algorithm

When the analysis starts, `MultiSolver` creates all solvers in the order of
the list `solvers`, each from its block inside the `solver` block. Then, in
every step:

1. Call `run` of the current solver; this performs one step of that solver.
2. If this solver has ended the analysis and it is not the last one in the
   list, make the next solver the current one and keep the analysis active.

The output modules run after every step, so they also write the last step
of every solver.

### State shared between the solvers

All solvers work on the same displacements, internal forces, history
variables and solver status. The following consequences were checked with
two [NonlinearSolver](NonlinearSolver.md) blocks on the patch test of
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro):

- **Step number and time continue.** The step number and the time are not
  reset when the next solver starts. `maxCycle` and `loadTable` of a
  `NonlinearSolver` refer to the step number of the whole analysis, and its
  `loadFunc` to the time of the whole analysis. A second solver with
  `maxCycle` smaller than or equal to the number of steps already done never
  ends; a `loadTable` skips the entries of the steps already done.
- **One time step for all solvers.** Every `NonlinearSolver` stores its
  `dtime` in the solver status when it is created, and all solvers are
  created at the start. The `dtime` of the last `NonlinearSolver` in the
  list is therefore used in all steps, also in those of the other solvers.
- **Load factor and prescribed displacements.** A `NonlinearSolver` sets the
  factor of the prescribed displacements to zero after each iteration and
  changes the load factor of the solver status. A
  [LinearSolver](LinearSolver.md) after it therefore solves with zero
  prescribed displacements and with the last load factor, and its solution
  replaces the displacements instead of adding to them.

### Convergence and termination

`MultiSolver` has no convergence check of its own. The analysis ends when the
last solver of the list ends it. A solver that stops with an error (for
example a `NonlinearSolver` that does not converge) stops the whole analysis.

### Output

`MultiSolver` writes nothing itself. The log shows the header of the solver
that performs the step, with its type (for example `LinearSolver`), not the
name of its block.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"MultiSolver"`. |
| `solvers` | Names of the solver blocks, in the order in which they run. | Array | Required. |

### Solver blocks

Every name in `solvers` is the name of a block inside the `solver` block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type of this block, for example `"LinearSolver"` or `"NonlinearSolver"`. | String | Required. An unknown type stops the analysis with a `ModuleNotFoundError`. |
| ... | The parameters of that solver. | | See the page of the solver. |

A `MultiSolver` cannot be one of the solver blocks of another `MultiSolver`:
the solvers of the inner one do not find their blocks and run with their
default parameters.

## Examples

### Example 1: two linear solves

From
[`examples/solver/multisolver/multisolver_test01.pro`](../../examples/solver/multisolver/multisolver_test01.pro),
the patch test of Section 2.6 of the book (see
[LinearSolver](LinearSolver.md)) solved twice:

```text
solver =
{
  type = "MultiSolver";

  solvers = ["linear","also"];

  linear =
  {
    type = "LinearSolver";
  };

  also =
  {
    type = "LinearSolver";
  };
};
```

The analysis has two steps; the second gives the same displacements as the
first, and the output modules write both (for example two VTU files).

### Example 2: loading and unloading

This is an illustration; no example file combines two non-linear solvers.
The first solver loads the patch test of Example 1 in five steps to
$\lambda = 5$; the second one unloads it to $\lambda = 0$:

```text
solver =
{
  type = "MultiSolver";

  solvers = ["loading","unloading"];

  loading =
  {
    type     = "NonlinearSolver";
    maxCycle = 5;
  };

  unloading =
  {
    type     = "NonlinearSolver";
    maxCycle = 10;
    loadFunc = "10.0-t";
  };
};
```

Because the step number and the time continue, the second solver starts at
step 6 and $t = 6$, with $\lambda = 10 - 6 = 4$, and ends at step 10 (its
`maxCycle`), with $\lambda = 0$. Its `maxCycle` is the last step of the
whole analysis, not the number of its own steps.

## Developer notes

### Source and classes

- Source: `pyfem/solvers/MultiSolver.py`, class
  {py:class}`pyfem.solvers.MultiSolver.MultiSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- The solver block itself is selected by
  {py:class}`pyfem.solvers.Solver.Solver`; see the
  [developer notes of NonlinearSolver](#nonlinearsolver-developer-notes).

### Creating the solvers

For every name in `self.solvers`, the constructor reads the `type` of the
block `self.myProps.<name>`, sets `props.currentModule = "solver.<name>"`,
imports the class with `exec` and creates it with
`eval( type + "( props , globdat )" )`. `BaseModule.__init__` of the
sub-solver uses `props.currentModule` to read its parameters from
`props.solver.<name>`; this path has always two levels, which is why the
blocks must be direct children of the `solver` block. `props.currentModule`
is not reset afterwards. Errors in a type name are not caught, unlike in
`Solver`.

The solvers are kept in `self.solverList`; `self.iSlv` is the index of the
current one.

### Switching solvers

`run` calls `self.solverList[self.iSlv].run( props , globdat )`. When
`globdat.active` is `False` afterwards and `self.iSlv` is not the last index,
it increases `self.iSlv` and sets `globdat.active = True`. Nothing else is
reset: `globdat.solverStatus` (step number, time, `dtime`, `lam`), the
constraint factors in `globdat.dofs` and `globdat.lam` keep the values of
the previous solver, and the constructors of all solvers have already run
(a `NonlinearSolver` constructor sets `globdat.lam = 0.0` and
`globdat.solverStatus.dtime`). A solver that should start from a clean
status, or that should count its own steps, has to do this itself.

## See also

- [LinearSolver](LinearSolver.md) and [NonlinearSolver](NonlinearSolver.md):
  the solvers most often combined.
- [StaggeredSolver](StaggeredSolver.md): solves coupled fields one after
  the other within each step.
- [Modules](../modules.md): all solvers.
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

The book does not treat the combination of solvers. The references of the
combined solvers are on their pages:

- Sections 2.4–2.5, pp. 41–53: incremental-iterative analysis, load and
  displacement control ([NonlinearSolver](NonlinearSolver.md)).
- Section 2.6, pp. 53–62: a linear code with displacement control
  ([LinearSolver](LinearSolver.md)).
