# NonlinearSolver

`NonlinearSolver` is the standard solver for quasi-static non-linear
analyses. It applies the load in a number of steps (cycles) and finds
equilibrium in every step with the full Newton–Raphson method. The load
factor $\lambda$ of a step follows from a function of time (`loadFunc`) or
from a table (`loadTable`); it scales both the external forces and the
prescribed displacements, so the solver can be used under load control and
under displacement control. It is the solver to use for non-linear material
models (plasticity, damage, visco-elasticity, ...), for geometrically
non-linear elements and for time-dependent problems.

The load factor is prescribed, so under load control the solver cannot pass
a limit point of the load. For snap-through or snap-back behaviour, use
[RiksSolver](RiksSolver.md) or
[DissipatedEnergySolver](DissipatedEnergySolver.md); for a linear analysis,
[LinearSolver](LinearSolver.md) needs only one solve.

This page also describes how PyFEM selects a solver from the input file and
how loads and prescribed displacements are applied in a step; the other
solver pages refer to it.

## Theory

The incremental-iterative solution of the non-linear equilibrium equations is
described in Section 2.4 (pp. 41–50) of *Non-Linear Finite Element Analysis
of Solids and Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd
edition, 2012). Section 2.5 (pp. 50–53) of the book compares load control and
displacement control, and Section 4.5 (pp. 134–138) treats load stepping and
convergence criteria.

### Load factor

The external force vector is a reference vector $\hat{\mathbf{f}}$ scaled by
the load factor $\lambda$:

```{math}
\mathbf{f}_{\mathrm{ext}} = \lambda\,\hat{\mathbf{f}} .
```

The analysis is divided into steps $n = 1, 2, \ldots$ at the times
$t_n = t_{n-1} + \Delta t$, with $t_0 = 0$ and the time increment
$\Delta t$ = `dtime`. The load factor of step $n$ is

```{math}
\lambda_n = f(t_n)
\qquad \text{or} \qquad
\lambda_n = \Lambda_n ,
```

where $f$ is the expression `loadFunc` and $\Lambda_n$ is the $n$-th entry of
`loadTable`. The increment of the load factor in step $n$ is
$\Delta\lambda_n = \lambda_n - \lambda_{n-1}$, with $\lambda_{n-1} =
f(t_{n-1})$ for `loadFunc` and $\Lambda_0 = 0$ for `loadTable`.

### Newton–Raphson iterations

At the start of step $n$, the nodal displacements $\mathbf{a}^{(n-1)}$ are in
equilibrium with $\lambda_{n-1}\hat{\mathbf{f}}$. The solver looks for the
increment $\Delta\mathbf{a}$ such that the internal force vector balances the
new external force vector. In iteration $j$ it solves

```{math}
\mathbf{K}_{j-1}\,\mathrm{d}\mathbf{a}_j =
\lambda_n \hat{\mathbf{f}} - \mathbf{f}_{\mathrm{int},j-1} ,
\qquad
\Delta\mathbf{a}_j = \Delta\mathbf{a}_{j-1} + \mathrm{d}\mathbf{a}_j ,
\qquad
\mathbf{a}_j = \mathbf{a}^{(n-1)} + \Delta\mathbf{a}_j ,
```

with $\Delta\mathbf{a}_0 = \mathbf{0}$, and with the tangent stiffness
matrix $\mathbf{K}_{j-1}$ and the internal force vector
$\mathbf{f}_{\mathrm{int},j-1}$ evaluated at $\mathbf{a}_{j-1}$. The tangent
stiffness matrix is assembled again in every iteration (full
Newton–Raphson); there is no modified Newton–Raphson, line search or
quasi-Newton option.

### Prescribed displacements

A prescribed displacement is given as a reference value $\hat{u}$ and is
scaled by the load factor in the same way as the forces. In the first
iteration of step $n$ the increment of a prescribed degree of freedom is
$\mathrm{d}a_1 = \Delta\lambda_n\,\hat{u}$; in all following iterations it
is zero. The system of equations is solved for the free degrees of freedom
only:

```{math}
\mathbf{K}_{\mathrm{ff}}\,\mathrm{d}\mathbf{a}_{\mathrm{f}} =
\mathbf{r}_{\mathrm{f}} - \mathbf{K}_{\mathrm{fp}}\,\mathrm{d}\mathbf{a}_{\mathrm{p}} ,
```

where the subscripts f and p denote the free and the prescribed degrees of
freedom and $\mathbf{r}$ is the right-hand side of the iteration above. When
all loads are prescribed displacements, $\hat{\mathbf{f}} = \mathbf{0}$ and
the analysis is displacement controlled (Section 2.5 of the book).

(nonlinearsolver-convergence-theory)=
### Convergence criterion

The residual is $\mathbf{r}_j = \lambda_n\hat{\mathbf{f}} -
\mathbf{f}_{\mathrm{int},j}$. Its Euclidean norm is taken over the free
degrees of freedom only, so the reaction forces at prescribed degrees of
freedom do not count. The step has converged when

```{math}
\frac{\| \mathbf{r}_j \|}{\| \lambda_n \hat{\mathbf{f}} \|} < \epsilon
\qquad \text{or, when } \| \lambda_n \hat{\mathbf{f}} \| < 10^{-16},
\qquad
\| \mathbf{r}_j \| < \epsilon ,
```

with $\epsilon$ = `tol`. Under displacement control the criterion is
therefore an absolute one, in force units.

## Implementation

(nonlinearsolver-selection)=
### Selecting a solver and the analysis loop

The solver is the block `solver` of the input file. Its `type` is the name of
a class in `pyfem/solvers/`: `type = "NonlinearSolver";` loads class
`NonlinearSolver` from `pyfem/solvers/NonlinearSolver.py`. All other keys of
the block become parameters of the solver. A `type` for which no module or
class exists stops the analysis with an `ImportError`.

PyFEM then repeats two actions as long as the analysis is active: the solver
performs one step (one call of `run`), and all output modules listed in
`outputModules` write their output for this step. A solver ends the analysis
by setting `globdat.active = False`; the output modules still write the last
step. [MultiSolver](MultiSolver.md) runs several solvers one after the other
in the same loop.

(nonlinearsolver-loads)=
### Loads and prescribed displacements

Loads and prescribed displacements are given in the mesh file (the file of
`input`). From
[`examples/ch03/NewtonRaphson.dat`](../../examples/ch03/NewtonRaphson.dat),
a beam clamped at nodes 0 and 11 with a vertical force on node 21:

```text
<NodeConstraints>
  u[0] = 0.;
  v[0] = 0.;
  u[11] = 0.;
  v[11] = 0.;
</NodeConstraints>

<ExternalForces>
  v[21] = 1000.;
</ExternalForces>
```

- **External forces.** A line `v[21] = 1000.;` in `<ExternalForces>` adds
  the value to the reference vector $\hat{\mathbf{f}}$ for the degree of
  freedom `v` of node 21. Only the first `<ExternalForces>` block of the
  file is read. In every step the external force vector is
  $\lambda_n\hat{\mathbf{f}}$ plus the contributions of elements that
  compute an external force themselves, such as
  [DistributedLoad](../elements/distributedload.md); these elements scale
  their load with the load factor themselves.
- **Prescribed displacements.** A line `u[0] = 0.;` in `<NodeConstraints>`
  prescribes the degree of freedom `u` of node 0. A non-zero value is a
  reference value $\hat{u}$: the displacement increment in step $n$ is
  $\Delta\lambda_n\hat{u}$, so the prescribed displacement after step $n$ is
  $(\lambda_n - \lambda_0)\,\hat{u}$. A node group defined in a
  `<NodeGroup>` block can be used instead of a node number, for example
  `u[clamped] = 0.0;`.
- **Named tables.** A mesh file can contain several `<NodeConstraints>`
  blocks. A block with a name, `<NodeConstraints name = "nodes1">`, forms a
  table of its own, which can follow a different load function (see
  [Load cases](#nonlinearsolver-load-cases)). Without load cases, all tables
  follow the main load factor.

The load factor itself comes from one of two sources:

- **`loadFunc`** (default `"t"`): an expression in the time `t`, evaluated as
  `lambda t : <loadFunc>`. Besides `t`, it may use `sin`, `cos` and `exp`,
  Python built-ins such as `abs`, `min` and `max`, and comparisons, which
  count as 0 or 1 (`t*(t<10)+10*(t>=10)` rises linearly and then stays at
  10). Other functions and constants, such as `sqrt` or `pi`, are not
  available and stop the analysis with a `NameError`. Write the expression
  between quotes; the input parser removes all spaces.
- **`loadTable`**: a list of load factors, one per step. When it is given,
  `loadFunc` and `loadCases` are not used.

With the defaults, `loadFunc = "t"` and `dtime = 1.0`, the load factor is the
step number: $\lambda_n = n$.

```{note}
External forces follow the load factor $\lambda_n$ itself, prescribed
displacements follow its increments. With a load function that is not zero
at $t = 0$ (for example `"1+t"`), the first step applies the force
$\lambda_1\hat{\mathbf{f}}$ but only the displacement
$(\lambda_1 - \lambda_0)\,\hat{u}$.
```

The time step `dtime` is also stored in the solver status
(`globdat.solverStatus.dtime`), where time-dependent material models (for
example [ViscoElasticity](../materials/ViscoElasticity.md)) and the thermal
elements read it.

(nonlinearsolver-load-cases)=
### Load cases

With `loadCases`, named `<NodeConstraints>` tables get a load function of
their own. Each name in `loadCases` refers to a block inside the solver block
with the name of the table (`nodeTable`) and its load function (`loadFunc`).
In every step the solver first sets the increment of all tables to the
increment of the main `loadFunc`, and then overwrites the increment of the
table of every load case with the increment of its own function. Load cases
act only on prescribed displacements: the external forces always follow the
main load factor. They are not used when `loadTable` is given, and a
`nodeTable` that does not exist in the mesh file is ignored without a
message.

### Algorithm

One call of `run` performs one step $n$:

1. Increase the step number by one and the time by `dtime`; set the
   iteration counter to zero and $\Delta\mathbf{a} = \mathbf{0}$.
2. Compute $\lambda_n$ and $\Delta\lambda_n$ (and those of the load cases),
   and set the prescribed displacement increments to
   $\Delta\lambda_n\hat{u}$.
3. Call the `prepare` action of the models (see the
   [models overview](../models/overview.md)).
4. Assemble $\mathbf{K}$ and $\mathbf{f}_{\mathrm{int}}$ at the converged
   state of the previous step, and the external force vector
   $\lambda_n\hat{\mathbf{f}}$ (plus element contributions).
5. Iterate:
   1. solve $\mathbf{K}\,\mathrm{d}\mathbf{a} = \mathbf{f}_{\mathrm{ext}}
      - \mathbf{f}_{\mathrm{int}}$, with the prescribed increments in the
      first iteration and zero prescribed increments afterwards;
   2. add $\mathrm{d}\mathbf{a}$ to $\Delta\mathbf{a}$ and $\mathbf{a}$;
   3. assemble $\mathbf{K}$ and $\mathbf{f}_{\mathrm{int}}$ at the new state;
   4. compute the error of the
      [convergence criterion](#nonlinearsolver-convergence) and write it to
      the log;
   5. stop with an error when the iteration counter has reached `iterMax`;
   6. repeat while the error is not smaller than `tol`.
6. Commit the history of the material models, set
   $\Delta\mathbf{a} = \mathbf{0}$, store $\mathbf{K}$ and
   $\mathbf{f}_{\mathrm{int}}$, and call the `commit` method of the elements
   and models.
7. End the analysis when the step number equals `maxCycle` or when
   $\lambda_n$ > `maxLam`.

(nonlinearsolver-convergence)=
### Convergence and termination

- **Convergence.** The criterion is the force norm of the
  [Theory](#nonlinearsolver-convergence-theory) section, with the tolerance
  `tol` (default $10^{-3}$). It is relative to the norm of the external force
  vector, or absolute when that norm is below $10^{-16}$, for example under
  displacement control.
- **No convergence.** When the iteration counter reaches `iterMax`, the
  solver raises `RuntimeError: Newton-Raphson iterations did not converge!`
  and the analysis stops; the step is not reduced. The test comes before the
  convergence check of the same iteration, so a step must converge in at
  most `iterMax` − 1 iterations: with `iterMax = 1` every analysis stops,
  even a linear one.
- **Termination.** After each converged step, the analysis ends when the
  step number equals `maxCycle` or when $\lambda_n$ > `maxLam`. The keys
  interact:

  | Keys given | Number of steps |
  | --- | --- |
  | none of `maxCycle`, `maxLam`, `loadTable` | 5 |
  | `maxCycle` | `maxCycle` |
  | `maxLam` | until the first step with $\lambda_n$ > `maxLam`; that step is still computed. If $\lambda$ never exceeds `maxLam`, the analysis does not end. |
  | `maxCycle` and `maxLam` | whichever is reached first |
  | `loadTable` | the length of the table; a given `maxCycle` is replaced, `maxLam` still applies |

  With the defaults and `maxLam = 3.0`, for example, the analysis stops after
  step 4, with $\lambda = 4$. The step number counts all steps of the
  analysis, also those of earlier solvers in a
  [MultiSolver](MultiSolver.md).

### Output

The solver writes no files; the output modules in `outputModules` write the
results after every converged step. The log contains, per step, a header
with the step number, one line per iteration with the error, and
`Converged`:

```text
    NonlinearSolver  step: 2
    ...
    Newton-Raphson............ : L2-norm residual
    Iteration    1 ........... : 2.3809e+02
    Iteration    2 ........... : 2.2790e+01
    ...
                                 Converged
```

With `logger = { level = "debug"; };` in the input file, the load factor
and its increment are also written (not when `loadTable` is used).

After each step, `globdat` contains the displacements (`state`), the
internal force vector (`fint`, which holds the reaction forces at the
prescribed degrees of freedom), the tangent stiffness matrix (`K`) and the
load factor (`lam`); these are available to output modules such as
[GraphWriter](../io/GraphWriter.md) (for example a column with
`type = "lam"`).

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"NonlinearSolver"`. |
| `tol` | Tolerance of the convergence criterion. | Float | Optional; default `1.0e-3`. |
| `iterMax` | Maximum number of iterations per step; reaching it stops the analysis. | Integer | Optional; default `10`. |
| `maxCycle` | Number of steps. | Integer | Optional; default 5 when neither `maxCycle` nor `maxLam` is given, otherwise no limit. Replaced by the length of `loadTable`. |
| `maxLam` | The analysis ends after the first step with $\lambda$ > `maxLam`. | Float | Optional; default `1.0e20` (no limit). |
| `dtime` | Time increment $\Delta t$ per step. | Float | Optional; default `1.0`. |
| `loadFunc` | Load factor as a function of the time `t`. | Expression | Optional; default `"t"`. Not used with `loadTable`. |
| `loadTable` | Load factor per step. | Array | Optional. Sets the number of steps. |
| `loadCases` | Names of the load case blocks. | Array | Optional; default `[]`. Not used with `loadTable`. See [Load case blocks](#nonlinearsolver-load-case-block). |

Any other key in the block is accepted and ignored. Several example files
contain keys that `NonlinearSolver` does not read, such as `fixedStep`,
`tmax` and `lam`; they have no effect.

(nonlinearsolver-load-case-block)=
### Load case blocks

Every name in `loadCases` is the name of a block inside the solver block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `nodeTable` | Name of a named `<NodeConstraints>` table in the mesh file. | String | Required. An unknown name is ignored. |
| `loadFunc` | Load factor of the table as a function of the time `t`. | Expression | Required; same rules as the main `loadFunc`. |

## Examples

### Example 1: load control

From [`examples/ch03/NewtonRaphson.pro`](../../examples/ch03/NewtonRaphson.pro),
a clamped beam of [FiniteStrainContinuum](../elements/finitestraincontinuum.md)
elements with a point load (the mesh file is shown in
[Loads and prescribed displacements](#nonlinearsolver-loads)):

```text
solver =
{
  type = "NonlinearSolver";

  maxCycle = 20;
};
```

With the default `loadFunc = "t"` and `dtime = 1.0`, step $n$ applies the
force $1000\,n$ on node 21, up to 20000 in step 20. The first step needs
nine iterations, close to the default `iterMax = 10`. The
[GraphWriter](../io/GraphWriter.md) block of the file writes the
displacement of node 21 against the load factor (`type = "lam"`).

### Example 2: displacement control

A cantilever beam loaded by a prescribed displacement; the header of the
file refers to Section 3.6 (pp. 103–105) of the book. From
[`examples/ch03/cantilever8PrescribedDisp.pro`](../../examples/ch03/cantilever8PrescribedDisp.pro):

```text
solver =
{
  type = "NonlinearSolver";

  fixedStep = true;
  maxCycle   = 10;
};
```

The mesh file
[`cantilever8PrescribedDisp.dat`](../../examples/ch03/cantilever8PrescribedDisp.dat)
prescribes the reference displacement of the loaded node and has no external
forces:

```text
<NodeConstraints>
 u[0]  = 0.0;
 v[0]  = 0.0;
 u[21] = 0.0;
 v[21] = 0.0;
 u[32] = 0.0;
 v[32] = 0.0;
 v[48] = 0.5;
</NodeConstraints>
```

In step $n$ node 48 moves to $v = 0.5\,n$. The external force vector is zero,
so the convergence criterion is absolute. The key `fixedStep` is not read by
the solver. The GraphWriter of the file writes the reaction force, the
column with `type = "fint"` at node 48.

### Example 3: load table for cyclic loading

From
[`examples/materials/plasticity/dogbone.pro`](../../examples/materials/plasticity/dogbone.pro),
a 3D dog-bone specimen with
[IsotropicKinematicHardening](../materials/isokinematichardening.md)
plasticity, loaded, unloaded and reloaded by a prescribed displacement
(`u[load_nodes1] = 0.15;` in the mesh file):

```text
solver =
{
  type = "NonlinearSolver";

  loadTable = [
  0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50,
  0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00,

  0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.60, 0.55, 0.50,
  0.45, 0.40, 0.35, 0.30, 0.25, 0.20, 0.15, 0.10, 0.05, 0.00,

  0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50,
  0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00
];
};
```

The table has 60 entries, so the analysis has 60 steps.

### Example 4: time-dependent load

For rate-dependent materials, `dtime` sets the time step and `loadFunc` the
load history. From
[`examples/materials/viscoelasticity/creep_test.pro`](../../examples/materials/viscoelasticity/creep_test.pro),
a creep test with [ViscoElasticity](../materials/ViscoElasticity.md):

```text
solver =
{
  type = "NonlinearSolver";

  maxCycle = 100;

  # Time stepping
  tmax = 50.0;
  dtime = 0.5;

  loadFunc = "t*(t<10)+10*(t>=10)";
};
```

The force rises linearly to 10 times the reference forces of the mesh file
at $t = 10$ and is then kept constant up to $t = 100 \times 0.5 = 50$. The
end time follows from `maxCycle` and `dtime`; the key `tmax` is not read.

### Example 5: load cases

This is an illustration; no example file uses load cases with
`NonlinearSolver`. It is the patch test of
[`examples/ch02/PatchTest4.pro`](../../examples/ch02/PatchTest4.pro) with the
prescribed displacements of the corner nodes moved to a named table:

```text
<NodeConstraints>
 u[0] = 0.0;
 v[0] = 0.0;
</NodeConstraints>

<NodeConstraints name = "corners">
 u[1]  = 2.4e-4;
 v[1]  = 1.2e-4;
 u[22] = 3.0e-4;
 v[22] = 2.4e-4;
 u[3]  = 6.0e-5;
 v[3]  = 1.2e-4;
</NodeConstraints>
```

```text
solver =
{
  type     = "NonlinearSolver";
  maxCycle = 3;

  loadCases = ["pull"];

  pull =
  {
    nodeTable = "corners";
    loadFunc  = "0.5*t";
  };
};
```

The main load factor is $\lambda_n = n$, but the displacements of the table
`corners` follow `0.5*t`: after step 3 node 22 has $u = 1.5 \times 3.0
\cdot 10^{-4}$. Without the load case the displacement would be twice as
large. The same mechanism is used by
[StaggeredSolver](StaggeredSolver.md) in
[`examples/elements/phasefield/dogbone/Dogbone9new.pro`](../../examples/elements/phasefield/dogbone/Dogbone9new.pro).

### Additional examples

- Book examples:
  [`examples/ch03/cantilever8.pro`](../../examples/ch03/cantilever8.pro)
  (Section 3.6 of the book, load control),
  [`examples/ch03/NewtonRaphson3D.pro`](../../examples/ch03/NewtonRaphson3D.pro).
- Load tables:
  [`examples/materials/viscoelasticity/strain_step.pro`](../../examples/materials/viscoelasticity/strain_step.pro)
  (a constant table: the load is applied in the first step and then held),
  [`examples/materials/viscoplasticity/bar_tension_dispcontrol.pro`](../../examples/materials/viscoplasticity/bar_tension_dispcontrol.pro),
  [`examples/materials/viscoplasticity/bar_tension_forcecontrol.pro`](../../examples/materials/viscoplasticity/bar_tension_forcecontrol.pro),
  [`examples/materials/micromodel/macro_bending.pro`](../../examples/materials/micromodel/macro_bending.pro).
- Time stepping with `dtime`:
  [`examples/materials/crystal/simple_tension.pro`](../../examples/materials/crystal/simple_tension.pro),
  [`examples/contact/contact_test.pro`](../../examples/contact/contact_test.pro),
  [`examples/elements/thermal/thermal_test01.pro`](../../examples/elements/thermal/thermal_test01.pro).
- Structural elements:
  [`examples/elements/beam/beam3D/cantilever_bending.pro`](../../examples/elements/beam/beam3D/cantilever_bending.pro),
  [`examples/elements/reissnermindlin/curved_cantilever.pro`](../../examples/elements/reissnermindlin/curved_cantilever.pro),
  [`examples/elements/sls/sls_cantilever01.pro`](../../examples/elements/sls/sls_cantilever01.pro).
- Interface elements with a prescribed displacement:
  [`examples/ch13/PeelTest60pres.pro`](../../examples/ch13/PeelTest60pres.pro).

(nonlinearsolver-developer-notes)=
## Developer notes

### Source and classes

- Source: `pyfem/solvers/NonlinearSolver.py`, class
  {py:class}`pyfem.solvers.NonlinearSolver.NonlinearSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Solver selection: {py:class}`pyfem.solvers.Solver.Solver` in
  `pyfem/solvers/Solver.py`.
- Constraints: {py:class}`pyfem.fem.Constrainer.Constrainer` in
  `pyfem/fem/Constrainer.py`, created by
  {py:class}`pyfem.fem.DofSpace.DofSpace` (`globdat.dofs`).
- Assembly: `prepare`, `assembleTangentStiffness`, `assembleExternalForce`
  and `commit` in `pyfem/fem/Assembly.py`.

### Solver selection

`Solver.__init__` reads `props.solver.type`, imports
`pyfem.solvers.<type>` with `importlib.import_module`, takes the class of the
same name from it, sets `props.currentModule = "solver"` and creates the
solver as `SolverClass( props , globdat )`. `BaseModule.__init__` uses
`props.currentModule` to find the input block and copies every key of it to
an attribute. Defaults are therefore set *before* the call of
`BaseModule.__init__`:

```python
self.tol      = 1.0e-3
self.iterMax  = 10
self.maxCycle = sys.maxsize
...
BaseModule.__init__( self , props )

if self.maxLam > 1.0e19 and self.maxCycle == sys.maxsize:
  self.maxCycle = 5
```

The analysis loop is in `main` of `pyfem/core/cli.py` (and in
`pyfem/core/api.py`):

```python
while globdat.active:
  solver.run( props , globdat )
  output.run( props , globdat )
```

### Load factor and constraints

- The constructor turns `loadFunc` into a function with
  `eval( "lambda t : " + str(self.loadFunc) )`. The expression is evaluated
  in the namespace of `NonlinearSolver.py`, which is why `sin`, `cos` and
  `exp` (imported from `math`) are available and `pi` is not. The function of
  a load case is created anew in every step.
- With `loadTable`, the constructor prepends a zero, so that
  `self.loadTable[cycle]` is the load factor of step `cycle` and
  `self.loadTable[cycle-1]` that of the previous step.
- `setLoadAndConstraints` sets `globdat.lam`, `globdat.dlam` and
  `globdat.solverStatus.lam`, and calls
  `globdat.dofs.setConstrainFactor( dlam )` for all tables, then
  `setConstrainFactor( dlam , loadProps.nodeTable )` per load case. It is
  called twice per step, before and after the first assembly, with the same
  result.
- `assembleExternalForce` returns the element contributions plus
  `globdat.fhat * globdat.solverStatus.lam`; `globdat.fhat` is filled from
  `<ExternalForces>` by `GlobalData.readFromFile`.
- `DofSpace.readFromFile` reads every `<NodeConstraints>` block into a
  `Constrainer`. Each table has a label (its `name`, or `"None"` for a table
  without a name) with the lists `constrainedDofs[label]` and
  `constrainedVals[label]` and the factor `constrainedFac[label]` (initially
  1.0). `flush` builds the sparse matrix $\mathbf{C}$ (`cons.C`) that maps the
  free degrees of freedom to all degrees of freedom.
- `DofSpace.solve( K , r )` computes the prescribed part
  $\mathbf{a}_\mathrm{p}$ = factor × value, solves
  $\mathbf{C}^\mathrm{T}\mathbf{K}\mathbf{C}\,\mathbf{x} =
  \mathbf{C}^\mathrm{T}( \mathbf{r} - \mathbf{K}\mathbf{a}_\mathrm{p} )$
  with `scipy.sparse.linalg.spsolve` and returns
  $\mathbf{C}\mathbf{x} + \mathbf{a}_\mathrm{p}$.
  `DofSpace.norm( r )` returns the norm of $\mathbf{C}^\mathrm{T}\mathbf{r}$.
- After the first iteration, `run` calls `setConstrainFactor( 0.0 )`, so the
  prescribed degrees of freedom do not change in later iterations. The
  factor stays zero after the step.

### Data in globdat

| Attribute | Read | Written |
| --- | --- | --- |
| `solverStatus` | `cycle`, `time`, `dtime` | `increaseStep()` (cycle, time, iiter), `iiter`, `lam`; `dtime` in the constructor |
| `state`, `Dstate` | yes | updated in place; `Dstate` is set to zero after convergence |
| `fhat` | through `assembleExternalForce` | |
| `lam`, `dlam` | | per step; `lam` is set to 0.0 in the constructor |
| `K`, `fint` | | after convergence |
| `active` | | `False` at the end |

Because `Dstate` is zero when the output modules run, they cannot use it to
see the increment of the step.

### Order of calls

Per step: `solverStatus.increaseStep`, `setLoadAndConstraints`, `prepare`
(models), `assembleTangentStiffness`, `setLoadAndConstraints`,
`assembleExternalForce`; per iteration `dofs.solve` and
`assembleTangentStiffness`; after convergence
`globdat.elements.commitHistory`, `commit` (elements and models). The
material history is committed before the `commit` hooks of the elements and
models are called.

### Combining and deriving

- [MultiSolver](MultiSolver.md) can run a `NonlinearSolver` before or after
  other solvers; see its page for the consequences of the shared step
  counter.
- [StaggeredSolver](StaggeredSolver.md) and
  [ReducedOrderSolver](ReducedOrderSolver.md) have their own copies of the
  load factor and load case logic; they do not derive from this class.
- A derived solver can reuse `setLoadAndConstraints` and override `run`. See
  [developing solvers](../develop/solvers_dev.md) for the general procedure;
  the pseudo-code of `NonlinearSolver` in that guide does not follow the
  code in all details (for example the termination test).

## See also

- [LinearSolver](LinearSolver.md): one linear solve.
- [MultiSolver](MultiSolver.md): several solvers in sequence.
- [RiksSolver](RiksSolver.md) and
  [DissipatedEnergySolver](DissipatedEnergySolver.md): path-following
  solvers.
- [StaggeredSolver](StaggeredSolver.md): staggered solution of coupled
  fields.
- [GraphWriter](../io/GraphWriter.md): load–displacement curves.
- [Modules](../modules.md): all solvers.
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 2.4, pp. 41–50: incremental-iterative analysis, Newton–Raphson
  method.
- Section 2.5, pp. 50–53: load control and displacement control.
- Section 3.6, pp. 103–105: the cantilever examples `cantilever8.pro` and
  `cantilever8PrescribedDisp.pro`.
- Section 4.5, pp. 134–138: load stepping and convergence criteria.
