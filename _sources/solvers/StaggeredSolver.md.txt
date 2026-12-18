# StaggeredSolver

`StaggeredSolver` solves a coupled problem in a staggered way: in every step
it first solves for one group of degree-of-freedom types (sub-solver
`solver1`) while all other degrees of freedom are kept fixed, and then for a
second group (sub-solver `solver2`), starting from the updated state. Each
sub-solve is either a single linear solve or a Newton–Raphson iteration. The
two fields are not iterated to mutual convergence: each step makes exactly
one pass.

The solver is used for the [`PhaseField`](../elements/phasefield.md)
element, where the phase field (`phase`) and the displacements (`u`, `v`)
are solved one after the other. To solve all degrees of freedom together,
use [`NonlinearSolver`](NonlinearSolver.md); to run complete solvers one
after the other, use [`MultiSolver`](MultiSolver.md).

```{warning}
In the current code, the increment of every prescribed displacement is
applied in **both** sub-solves of a step, so prescribed values grow twice as
fast as `loadFunc` prescribes. See
[Prescribed values](#staggeredsolver-prescribed).
```

## Theory

Consider a discretised problem with two fields, with the nodal unknowns
split as $\mathbf{a} = [\mathbf{a}_1 ,\ \mathbf{a}_2]$ and the residual
$\mathbf{r} = \mathbf{f}_{\mathrm{ext}} - \mathbf{f}_{\mathrm{int}}
(\mathbf{a}_1 , \mathbf{a}_2)$. A monolithic Newton–Raphson method (Section
2.4, pp. 41–50, of *Non-Linear Finite Element Analysis of Solids and
Structures* (de Borst, Crisfield, Remmers and Verhoosel, 2nd edition, 2012))
solves for both fields with the full tangent matrix

```{math}
\mathbf{K} =
\begin{bmatrix}
\mathbf{K}_{11} & \mathbf{K}_{12} \\
\mathbf{K}_{21} & \mathbf{K}_{22}
\end{bmatrix} .
```

A staggered scheme ignores the coupling blocks $\mathbf{K}_{12}$ and
$\mathbf{K}_{21}$ and solves the two fields one after the other. In step
$n+1$, starting from the converged state $(\mathbf{a}_1^n ,
\mathbf{a}_2^n)$:

1. solve $\mathbf{r}_1(\mathbf{a}_1 , \mathbf{a}_2^n) = \mathbf{0}$ for
   $\mathbf{a}_1^{n+1}$ with $\mathbf{a}_2 = \mathbf{a}_2^n$ fixed, using
   only $\mathbf{K}_{11}$:

   ```{math}
   \mathbf{K}_{11}\,\delta\mathbf{a}_1 = \mathbf{r}_1 ,
   \qquad
   \mathbf{a}_1 \leftarrow \mathbf{a}_1 + \delta\mathbf{a}_1 ;
   ```

2. solve $\mathbf{r}_2(\mathbf{a}_1^{n+1} , \mathbf{a}_2) = \mathbf{0}$ for
   $\mathbf{a}_2^{n+1}$ with the new $\mathbf{a}_1^{n+1}$ fixed, using only
   $\mathbf{K}_{22}$.

Each sub-problem is smaller than the coupled problem. The price is that the
step ends with a residual in $\mathbf{r}_1$, because $\mathbf{a}_2$
changed after $\mathbf{a}_1$ was computed; this error is controlled only
by the step size.

% TODO literature reference: the code does not name a source for the
% staggered scheme.

## Implementation

The two fields are defined by degree-of-freedom types, not by node sets: a
sub-solver with `dofTypes = ["phase"]` solves for all `phase` degrees of
freedom of the mesh. At construction, each sub-solver gets a copy of the
constraints of the mesh file in which all degrees of freedom of the *other*
types are fixed; the solve in a sub-solver is therefore the solve of the full
tangent matrix restricted to the rows and columns of its own types.

### Algorithm

In every step (cycle):

1. The step number and the time are increased: $t \leftarrow t +
   \Delta t$, with $\Delta t$ = `dtime`.
2. For `solver1` and then `solver2`:
   1. Assemble the tangent stiffness matrix $\mathbf{K}$, the internal force
      $\mathbf{f}_{\mathrm{int}}$ and the external force
      $\mathbf{f}_{\mathrm{ext}}$ of the current state.
   2. Set the prescribed values to the increment $\lambda(t) -
      \lambda(t - \Delta t)$ of the load function (and of each load case,
      for its own node table).
   3. Solve $\mathbf{K}\,\Delta\mathbf{a} = \mathbf{f}_{\mathrm{ext}} -
      \mathbf{f}_{\mathrm{int}}$ for the degrees of freedom of the
      sub-solver, with the prescribed increments, and add
      $\Delta\mathbf{a}$ to the state.
   4. Only when the sub-solver `type` is `"Nonlinear"`: Newton–Raphson
      iterations. Each iteration assembles $\mathbf{K}$ and
      $\mathbf{f}_{\mathrm{int}}$ at the current state, solves with zero
      prescribed increments, and updates the state, until the convergence
      criterion below is met.
3. Assemble the internal force of the final state (stored for output),
   call the `commit` method of the elements and commit the material
   history.

### Convergence and termination

- **Sub-solver of type `"Linear"`** (or any other value than
  `"Nonlinear"`): one solve, no convergence check.
- **Sub-solver of type `"Nonlinear"`**: the error of an iteration is the
  Euclidean norm of $\mathbf{f}_{\mathrm{ext}} - \mathbf{f}_{\mathrm{int}}$
  over the free degrees of freedom of the sub-solver, where
  $\mathbf{f}_{\mathrm{int}}$ is the internal force *before* the correction
  of that iteration. It is an absolute norm, not scaled by the external
  force. The iterations stop when the error is at most `tol`; the state then
  already includes one more correction. When the iteration counter reaches
  `iterMax`, the analysis stops with
  `RuntimeError: Newton-Raphson iterations did not converge!`, also when
  the error of that last iteration is below `tol`.
- **Coupling**: there is no check of the residual of the other field.
- **End of the analysis**: after step `maxCycle`. There is no other
  criterion; `maxCycle` has no useful default (see
  [Parameters](#staggeredsolver-parameters)).

(staggeredsolver-prescribed)=
### Loads and prescribed values

- **Prescribed values** from the `<NodeConstraints>` tables of the mesh file
  are applied incrementally: in a step, the increment is the prescribed
  value times $\lambda(t) - \lambda(t-\Delta t)$, with $\lambda$ =
  `loadFunc`. A load case (see [Load cases](#staggeredsolver-loadcases))
  replaces this factor for the dofs of its node table.
- Each sub-solver has its own copy of all prescribed values, also of the
  degrees of freedom of the other field. The increment is therefore applied
  in **both** sub-solves of a step: a prescribed value grows by twice the
  intended increment per step. In
  [`PhaseFieldPatch4.pro`](../../examples/elements/phasefield/PhaseFieldPatch4.pro)
  (`v = 0.001` on the top nodes, `loadFunc = "t"`), $v$ of nodes 2 and 3
  is 0.002 after step 1 and 0.1 after step 50, instead of 0.001 and 0.05; in
  [`Dogbone9new.pro`](../../examples/elements/phasefield/dogbone/Dogbone9new.pro)
  (`loadFunc = "0.25*t"` on `u = 0.001`) it is 0.0005 per step instead of
  0.00025. In the first sub-solve (the phase field in all examples), the
  prescribed nodes move while all other displacements are fixed, so the
  next assembly sees distorted elements at the boundary.
- **Nodal forces** of the `<ExternalForces>` table are **not** scaled by
  `loadFunc`: the solver does not set the load factor, so they act with
  their full value from the first step on. Element loads that use the load
  factor (for example [`DistributedLoad`](../elements/distributedload.md))
  are likewise applied with factor 1.

### Output

- **Log**: per step a header `StaggeredSolver  step: <n>`, the name of each
  sub-solver, and for `"Nonlinear"` sub-solvers the error of each
  iteration.
- **Data**: the state vector `globdat.state` and the internal force
  `globdat.fint` of the final state; they are written by the output modules,
  for example [`MeshWriter`](../io/MeshWriter.md) with
  `extraFields = "phase"` for the phase field.

(staggeredsolver-parameters)=
## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"StaggeredSolver"`. |
| `solver1` | First sub-solver. | Block | Required; see [Sub-solver blocks](#staggeredsolver-subsolver). |
| `solver2` | Second sub-solver, solved after `solver1`. | Block | Required; see [Sub-solver blocks](#staggeredsolver-subsolver). |
| `maxCycle` | Number of steps. | Integer | Optional in the code, but in practice required: the default is `sys.maxsize`, so without `maxCycle` the analysis does not stop by itself. |
| `dtime` | Time increment per step. | Float | Optional; default 1.0. |
| `loadFunc` | Load factor $\lambda$ as a function of the time `t`, for the prescribed values. | Expression | Optional; default `"t"`. A Python expression in `t`; NumPy is available as `np`. |
| `loadCases` | Names of load-case blocks in the solver block. | Array | Optional; default `[]`. See [Load cases](#staggeredsolver-loadcases). |
| `tol` | Tolerance on the absolute residual norm of a `"Nonlinear"` sub-solver. | Float | Optional; default 1.0e-3. |
| `iterMax` | Maximum number of Newton–Raphson iterations per `"Nonlinear"` sub-solve. | Integer | Optional; default 10. |

The key `maxLam` is set to a default (1.0e20) but not used; the solver does
not stop on the load factor.

(staggeredsolver-subsolver)=
### Sub-solver blocks

The blocks `solver1` and `solver2` are not solver modules: their `type` is
read only by `StaggeredSolver`.

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `name` | Name of the sub-solver, printed in the log. | String | Required. The name `"dummy"` makes a `"Nonlinear"` sub-solver stop after one Newton–Raphson iteration (when `tol` > 1.0e-8). |
| `type` | `"Nonlinear"` for Newton–Raphson iterations; any other value (the examples use `"Linear"`) for a single linear solve. | String | Required. |
| `dofTypes` | Degree-of-freedom types solved by this sub-solver, for example `["phase"]` or `["u","v"]`. | Array | Required. All other types are fixed during this sub-solve. |

The code does not check the lists: a type that is in both lists is solved
twice, and a type that is in neither list is never solved (it keeps its
prescribed values). In 3D, the displacement sub-solver needs
`["u","v","w"]`.

(staggeredsolver-loadcases)=
### Load cases

Each name in `loadCases` refers to a block in the solver block:

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `nodeTable` | Name of a `<NodeConstraints name = "...">` table in the mesh file. | String | Required. |
| `loadFunc` | Load factor of the prescribed values of this table, as a function of `t`. | Expression | Required. Replaces the main `loadFunc` for this table. |

## Examples

### Example 1: patch test with linear sub-solvers

[`examples/elements/phasefield/PhaseFieldPatch4.pro`](../../examples/elements/phasefield/PhaseFieldPatch4.pro)
pulls a single [`PhaseField`](../elements/phasefield.md) element in the
$y$-direction (`v = 0.001` on the top nodes in the mesh file). Each step
makes one linear solve for the phase field and then one for the
displacements:

```text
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

outputModules = ["vtk","output"];

vtk =
{
  type = "MeshWriter";

  extraFields = "phase";
};
```

Because the prescribed increment is applied in both sub-solves (see
[Prescribed values](#staggeredsolver-prescribed)), the top nodes are at
$v = 0.1$ after the 50 steps.

### Example 2: Newton–Raphson iterations per field

[`examples/elements/phasefield/dogbone/Dogbone9.pro`](../../examples/elements/phasefield/dogbone/Dogbone9.pro)
solves a strip of four-node elements with `"Nonlinear"` sub-solvers, with
the default `tol` and `iterMax`:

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

The log shows the error of each iteration, for example in step 1:

```text
    Solver.................... : PhaseField
      Newton-Raphson........... : L2-norm residual
      Iteration    1 ........... : 1.3462e+00
      Iteration    2 ........... : 2.2312e-16
    Solver.................... : Displacement
      Newton-Raphson........... : L2-norm residual
      Iteration    1 ........... : 8.0799e-13
```

### Example 3: a load case

[`examples/elements/phasefield/dogbone/Dogbone9new.pro`](../../examples/elements/phasefield/dogbone/Dogbone9new.pro)
prescribes the horizontal displacement of the right end in a separate node
table `nodes1` of the mesh file `Dogbone9new.dat`, with its own load
function:

```text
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

  maxCycle = 4;
  dtime = 1.0;

  loadCases = ["loadCase1"];

  loadCase1 =
  {
    nodeTable = "nodes1";
    loadFunc  = "0.25*t";
  };
};
```

with, in the mesh file:

```text
<NodeConstraints name = "nodes1" >
 u[10] = 0.001;
 u[20] = 0.001;
</NodeConstraints>
```

### Additional examples

No other input files use `StaggeredSolver`.
[`examples/elements/phasefield/dogbone/dogbone3D.pro`](../../examples/elements/phasefield/dogbone/dogbone3D.pro)
contains `solver1` and `solver2` blocks, but uses `NonlinearSolver`, which
ignores them.

## Developer notes

### Source and classes

- Source: `pyfem/solvers/StaggeredSolver.py`, class
  {py:class}`pyfem.solvers.StaggeredSolver.StaggeredSolver`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Helpers: `assembleTangentStiffness`, `assembleExternalForce`,
  `assembleInternalForce` and `commit` from `pyfem/fem/Assembly.py`;
  `DofSpace.copyConstrainer`, `DofSpace.solve` and `DofSpace.norm` from
  `pyfem/fem/DofSpace.py`; {py:class}`pyfem.fem.Constrainer.Constrainer`.

### Sub-solver constraints

The constructor creates one constrainer per sub-solver:

```python
dofsToRemove = [e for e in globdat.dofs.dofTypes if e not in self.solver1.dofTypes ]
self.solver1.cons = globdat.dofs.copyConstrainer(dofsToRemove)
```

`copyConstrainer` deep-copies the main constrainer `globdat.dofs.cons` and
adds a zero constraint for every dof of the removed types, in every label
(node table). A dof that is already prescribed in a label keeps its value,
because `Constrainer.addConstraint` *adds* the new value (0.0) to the
existing one. This is why each sub-solver keeps all prescribed values of the
mesh file and applies them (see
[Prescribed values](#staggeredsolver-prescribed)). The constrainers are
stored as attributes `cons` on the `solver1` and `solver2` property blocks,
and the blocks are collected in `self.solvers`, which `run` loops over.

### globdat

| Attribute | Use |
| --- | --- |
| `globdat.dofs` | Constrainers, `solve`, `norm`; `setConstrainFactor` is called on the sub-solver constrainers, not on `globdat.dofs.cons`. |
| `globdat.state` | Updated in place after every solve. |
| `globdat.Dstate` | Not changed: it keeps its initial value (zero). Materials that use the strain increment (`deformation.dstrain`) therefore get a zero increment. |
| `globdat.fint` | Set at the end of the step by `assembleInternalForce`. |
| `globdat.fhat` | Read through `assembleExternalForce`, multiplied by `solverStatus.lam`, which this solver never sets (initial value 1.0). |
| `globdat.solverStatus` | `increaseStep` (cycle, time), `iiter`; `dtime` is set in the constructor. `lam` is not set. |
| `globdat.lam`, `globdat.dlam` | Not set. |
| `globdat.active` | Set to `False` after step `maxCycle`. |

### Order of assembly calls

Per step: for each sub-solver `assembleTangentStiffness`,
`assembleExternalForce`, a solve, and for `"Nonlinear"` sub-solvers one
`assembleTangentStiffness` and one solve per iteration; then
`assembleInternalForce`, `commit` (the `commit` method of the elements, for
example the history field of `PhaseField`) and
`globdat.elements.commitHistory()` (the material history).

### Pitfalls

- Prescribed values are applied in both sub-solves (above). A fix would set
  the factor of the prescribed dofs of the *other* types to zero in each
  sub-solver.
- The scaling of the error by the initial residual is never used because of
  the threshold:

  ```python
  elif norm < 1.0e16:
    error = globdat.dofs.norm( fext-fint, solver.cons )
  else:
    error = globdat.dofs.norm( fext-fint ) / norm
  ```

  `NonlinearSolver` uses `1.0e-16` at this place; here the absolute norm is
  always used.
- `self.fext` and `maxLam` are set but not used.
- The `iterMax` check comes after the error is computed, so the solver
  stops with an error when convergence is reached exactly in iteration
  `iterMax`.

### Deriving from the solver

`run` loops over `self.solvers`, so a derived class can append more
sub-solver blocks (each with a `cons`, `name`, `type` and `dofTypes`) in its
constructor to stagger more than two fields. A loop over the sub-solvers
until both residuals are small (an iterated staggered scheme) would replace
the single pass in `run`. See [developing solvers](../develop/solvers_dev.md)
for the general procedure.

## See also

- [`PhaseField`](../elements/phasefield.md): the element solved with this
  solver.
- [`NonlinearSolver`](NonlinearSolver.md): monolithic Newton–Raphson
  solver.
- [`MultiSolver`](MultiSolver.md): runs several solvers one after the
  other.
- [`MeshWriter`](../io/MeshWriter.md): writes the phase field with
  `extraFields`.
- [Modules](../modules.md).
- [Developing solvers](../develop/solvers_dev.md).

### Textbook

- Section 2.4, pp. 41–50: incremental-iterative analysis and the
  Newton–Raphson method used in each sub-solve.
