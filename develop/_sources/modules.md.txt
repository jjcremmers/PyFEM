# Modules

PyFEM modules run an analysis and exchange model and results data with files.
They are configured in the `.pro` input file and combined into a complete
analysis: a solver advances the solution, the input reader reads the model,
and output writers store the results for post-processing. The pages in this
chapter describe each solver and input/output module, the keys it reads, and
how it is implemented.

(modules-solvers)=
## Solvers

A solver is selected with the block `solver = { type = "..."; ... };` in the
`.pro` file; see [NonlinearSolver](#nonlinearsolver-selection) for how the
solver is selected and how loads and prescribed displacements are applied in
each step.

| Solver | Purpose |
| --- | --- |
| [LinearSolver](solvers/LinearSolver.md) | Solves a linear problem in a single step with the prescribed displacements and external forces of the mesh file. |
| [NonlinearSolver](solvers/NonlinearSolver.md) | Applies the load in steps controlled by a load function or table and finds equilibrium in each step with the full Newton–Raphson method. |
| [MultiSolver](solvers/MultiSolver.md) | Runs several solver blocks one after the other, each continuing from the state the previous one left. |
| [RiksSolver](solvers/RiksSolver.md) | Arc-length (Riks) path following with nodal reference loads, for snap-through and buckling past limit points. |
| [DissipatedEnergySolver](solvers/DissipatedEnergySolver.md) | Path following that starts with arc-length control and switches to control of the dissipated energy, for delamination and other material failure. |
| [ExplicitSolver](solvers/ExplicitSolver.md) | Explicit time integration (central differences with a lumped mass) for fast dynamic events such as stress waves and impact. |
| [DynEigSolver](solvers/DynEigSolver.md) | Computes the lowest natural frequencies and mass-normalised vibration modes. |
| [BuckEigSolver](solvers/BuckEigSolver.md) | Linear buckling analysis: critical load factors and buckling modes for a reference load. |
| [ModalSolver](solvers/ModalSolver.md) | An older eigenfrequency solver that cannot be used in the current code; use `DynEigSolver`. |
| [StaggeredSolver](solvers/StaggeredSolver.md) | Solves two groups of degree-of-freedom types (for example phase field and displacements) one after the other in each step. |
| [ReducedOrderSolver](solvers/ReducedOrderSolver.md) | Newton–Raphson solver in a reduced basis of modes; the online stage of the reduced-order workflow. |
| [ROMBasisBuilder](solvers/ROMBasisBuilder.md) | Computes a POD basis from stored snapshots for the reduced-order workflow. |

```{toctree}
:hidden:
:titlesonly:

solvers/LinearSolver.md
solvers/NonlinearSolver.md
solvers/MultiSolver.md
solvers/RiksSolver.md
solvers/DissipatedEnergySolver.md
solvers/ExplicitSolver.md
solvers/DynEigSolver.md
solvers/BuckEigSolver.md
solvers/ModalSolver.md
solvers/StaggeredSolver.md
solvers/ReducedOrderSolver.md
solvers/ROMBasisBuilder.md
```

(modules-output-writers)=
## Output writers

Output modules are listed in `outputModules = [...];` with a block of the same
name for each; see [Output modules in an analysis](#outputwriter-output-modules).

| Module | Purpose |
| --- | --- |
| [OutputWriter](io/OutputWriter.md) | Writes all nodal degrees of freedom, internal forces and nodal output to `<prefix>_glob.out` after every step. |
| [MeshWriter](io/MeshWriter.md) | Writes VTK files (`.vtu`) and a ParaView collection (`.pvd`) with the mesh, displacements, nodal output and eigenmodes. |
| [GraphWriter](io/GraphWriter.md) | Writes chosen quantities, such as a displacement, a reaction force or the load factor, as one line per step, and can plot them. |
| [ContourWriter](io/ContourWriter.md) | Writes the coordinates, degrees of freedom and nodal output of a list of nodes to a new file at every output step. |
| [HDF5Writer](io/HDF5Writer.md) | Writes the mesh and the results of every step, or the eigenmodes, to one HDF5 file. |
| [ROMSnapshotWriter](io/ROMSnapshotWriter.md) | Appends the state after every step to an HDF5 snapshot file for building a reduced-order basis. |

```{toctree}
:hidden:
:titlesonly:

io/OutputWriter.md
io/MeshWriter.md
io/GraphWriter.md
io/ContourWriter.md
io/HDF5Writer.md
io/ROMSnapshotWriter.md
```

(modules-input)=
## Input and restart

The `InputReader` reads the model at the start of every analysis. `DataDump`
stores the complete state of an analysis, which can be inspected or continued
later.

| Module | Purpose |
| --- | --- |
| [InputReader](io/InputReader.md) | Reads the `.pro` property file and the mesh file (or a Gmsh mesh), and restores a saved state for a restart. |
| [DataDump](io/DataDump.md) | Writes the complete analysis state to a file, so that it can be inspected or continued with `pyfem -d`. |

```{toctree}
:hidden:
:titlesonly:

io/InputReader.md
io/DataDump.md
```
