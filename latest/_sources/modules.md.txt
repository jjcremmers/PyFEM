# Modules

PyFEM provides solver and input/output modules that manage the execution of
analyses and the exchange of model and results data.

## Introduction

The modules described in this chapter are configured through PyFEM input files
and can be combined to build complete analyses. Solvers advance the solution,
while I/O modules read input data and write results for post-processing.

## Solvers

A solver is selected with the block `solver = { type = "..."; ... };` in the
`.pro` file; see [NonlinearSolver](#nonlinearsolver-selection) for how the
solver is selected and how loads and prescribed displacements are applied in
each step.

| Solver | Purpose |
| --- | --- |
| `LinearSolver` | Solves a linear problem in a single step with the prescribed displacements and external forces of the mesh file. |
| `NonlinearSolver` | Applies the load in steps controlled by a load function or table and finds equilibrium in each step with the full Newton–Raphson method. |
| `MultiSolver` | Runs several solver blocks one after the other, each continuing from the state the previous one left. |
| `RiksSolver` | Arc-length (Riks) path following with nodal reference loads, for snap-through and buckling past limit points. |
| `DissipatedEnergySolver` | Path following that starts with arc-length control and switches to control of the dissipated energy, for delamination and other material failure. |
| `ExplicitSolver` | Explicit time integration (central differences with a lumped mass) for fast dynamic events such as stress waves and impact. |
| `DynEigSolver` | Computes the lowest natural frequencies and mass-normalised vibration modes. |
| `BuckEigSolver` | Linear buckling analysis: critical load factors and buckling modes for a reference load. |
| `ModalSolver` | An older eigenfrequency solver that cannot be used in the current code; use `DynEigSolver`. |
| `StaggeredSolver` | Solves two groups of degree-of-freedom types (for example phase field and displacements) one after the other in each step. |
| `ReducedOrderSolver` | Newton–Raphson solver in a reduced basis of modes; the online stage of the reduced-order workflow. |
| `ROMBasisBuilder` | Computes a POD basis from stored snapshots for the reduced-order workflow. |

```{toctree}
:maxdepth: -1

solvers/BuckEigSolver.md
solvers/DynEigSolver.md
solvers/DissipatedEnergySolver.md
solvers/ExplicitSolver.md
solvers/LinearSolver.md
solvers/ModalSolver.md
solvers/MultiSolver.md
solvers/NonlinearSolver.md
solvers/ROMBasisBuilder.md
solvers/ReducedOrderSolver.md
solvers/RiksSolver.md
solvers/StaggeredSolver.md
```

## I/O Modules

Input is read by the `InputReader`. Output modules are listed in
`outputModules = [...];` with a block of the same name for each; see
[Output modules in an analysis](#outputwriter-output-modules).

| Module | Purpose |
| --- | --- |
| `InputReader` | Reads the `.pro` property file and the mesh file (or a Gmsh mesh), and restores a saved state for a restart. |
| `OutputWriter` | Writes all nodal degrees of freedom, internal forces and nodal output to `<prefix>_glob.out` after every step. |
| `MeshWriter` | Writes VTK files (`.vtu`) and a ParaView collection (`.pvd`) with the mesh, displacements, nodal output and eigenmodes. |
| `GraphWriter` | Writes chosen quantities, such as a displacement, a reaction force or the load factor, as one line per step, and can plot them. |
| `ContourWriter` | Writes the coordinates, degrees of freedom and nodal output of a list of nodes to a new file at every output step. |
| `HDF5Writer` | Writes the mesh and the results of every step, or the eigenmodes, to one HDF5 file. |
| `DataDump` | Writes the complete analysis state to a file, so that it can be inspected or continued with `pyfem -d`. |
| `ROMSnapshotWriter` | Appends the state after every step to an HDF5 snapshot file for building a reduced-order basis. |

```{toctree}
:maxdepth: -1

io/ContourWriter.md
io/DataDump.md
io/GraphWriter.md
io/HDF5Writer.md
io/InputReader.md
io/MeshWriter.md
io/OutputWriter.md
io/ROMSnapshotWriter.md
```
