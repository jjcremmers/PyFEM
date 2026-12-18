# ROMBasisBuilder

`ROMBasisBuilder` computes a reduced basis from a set of full-order
solutions (snapshots) by proper orthogonal decomposition (POD), and stores
the basis in the HDF5 file that holds the snapshots. It is the offline stage
between the collection of the snapshots with
[`ROMSnapshotWriter`](../io/ROMSnapshotWriter.md) and the reduced solve with
[`ReducedOrderSolver`](ReducedOrderSolver.md) (see
[Reduced-order workflow](#rombasisbuilder-workflow)).

It is used as the solver of an analysis, but it does not solve the model: it
runs once and then ends the analysis. The input file must still contain the
model (the mesh file and the element groups), because PyFEM reads the model
before the solver starts.

## Theory

The book does not treat reduced-order models or proper orthogonal
decomposition.

% TODO literature reference: proper orthogonal decomposition of snapshots;
% the code does not name a source.

The $m$ snapshots $\mathbf{a}_1, \ldots, \mathbf{a}_m$, each a full vector of
$n$ nodal degrees of freedom, form the columns of the snapshot matrix
$\mathbf{X}$ ($n \times m$). Its singular value decomposition is

```{math}
\mathbf{X} = \mathbf{U}\,\boldsymbol{\Sigma}\,\mathbf{W}^{\mathrm{T}} ,
```

with the orthonormal left singular vectors $\mathbf{u}_i$ (the columns of
$\mathbf{U}$, $n \times n$) and the singular values $\sigma_1 \ge \sigma_2
\ge \ldots \ge 0$. The POD basis of size $k$ is $\mathbf{V} =
[\mathbf{u}_1, \ldots, \mathbf{u}_k]$. Among all orthonormal bases of $k$
vectors, it gives the smallest sum of squared projection errors of the
snapshots, and this sum is

```{math}
\sum_{j=1}^{m} \left| \mathbf{a}_j - \mathbf{V}\mathbf{V}^{\mathrm{T}}
\mathbf{a}_j \right|^2 = \sum_{i > k} \sigma_i^2 .
```

The fraction of the snapshot "energy" that the first $k$ modes capture is

```{math}
E(k) = \frac{\sum_{i=1}^{k} \sigma_i^2}{\sum_{i} \sigma_i^2} .
```

The snapshots are used as they are: the mean is not subtracted, and all
degrees of freedom have the same weight (the Euclidean inner product, also
when the model has degrees of freedom of different types).

## Implementation

(rombasisbuilder-workflow)=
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

In its single step, the solver:

1. opens the file `filename` for reading and writing;
2. reads the dataset `state` ($m \times n$, one snapshot per row) and
   computes the singular value decomposition of its transpose,
   $\mathbf{X}$ (`scipy.linalg.svd`, full matrices);
3. replaces the datasets `modes` ($\mathbf{U}$, $n \times n$) and
   `eigenvals` (the $\min(m, n)$ singular values, in decreasing order) when
   they exist, and writes them otherwise;
4. ends the analysis.

Note that `modes` is square: only the first $\min(m, n)$ columns have a
singular value, and only the columns with $\sigma_i > 0$ are determined by
the snapshots. The remaining columns are an arbitrary orthonormal
completion; do not use more modes than snapshots in
[`ReducedOrderSolver`](ReducedOrderSolver.md). Despite its name,
`eigenvals` contains the singular values $\sigma_i$, not their squares.

### Convergence and termination

There is no iteration. The analysis ends after the first step
(`globdat.active = False`); the output modules run once more after it.

### Output

- **HDF5 file**: the datasets `modes` and `eigenvals`, in single precision;
  see [HDF5 file](#romsnapshotwriter-file).
- **Log**: the file name, the method, the number of snapshots $m$, the
  state dimension $n$, the number of modes (the number of columns of
  `modes`, $n$), $\sigma_1$, $\sigma_2$, $E(1)$ and $E(2)$, and the shapes
  of the stored datasets.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Solver type. | String | Required; `"ROMBasisBuilder"`. |
| `filename` | Name of the HDF5 file with the dataset `state`; the basis is written to the same file. | String | Required; without it, the solver stops with an `AttributeError`. Relative to the working directory. |
| `method` | Method to compute the basis. | String | Optional; default `"POD"`, the only method available. Other values stop with a `NotImplementedError`. |

## Examples

### Example 1: POD basis of the clamped beam

[`examples/rom/clamped_beam_prepare.pro`](../../examples/rom/clamped_beam_prepare.pro)
computes the basis from the snapshots of the three training runs
`clamped_beam_training1.pro` to `clamped_beam_training3.pro` (see
[`ReducedOrderSolver`](ReducedOrderSolver.md) for the whole workflow and
the model). The file contains the model of the training runs and this
solver block:

```text
solver =
{
  type = "ROMBasisBuilder";

  filename = "clamped.h5";
};
```

It has no output modules. With the 15 snapshots of the training runs, the
log shows:

```text
Preparing reduced-order basis ........
    snapshot file    : clamped.h5
    method           : POD
    snapshot count   : 15
    state dimension  : 366
    mode count       : 366
    leading sigma    : 1.4373e+01
    second sigma     : 3.6224e-01
    energy(1 mode)   : 0.9993
    energy(2 modes)  : 1.0000
    stored dataset   : modes (366, 366)
    stored dataset   : eigenvals (15,)
```

The first mode captures 99.93 % of the energy, and the first two 99.998 %
(rounded to 1.0000 in the log). The third singular value is 6.6e-2, the
fourth 8.8e-7: the snapshots span three independent load patterns (the
problem is linear and the training runs use three independent loads), so
three modes represent them up to round-off. This agrees with the accuracy
of `ReducedOrderSolver` for 1, 2 and 3 modes in its
[Example 1](#reducedordersolver-example1).

### Choosing the number of modes

The log gives $E(k)$ only for $k = 1, 2$. The full list of singular values
is in the dataset `eigenvals`. This is an illustration, not a file in
`examples/`: a short Python script that prints $E(k)$:

```python
import h5py
import numpy as np

with h5py.File("clamped.h5", "r") as f:
    sigma = np.asarray(f["eigenvals"][:], dtype=float)

energy = np.cumsum(sigma**2) / np.sum(sigma**2)
for k, e in enumerate(energy, start=1):
    print(f"{k:3d}  sigma = {sigma[k-1]:10.4e}  E = {e:.8f}")
```

Choose `modeCount` of `ReducedOrderSolver` where $\sigma_k$ has dropped by
several orders of magnitude, and at most the number of snapshots.

## Developer notes

### Source and classes

- Source: `pyfem/solvers/ROMBasisBuilder.py`, class
  {py:class}`pyfem.solvers.ROMBasisBuilder.ROMBasisBuilder`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`.
- Helpers: `h5py` for the file and `scipy.linalg.svd` for the
  decomposition.
- Methods: `run` dispatches on `method` to `runPOD`; `runLinMan`
  (`"LinearManifold"`) and `runQuadMan` (`"QuadraticManifold"`) are
  placeholders that raise `NotImplementedError`.

### globdat

The solver uses only `globdat.active` (set to `False`) and
`globdat.startTime` (for the log). It makes no assembly calls and does not
change the state; the model of the input file is read but not used.

### Pitfalls

- `svd` is called with full matrices, so `modes` has $n \times n$ entries
  even when there are only a few snapshots. For a model with $10^5$ degrees
  of freedom, this is $10^{10}$ numbers (40 GB in single precision).
  `full_matrices=False` would store only the $\min(m,n)$ columns that
  belong to the data.
- The datasets are stored in single precision (`dtype="f"`), also when the
  snapshots were computed in double precision; see
  [Loads and constraints](#reducedordersolver-loads) for the effect on
  constrained degrees of freedom.
- `filename` is opened in append mode in `run` only, so a wrong name gives
  a `KeyError` (no dataset `state`) after an empty file is created.

### Adding a method

A new method is a branch in `run` and a method `runXxx( data , props ,
globdat )` that reads `data["state"]` and writes a dataset `modes` with one
row per degree of freedom and one column per mode, the only dataset that
`ReducedOrderSolver` reads. See
[developing solvers](../develop/solvers_dev.md) for the general procedure.

## See also

- [`ROMSnapshotWriter`](../io/ROMSnapshotWriter.md): collects the
  snapshots (stage 1).
- [`ReducedOrderSolver`](ReducedOrderSolver.md): uses the modes (stage 3).
- [Modules](../modules.md).
- [Developing solvers](../develop/solvers_dev.md).
