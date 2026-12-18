# DataDump

`DataDump` is an output module that writes the complete state of the
analysis, the input parameters `props` and the global data `globdat`, to a
binary file with Python's `pickle`. An analysis can be continued from such a
file with `pyfem -d <file>` (see
[Restart from a dump file](#inputreader-restart)), and the
file can be loaded in Python to inspect the state after a cycle. Use
[HDF5Writer](HDF5Writer.md) or [MeshWriter](MeshWriter.md) instead to store
results for post-processing in other programs.

## Implementation

### Algorithm

The output manager calls the module after every solver cycle. When the
cycle number `globdat.solverStatus.cycle` is a multiple of the interval,
the module:

1. writes the header `Module DataDump` to the log (only at the log level
   `debug`);
2. collects `props` and `globdat` in a dictionary with the keys `"props"`
   and `"globdat"`;
3. writes this dictionary with `pickle.dump` to the file below, replacing
   an existing file of that name.

### Output

| Setting | File |
| --- | --- |
| default | `<prefix>_<cycle>.dump`, one file per written cycle, for example `PatchTest4_5.dump` |
| `lastOnly = true` | `<prefix>.dump`, written every cycle and replaced, so that it holds the last cycle |

`<prefix>` is the key `prefix` or, by default, `globdat.prefix`: the name
of the `.pro` file without its extension (including its directory when the
input file was given with one).

The file contains everything in `globdat`: the mesh, the element objects
with the history of their materials, the degrees of freedom and
constraints, the state vectors, `solverStatus` (cycle, time, load factor)
and the models. The solver object and the other output modules are not in
the file; at a restart they are created again from `props`.

A dump file can be read with `pickle` or with
{py:func}`~pyfem.io.InputReader.InputRead`:

```python
from pyfem.io.InputReader import InputRead

props, globdat = InputRead( None , "PatchTest4_5.dump" )
print( globdat.solverStatus.cycle , globdat.state )
```

Loading a pickle file runs code from that file; load only dump files that
you trust.

(datadump-parameters)=
## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Module type. | String | Required; `"DataDump"`. |
| `interval` | Write a file every `interval` cycles. | Integer | Optional; default 1. Only used when the `.pro` file also has a top-level key `interval` (see the warning). |
| `lastOnly` | Write one file, `<prefix>.dump`, with the last cycle only. | Boolean | Optional; default `false`. Sets `interval` to 1. |
| `prefix` | First part of the file name. | String | Optional; default `globdat.prefix`, the name of the `.pro` file without extension. |
| `extension` | Extension of the file name. | String | Optional; default `".dump"`. |

```{warning}
The module tests for `interval` in the top-level properties instead of in
its own block. Without a top-level key `interval`, the `interval` of the
block is replaced by 1 and a file is written every cycle. With a top-level
key `interval` (any value) the `interval` of the block is used; then the
block must contain `interval` itself, or the module stops with an
`AttributeError` in the first cycle.
```

## Examples

No input file in `examples/` uses `DataDump`. The examples below are
illustrations; they were tested with a copy of the patch test.

### Example 1: a dump file every cycle

```text
outputModules = ["vtk","dump"];

vtk =
{
  type = "MeshWriter";
};

dump =
{
  type = "DataDump";
};
```

With a [NonlinearSolver](../solvers/NonlinearSolver.md) with
`maxCycle = 5`, this writes `<prefix>_1.dump` to `<prefix>_5.dump`.

### Example 2: only the last cycle

```text
dump =
{
  type     = "DataDump";
  lastOnly = true;
};
```

### Example 3: restart

Continue an analysis from cycle 3, with a larger number of cycles:

```bash
pyfem -d PatchTest4_3.dump -p solver.maxCycle=10
```

The dump file of the last cycle of an analysis has `globdat.active` set to
`False`; a restart from that file stops at once. Restart from an earlier
file instead. See [Restart from a dump file](#inputreader-restart)
for restarting with a changed `.pro` file.

## Developer notes

### Source and classes

- Source: `pyfem/io/DataDump.py`, class
  {py:class}`pyfem.io.DataDump.DataDump`, derived from
  {py:class}`pyfem.util.BaseModule.BaseModule`, which copies the keys of the
  module block to attributes.
- The dump is read by {py:func}`pyfem.io.InputReader.InputRead`
  (`dname` argument, command-line option `-d`).

### Data used and produced

- Reads `globdat.prefix` (in the constructor) and
  `globdat.solverStatus.cycle` (in `run`).
- Writes no `globdat` attributes; it only writes the dump files.
- The constructor sets the defaults `prefix`, `extension = ".dump"` and
  `lastOnly = False` before `BaseModule.__init__`, so that the keys of the
  block overwrite them.

### Pitfalls

- The test `if not hasattr(props, "interval")` uses the global `props`, not
  the module block (`self.myProps`); see the warning under
  [Parameters](#datadump-parameters). `HDF5Writer` has the same test.
- The file is opened with `open(name, "wb")` without closing it; it is
  closed when the file object is garbage-collected.
- `run` calls `writeHeader` but not `writeFooter`.
- Everything reachable from `globdat` must be picklable. A model, element
  or module that stores a lambda, an open file or an HDF5 handle in
  `globdat` makes `DataDump` fail. `NonlinearSolver`, for example, keeps
  the lambda of its `loadFunc` in the solver object, not in `globdat`.
- Because the output modules run in the order of `outputModules`, a dump
  written before another module in the same cycle does not contain the
  changes that module makes to `globdat`.

## See also

- [InputReader](InputReader.md): reading dump files and
  [restarting](#inputreader-restart).
- [HDF5Writer](HDF5Writer.md), [MeshWriter](MeshWriter.md): output for
  post-processing.
- [Developing I/O modules](../develop/io_dev.md).
