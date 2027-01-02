# Examples of pyfem.mesher

Each script builds a geometry, checks its mesh and exports it to the current folder.
Use `--output` for another folder, and `--help` for the other options. They need the
`gui` extra of PyFEM.

| Script | Shows | Mesh |
|---|---|---|
| [plate_with_hole.py](plate_with_hole.py) | Named end faces and a refined bore; `--radius` changes the hole | Tet4 |
| [two_region_plate.py](two_region_plate.py) | Two bonded materials, and enlarging the hole afterwards | Tet4 |
| [graded_plate.py](graded_plate.py) | Growth rate and inspection of element sizes | Tet4 |
| [layered_beam.py](layered_beam.py) | Plies with their own layers, and a surface for a load | Hex8 or Wedge6, swept |

```bash
python examples/mesher/layered_beam.py --element Wedge6 --output /tmp
```

See [Making meshes with Python](../../doc/introduction/mesher.md) and the
[layered beam tutorial](../../doc/tutorials/layered_beam.md).
