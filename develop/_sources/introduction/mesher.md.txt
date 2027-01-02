(meshing-with-python)=
# Making meshes with Python

The package `pyfem.mesher` makes 3D solids and meshes them with Gmsh. It is the
engine of the [Geometry page](#gui-geometry) of the GUI, and you can also use it in
a script. Install it with the `gui` extra; see [Install the GUI](#installation-gui).

It makes Tet4, Hex8 and Wedge6 elements. It exports to PyFEM (`format="pyfem"`), to
[Dawn](https://jorisremmers.com/software/dawn/) (`format="dawn"`) and to VTU files
for ParaView.

## Example

```python
from pyfem.mesher import Model

model = Model("Cube", units="mm")
cube = model.box(origin=(0, 0, 0), size=(1, 1, 1))
model.element_group("Solid", cube)
model.node_group("Left", cube.faces.at(x=0))
model.mesh.set_divisions(4, 3, 2)
model.mesh.generate(element="Hex8")
model.export("cube.dat", format="pyfem")
```

[`examples/mesher/plate_with_hole.py`](../../examples/mesher/plate_with_hole.py) meshes a plate with a
refined bore. Run it with `--radius 15` to change the hole.

### Solids

| Call | Result |
|---|---|
| `box(origin, size)` | An axis-aligned box |
| `cylinder(origin, axis, radius)` | A cylinder; the length of `axis` is its height |
| `import_step(path, solids=1)` | The solids of a STEP file, in the units of the model |
| `copy(solid)` | A copy; the original stays |
| `translate(solid, vector)` | The moved solid |
| `rotate(solid, origin, axis, angle)` | The rotated solid, with the angle in degrees |
| `subtract(target, *tools)` | The target without the tools |
| `union(target, *others)` | One solid |
| `intersect(target, *others)` | What the solids have in common |
| `partition(solid, x=50)` | The parts below and above a plane |

### Changing the geometry

The examples from here to *Element sizes* belong together:

```python
model = Model("Plate", units="mm")
plate = model.box(origin=(0, 0, 0), size=(100, 50, 10))
tool = model.cylinder(origin=(50, 25, -1), axis=(0, 0, 12), radius=10)
solid = model.subtract(plate, tool)
left, right = model.partition(solid, x=50)
model.node_group("Bore", left.faces.inherited_from(tool))

model.edit(tool, radius=15)
```

- An operation replaces the solids it uses, so continue with its result. A
  handle to a used solid, such as `tool`, still works for `edit`.
- Groups on the first solid of an operation move on to the result.
- `faces.inherited_from(tool)` follows the tool when it is edited. A rule with a
  fixed radius or position does not, and meshing fails if it no longer matches.
- Partitioned parts share nodes. Other touching solids stay separate unless you
  call `model.bond(first, second)`.
- `model.inspect()` gives the volume, size and face count of each solid. Use it
  to check the dimensions of an imported STEP file.

See [`examples/mesher/two_region_plate.py`](../../examples/mesher/two_region_plate.py).

### Selections and project files

```python
end, bottom = left.faces.at(x=0), left.faces.at(z=0)
model.node_group("Edge", end & bottom)
model.node_group("Both", end | bottom)
model.node_group("Outside", left.faces.exterior())
model.node_group("Everything", left)

model.save("plate.mproj")
model = Model.open("plate.mproj")
model.save_script("plate_model.py")
```

A project file keeps the mesh with its exact numbering, if it was up to date. The
script builds and meshes the same model without the project file. Imported STEP
files go in a folder next to it. On the Geometry page, use *File > Export to Python
script*.

### Element sizes

```python
bore = left.faces.inherited_from(tool) | right.faces.inherited_from(tool)
model.mesh.set_size(8)
model.mesh.refine(bore, size=1, growth=1.3)  # each next element 30% larger
model.mesh.refine(end, size=2, distance=10)  # back to 8 mm after 10 mm
model.mesh.refine_curvature(24, min_size=0.5)  # 24 elements per full circle
model.mesh.generate("Tet4")
print(model.mesh.sizes())
```

Where several controls apply, the smallest size wins. The size of an element is
its mean edge length. Gmsh treats the requested size as a target, and typical
elements come out about 20% larger. See [`examples/mesher/graded_plate.py`](../../examples/mesher/graded_plate.py).

### Structured and swept meshes

For boxes and for solids with a constant cross-section, where `right` and `ply` are
solids of the model:

```python
model.mesh.set_divisions(20, 5, 5)  # for all boxes
model.mesh.set_divisions(10, 5, 5, grading=(4, 1, 1), solid=right)
model.mesh.generate("Hex8")

model.mesh.set_layers(4)  # for all solids
model.mesh.set_layers(2, grading=0.5, solid=ply)
model.mesh.set_sweep_axis("z")
model.mesh.generate("Hex8", swept=True)  # or "Wedge6"
```

The grading is the size of the last element divided by that of the first. A
swept mesh needs flat ends and a constant cross-section; partition a solid where
the cross-section changes. Its element size and refinements apply to the
cross-section. Solids that share a side need the same divisions or layers there,
and PyFEM names the two solids if they differ. On the Geometry page, choose the
mesh type in the toolbar and select *Mesh* or a solid to edit these settings.
See [`examples/mesher/layered_beam.py`](../../examples/mesher/layered_beam.py) and the
step-by-step tutorials [in Python](#layered-beam-python) and
[in the GUI](#layered-beam-gui).

### Element quality

```python
from pyfem.mesher.mesh.quality import QualityLimits

print(model.mesh.quality())  # the worst and median values
report = model.mesh.validate(limits=QualityLimits(scaled_jacobian=0.2))
print(report.errors, report.warnings, report.poor)
```

| Measure | Meaning | Default limit |
|---|---|---|
| Scaled Jacobian | How close the worst corner is to that of an ideal element: 1 is ideal, 0 or less is invalid | At least 0.1 |
| Jacobian ratio | Smallest Jacobian divided by the largest, at the nodes and quadrature points: 1 is undistorted, and always holds for Tet4 | At least 0.1 |
| Aspect ratio | Longest edge divided by the shortest | At most 20 |

An invalid element is an error and blocks export. An element beyond a limit only
gives a warning. `report.poor` holds the numbers of both. A limit of `None`
skips that check.

On the Geometry page, choose *Mesh > Isolate poor elements* (I) to see only those
elements inside an outline of the mesh, and click one for its values. *View* has
colours for each measure. *Mesh > Quality limits* changes the limits until you
close the GUI; they are not saved in the project.

### Loads

To apply a load, name a surface:

```python
model.surface_group("Top", upper.faces.at(z=3))
```

The solver gets it as extra elements in an element group with that name. Their
normals point out of the solid. In PyFEM, a positive `pressure` of a
`DistributedLoad` pulls on the surface and a negative one pushes; in Dawn it is the
other way around. PyFEM can only load faces with 4 nodes.

Node groups can use `|`, `&` and `-`, which work on nodes. A refinement accepts
faces and unions of faces.

To add the supports and run the mesh, see
[step 8 of the Python tutorial](#layered-beam-python). How the package is built is
described in the [developer's guide](../develop/mesher_dev.md).
