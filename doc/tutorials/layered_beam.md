(layered-beam-python)=
# Mesh a layered beam with Python

In this tutorial you mesh a sandwich beam with a pin hole and solve it in
PyFEM. You will learn how to

- divide a solid into plies that share their nodes,
- sweep a mesh in layers, with a different number of layers in each ply,
- name the parts that need a material, a support or a load,
- check the mesh and export it.

![Mesh of the beam, with the core in orange](../img/mesher/layered_beam_mesh.png)

The beam is 40 × 10 × 3 mm. Its stiff outer plies are 0.5 mm thick and its soft
core is 2 mm thick. The left end is clamped, and a pressure of 0.01 MPa pushes
down on the top. The materials, supports and load values
go in the input files of the analysis, in step 8.

You need PyFEM with the `gui` extra; see [Install the GUI](#installation-gui).
Put the Python code below in one file, for example `beam.py`, or type it in a
Python session. `examples/mesher/layered_beam.py` has the finished model.

## Step 1: Make the beam

```python
from pyfem.mesher import Model

model = Model("LayeredBeam", units="mm")
beam = model.box(origin=(0, 0, 0), size=(40, 10, 3))
```

The plies will be stacked along z, and the length of the beam is along x.

## Step 2: Drill the hole

```python
pin = model.cylinder(origin=(8, 5, -1), axis=(0, 0, 5), radius=2)
beam = model.subtract(beam, pin)
```

The cylinder starts 1 mm below the beam and ends 1 mm above it, so that it cuts
all the way through. `subtract` returns a new solid that replaces both others,
so keep using its result.

## Step 3: Divide the beam into plies

```python
lower, rest = model.partition(beam, z=0.5)
core, upper = model.partition(rest, z=2.5)
```

`partition` returns the part below the plane first, then the part above it. The
parts of a partition stay bonded: they share the nodes on their interface.

Check the result before you go on:

```python
for name, solid in (("Lower", lower), ("Core", core), ("Upper", upper)):
    info = model.inspect()[solid]
    print(f"{name}: {info.volume:.1f} mm3")
```

```text
Lower: 193.7 mm3
Core: 774.9 mm3
Upper: 193.7 mm3
```

## Step 4: Name the parts

```python
model.element_group("Lower", lower)
model.element_group("Core", core)
model.element_group("Upper", upper)

left = lower.faces.at(x=0) | core.faces.at(x=0) | upper.faces.at(x=0)
model.node_group("Left", left)
model.surface_group("Top", upper.faces.at(z=3))
```

| Kind of group | Used for | Here |
|---|---|---|
| Element group | A material | One for each ply |
| Node group | A support | The left end, which has a face on each ply. `\|` joins them |
| Surface group | A pressure or traction | The top of the upper ply |

The groups describe which faces you mean, not which nodes. They are worked out
again for every new mesh.

## Step 5: Choose the element sizes

```python
model.mesh.set_layers(2)
model.mesh.set_layers(4, solid=core)
model.mesh.set_size(1.5)
model.mesh.refine_curvature(24)
```

A swept mesh repeats one cross-section in layers along z:

- `set_layers` sets the number of elements through the thickness. The first line
  is for all solids, and the second one replaces it for the core.
- `set_size` and `refine_curvature` control the cross-section. The elements are
  about 1.5 mm, with 24 elements around the hole.

## Step 6: Generate and check the mesh

```python
model.mesh.generate("Hex8", swept=True)
report = model.mesh.validate(raise_on_error=True)
sizes = model.mesh.sizes()
print(f"{sizes.count} elements, volume {report.volume:.1f} mm3")
print(f"Sizes from {sizes.smallest:.2f} to {sizes.largest:.2f} mm")
```

```text
2208 elements, volume 1162.7 mm3
Sizes from 0.39 to 1.36 mm
```

`validate` stops with an error if the mesh has, for example, inverted elements.
The exact volume is 40 × 10 × 3 − π × 2² × 3 = 1162.3 mm³. The mesh has slightly
more, because straight element edges cut the corners of the round hole. Your
number of elements can differ a little with another version of Gmsh.

For wedges instead of hexahedra, use `model.mesh.generate("Wedge6", swept=True)`.
PyFEM cannot load the `Top` surface of a wedge mesh, because it consists of
triangles.

## Step 7: Export the mesh

```python
model.export("beam_pyfem.dat", format="pyfem")
model.export("beam.vtu")
model.save("beam.mproj")
```

Open `beam.vtu` in ParaView to look at the mesh and its groups. `beam.mproj` is
the geometry file, which you can also open in the [Geometry page](#gui-geometry) of
the GUI.

## Step 8: Solve it

PyFEM reads the supports from the mesh file. Add them to the end of it:

```python
with open("beam_pyfem.dat", "a") as file:
    file.write(
        "\n<NodeConstraints>\n"
        "  u[Left] = 0.0;\n"
        "  v[Left] = 0.0;\n"
        "  w[Left] = 0.0;\n"
        "</NodeConstraints>\n"
    )
```

Every export writes a new file, so add the supports again after each export.

Save this as `beam_pyfem.pro`. The name of a block is the name of its group in
step 4:

```text
input = "beam_pyfem.dat";

Lower =
{
  type = "SmallStrainContinuum";
  material = { type = "Isotropic"; E = 70000.0; nu = 0.3; };
};

Core =
{
  type = "SmallStrainContinuum";
  material = { type = "Isotropic"; E = 1000.0; nu = 0.3; };
};

Upper =
{
  type = "SmallStrainContinuum";
  material = { type = "Isotropic"; E = 70000.0; nu = 0.3; };
};

Top =
{
  type = "DistributedLoad";
  pressure = -0.01;
};

solver = { type = "LinearSolver"; };

outputModules = [ "vtk" ];

vtk = { type = "MeshWriter"; };
```

Run it with `pyfem beam_pyfem.pro`. The result is in `beam_pyfem_t1.vtu`. This
takes a minute or two. For a quick first run,
set the size to 3 and the elements per circle to 12 in step 5.

The pressure is **negative**, because a positive pressure pulls on the surface.

## Step 9: Check the result

![Deflection of the beam, enlarged 100 times](../img/mesher/layered_beam_deflection.png)

Open the result in ParaView and show the displacement. The free end moves down by
0.039 mm.

As a check, sandwich beam theory gives 0.0354 mm for a beam without a
hole: 0.0287 mm from bending and 0.0067 mm from shear in the core. The hole near the
clamped end makes the beam more flexible, so a larger value is expected.

## Step 10: Change the design

You do not have to start again for another hole. Edit the cylinder and generate
a new mesh:

```python
model.edit(pin, radius=3)
mesh = model.mesh.generate("Hex8", swept=True)
print({name: len(nodes) for name, nodes in mesh.node_groups.items()})
```

The plies, groups and sizes follow the change. After an edit, PyFEM refuses to
export the old mesh until you generate a new one.

## The same model in the GUI

The [GUI tutorial](layered_beam_gui.md) builds this beam step by step without
Python.

## If something goes wrong

| Message | What to do |
|---|---|
| "cannot be swept along z: its cross-section changes at z = ..." | Partition the solid at that height |
| "share a side but have 3 and 5 layers there" | Give the two solids the same layers. This applies to solids side by side, not to stacked plies |
| "No face matches ..." | Check the coordinate in `faces.at(...)` |
| "The model has changed: generate the mesh again" | Call `generate` after the last change |
