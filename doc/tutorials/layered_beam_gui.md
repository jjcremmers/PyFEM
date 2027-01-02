(layered-beam-gui)=
# Mesh a layered beam in the GUI

In this tutorial you build and mesh a sandwich beam with a pin hole on the
Geometry page of the GUI, without writing any Python. The beam is 40 × 10 × 3 mm, with
two outer plies of 0.5 mm and a core of 2 mm.

The [Python tutorial](layered_beam.md) makes the same model with a script. It
also explains the analysis.

![The finished mesh](../img/mesher/gui_mesh.png)

## Step 1: Open the Geometry page

Start the GUI with `pyfem-gui` and click the **Geometry** tab of the ribbon. The
menus in this tutorial are those of the page, below the ribbon. The page has
five parts:

- **Toolbar**, at the top: the most used commands, the mesh type and the view.
- **Model**, on the left: a tree with everything in your model.
- **Viewport**, in the middle: the geometry or the mesh.
- **Properties**, on the right: the settings of what you select.
- **Messages**, at the bottom: what happened, with errors in red.

To move the view, drag with the left mouse button to turn it and use the wheel to
zoom. Press F to see the whole model from the starting direction again.

Select **Model (mm)** at the top of the tree. Change the name to `LayeredBeam`
under *Properties* and click **Apply**.

## Step 2: Add the beam and a cylinder for the hole

1. Choose **Geometry > Box**. Fill in the values below and click **OK**.
2. Choose **Geometry > Cylinder** and do the same.

| | Origin | Size or axis | Radius |
|---|---|---|---|
| Box | 0, 0, 0 | 40, 10, 3 | |
| Cylinder | 8, 5, -1 | 0, 0, 5 | 2 |

![Cylinder dialog](../img/mesher/gui_cylinder.png)

The cylinder is longer than the beam is thick, so that it cuts all the way
through. The length of its axis is its height.

## Step 3: Drill the hole

1. In the tree, click **Solid 0.0 (Box)**. Hold Ctrl and click **Solid 1.0
   (Cylinder)**.
2. Choose **Geometry > Subtract**.
3. Leave *Subtract from* at the box and click **OK**.

![Both solids selected](../img/mesher/gui_solids.png)

You now have one solid, **Solid 2.0 (Subtract)**. The box and the cylinder are
still under *History*, where you can change them later.

## Step 4: Divide the beam into plies

1. Select **Solid 2.0 (Subtract)** and choose **Geometry > Partition**. Set the
   axis to `z` and the value to `0.5`, and click **OK**.
2. Select **Solid 3.1 (Partition)**, which is the part above the cut. Partition
   it in the same way at z = `2.5`.

You now have three solids:

| Solid | Ply | From z | Thickness |
|---|---|---|---|
| Solid 3.0 | Lower | 0 | 0.5 mm |
| Solid 4.0 | Core | 0.5 | 2 mm |
| Solid 4.1 | Upper | 2.5 | 0.5 mm |

Select a solid to see it in orange and to check its size under *Properties*. The
plies share their nodes, because they come from a partition.

![The core selected](../img/mesher/gui_plies.png)

## Step 5: Name the plies

The solver needs a name for each ply, to give it a material.

1. Select **Solid 3.0** and choose **Groups > Name elements of a solid**. Enter
   `Lower` and click **OK**.
2. Do the same for **Solid 4.0** with the name `Core`.
3. Do the same for **Solid 4.1** with the name `Upper`.

## Step 6: Name the loaded surface

1. Make sure that the toolbar shows **Pick faces**.
2. Click the top of the beam in the viewport. The face turns orange.
3. Under *Properties*, click **Name surface**. Enter `Top` and click **OK**.

## Step 7: Name the clamped end

The clamped end is the one nearest the hole. It faces away from you at first.

1. Drag to the left across about half of the viewport, until you see the end
   near the hole. Zoom in if the plies look thin.
2. Click the end of one ply. Hold Ctrl and click the ends of the other two.
   *Properties* must say **3 faces picked**, with areas of 5, 20 and 5 mm².
3. Click **Name nodes on picked faces**. Enter `Left` and click **OK**.
4. Press F to go back to the first view.

![The three faces at the end](../img/mesher/gui_picked.png)

If you pick a wrong face, hold Ctrl and click it again.

## Step 8: Set the element sizes

1. Choose **Hex8 swept** as the mesh type in the toolbar, where it says *Tet4*.
   This repeats a cross-section in layers.
2. Select **Mesh** at the bottom of the tree.
3. Set the element size to `1.5`, the elements per circle to `24` and the layers
   to `2`. Leave *Smallest size* empty, the grading at 1 and the axis at z.
4. Click **Apply**.

![Settings for the whole mesh](../img/mesher/gui_mesh_settings.png)

The core is thicker, so give it more layers:

5. Select **Solid 4.0**, set its layers to `4` and click **Apply**.

![Layers of the core](../img/mesher/gui_core_layers.png)

## Step 9: Generate and check the mesh

1. Click **Generate**, or press F5. The viewport changes to the mesh.
2. Select **Mesh** in the tree and look at *Properties*. You should see about
   2208 elements, a volume of 1162.73 mm³ and no errors.
3. Select **Core** under *Element groups* to see its elements in orange, or
   **Left** and **Top** to check the other groups.

To see the inside, click **Colour by element size** and change *No cut* to **Cut
y**. Move the slider beside it to move the cut. Click an element to see its
number and size.

![Element sizes in a cut through the beam](../img/mesher/gui_sizes.png)

Set the cut back to **No cut** when you are done.

## Step 10: Save and use the mesh

1. Choose **File > Save** and name the geometry `beam.mproj`. The file keeps the
   geometry and the mesh.
2. Click **Use in Model** in the ribbon. Name the input file `beam.pro` and the
   mesh file `beam.dat`.

The GUI shows the mesh in the model, with a block for each ply and for `Top`.
To complete the model:

1. Select the material of `Lower` in the Model Builder. Set `E` to `70000.0` and
   `nu` to `0.3`. Do the same for `Upper`. For `Core`, set `E` to `1000.0` and
   `nu` to `0.3`.
2. Select `Top` and set `pressure` to `-0.01`. It is negative, because a positive
   pressure pulls on the surface.
3. Add the supports to the end of `beam.dat` with a text editor:

   ```text
   <NodeConstraints>
     u[Left] = 0.0;
     v[Left] = 0.0;
     w[Left] = 0.0;
   </NodeConstraints>
   ```

4. Click **Run**. This takes one to two minutes. For a quick first run, use an
   element size of 3 and 12 elements per circle in step 8.

After the run, the Mesh tab can show the deformed beam: choose **Results**. The
free end moves down by 0.039 mm.

![The displacements, enlarged 100 times](../img/mesher/gui_run.png)

To continue in Python, choose **File > Export to Python script**. The script
builds the same geometry and mesh.

## Step 11: Change the hole

1. Under *History*, select **1: Cylinder**. Set the radius to `3` and click
   **Apply**.
2. If you look at the mesh, it now has a red warning that it is out of date. You
   cannot export it.
3. Press F5 to generate a new mesh. All groups and sizes still apply.
4. Click **Use in Model** and choose `beam.dat` again. The supports stay, because
   they refer to the node group `Left`.

![Warning for a mesh that is out of date](../img/mesher/gui_outdated.png)

Undo (Ctrl+Z) works for every change to the model.

## If something goes wrong

| What you see | What to do |
|---|---|
| A menu item is grey | Select something first: one solid to partition or name, two or more to subtract, or a picked face |
| Clicking the viewport selects a whole solid | Choose **Pick faces** in the toolbar |
| No layers under *Properties* of a solid | Choose **Hex8 swept** in the toolbar. After a change, wait a moment until the geometry is updated |
| A group is red in the tree | It no longer matches a face. Delete it with the Delete key and pick the face again |
| PyFEM export says that elements have no group | Name the elements of every solid, as in step 5 |
