(gui-getting-started)=
# Getting started with the GUI

The PyFEM GUI is a window around the input file of an analysis. You can:

- make a 3D geometry and mesh it;
- open a `.pro` file, edit it as text or as a form;
- run the analysis;
- view the mesh, the deformed mesh and the GraphWriter results.

It uses the same input files and the same solver as the `pyfem` command, so
a model made in the GUI also runs from the command line, and the other way
around.

The GUI is optional. Install it with the `gui` extra; see
[Install the GUI](#installation-gui).

## Start the GUI

With the virtual environment active, run:

```bash
pyfem-gui
```

Start it from the folder of the repository: the **Open** dialog then starts
in the `examples` folder.

## The window

```{figure} ../img/gui/gui_window.png
:alt: The PyFEM GUI with the NewtonRaphson example after a run
:width: 100%

The GUI with `examples/ch03/NewtonRaphson.pro` after a run. The material of
the element group is selected in the Model Builder; the Mesh tab shows the
deformed mesh of the last step.
```

- **Menu, toolbar and ribbon** (top): New, Open, Save, Run and Abort. The
  ribbon tabs Model and Results go to the views below; the tab Geometry opens
  the [Geometry page](#gui-geometry). Keyboard shortcuts:
  Ctrl+N, Ctrl+O, Ctrl+S, Ctrl+Shift+S (Save As) and Ctrl+R (Run).
- **Model Builder** (left): the parts of the model, sorted by kind. You see:
  - the mesh file;
  - each element group with its material;
  - the loads and boundary conditions of the mesh file;
  - the solver;
  - the output modules.

  Select a part to see its parameters on the right.
- **Workspace** (middle), with four tabs:
  - **Graphics:** a summary of the model.
  - **Input File:** the text of the `.pro` file. You can edit it here; the
    Model Builder follows your changes.
  - **Mesh:** the mesh, or the deformed mesh of a step after a run.
  - **Results:** a graph of the GraphWriter output.
- **Messages** (below the workspace): what the analysis prints, as with
  the `pyfem` command. A failed run shows its full error message here.
- **Settings** (right): the parameters of the selected part
  (**Properties**), and the solver and output modules that run in every
  step (**Analysis Loop**).

The GUI has the look of Windows. On Windows, the system draws the controls itself.
On Linux and macOS, a theme imitates Windows 11. In WSL, the GUI uses the fonts and
icons of your Windows; on other systems it uses similar ones. The GUI always uses
light colours.

## A first analysis

This example uses the large-deformation analysis of a cantilever beam in
`examples/ch03/NewtonRaphson.pro`.

1. **Open the model.** Choose **Open** and select
   `examples/ch03/NewtonRaphson.pro`. The Model Builder shows the element
   group `ContElem`, its material, the prescribed displacements and the
   force from `NewtonRaphson.dat`, the `NonlinearSolver`, and the output
   modules `MeshWriter` and `GraphWriter`.
2. **Look at the mesh.** Open the **Mesh** tab. The legend gives the
   element groups and their element types.
3. **Change a parameter.** Select `material (PlaneStress)` in the Model
   Builder and change `E` under Properties, or edit the text in the
   **Input File** tab. The title bar shows `*` while there are unsaved
   changes.
4. **Run.** Choose **Run** (Ctrl+R). The GUI saves the file first. The
   analysis runs in a separate process, so the window stays responsive.
   **Abort** stops a run at once.
5. **View the results.** After a successful run, the GUI opens the
   **Results** tab. Choose the GraphWriter file and the columns for the x
   and y axes. For this example: the vertical displacement `disp` of the
   loaded node against the load factor `load`.

   ```{figure} ../img/gui/gui_results.png
   :alt: The Results tab with the load-displacement curve
   :width: 90%

   The Results tab: the columns of the GraphWriter output against each
   other.
   ```

6. **View the deformed mesh.** In the **Mesh** tab, choose **Results**. Then
   choose:
   - the step, that is, the MeshWriter output file;
   - the field for the colours;
   - the scale of the displacements. The GUI chooses a scale itself when
     the step changes.

   **Mesh** shows the undeformed mesh again.

Use the toolbar of a plot to zoom, pan or save it as an image.

## Set parameters

```{figure} ../img/gui/gui_settings.png
:alt: The Settings panel with the material parameters and the analysis loop
:width: 40%

The Settings panel: the parameters of the material, and the analysis loop.
```

The **Properties** form shows the parameters that the selected part
declares, with their type and default.

- **Required parameters** are marked with `*`.
- **An empty field** uses the default. The default is shown in grey in the
  field.
- **Choices**, such as `failureType`, are drop-down lists.
- **Out of range:** a value outside the allowed range, for example
  `nu = 0.7`, is written to the file but marked in red. Text that PyFEM
  cannot read is refused.
- **Unknown keys:** keys in the file that the part does not read are marked
  with `!`. Usually this is a typing error, such as `thick` for
  `thickness`.
- **Keys read by the element:** some keys in a material block are read by
  the element, not by the material, for example the density `rho` of the
  continuum elements. They are listed under *Read by the … element*.
- **The drop-down list at the top** changes the type of the part, for
  example from `PlaneStress` to `PlaneStrain`. The other keys stay.

Every change is written to the text of the input file, so the Input File
tab always shows the complete model. The parameters of each class are also
listed in its page of this manual.

The loads and boundary conditions in the mesh file are shown as tables, but
can't be changed in the GUI yet. Edit the mesh file to change them.

## Change the analysis loop

In every step, PyFEM runs the solver and then each output module in
`outputModules`, in order. The **Analysis Loop** panel shows this loop as a
column of cards. Below it, **Output modules** and **Solvers** list the
modules you can add.

- **Add an output module:** drag it from the list into the loop, at the
  place where it should run, or double-click it. The GUI adds it to
  `outputModules`.
- **Change the order:** drag a card to another place.
- **Remove a module:** drag its card out of the loop, click its `x`, or
  select it and press Delete.
- **Replace the solver:** drop another solver on the solver card.
- **Select a card** to show the parameters of the module under Properties.

(gui-geometry)=
## Make a mesh

```{figure} ../img/gui/gui_geometry.png
:alt: The Geometry page with a layered beam, meshed with hexahedra
:width: 100%

The Geometry page with the meshed beam of the tutorial.
```

The **Geometry** tab of the ribbon opens a page where you make 3D solids and mesh
them with Gmsh. The [tutorial](#layered-beam-gui) builds a complete model.

1. **Make the solids** with the *Geometry* menu of the page, or import a STEP
   file with its *File* menu.
2. **Name the parts** with the *Groups* menu:
   - *Name elements of a solid*: every solid needs a name, which becomes an
     element group;
   - *Name nodes on picked faces*: a node group, for the supports;
   - *Name surface*: a surface for a load. PyFEM needs faces with 4 nodes here,
     so use Hex8 elements, or the sides of a Wedge6 mesh.
3. **Generate the mesh.** Choose the element type in the toolbar of the page and
   click **Generate Mesh**.
4. **Use the mesh.** Click **Use in Model** and choose the mesh file. A model
   that was never saved first gets a file name. The GUI then:
   - writes the mesh file and makes it the `input` of the model;
   - adds a `SmallStrainContinuum` with an `Isotropic` material for each new
     element group, and a `DistributedLoad` for each new surface. Blocks that
     are already there do not change.
5. **Complete the model.** Set the material constants, and `trac` or `pressure`
   of the loads, under Properties. A new model has a `LinearSolver`, which applies
   the load in one step; for a nonlinear analysis, choose another solver in the
   Analysis Loop. Add the supports to the mesh file, with the
   names of the node groups:

   ```text
   <NodeConstraints>
     u[Left] = 0.0;
     v[Left] = 0.0;
     w[Left] = 0.0;
   </NodeConstraints>
   ```

To change the mesh later, generate it again and click **Use in Model** with the
same file. Supports on node groups stay. Entries on node numbers are left out,
because the numbers change. The Messages panel lists them, and the old file is
kept with `.bak` after its name.

The page has its own **File** menu for its geometry, which is stored in a
`.mproj` file. While the page is open, Ctrl+N, Ctrl+O and Ctrl+S work on the
geometry. The toolbar at the top of the window always works on the input file.

To make a geometry with a script, see [Making meshes with Python](#meshing-with-python).

## New models and saving

**New** starts a model from a short template with a `LinearSolver`, a
`MeshWriter` and an `OutputWriter`. It expects the mesh in `mesh.dat`. Add
the element groups in the Input File tab. The first time you run or save a
new model, the GUI asks for a file name.

Before **New**, **Open** or closing the window, the GUI asks whether to
save unsaved changes: **Save**, **Discard** or **Cancel**.

## What the GUI does not do (yet)

- It makes 3D meshes only. For 2D meshes, use Gmsh or another program, or
  write the `.dat` file yourself; see [InputReader](../io/InputReader.md).
- It shows loads and boundary conditions but can't edit them.
- 3D results are shown as coloured points, not as a shaded surface. Use
  ParaView with the MeshWriter output for 3D models.
