# Desktop GUI

`meshioplusplus-gui` is a desktop application over the meshio++ Python API: a [VTK](https://vtk.org) viewport, a document panel and an embedded [IPython](https://ipython.org) console in one Qt ([PySide6](https://doc.qt.io/qtforpython-6/)) window. It is a separate package, so Qt and VTK never become dependencies of `meshioplusplus` itself.

```sh
pip install "meshioplusplus[gui]"                 # or: pip install meshioplusplus-gui
meshioplusplus-gui part.vtu result.vtu
```

It covers post-processing (colour by field, volume or boundary, edges, colour maps, screenshots), every public operation through generated forms, CAD pre-processing (face and edge picking on B-rep models, meshing, sizing and boundary layers from selections), transient results (a time slider over [sequences](./sequences.md), line probes and plots), and macros. Every action is a replayable line of Python, and a session exports as a [pipeline](./pipeline.md).

![The viewport toolbar, colour-map preview and Model Tree around a hexahedral mesh coloured by displacement](/images/desktop-gui.png)

Browse the [desktop workflow gallery](./gui-gallery.md) for a visual guide to workspace settings, sketches, mesh controls, solver tools, result analysis and offline examples.

## Offline documentation

Choose **Help → Documentation** for the full manual or **Help → Desktop guide** for this page. Installed packages open their own version of the site in your browser. Search, navigation and illustrations work offline while the desktop is running. The separately hosted interactive web viewer, Doxygen reference and external links require a connection. **Help → Online documentation** always opens the published site.

## Desktop workspace

### Navigate the viewport

Choose a walkthrough on the start page and click **Start tutorial** to open its steps. Drop a mesh into the empty viewport, open a time series or project, or choose **Browse sample gallery**. The top right of the menu bar keeps pinned commands beside Undo, Redo and Theme. On narrow windows the ribbon groups camera directions under **Views** and switches to icons with group labels when space runs out.

The toolbar above the mesh stays available when you fold the ribbon with **Ctrl+F1**. Switch documents on the left, frame the active mesh or select entities in the middle, and choose a field on the right. Choose **(solid)** to clear field colouring. The **Documents** panel previews each colour map and groups layer actions below the file list. In **Model Tree**, expand a branch to see the individual blocks, regions or fields. Saving a scene reveals the restore controls.

A fitted view adjusts when you open panels or resize the window. Moving the camera manually keeps your chosen framing. The viewport follows the window theme. Choose **View → White viewport** to keep a white background across themes, including in snapshots. The desktop remembers this choice. Headless rendering still defaults to white.

The status bar shows the current picking mode. Use its menu to switch from rotation to a selection tool. For a numerical field, **Documents → Colour range** shows the limits used by the renderer. **Lock** keeps the current limits, **Set range** accepts explicit bounds and **Auto** follows the data. Use the arrow beside the range mode to move the legend between the right and bottom edges.

### Desktop preferences

Choose **Settings → Preferences** or press **Ctrl+,**. Use **OK** to apply changes or **Cancel** to discard them. **Restore Defaults** resets all tabs for review before you apply. The desktop saves these choices with the workspace on close. Launching with `--fresh` leaves the saved preferences alone.

![Interaction preferences for selection radius, X-ray opacity and playback speed](/images/desktop-preferences.png)

| Tab | Controls |
| --- | --- |
| Appearance | Choose dark, light or high contrast, keep the viewport white, use icons only in the ribbon or reduce motion by disabling dock animations. |
| Interaction | Set the selection brush radius (20 px by default), X-ray opacity (35% the next time X-ray is enabled) and timeline playback speed (4 fps). |
| Files | Show the start page at launch, choose a project folder autosave interval (5 minutes) and set the recent mesh limit (12). Zero turns either option off. Lowering the limit trims the recent list. |

**Settings → Quick access** manages pinned commands. **Settings → Keyboard shortcuts** edits bindings and shows conflicts.

### Keyboard inspection

Hold **Alt** to reveal numbered ribbon tabs. Press **Alt+1** through **Alt+7** to select a tab, then **Down** to enter its tools. Use the arrow keys to move between tools and **Up** to return to the tabs. Closing a modal dialog restores focus to its invoking control when it is still available.

| Shortcut | Action |
| --- | --- |
| **Ctrl+Shift+F** | Filter the colour fields. Type part of a name and press Enter to use the first match. |
| **Ctrl+G** | Enter a node or cell ID, or use `xyz 1.5 0 2` to locate the closest node on the displayed shape. While picking a line or measurement, use this shortcut for each node. |
| **Enter** in the entity table | Frame the current node or element using its original ID, even after sorting or filtering. |
| **Ctrl+Shift+H** | Review **View → Recent messages**. Use **Ctrl+C** to copy selected text and **Esc** to return. |
| **Ctrl+Shift+Y** | Open **Plot → Samples** for the plotted profiles, pinned references and histories. |

**Recent messages** keeps up to 100 messages in memory for each window, newest first. Choose **Clear history** to empty it. Find and viewport queries report original IDs and the active field value when available, using the unit entered for the legend. Working selections list up to five IDs per kind and a count for the rest. The history also includes picking instructions, preflight results, warnings and errors.

Screen readers receive progress updates when the stage changes or progress enters a new ten-percent interval. During playback, rapid steps are combined into one announcement after a pause. A deliberate seek or the last step is announced immediately.

In **Samples**, choose a curve and move through its rows with the arrow keys. **Minimum** and **Maximum** skip gaps and select the first matching sample. **Ctrl+C** copies the selected row with headers and full precision. **Locate** or **Enter** marks the sample on a live profile or seeks a transient history. Pinned profiles and standalone histories can be inspected and copied. Use **Plot → CSV** for all curves.

### Find a tool

Choose **Panels** beside the ribbon tabs to open tools for the current task. For example, on **Results** choose **Path probe**, enter the vertices, choose a point field and press **Probe**. The chart appears directly under the button. Expand **Sampling options** to adjust spacing or **Build from geometry** to use an existing edge or section. Collapsing a section keeps its values active. Expand it again to review or change them.

| Ribbon tab | Panel groups in Window |
| --- | --- |
| CAD | Geometry |
| Mesh | Mesh |
| Solve | Materials and loads, Solver and studies |
| Results | Results and plots |
| Tools | Workflows and learning |

**Find command** works from every tab. Pin frequent actions to [quick access](./gui-gallery.md#group-1). In **Tools → Panels → Workflow tools**, type part of a calculator name and select a suggestion. Switching calculators keeps your inputs while the window stays open.

### Keep the viewport controls focused

In **Documents → Display**, choose a result under **Colour by**. **Component** appears for fields with multiple components. When a point vector is available, choose it under **Deform by** to reveal **Scale** and **Undeformed**. Select **(undeformed)** to return to the original geometry. The colour settings remain available throughout.

During playback, open the circled **i** beside **Loop**, **Once** or **Ping-pong** for an explanation of the range and direction. In the entity table, the **i** beside the numeric filters explains how **Min** and **Max** include their endpoints.

### Understand a parameter

Look for a circled **i** beside an input. Hover for a hint, click for a longer look, or focus the input and press **F1**. Press **Esc** to dismiss the explanation. Every input in **Workflow tools** has help, including the text boxes for lists and JSON.

- In **Thermal setup**, work through **Flow conditions**, **Heat transfer**, then **Thermal inertia and time step**. Open the help for **Kinematic viscosity** to check how to convert dynamic viscosity. [See the example](./gui-gallery.md#parameter-help).
- In **Study**, choose **latin** to set the number of runs and the seed, or **factorial** to set the number of levels per parameter. Switching back restores the values you entered.
- In **Fasteners**, choose **listed** to type positions instead of specifying a circle. In **Streamlines**, expand **Seed shape and clipping** and choose **ring** to set its radius.


![Results panels and a temperature event on the mesh](./public/images/desktop/task-panels.png)


#### Navigation cube

The cube at the top right of the viewport turns with the model and takes you to a view. Views are Z-up: Front looks along +Y, Right along -X and Top along -Z, and **Reset** (`R`) shows the front, right and top. A mesh that is flat in XY opens from the top.

| Part | Action |
| --- | --- |
| A face, edge or corner of the cube | Look at the model from there |
| The cube itself, dragged | Turn the model freely |
| The four triangles | Turn by 45° |
| The two curved arrows | Roll by 45° |
| The house | Go to the home view |
| The double arrow | Look from the opposite side |
| The icon at the bottom right | Fit the view, switch between orthographic and perspective, or hide the cube |

Turns are animated unless **Reduce motion** is on. Every pane of a split view has its own cube, and *Link cameras* moves the others along. A click on the cube never selects cells, and snapshots leave it out. **Nav cube** on the **Home** tab shows or hides it; the separate axes in the corner start hidden behind **Axes**.

### Open a model

Open one or more files with **Ctrl+O** or drop them into the window. The application reads them in order. Click a document name to make it active. Its checkbox controls visibility independently. The panel lists the most common cell types, with the full breakdown in the tooltip. The status bar counts points, cells and fields in the active document.

| Ribbon tab | Tasks |
| --- | --- |
| **Home** | Fit an isometric view with **Reset** (`R`), align to a side with **Views** or the [navigation cube](#navigation-cube), switch projection with **Ortho**, toggle axes and edges, isolate the active document, show all layers or save a PNG. **Scenes** opens the [Model Tree and saved views](#saved-scenes-and-layers). **Store** remembers one camera for the window and **Recall** restores it, including projection. |
| **CAD** | Build a new part or edit a STEP or BREP solid. Draw profiles, combine solids, edit the feature history and detach the surface for meshing. Requires the [CAD extra](#cad-modeling). |
| **Mesh** | Clean, extract a surface or skin, flip normals, mesh CAD selections or open **All tools** for parameter forms. Use Undo to restore the previous mesh. |
| **Solve** | Define materials, sections and conditions, check the problem, exchange solver cases and monitor runs. |
| **Results** | Open a series, restore solid colour, set or reset the field range, create line probes and show plots. Choose a field and colour map in Documents. |
| **Inspect** | Switch between rotation, face picks and edge picks. **Quality** runs `compute_quality` and shows its report in the console. |
| **Tools** | Open, save or close documents, run or record macros, export a pipeline and reopen hidden panels. |

Use **File → Macros** to run a saved macro, **Edit** for undo and redo, and **View** for display and ribbon settings. **Window → Switch document** lists open documents and marks the active one. The **Window** menu also switches viewport layouts and reopens hidden panels. **Help** includes command search, keyboard shortcuts, the desktop guide and version information.

**Find command** (`Ctrl+Shift+P`) searches available actions and the operation catalogue. Type a name with spaces or underscores. Press Enter for the first result or double-click a result. Choose **Settings → Preferences → Appearance** to show only icons. The chevron or `Ctrl+F1` collapses the ribbon. Select a tab to expand it. The **Console** button shows the IPython dock, initially hidden to leave room for the mesh.

**Wireframe** and **Points** are alternative representations. Toggle the selected mode off to return to shaded faces. **X-ray** switches between your preferred opacity and 100%. These controls preserve the underlying mesh. Display and visibility commands replay in macros. Camera position, axes and panel layout are local to the window.

```python
session.set_view(representation="wireframe", opacity=0.35)
session.show_layers(isolate=True)
session.show_layers()
session.set_view(representation="surface", opacity=1.0)
```

See the [desktop display notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/80_desktop_display.ipynb) for a comparison of the three representations.

## A shell over commands

The window never changes a mesh itself. Each document command runs in the console namespace and is appended to the session log.

| You do | The window runs |
| --- | --- |
| File → Open | `session.open('part.vtu')` |
| pick a field in *Colour by* | `session.set_view(color_by='point:T')` |
| Mesh → Surface | `session.apply('extract_surface')` |
| Mesh → All tools → `remesh, target_edge_length=0.05` | `session.apply('remesh', target_edge_length=0.05)` |
| Edit → Undo | `session.undo()` |

The console sees the same objects: `session`, `mio` (the `meshioplusplus` module), `np`, and `mesh`, the active document's mesh. Typing works like clicking, and rebinding `mesh` replaces the active document's mesh (undoably):

```python
mesh = mio.clean(mesh)                       # the viewport updates
session.apply("remesh", target_edge_length=0.02)
session.apply("extract_skin", as_new="skin")  # a new document instead
mio.compute_quality(mesh)                             # anything that is not a Mesh is just returned
```

`session.apply(op, ...)` calls `mio.<op>(mesh, ...)` on the active document (or `document=`): every public meshio++ operation is available without the GUI knowing about it. A returned `Mesh` replaces the document's mesh, or becomes a new document with `as_new=` (and the source document is hidden, since both draw in the same place); any other result is returned and the document is left alone.

Operations, reads, writes and macros run on a worker thread. The core releases the GIL while it works ([threads and the GIL](./architecture.md#threads-and-the-gil)), so the window keeps drawing; the console is disabled until the command finishes. Every command that takes a document names it `document=` (the active one when omitted).

## Macros

**File → Macros** accepts Python scripts and [CLI pipeline JSON](./pipeline.md). Choose **Run macro file** to open either format. For JSON, check the output path and working directory and expand the details to review the instructions before running. The CLI reads and writes files on disk and reports results to the console. It leaves open meshes unchanged. Run only trusted files, as the pipeline can replace existing output files.

Choose **Save session as macro** and select **CLI pipeline** or use **Export CLI pipeline** directly. Start with one mesh opened from disk and apply supported operations. If the mesh has no recorded save, choose the output path when prompted. Export writes instructions only. View changes are skipped. For multiple documents, custom Python or unsupported operations, choose **Python** instead. The Pipeline Graph editor also exports CLI JSON and lets you choose both mesh paths.

A Python macro is a plain Python script run in the session namespace, so it can use `session`, `mio`, `np` and `mesh` like the console. Commands inside a macro are not logged one by one: the log records the `session.run_macro(...)` call, so a saved session replays to the same state.

```python
# macros/clean_and_skin.py
mesh = mio.clean(mesh)
session.apply("extract_skin", as_new="skin")
session.set_view(color_by=None, show_edges=True)
```

| | |
| --- | --- |
| `%macro list` | the macros found, by name |
| `%macro run clean_and_skin` | run a named macro, or a file path |
| `%macro save session.py` | write the session log as a Python macro |
| `%macro save steps.json` | export a compatible session with recorded input and output paths |
| `%macro run steps.json` | execute a CLI pipeline on disk |
| `%mio info part.vtu` | a [`meshioplusplus` CLI](./cli.md) verb, on files (`session.cli([...])`) |
| File → Macros | the same list, *Run file…* and *Save session as macro…* |

Named macros are the `*.py` and `*.json` files of `$MESHIOPLUSPLUS_GUI_MACROS` (folders separated by `os.pathsep`), `~/.config/meshioplusplus-gui/macros/` (`$XDG_CONFIG_HOME` is honoured) and `./macros`, in that order. The first folder wins on a name clash, with Python first inside each folder. Use a full path to select another file.

### Without a window

Macros also run without Qt, for batch work and CI:

```sh
meshioplusplus-gui --macro steps.json --headless
meshioplusplus-gui part.vtu --macro clean_and_skin.py --headless
meshioplusplus-gui part.vtu --macro clean_and_skin.py --headless --screenshot part.png --save-log replay.py
```

`--headless` imports neither Qt nor VTK unless `--screenshot` asks for an off-screen render, which needs an OpenGL-capable VTK build (EGL or OSMesa where there is no display). From Python, the same session object works without the window:

```python
from meshioplusplus_gui import Session

session = Session()
session.open("part.vtu")
session.run_macro("clean_and_skin")
session.save("out.vtu")
```

## Performance

Python only carries control flow; the mesh data never passes through a Python loop.

- The core reads and computes in C++ with the GIL released and returns numpy arrays without copying.
- The VTK adapter (`meshioplusplus_gui.vtk_adapter.mesh_to_vtk`) hands points, point data and the connectivity of a single-block `int64` mesh to VTK **without a copy**. `numpy_to_vtk(deep=False)` keeps the numpy owner alive on the VTK array.
- Copies are made only where the layouts differ: 2-D points padded to 3-D, several blocks concatenated into one connectivity array, higher-order Lagrange cells permuted into VTK's order (with the VTU writer's table), cell data concatenated block-major.
- *Draw: surface* renders the boundary from `extract_surface`, with cell data carried through `surface:parent_cell`. A mesh holding polyhedra is always drawn that way.

The colour maps are meshio++'s own tables, the ones [terminal rendering](./tui.md) and the SVG writer use, so a field reads the same in every viewer.

## Relation to the other viewers

| | GUI (this page) | [`view()`](./viewer.md) Polyscope (legacy) | [browser](./viewer.md) | [terminal](./tui.md) |
| --- | --- | --- | --- | --- |
| install | `meshioplusplus[gui]` | `meshioplusplus[viewer]` | nothing extra | nothing extra |
| editing and operations | yes, logged and replayable | no | no | no |
| console and macros | IPython | no | no | no |
| needs a display | yes (`--headless` does not) | yes | no | no |

Polyscope stays as the legacy desktop backend of `view()`; nothing about it changes.

## Operation forms

*Mesh → All tools* (Ctrl+R) lists every public function whose first parameter is a mesh, with a search box. The form is generated from the function's signature and docstring: booleans become check boxes, numbers spin boxes, values the help quotes as alternatives (``"laplacian"`` or ``"taubin"``) a drop-down, and anything else a text field read as a Python literal. Only the fields that differ from the defaults are written, so the logged line stays short: `session.apply('smooth', method='taubin', iterations=5)`. *Result as new document* adds `as_new=`.

## Progress and cancellation

Operations run inside `mio.progress_context`, so the status bar shows the core's progress and stage, and *Cancel* (or `session.cancel()`) stops the command. Cancellation lands at the operation's next checkpoint: the long kernels check it (tetrahedralization, octree meshing, `fit_cad`, volume adaptation and optimization, sequence reads), short operations finish first. A cancelled command leaves the document as it was and is not logged.

## Export as a pipeline

*Tools → Pipeline* (or `session.export_pipeline("steps.json", input_path="part.vtu", output_path="out.vtu")`) writes the logged `session.apply(...)` lines as a [pipeline](./pipeline.md) settings file, mapping each operation and keyword to the pipeline's step and key names. `mio.run_pipeline` and the CLI then replay the session without the GUI. View changes are skipped; a line with no pipeline step (a CAD command, an operation the pipeline does not offer) raises an error that names it.

## CAD modeling

Install the optional solid modeler with `pip install "meshioplusplus-gui[cad]"` and restart the desktop. It loads CadQuery and OpenCASCADE when you build or import a solid. The standard mesh viewer and existing CAD pre-processing commands remain available without this extra.

![CAD ribbon and feature history for a mounting plate with a raised boss and four counterbores](/images/desktop-gui-cad-model.png)

### Build a part

1. Choose **CAD → New**. The first form proposes a box. Enter length 80, width 52 and height 10, then **Apply box**. Coordinates and lengths use millimetres. The bottom face is centred on X and Y at the given Z.
2. Select **Cylinder**, choose **Union**, set radius 16, height 17 and Z to 10. Apply the feature. Choose **Hole** with diameter 19 along Z to drill through the boss and plate.
3. Use the arrow beside **Hole** for **Counterbore**. Place one at X = 30 and Y = 16. The drill cuts through the part. The larger recess starts at the first surface below the drill along negative Z.
4. Double-click the cylinder in the feature list, change its height and choose **Update feature**. The remaining operations rebuild in order. **On/off** suppresses or restores a feature. The arrows change its order. **Delete**, **Undo** and **Redo** let you revise the design. A failed rebuild leaves the previous geometry intact.

The [mounting plate notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/85_desktop_cad.ipynb) constructs the illustrated model with rounded corners and four counterbores. The small arrows on the ribbon and the dock’s operation list expose the additional tools.

### Sketch and edit

- **Sketch** extrudes a closed XY polygon. **Revolve** uses radius and height pairs around the local Z axis. Open *Draw profile* to click vertices on a millimetre grid. Drag to move, right-click to remove or type precise pairs such as `0,0; 30,0; 30,10; 10,10; 10,25; 0,25`. The last segment closes automatically.
- **Extrude** uses a planar face picked in the view. Positive distances add material and negative distances cut into the solid. **Fillet** and **Chamfer** use edge picks. Hold Shift to extend a selection, or type zero-based edge indices separated by commas. The default `all` applies to every edge. Check indices after upstream changes because those changes can renumber topology.
- **New**, **Union**, **Subtract** and **Intersect** control how a primitive or profile affects the active part. **Combine** takes a snapshot of a second open CAD document. Later edits to the tool document leave that snapshot unchanged.
- **Move**, **Rotate**, **Mirror**, **Scale** and the linear and circular patterns act on the whole part. Pattern counts include the original. Angles use degrees.

![Snap grid with an editable L-shaped profile](/images/desktop-gui-cad-sketch.png)

### Editing a hole pattern

**CAD → Recover** (or *Recover hole pattern…* in the CAD dock) turns a drilled plate, a scan or a mesh as well as an editable solid, into a solid whose holes are one feature. It [recognises the holes](./recognize_holes.md) of the active document, lists the grids and bolt circles they make, fits the solid with `fit_cad` and opens it in a new document with the faces of the chosen pattern selected. The source document does not change. From the console:

<!--pytest-codeblocks:skip-->

```python
session.recover_hole_pattern(document="plate")             # the only pattern
session.recover_hole_pattern(0, model="grid")              # a square: choose
session.cad_feature("HoleGrid", index=0, diameter=8)       # or pitch_x, pitch_y
session.cad_feature("HoleCircle", index=0, radius=25)      # or diameter
```

A `HoleGrid` has one diameter and two pitches and stays centred where it was; a `HoleCircle` has one diameter and a radius about the same centre. Holes sit on the sites of the fitted pattern, so a hole found slightly off its site moves onto it, and an empty site stays empty. The feature takes the original holes out and drills the new ones, so it can be edited, suppressed (which brings the original holes back), undone and saved in a `.mppcad` model or a project like any other feature.

Every edit is checked before it replaces the model: each opening lies wholly inside its planar face, the holes stay apart, the solid is valid, the volume changes by exactly what the new holes hold, and the solid read back from a STEP file has the same volume and surface. An edit that breaks through an outer edge or runs into a boss, a neighbouring hole or another feature is refused, and the previous model stays. Only plain through and blind holes can be edited: a pattern of counterbores is refused with that reason.

### Exchange and meshing

Use **CAD → Import** for a STEP, BREP or editable `.mppcad` file. An imported solid is the base of a new feature sequence. The originating application’s construction history is unavailable. For a STEP file already open through the standard reader, choose *Edit a copy of the STEP source* in the CAD dock.

**Save CAD** offers an editable `.mppcad` model or a STEP or BREP export of the current shape. An editable model embeds the imported base, Boolean operands and ordered feature parameters. Projects also store this editable representation and need the CAD extra to reopen it. Exporting an exchange file leaves the editable design marked unsaved.

Use **CAD → Surface** to create an independent triangle mesh of the displayed boundary. The original solid remains in Documents. For prescribed surface sizes, export STEP and reopen it through the normal STEP reader with the CAD meshing provider described below.

## CAD pre-processing

A STEP or IGES read (through [OpenCASCADE](./formats/step.md)) or a CAD JSON model opens as a tessellation whose cells carry their B-rep face and edge ids, with the model in `mesh.info["brep"]`; models without edge cells get their edges sampled from the B-rep and drawn on top. The Picking group on the Inspect tab switches the left mouse button between rotating, picking faces and picking edges: a click selects the entity under the cursor, shift-click adds and ctrl-click removes, each logged as `session.select(faces=[2], mode='add')`. The selection is highlighted in orange.

| Command | What it runs |
| --- | --- |
| Mesh → CAD meshing → Surface | `session.mesh_surface(0.1, face_size=0.02)`: `mesh_cad_surface`, the selected faces and edges sized by `face_size` / `edge_size` |
| Mesh → CAD meshing → Volume | `session.mesh_volume()`: `tetrahedralize` on the surface mesh |
| Mesh → CAD meshing → Layers | `session.boundary_layer(0.01, num_layers=3)`: `boundary_layer` on the selected faces, or the whole surface |

A meshed surface keeps its `cad:face` / `cad:edge` ids, so faces stay pickable after meshing. Each command makes a new document (`as_new=`) and hides its source. STEP and IGES need a meshio++ built with OpenCASCADE; CAD JSON models need no kernel.

## Transient results

Open **Results → Series** or **File → Open series…** to load a [time series](./sequences.md) as one document. The command line accepts `--series 'run/*.vtu'` and the console accepts `session.open_series('run/*.vtu')`. The viewer reads steps on demand. **Results → Set range** fixes the colour scale so the same colour represents the same value throughout playback.

![A moving heat source with its live temperature profile, a pinned earlier profile and a node history linked to the playback bar](/images/desktop-gui-playback.png)

### Review a time interval

- Drag the slider to preview a step number and its time. Release to load that frame. Type a **Step** number or enter a physical time in **t** and press Enter to jump to the nearest available sample. The toolbar counts from 1. Python uses zero-based indices, so step 8 corresponds to `session.set_step(7)`.
- Set **From** and **To** to limit playback. The outer step buttons jump to these endpoints. The arrows beside Play move one frame at a time. Reset restores the full interval.
- Choose **Once**, **Loop** or **Ping-pong** and toggle the double left arrow for reverse playback. Adjust the target speed from 1 to 30 frames per second. Loading and rendering large frames can reduce the actual rate. Playback records the final step in the macro log. Save mesh edits before switching steps.

### Compare simulation and measurements

![A simulated temperature history and synthetic thermocouple readings with the largest absolute error marked in orange](/images/desktop-gui-errors.png)

1. Open a mesh or series. Choose **Results → Import data** and select a UTF-8 table. The preview shows up to eight records. Check the delimiter (comma, tab, semicolon or pipe), header setting and time column. Check one or more value columns. Each data row must have the same number of columns.
2. Match the time and value units to the simulation. Each conversion multiplies by a scale and then adds an offset. For example, enter `0.001` as the time scale to convert milliseconds to seconds. Value settings apply to all checked columns. Unit labels in headers are descriptive. The app does not infer conversions.
3. Choose **Import**. Times must be finite and strictly increasing. Empty cells, `NA`, `N/A`, `null` and nonfinite numeric readings give gaps. An invalid column cancels the entire import. Dashed curves show observations. Saving the project embeds the converted samples, so reopening does not require the table. Replaying a recorded import command still needs the file.
4. Add a simulation history or import another curve. With at least two time histories, choose **Plot → Errors** and select **Prediction** and **Reference**. Prediction times must increase strictly. The app linearly interpolates the prediction at each reference time without extrapolating or filling gaps. Each matched pair carries equal weight. The signed error is prediction minus reference.
5. The chart reports matched samples, bias (mean signed error), mean absolute error (MAE), root mean square error (RMSE) and peak absolute error. **Go to largest error** seeks the nearest available simulation frame. **Export errors** writes time, reference, interpolated prediction and signed residual. Unmatched readings remain in the file with unavailable values left blank.

The equivalent import command is `session.import_history("sensor.csv", 0, [1, 2], time_scale=0.001)`. Column indices start at zero. **Plot → CSV** labels imported samples as `observed`. Remove one curve from **Statistics** or use **Results → Clear** to clear all plot data.

### Track a group over time

![Minimum, mean and maximum temperatures of 48 nodes with sample coverage and IDs of the nodes responsible for the extrema](/images/desktop-gui-group-history.png)

1. Open a series and choose **Inspect → Data**. Select a node or element field column. Choose a set, filter the table or select individual rows. **Group history** uses the selected rows when present and all matching rows otherwise. With no filters or selection it uses the whole mesh.
2. Choose **Minimum, mean and maximum** to get three curves in one pass, or choose a single statistic. The app captures the displayed IDs once and resolves them again in every frame. A threshold therefore tracks the original group even when values later cross that threshold. Missing IDs stop the request. Files without explicit IDs need consistent entity ordering.
3. Hover over the chart to see the finite sample count and, for minimum or maximum, the responsible ID. Missing numeric values are excluded. A frame with no finite samples leaves a gap. Each entity has equal weight. **Sum of column** adds the selected scalar values, so a magnitude column sums individual magnitudes. Use a signed component to preserve cancellation.
4. Open **Plot → Statistics**, select an extrema curve and choose **Go to minimum** or **Go to maximum**. The app seeks the exact frame and focuses the mesh on the responsible node or element. The first occurrence wins a tie. Mean and sum curves jump to the frame only. Projects retain sampled curves, counts and source IDs.

For example, `session.time_histories("cell", [12, 19, 34], "cell:S", "von_mises", statistics=("min", "mean", "max"), group="Root")` tracks three elements. Pass `None` instead of the list to use every current element ID.

### Compare curves

![Four temperature histories and their colour-matched statistics on a moving heat source](/images/desktop-gui-statistics.png)

1. Open a series, choose **Inspect → Data** and select a node or element field column. Use Ctrl or Shift to select several rows, then choose **History**. The app reads each step once and adds the curves together. Missing IDs or cancellation leave the existing plot intact. The equivalent Python command is `session.time_histories("node", [282, 290, 299, 304], "point:Temperature")`. When the file supplies no IDs the rows must retain their order across frames.
2. Open **Plot → Statistics** to pause playback and compare the curves. Colour swatches match the chart. **At min** and **At max** give the first occurrence of each extreme in time or distance. Select a history and use **Go to minimum** or **Go to maximum** to seek the exact sample and locate its source when available. For a live line these buttons mark the sample on the mesh. Pinned profiles retain their statistics without a link to the original geometry.
3. **Copy table** puts full-precision values on the clipboard as tab-separated text. Mean and root mean square (RMS) weight each finite sample equally. The signed trapezoidal integral uses actual time or distance intervals, skips gaps and requires an increasing axis with at least one adjacent finite pair. A dash means the statistic is unavailable.
4. **Remove history** deletes just the selected history. **Save chart** on the Plot toolbar exports the displayed figure as a 200 dpi PNG or a vector SVG or PDF. Use **CSV** for the underlying samples.

### Pick a line on the mesh

![The line from A to B across a heated bar with a selected sample, its live temperature and a dashed reference profile](/images/desktop-gui-probe.png)

1. Display an undeformed mesh with numeric point data. Choose a point field and click **Results → Pick line**. Playback pauses. Click near a node on the active mesh to mark **A**, then a second node for **B**. Press **Esc** to cancel. Picking uses the nearest node of the hit cell. With no point field active the plot samples all numeric point arrays. Vector curves show magnitude.
2. Alternatively, open **Inspect → Data**, choose **node** and a field column, select two rows and click **Probe line**. The first row in the current table order defines A. This works for interior nodes too. Both methods record `session.probe_nodes(start_id, end_id, field=...)` using the displayed IDs. The line stays at the coordinates of the picked nodes in that frame, even on a moving mesh.
3. Choose a live line in **Plot** and click the profile chart. The cursor snaps to the nearest sample along that line. The viewport shows distance from A and, for a single curve, the current value. Play the series to track that distance through time. The overlay appears in the main view while the Plot panel and undeformed mesh are visible.
4. Use the **Line** menu to hide the overlay, reverse A and B, change the interval count or remove just that line. The default 200 intervals give 201 samples. Pinned curves keep their original direction and values. The equivalent commands for the first line are `session.update_probe(0, reverse=True)`, `session.update_probe(0, n=100)` and `session.remove_probe(0)`.

### Compare line profiles

1. Choose **Results → Probe** (`Ctrl+L`). Enter two endpoints, a segment count and an optional point field. Each curve shows values along the line, using magnitude for vectors. Gaps indicate samples outside the mesh.
2. Select **Pin frame** in the Plot panel. Change the step to compare the live solid curves with the dashed reference curves. Pin more frames to compare several times. Choose a frame in the list and click **Unpin** to remove only its reference curves. **Results → Clear** removes live probes, pinned profiles and histories.
3. Add a **Results → History** curve and click the chart to jump to the nearest time. Hover over either chart to read a sampled value. The vertical marker shows the current time.
4. Save the project to keep the sampled references alongside the saved mesh. **CSV** exports rows labelled `probe`, `pinned` and `history`. A pinned profile needs no source series to reopen. Interactive playback still needs the series.

The [FEM post-processing notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/82_desktop_fem_postprocessing.ipynb) uses `session.pin_profiles()` to compare deflection along a beam at two loads. Use `session.unpin_profiles(0)` to remove the first reference.

## Results post-processing

The *Results* ribbon tab and the display panel hold what an analyst looks at first on a result file. Every control is a logged line, so a post-processing session replays as a macro.

- **Components.** A vector field is coloured by its magnitude or by `x`, `y` or `z`; a tensor of six (Voigt `xx yy zz xy yz xz`) or nine components by von Mises (the default), the maximum, middle or minimum principal value, or any entry: `session.set_view(color_by='cell:S', component='von_mises')`. The colour bar is titled `S · von Mises`.
- **Deformed shape.** *Deform* warps the drawing by a node vector field named like a displacement (`displacement`, `U`, `DISP`…) at a scale that makes the largest displacement a tenth of the model size, rounded to two figures: `session.deform()`, or `session.deform('U', scale=1.0)` for the true shape (*×1*). *Undeformed* draws the original outline in grey. The warp follows the time step and never changes the mesh.
- **Min / max.** *Min/Max* marks the smallest and largest value of the coloured field, labelled with the node or cell ID (`max 100.4 @ cell 90`), over the deformed shape; `session.extrema()` returns them with their locations.
- **Colour range.** *Auto* follows the data, *Results → Set range → Lock colour range to current values* fixes the current one, *Results → Set range → Fit colour range to visible documents* spans every document drawn, and *All steps* scans a series once for the range of every step so the colour bar holds still through an animation: `session.fit_range('all_steps')`.

![A cantilever drawn deformed by its displacement, coloured by von Mises stress, with the undeformed outline and min / max markers](/images/desktop-gui-results.png)

### Field explorer

Choose a numeric field and component under *Documents → Colour by*, then open **Results → Explore**. The histogram counts finite field samples over the active mesh. For example, the top tenth of the temperatures in a block can occupy a small volume inside an otherwise cool exterior.

![Thermal block with three temperature contours, the Results ribbon and the field histogram](/images/desktop-gui-field-explorer.png)

1. Click a histogram bar, type both bounds or choose *Top 10%* or *P5 – P95*. The count includes both endpoints. Ties at a percentile can increase the sample count. *Fit colours* maps the colour scale to these limits.
2. Choose *Threshold* to show whole cells. A cell field gives one test per cell. For point data, one matching node suffices unless *Require every node of a cell* is checked. The preview count reports output cells. The faint source mesh still receives picks. *Save interval as element set* stores the component, limits and node rule as a query. It evaluates on the full mesh at the current time step, even when the preview shows only a surface. Open *Inspect → Sets* to highlight, combine or promote it to a region.
3. For a varying, finite point field, release the slider for a single contour or enter up to 32 comma-separated levels and press Enter. *Space in interval* fills the requested number of levels strictly inside the bounds. Use *Preview* to see the surfaces on the displayed geometry.
4. *Extract mesh* creates a separate document on the **undeformed** mesh. It retains parent IDs and colours by `cell:iso:value`. Named source regions may have no equivalent on the new cells. Show the original document again to resume the study.

*Clear filter* removes the overlay. Switching field or component clears it too. Projects remember the active filter. See [the executable thermal example](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/83_desktop_field_explorer.ipynb).

### Result envelopes

A peak can move during a run. **Results → Envelope** finds the extreme at each node or cell independently. In the [three-heater example](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/84_desktop_envelopes.ipynb), each heater governs a different part of the plate. The combined map shows temperatures that need never occur simultaneously.

![Native result envelope with three hot spots, the ranked node list and the governing outlet case](/images/desktop-gui-envelope.png)

1. Choose a numeric field and component under *Documents*. Open **Results → Envelope** and choose all steps of a series or check at least two open cases. Cases contribute their currently displayed frame. The active document supplies the reference mesh.
2. Select *Maximum*, *Minimum* or *Largest magnitude (signed)*. The last choice keeps the sign of the value with the greatest absolute magnitude. Optionally enter an upper limit, then choose *Compute envelope*. Cancel during a long scan to leave the inputs unchanged.
3. The new document contains all three extremes, the span, the finite sample count and a one-based source number for each extreme. Ties use the first source in list order. Non-finite samples are ignored. A location with no finite observations has source zero and undefined extremes. Switch *Colour by* to inspect any output or use *Explore* to save a threshold set.
4. Click a ranked location, enter a file ID or use *Inspect → Query*. *Open governing source* isolates the original case, selects the corresponding step and focuses the entity. Use *Back to envelope* to return. Project files retain the source list and result fields. A saved time-series snapshot cannot reopen other frames, so rebuild from the original series to navigate them.

**Reading limit statistics.** The count includes only values strictly above the limit. For a time series with a limit, use finite, strictly increasing times. The desktop interpolates linearly between consecutive finite samples for the first crossing and duration above the limit. A first observation already above the limit counts from its sample time. Missing intervals contribute to neither exposure nor observed duration. Check observed duration before interpreting a zero exposure.

**Matching cases.** Use consistent units and a common mesh. The tool aligns unique imported IDs, falling back to positional order when both inputs lack IDs. Coordinates, fixed-width cell blocks and connectivity must agree after alignment. Changed meshes require an explicit transfer choice.

**Restart segments.** Choose the active reference mesh, then **Restart segments** to use all frames of the checked time series in list order. Keep the first or last frame at duplicate physical times. The desktop saves this choice and processes the surviving samples chronologically, counting overlapping timestamps once. The earliest surviving extreme wins a tie.

**Transfer and coverage.** Choose barycentric transfer for nodal results or conservative overlap transfer for cell results. The selected scalar component is mapped to the reference mesh. Unsupported locations stay missing. Inspect the unmapped sample count per entity and the list of unmatched reference IDs per source in `result.envelope_info["sources"]`. The round-trip diagnostic gives the maximum absolute difference after mapping the field back to the original mesh, over finite pairs only. It measures lost detail and cannot bound the true solution error.

Enter a reference ID and choose **Plot reference trace** to reread the surviving source frames with gaps at unsupported locations. Keep the original series open. For an interpolated extreme, **Open governing source** opens the contributing frame without assigning the reference ID to a different mesh. See the [travelling pulse example](../example/python/96_desktop_restart_envelope.ipynb).

```python
result = session.envelope("point:Temperature", documents=["Inlet", "Centre", "Outlet"], limit=75)
source = session.governing_source(905, "maximum", open_source=True)
```

### Resolve field units and axes

After opening a result, choose **File → Field units and axes** for the active document. Blank entries use the file's [field unit](./units.md) and world axes. Enter a known unit such as `MPa` or `mm`. Use `K`, `degC` or `degF` for absolute temperatures and `delta_K`, `delta_degC` or `delta_degF` for increments. For local components, supply the three orthonormal right-handed axes as comma-separated XYZ triples. For example, `0 1 0, -1 0 0, 0 0 1` points local X along world Y. Save the project to retain overrides across frames. The source files stay unchanged.

![Local stress axes and MPa assigned in the field units dialog](/images/desktop/field-axes.png)

**Compare** converts A to B's units and axes before computing the chosen component. A difference of absolute temperatures is an increment. Comparisons reject incompatible quantities and mixing known and unknown units. Two undeclared fields retain their original numerical convention. Geometry coordinates must already use the same units. **Link range** uses the first eligible document in alphabetical order as the reference for each field and component. Incompatible groups keep independent ranges. Fixed ranges are excluded.

In the path probe's **Export samples** section, enter an optional CSV unit. Converted samples include a unit column. Vector probes first rotate into world coordinates to project along the path. Review the command log for the units and axes used in each conversion.

### Check section loads

In **Studies & Reports → Section loads**, enter a stress field such as `cell:S` or `point:S`. Supply symmetric components in xx, yy, zz, xy, yz, zx order or all nine in row order. Enter three right-handed orthonormal local axes in world coordinates. Use consistent units throughout, for example MPa and mm give N and N·mm.

Choose a plane point and outward normal. Enter the moment origin or find a node or cell on the active document and choose **Use last Find location for moment**. Use undeformed coordinates for the reference geometry. **Integrate active section** reports world force and moment on the side opposite the normal. On an internal face the cut takes the stress from that side, so reversing the normal at a discontinuity can also change the magnitude.

![Section loads on a beam with the moment origin at the section centre](/images/desktop/beam-loads.png)

Linear tetrahedra, hexahedra, wedges and pyramids contribute constant cell stress or nodal stress interpolated on the core's simplex subdivision. The panel lists intersecting unsupported elements and parents with nonfinite cut samples separately. A partial area and its resultants cover only the included elements. Diagrams and histories require complete cuts.

For **Draw path diagrams**, enter comma-separated XYZ stations inside the solid. Each cut passes through its station perpendicular to the local tangent, using the bisector at corners. Moments refer to that station. The transverse directions are the projected up vector and tangent crossed with up. Choose an up vector away from the tangent.

![Axial force, shear, torsion and bending along a beam with a prescribed stress field](/images/desktop/beam-diagrams.png)

For **Export negative-side balance CSV**, enter the names of two world-coordinate nodal force arrays for reactions and applied loads. The CSV sums each array over nodes on or behind the plane, takes moments about the chosen origin and adds both contributions to the cut action. Every frame includes the three signed contributions and their residual in each component. A static document uses time zero. Supply equivalent nodal loads for distributed forces. No inertial terms or independent couples are inferred.

### Track mesh convergence

Open three meshes of the same model. In **Studies & Reports → Convergence**, select each document and enter its positive characteristic size `h`. Runtime in seconds and peak memory in MiB are optional measured inputs. Specify a nodal field such as `point:T` and, for vector fields, a component such as `y`. A blank component uses the magnitude.

Enter an origin and a nonzero normal for a plane. A positive radius selects a cylindrical wall about the axis through the origin instead. Every vertex of a face must lie within the distance tolerance. The calculation uses exterior linear triangles and splits quads along the first diagonal. It integrates the piecewise linear field on those triangles to obtain the area-weighted average. All matching faces count, including disconnected patches.

**Track supports and compute GCI** sorts the grids from coarse to fine and opens the report. Coverage is the matched area divided by the reference area, which defaults to the coarsest grid's matched area. Lost area is the positive shortfall. Area alone cannot establish that two patches coincide. Check the coverage warning and the element counts before interpreting the plot.

![Report Builder with a grid study approaching an extrapolated surface average of 1.5](/images/desktop/grid-report.png)

The optional solver tolerance is an absolute uncertainty in the reported quantity for each grid. If an adjacent difference is no larger than twice that uncertainty, the report withholds the observed order, extrapolation and fine-grid convergence index. It also explains missing support, oscillation and divergence, and lists both refinement ratios. **Compute GCI** on the Parameter Study tab applies the same diagnostics to the three finest completed rows. See the [quadratic convergence notebook](../example/python/95_desktop_convergence.ipynb).

### Review a result or limit occurrence

Colour the active document by a point or cell result. Open **Studies & Reports → Review**, enter the displayed node or cell ID, a lower or upper bound (or both), the unit and a discussion note. Choose **Pin active result** to record the full-precision sample, physical time, zero-based frame, camera and a PNG of the model with the selected entity marked. The unit is a label and does not convert values.

For a time history, select an occurrence in **Limit events** and choose **Pin for review** on the playback toolbar. The pin records the governing peak, contributing sources, available entity IDs, threshold settings, entry and exit details, and unresolved intervals. A series supplies the frame nearest the peak time. A standalone history keeps its sample index with the current mesh snapshot.

Select a pin, edit the discussion or disposition, and choose **Update decision**. **Save review** writes a ZIP containing the review data, frame images, CSV, a static HTML index and a checksum manifest. Absolute paths in text are redacted. Inspect the images and notes for sensitive model information before sharing. Checksums detect damaged files and do not authenticate the reviewer.

**Open review** checks the package and adds its pins without needing a solver or the original mesh. Extract the archive and open `index.html` for the static view. With the original document open, **Jump to frame** restores the step, field, entity and camera. Activate a rerun and choose **Compare active case** to compare the same sample. Changed inputs or evidence, missing references and a formerly out-of-bounds sample now within limits clear the previous decision. A resolved sample says nothing about other times or locations. For event pins, recreate the matching histories before comparison. Pin the new evidence before approving a revision. See the [heat-transfer example](../example/python/94_desktop_review.ipynb).

### Limit episodes and events

A history that hovers around a limit is easier to review as episodes than as raw samples. `session.history_events` scans the plotted simulated histories (never measured curves) for stretches beyond an upper, lower or band limit. Hysteresis keeps a noisy pulse as one episode: it ends only after the value returns by that distance inside the limit. A minimum duration drops short episodes. Linear interpolation places entry and exit between samples, while hold uses the sample times.

An episode reports its entry, exit, peak time and value, and recovery time (peak to exit). An episode already active at the first sample, or still active at the last, is marked unresolved and has no recovery time. A non-finite sample or a spacing above the maximum gap splits an episode there and lists the interval as unresolved, so missing data is never filled.

Combine channels with `any` (overlap merged), `all` (simultaneous) or `sequence` (each next channel starts within a given time of the previous one). Each occurrence names its earliest contributor and the governing source with the largest excess. Navigate with `next_occurrence`, `previous_occurrence` and `playback_window` (lead-in and follow-up, clamped to the series). The CSV export lists thresholds, durations, source IDs, evidence frames and the unresolved intervals.

```python
from meshioplusplus_gui.events import Limit
out = session.history_events(Limit(upper=75, hysteresis=2, min_duration=0.5), rule="any", path="events.csv")
```

Open **Results → Events**. Choose a simulated history, or combine all simulated histories. To check a region directly, open a series, colour by a cell field, select cells and press **Use selected cells and active cell field**. The dock collects maxima for an upper limit, minima for a lower limit and both for a band. The source list distinguishes even identically named histories. Check the units before combining channels.

1. Set the thresholds, hysteresis, minimum duration and crossing convention. Expand **Crossings and combination rules** for these options. For sequences, set the allowed time between successive entries independently of playback padding.
2. Select **Find events**, then click an interval under the time slider or a row in the table. The taller interval is the current occurrence. **Previous** and **Next** step through the list. **Loop** wraps at its ends.
3. Choose **Show source** to visit the governing sample and highlight the responsible node or cell when its ID and source series are available. **Set range** brackets the occurrence with recorded frames, including lead-in and follow-up from **Playback padding**. Use the normal playback controls to play or repeat that range.
4. Use **Add to report** to copy the source, limit, interval and peak into Report Builder, or **Export table…** for CSV. **Save limits** stores the rule and numeric settings on the current document. Save the project to keep them. Recompute the table after reopening. Saved histories alone cannot restore a missing source series.

![The selected temperature event locates node 115 at the governing frame](./public/images/desktop/timeline.png)

See the [event and report examples](./gui-gallery.md#group-33) and the [FEM notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/82_desktop_fem_postprocessing.ipynb) for a stress-limit example.

### Workspace, presentation and workflow building blocks

Use **Window → Workspaces** to switch between compact, CAD, meshing and results layouts. In **Customise ribbon…**, type a tab or group name to narrow the list. Clearing the search restores the full list and keeps your check marks. Use Down from a tab to enter its tools, Left or Right to move between enabled buttons, Home or End to jump and Up to return. **Find command** explains disabled actions and offers shortcuts to prerequisites such as opening a series or choosing a field.

**Settings → Quick access → Customise quick access…** searches by name or identifier. Pin, unpin or move a command, then accept the changes. Filter **Settings → Keyboard shortcuts…** by command, key combination or context. Hidden rows keep their edits and participate in conflict checks. The editor validates keys and checks conflicts by focus context.

**Save current layout…** records local dock positions, the active tab, hidden groups, compact mode, quick access, viewport layout and splitter proportions. To share the arrangement, use **Export layout…** and **Import layout…**. The JSON includes panel visibility and view choices. Native window coordinates, model contents and file history stay local. Review unavailable commands before applying. Missing pins stay in the list for when their provider returns. **Reset layout** brings the panels and ribbon back without editing the model. [See the workspace controls](./gui-gallery.md#group-1).

Three Qt-free modules back the interface work in the desktop workspace. `workspace` stores a layout and quick access strip by action identifier and finds shortcut conflicts by focus context: a global key overlaps every context, while sketch capture and the viewport do not overlap each other. It previews an import by listing unavailable actions and always keeps a recovery command reachable. `presentation_tracks` interpolates display properties with hold, linear or eased keys, snaps keys to simulation events and keeps solver samples discrete unless interpolation is requested. Its frame manifest records a checksum per frame, so an interrupted export renders only missing or changed frames. `workflow_cache` reruns a step only when its inputs, parameters or provider change, and reports why.

### Analysis building blocks

In **Analysis → Contrast**, choose a colour vision simulation and click **Check current viewport and plots** to refresh the legend preview and contrast table. The simulation changes the preview only. The table uses configured background colours, so the appearance of translucent labels over mesh geometry can vary. The **Contrast** tab shows sample text in your chosen foreground and background colours. The buttons give the hex values. Compare the ratio with the thresholds for text and plot lines before applying colours elsewhere.

### Selection growth

In **Selection Sets**, **Grow** adds one ring of cells that share a node with the selection. Expand **Growth options** to choose more rings or **Surface angle**. Angle growth follows neighbouring faces while the angle between their normals stays within the limit. Both modes support two independent stops.

- **Stop at material changes** keeps each seed within its own material. Section assignments take priority, with unassigned cells treated as a separate group. Without sections, the first available cell field supplies the labels in this order — `material_id`, `gmsh:physical`, `property_id`, `material`, `block_id`. If none exists, the selection stays unchanged and the dock explains why.
- **Stop at non-manifold junctions** crosses only a shared edge on surfaces, a shared face in solids or a shared endpoint on lines with exactly two owners. This also prevents jumps between surfaces touching only at a corner.

Choose **Isolate selection** to show just the current working cells in the main viewport. The isolated cells stay fixed while you refine the selection. Window, brush and lasso picks ignore hidden cells. Grow and Invert still operate on the full mesh. **Restore view** in the dock or status bar brings back the visible layers and highlights your current selection. Switching documents, hiding the active layer or replacing its mesh also ends isolation. Isolation leaves the document, camera settings and selection history intact.

**Shrink** removes one ring, **Invert** flips the working selection within the document, **Undo** and **Redo** step through selection history and **Save as set** promotes the result to a named set. In Python, use `session.grow_selection(rings=3, stop_at_material=True, stop_at_non_manifold=True)` or replace `rings=3` with `max_angle=30`. Add `stop_sets=["seam"]` to exclude a named seam. Use `session.undo_selection()` to restore the previous IDs.

The dock's `pick_in_view` selects cells whose centroids project into a screen rectangle (containment, or crossing), a polygon lasso or a radius brush under the current camera, optionally adding to the working set (`Scene.cell_screen_positions` gives the projected positions). Two pick modes on the toolbar drive it: *window* (drag left to right to select cells wholly inside, right to left to include cells the box touches, shift to add) and *brush* (click to select cells within the configured brush radius, shift to add). Rectangles compare each cell's screen bounding box (`Scene.cell_screen_bounds`). See [precise selection](#precise-selection) for visible-only and through picks.

Further Qt-free modules back [precise selection](#precise-selection), load schedules, [modal correlation](#compare-mode-shapes-and-harmonic-responses), [signal analysis](#inspect-the-frequency-content-of-a-history) and [extension diagnostics](#inspect-desktop-extensions). `selection_ops` provides containment and crossing windows, polygon lasso, radius brush, depth-ordered candidates, growth by adjacency or angle that stops at named cells, one-ring shrink, inversion within a scope, and a selection history separate from mesh undo. `load_functions` evaluates table, ramp, step and sine time functions and linear load combinations, and reports the governing combination at an entry. `signal_analysis` resamples, detrends, filters, computes amplitude spectra, cross-correlation lag and fit metrics. `modal` computes the modal assurance criterion, matches modes between two sets and builds a receptance by modal superposition with its resonance peaks. `extension_check` finds shortcut conflicts among enabled extensions, previews what enabling one would introduce and keeps the settings of absent extensions.

### Review and scale building blocks

**Results → Analysis** opens a tabbed dock over four of these modules. *Signals* reports the dominant frequency of a plotted history and, against a second history, RMSE, bias, R² and lag. *Contrast* rates a foreground and background pair with a shape-plus-text verdict. *Memory* estimates geometry, connectivity, fields and GPU copies from counts before a large model is opened. *Sizes* checks the largest neighbour ratio of a chain of mesh sizes.

More Qt-free modules back accessibility checks, size fields, acceptance loops, design exploration, large-model budgets and [offline tutorials](#replay-an-offline-tutorial). `accessibility` checks WCAG contrast, previews colour-vision deficiencies and flags colours that become indistinguishable. `size_field` evaluates point and line sources with growth against a background size and reports gradation. `acceptance` tests per-cell criteria with an allowed violating fraction and runs a bounded measure-and-refine loop that stops when it stalls. `design_exploration` builds factorial and Latin hypercube plans, summarises outcomes, ranks standardised sensitivities and selects only the cases whose parameters changed. `large_models` estimates memory before opening, keeps a byte-budgeted cache that records why it evicted each entry, and discards late reads for superseded seeks. `diagnostics_bundle` previews a bundle, redacts home directories and refuses model files.

### Modelling and result building blocks

Nine more Qt-free modules back project recovery and revision branches, sketch constraints, interference, material curves, layups, run orchestration, derived fields, stress recovery and streamlines. `project_revisions` keeps named branches of snapshots, compares two heads and lists referenced files missing on this machine. `constraint_solver` resolves named parameters from safe arithmetic expressions and solves 2-D sketches with distance, horizontal, vertical, fixed and perpendicular constraints, reporting remaining degrees of freedom and conflicting constraints. `interference` places parts rigidly and finds penetrating pairs and points by bounding box. `material_curves` validates a stress-strain curve, measures the modulus and offset yield and fits a bilinear law. `laminate` builds the ABD matrix of a layup, ply stresses and a Tsai-Wu index. `solver_log` links warnings to element, node and material names and selects the cases to retry. `field_graph` marks only the transitive dependents of a changed field stale and explains why. `stress_recovery` averages element values at nodes with their spread and computes von Mises and principal values. `streamlines` integrates a vector field with RK4 and reports why each line stopped.

### Editing in the viewport

Use **Window → Selection Sets** with the window, lasso or brush pick modes. Drag a rectangle or lasso to preview a count before release. Brush strokes add cells to the working selection. Expand **Limit viewport picks** to restrict candidates by cell type, region, block or CAD entity. Filters stay active when collapsed. Expand **Combine saved sets** for union, intersection, subtraction or inversion. Invert needs only the selected set. [Compare the three gestures](./gui-gallery.md#group-3).

In **Sketch**, open the **i** beside **Constraints** for the constraint syntax. Expand **Arcs and sketch plane** for curved edges or a different plane normal.

Choose **Handles** with the relevant tool visible. Drag a sketch point, a size source, a path vertex or a streamline seed endpoint. The sketch projects the point back onto its plane and solves again. For boundary layers, enter a point and normal as six numbers in **Symmetry plane** to hold boundary points on that plane as layers grow.

In **Window → Mesh → Size field**, enter a `.mesh` or `.meshb` filename and choose **Export the size map for a mesher**. The companion `.sol` or `.solb` contains the target size at each node. In **Window → Geometry → Section drawing**, add two viewport picks to define a dimension. Enable snapping to place the endpoints at nearby section corners.

### Preview and calibrate signal histories

In **Results → Analysis → Signals**, open **Preview history changes**. Click **Preview changes** to see a candidate beside the original. **Discard preview** leaves the document unchanged. **Add preview as new history** stores a separate curve with the transformation settings in the project. Changing an input clears the proposal. Remove a derived history from the Plot dock to return to the original.

- To synchronise clocks, choose the reference clock in **History** and the sensor in **Compare with**. **Align by triggers** takes the two times of a common event in that order. The preview marks both triggers. **Align by lag** estimates a constant offset from the cross-correlation peak inside an optional start and end interval. It uses only the common time span. The approved curve stores the original clock and the offset separately.
- To process **History**, choose **Smooth**, **Detrend** or **Resample**. Smoothing uses the odd width set under **Alignment, smoothing and uncertainty**, with held or reflected endpoints. Detrending fits a line against the recorded times. Resampling interpolates linearly on a grid starting at the first time and ending within the record. Smoothing and resampling stop at clock gaps larger than 1.5 times the median step unless you allow crossing gaps.
- To calibrate a measurement, import the sensor, standard uncertainty and optional censor flag columns as histories with the same timestamps. Select the prediction under **History** and the sensor under **Compare with**. Choose **Calibrate sensor**, enter the gain and offset, and select the columns. The calibrated value is gain times reading plus offset. Standard uncertainty scales by the absolute gain. A flag of 1 excludes a reading from the weighted error. A flag of 0 keeps it eligible. The preview lists the one-based sensor rows with finite matches that entered the inverse-variance weighted RMSE. Each approved revision keeps its settings, contributing samples and shaded one-standard-uncertainty band.

### Inspect desktop extensions

Open **Window → Workflows and learning → Extensions**. The table shows each registered extension's version, compatible API, commands, docks, shortcuts, declared dependencies, source location when available and startup time in milliseconds. Selecting a row previews the workspace changes and names other owners of shared shortcuts, command IDs and docks. Enabling an extension with a conflict is allowed. Disable one owner to clear the conflict.

**Safe mode** suspends all registered extensions. **Reopen saved project without extensions** opens the last save in a separate window with a fresh registry in safe mode. Your original window retains unsaved edits. Project files retain settings for installed and absent extensions as data. Opening a project never calls a factory from the file.

Use **Write an example extension to a folder** to generate a Python module and its headless test. The module supplies a three-value fixture, a scale command and a Qt form with a numeric factor, a translated label and a standard icon. For the default name, run `python -m pytest test_example_extension.py` in the output directory. Register a trusted module with `window.extensions.load(example_extension.build)` to measure the factory and registration together. Direct `register` calls report only registration time. See the [extension notebook](../example/python/92_desktop_extensions.ipynb).

### Render a transient presentation

Open **Window → Results and plots → Presentation plan**. Separate tracks with a blank line. Each block starts with a property and an optional `hold`, `linear` (default) or `ease` interpolation mode, followed by output times and values. The following example moves a cut along X while one second of playback advances through two units of solver time.

```text
result_time linear
0 0
1 2

clip ease
0 0 0 0 1 0 0
1 0.9 0 0 1 0 0
```

The six clip values give the plane origin and normal. Use **Full and clipped panes** to show the intact model on the left. Both views use the same camera and physical time. The renderer selects the latest available solver step at or before the requested time, clamped to the series endpoints. Interpolation controls display properties and the requested clock only. The physical time label always reports the actual sample.

Use `zoom` for a positive factor, `azimuth`, `elevation` and `roll` for angles in degrees, and `warp_scale` after choosing a displacement field. Use `annotations hold` with 1 to show labels, extrema and callouts or 0 to hide them. A positive **Snap tolerance** aligns key times with the nearest entry or exit detected in **Limit events**. Coincident keys require correction before rendering.

Enter callouts as `start end text` or attach them to a displayed ID, for example `0 1 @node 116 40 38 Centre`. The two pixel offsets move the caption right and up. Use `@cell` for cell centres. Occluded anchors have a faint leader. Captions shift to avoid other captions and the legend. Choose the frame dimensions, background and projection. The scale bar requires orthographic projection. **Preview at output size** shows one zero-based frame without changing the export directory.

Choose **Plan frames** and an output folder. **Save plan to folder** writes `plan.json`. **Render pending frames** records the source step, settings, fitted cameras and PNG checksum in `manifest.json`. An interrupted run resumes by checking the images and their inputs. Replanning reads the referenced solver steps to detect changed results. Assemble verified images as GIF, MP4 or WebM. MP4 and WebM require the corresponding ffmpeg encoder. See the [two-pane notebook](../example/python/91_desktop_presentation.ipynb).

### Compare histories in linked plots

In **Window → Results and plots → Linked plots**, choose **Build panels from histories**. Each field and unit gets a panel. Histories need unique labels and at least two strictly increasing times. Choose the grid width, then open **Edit panels**. Move a curve to another panel of the same quantity and unit or type a new panel name to split it off.

![Temperature and tip displacement histories with a shared cursor at 4.5 seconds](/images/desktop/linked-history.png)

Choose a caption, scale and optional lower and upper reference limits separated by a space. Press **Apply panel settings**. Line, step, scatter and heat map panels can share time. Disable **Share time axis and brush** to isolate one. Heat maps sample each row at the first curve's times. Phase plots use another curve interpolated at the plotted times. Histograms use the chosen bin count and cumulative distributions show the fraction at or below each observed value.

Use the toolbar to zoom and go back. Turn off pan and zoom before picking. Click twice on one time panel to compare nearest samples A and B. **Read at cursor** interpolates every history and reports NaN outside its time range. Drag across time to shade the interval, select the summary rows and mark available node or cell locations on the active mesh. Statistics include both endpoints and skip nonfinite values. Brushing leaves the source histories intact.

Under **Figure and recipe**, choose a palette and dimensions in inches. Enter a JSON path and save the recipe. Activate another study and load the file to reuse the layout. Matching uses labels and source metadata, with a fallback for uniquely identifiable entities. Missing, ambiguous or incompatible histories leave the previous figure intact. Export the configured grid to SVG, PDF or PNG. Temporary selections and zoom are excluded. See the [four-panel example](../example/python/90_desktop_linked_plots.ipynb).

### Inspect the frequency content of a history

Open **Results → Analysis → Signals**, select a plotted history and expand **Frequency analysis**. Use time in seconds. Click **Plot spectrum** to check the sampling rate, bin width and window. The tool checks the original clock before any FFT. Gaps, uneven spacing, duplicate times and non-finite samples prevent a spectrum. Inspect the reported gaps or select a uniformly sampled record.

- **Peak amplitude** uses the entire record. The result has the signal's units. A sinusoid centred on a frequency bin has its peak amplitude after window gain correction.
- **Power spectral density** averages the one-sided power densities of complete segments using Welch's method. Values are in squared signal units per Hz.
- **Spectrogram** displays the same densities by segment centre time, so you can see when a frequency appears.

Choose a periodic Hann window to reduce leakage or a rectangular window for a periodic record with whole cycles. Both remove the frame mean first. For density and spectrograms, choose a segment length in samples and an overlap percentage. **Automatic** uses a quarter of the sample count, rounded down and limited to 2 through 256 samples. Overlap rounds down to whole samples. The panel reports the shared samples and any unused tail. Longer segments give finer frequency resolution and fewer independent time intervals.

Choose **Channel comparison** to use **Compare with** as excitation and **History** as response. Both must share uniform timestamps. Use at least two complete frames. Choose H1 transfer gain, wrapped phase in degrees, magnitude-squared coherence or normalised cross-correlation. Positive delay means the response lags the input. The relative power floor in dB excludes weak excitation bins from transfer and coherence. The report lists supported input bands, the sample count and the time interval used. High coherence alone does not establish a causal relationship.

### Compare mode shapes and harmonic responses

Open **Window → Results and plots → Modal correlation**. Choose a document for each case and select one point field per mode. Each list shows the reported frequency in Hz, damping ratio and participation factors in stored order. A dash means the value is unavailable. Zero frequency is flagged as rigid. Frequencies within one part per million of each other in the same case are flagged as repeated. For a field named `bend`, use mesh field data `bend_frequency` in Hz or `bend_eigenvalue` in rad²/s², `bend_damping` and `bend_participation`.

Click **Compare** to see the modal assurance criterion (MAC) matrix and greedy matches above the threshold. A value of one means identical shapes up to scale and phase. A value near zero means nearly orthogonal shapes. Both meshes must have matching coordinates and use the same component order and coordinate basis. When both supply original node IDs, the tool aligns set B to set A by ID. With no IDs it checks coordinates in stored order. Duplicate IDs, one-sided IDs, mismatched coordinates and inconsistent component counts prevent comparison.

Choose **Mass field (A)** for diagonal weighting. A positive scalar per node applies to all its components. A positive vector supplies one mass per component in node order. The default uses uniform weights. For repeated modes, compare the whole set before interpreting individual matches because a solver can return different bases for the same eigenspace.

In **Mode display**, show the first selected real vector of either set. Drag the phase slider or loop a sine cycle. With peak normalisation enabled, the amplitude is the maximum displayed displacement in mesh length units. Otherwise it multiplies the stored vectors. The reference mesh and result fields stay unchanged. **Phase animation** records the same side, scaling and sine convention from zero phase.

In **Frequency response**, enter one modal frequency per selected scalar shape in set A or read the recorded values. The computed sweep assumes mass-normalised shapes and uses zero-based drive and response node indices. Alternatively paste rows of `Hz, real, imaginary` in increasing frequency order and choose **Plot supplied response**. Switch between magnitude, real part, imaginary part and unwrapped phase in degrees. Phase uses the argument of the real part plus i times the imaginary part. At or below 10⁻⁸ of peak magnitude, the table marks phase as unreliable and an orange tick marks the break in the phase plot. Unwrapping restarts after each break.

Expand **Resonance inspection** to choose a local magnitude peak or select its row in the response table. The chart reconstructs one sensor cycle from that complex sample. Choose a cosine or sine drive and set the drive phase to inspect the simultaneous response. For a transfer function H and phase θ, the cosine reference uses the real part of H exp(iθ) and the sine reference uses the imaginary part. The cycle duration is 1/f seconds. You can label peaks and figures in Hz or rad/s without changing the sweep inputs in Hz.

For a computed sweep, **Add operating shape to viewport** creates a separate document with the signed scalar snapshot at each node and the unscaled magnitude, real and imaginary responses. **Normalise by peak amplitude** divides the snapshot and trace by the largest nodal magnitude at the selected frequency. A supplied single channel provides only the trace, scaled by its own magnitude when normalised. The spectrum always shows the original magnitude.

Enter a PNG, SVG or PDF path and choose **Save resonance figure** to export the spectrum, sensor cycle and, for computed sweeps, the nodal profile. The figure records the phase convention, selected phase, normalisation and frequency units. Recompute the sweep after changing the modes or drive settings.

### Inspect flow trajectories

Open **Window → Results and plots → Streamlines** on the source mesh. Pick a nodal velocity and optionally choose **Sample scalar**. Set the start and end coordinates or take them from viewport picks. Expand **Seed shape and clipping** to choose a line, ring, patch or grid, then clip to a box, named region or the neighbourhood of the mesh nodes.

Click **Preview seeds and short steady tracks** or choose **Handles** and drag either endpoint. The preview uses at most 64 candidate seeds before clipping and shows up to six tracks of eight steps on the current frame. A narrow clip can miss all the coarse seeds. The full trace uses the requested seed count, per axis for patches and grids.

- **Trace steady streamlines** follows the current field until stagnation, the mesh bounding box or the step limit. Residence time accumulates segment length divided by mean endpoint speed.
- For a series with fixed node positions, set **Release time** and **Stop / observe at** in **Transient releases**. Empty fields use the first and last recorded times. **Integrate backward in time** reverses these defaults. In **Particle paths**, trace pathlines to follow individual particles or streaklines to see where successive releases lie at one observation time. Streakline releases include the start and exclude the observation instant.
- The integrator uses fixed-step RK4 with a shortened final step to reach the stop time. Velocity and scalar samples use inverse-distance weights on the four nearest nodes and linear interpolation between recorded frames. Pathlines sample at each particle time. Streaklines sample at the observation time and keep each particle's release time and age.

Select a trajectory row and change **Sample** to inspect coordinates, speed, residence time and any extra field. In **Flow visualisation**, choose `sample:<name>` to colour tubes or ribbons by that field. Use the arrow spacing in model units to show direction, or **Mark trajectory ends** to see the last retained positions. For streamlines and pathlines, **Group the lines by exit patch** finds the nearest named facet centre. A positive maximum distance labels farther endpoints as trapped. This is a proximity test, so check the stop reason before inferring a boundary crossing.

### Edit a probe path in the viewport

Open **Window → Results and plots → Path probe**, choose a field and click **Show path in viewport**. Select **Handles** and drag a pink vertex. The vertex stays at its current depth relative to the camera. Rotate the view first to move it in another plane. The coordinates and the last scalar, vector or gauge plot update as you drag. On a closed path, the first and last vertices move together.

Keep the panel open while dragging. After typing new coordinates or replacing the path overlay with an interval highlight, click **Show path in viewport** again to restore the handles.

In **Window → Results and plots → Path probe**, sample a polyline and drag horizontally across its chart. The two interval fields follow the selected arc lengths. The viewport highlights the corresponding path segment and the status line gives the sample count, range and mean.

![A shaded interval across the temperature profile highlights its path on the mesh](./public/images/desktop/interval.png)

### Remaining workflow building blocks

In **Job graph**, expand **Resource limits** to cap CPU, memory, scratch space or licence use. Zero leaves a resource unrestricted.

Window → Solver and studies → Job graph takes one line per stage, `name: needs a b; cpu 2; mem 4; time 3`, orders the stages by their declared inputs, rejects unknown inputs and dependency cycles, and plans start and end times under CPU and memory limits with the reason each waiting job is held.

The presentation plan dock also takes a Callouts box of `start end text` lines; each label is drawn at the top left of every frame whose time falls within the range, and it takes part in the frame key so resuming re-renders only changed frames.

With "Faces do not match" ticked, midsurface extraction pairs each top node with the nearest node of the bottom face instead of requiring identical connectivity. The thickness is the distance between the paired nodes, so it overestimates where the bottom face is coarse; the result keeps the top face's cells.

The laminate dock's fibre direction takes a reference vector and an angle. For each surface cell the vector is projected into the cell's plane and rotated about the normal by the angle (right-hand rule); the result is the cell data `fibre_direction`. A cell whose normal is parallel to the reference uses its first edge instead and is counted in the status. The direction is uniform in space, not a field that follows curvature.

"Select cells at seams" in the surface preparation dock runs the seam search and selects every cell that uses a node of a seam pair, which the viewport draws as a selection. It replaces the working selection.

"Add reference aligned in time" in the Signals tab measures the lag of the Compare-with history against the chosen one (peak of the cross-correlation, on the selected history’s median time step inside the shared interval) and adds the reference with its times shifted by that lag, labelled with the shift. The original is untouched; the shift is one number for the whole curve, so it will not fix a drifting clock.

Assemble video in the presentation plan dock joins `frame_*.png` in plan order into the named file (`.gif` through Pillow; `.mp4` and `.webm` need ffmpeg on the PATH). A relative name is placed inside the output folder. It refuses until every planned frame is rendered and current, so a video never mixes frames from different settings.

The sketch dock's arcs box takes `arc i j k`: the circle through points i, j and k, drawn from i to k on the side that passes through j. Arcs are added to the created document as extra open polylines of 16 segments; they are not constraints and do not move when the sketch is re-solved after creation.

Render pending frames in the presentation plan dock writes `frame_00000.png`, `frame_00001.png` and so on for the frames the folder's manifest has not verified. Tracks may drive `zoom` (multiplies the fitted view), `azimuth` and `elevation` (degrees of orbit from it); any other track name is refused before anything is drawn, and so is a non-positive zoom. A frame is recorded after its file is written, so re-running after an interruption renders only what is missing.

The Signals tab of the Analysis dock can also add derived histories: a centred moving average of the chosen width (odd; edges are held) or a linear detrend. Each becomes a new curve labelled with its source and operation, so it is plotted next to the raw one; a history with fewer samples than the width, or a repeated operation, is refused.

The material curve dock also takes temperature tables, one property per line (`YOUNG_MODULUS 20:200e9 600:100e9`). They are stored on the material and interpolated linearly by temperature (end values hold), as the problem's materials already do; each table needs two or more points with strictly increasing temperatures.

The Solver log dock also takes a cases box (`name: element 1 2; material steel`, kinds `element`, `node`, `material`). Which cases need a retry intersects each case's objects with those mentioned by the shown error and warning lines (notes are ignored), so filtering the table first narrows the answer. It names cases; it does not start runs.

After a fit, Window → Materials and loads → Material curve can add the law to the current problem (start one first): `YOUNG_MODULUS`, `YIELD_STRESS`, `ISOTROPIC_HARDENING_MODULUS` and the chosen `POISSON_RATIO`, with provenance "fitted from curve". A material of the same name is replaced and the problem is revalidated; the units are whatever the table used.

Surface preparation also extracts a midsurface: choose the top and bottom face documents, which must have the same number of nodes and identical connectivity (node i of one faces node i of the other). The result takes the node-wise midpoints and stores the distance between each node pair as the point data `thickness`; faces that do not match are refused with the reason.

Window → Results and plots → Presentation plan [previews and renders a sequence](#render-a-transient-presentation) from display tracks and recorded solver steps.

Window → Workflows and learning → Extensions lets you [inspect desktop extensions](#inspect-desktop-extensions) and reopen the saved project in safe mode.

Window → Mesh → Boundary layer takes a target y+, flow velocity, reference length, kinematic viscosity, growth ratio, stack thickness and core mesh size. The first height uses a flat-plate skin-friction estimate (Cf = 0.026 Re^-1/7); the layer count is the smallest geometric stack reaching the thickness. A core-to-last-layer ratio outside 0.5 to 2 is flagged as abrupt. A first height that is not below the thickness is refused. The design does not touch the mesh yet.

Window → Materials and loads → Thermal setup takes flow velocity and length, the fluid's kinematic viscosity, diffusivity and conductivity, and the solid's conductivity, density, specific heat, volume, wetted area and mesh size, all in SI units. It reports Re and the regime, Pr, the average flat-plate Nusselt number (laminar or turbulent correlation), the film coefficient, Bi using volume/area as the length, the largest stable explicit step (a conservative 1-D bound) and the lumped time constant. Bi below 0.1 is reported as acceptable for a lumped model. The film coefficient is a flat-plate estimate, not a substitute for a conjugate simulation.

Window → Materials and loads → Fasteners takes a circular pattern (centre, radius, count, start angle) or listed `x y` positions, an in-plane force and a moment about the pattern centroid, a fastener diameter and plate thickness. Equal fasteners share the force directly and the moment as a rigid-plate twist, so the shares always sum to the applied force. The critical fastener's resultant gives the bearing stress; a tightening torque gives the short-form preload (K = 0.2). "Add fastener positions as points" creates a point document at those positions on z = 0.

Window → Materials and loads → Load functions saves named time functions: `table` takes `time:value` pairs, `ramp` `start= end= [value=]`, `step` `at= [value=]`, `sine` `frequency= [amplitude= phase=]`; bad or missing parameters are rejected by name. The combination box takes `field factor [function]` lines over point fields of the active document; the result is `sum(factor * function(t) * field)` stored under the result name. Functions live in the dock and are not saved with the project.

Window → Materials and loads → Laminate takes plies as `angle thickness` lines (bottom to top), one orthotropic ply material (`E1 E2 G12 nu12`) with its strengths (`Xt Xc Yt Yc S`, in the same units) and an applied mid-plane strain. The ABD matrix tells whether the stack is symmetric (no extension-bending coupling); each ply gets its material-axis stresses and a Tsai-Wu index, where 1 or more fails. Curvature is not applied and all plies share one material.

Window → Results and plots → Linked plots opens an editable [grid of history plots](#compare-histories-in-linked-plots).

Window → Solver and studies → Case readiness lists the items a problem type requires (materials, boundary conditions, loads). Tick the ones the case defines and Check names what is missing; typing a solver's supported features, one per line, also names the required items it does not declare. The check does not read the open case yet; ticking is manual.

Window → Results and plots → Modal correlation compares mode shapes from two cases and plots complex spectra. See [Compare mode shapes and harmonic responses](#compare-mode-shapes-and-harmonic-responses).

Window → Results and plots → Streamlines creates a line document from a steady field or a recorded series. See [Inspect flow trajectories](#inspect-flow-trajectories).

Window → Results and plots → Path probe takes polyline vertices (`x y [z]` per line), a scalar point field and a sample count. Samples are evenly spaced in arc length; the value is the inverse-distance average of the four nearest nodes (the node value itself on a node), so it is a nodal estimate, not an element interpolation. The reported distance to the nearest node shows how far a sample is from real data. Export CSV writes `s,value,distance_to_node`.

In **Window → Results and plots → Nodal recovery**, browse for a CalculiX `.dat` or a `.csv`, `.tsv` or `.txt` table. Plain tables start with the element and integration-point numbers followed by components. A header can identify a time column, for example `element,ip,time,sxx,syy`. Enter a time or leave it blank for the last table. Read the stresses, choose a zero-based cell index and inspect the raw samples, mean and spread. Solver element numbers default to the cell index plus one. [See the sample values](./gui-gallery.md#group-27).

Window → Results and plots → Nodal recovery averages a scalar cell field over the cells that share each node and stores `<field>:nodal` and `<field>:jump` as point data in one undoable edit. The jump index is the spread of the contributing cells relative to the local scale; nodes above 0.5 are flagged, because averaging hides a real jump there (a material interface or a singular corner). Nodes used by no cell are NaN. Vector and tensor cell fields are not averaged.

Window → Results and plots → Derived fields defines a point-data field from an expression over existing fields. Expressions allow arithmetic, `**` and the functions `sqrt abs exp log sin cos maximum minimum`; nothing else is evaluated. Definitions that would depend on themselves are refused. Any mesh edit marks the derived fields stale; Recompute writes them in dependency order as a single undoable edit, and skips only the fields that read one that failed.

Window → Solver and studies → Study takes `name low high` lines and generates either a Latin hypercube (one sample per stratum of every parameter, reproducible from the seed) or a full factorial (capped at 100000 runs). Export plan CSV writes `run,<parameters>`. After running the cases elsewhere, paste one response per line (a blank line marks a failed run); the dock reports the summary, the failed count, R² of the linear fit and the standardised sensitivity of each parameter, ranked.

Window → Solver and studies → Solver log reads a log from a file or the text box. A line containing error, warning or note becomes a diagnostic; element, node and material references in it are listed. Select mentioned elements turns the shown diagnostics' element numbers into cells of the active document (the checkbox says whether the solver counts from 1) and tells you how many numbers fall outside the mesh.

Window → Materials and loads → Material curve reads strain and stress pairs (spaces, commas, semicolons or tabs; `#` starts a comment) from the text box or a file. Fit bilinear rejects tables whose strain does not strictly increase, then reports Young's modulus (fitted on points below 40% of the peak stress), the stress where the curve crosses the offset line, and the post-yield slope, and plots the table against the fit.

Window → Geometry → Surface preparation compares a wall thickness with the smallest span (under 10% suggests a shell), lists node pairs within the seam tolerance, and sews them by keeping the lowest index of each cluster. Point data follows the kept nodes, cell data the surviving cells, and cells with repeated nodes after merging are dropped. Seam search and sewing are limited to 5000 nodes.

Window → Geometry → Features edits a feature dependency list: add a feature with the features it reads, suppress or unsuppress the selected one (the status names the dependents that stop rebuilding), roll back to a feature so later ones are inactive, or delete a feature nothing reads. The list is not yet bound to geometry.

Window → Geometry → Sketch holds three text blocks: parameters (`name = expression`, resolved in dependency order, cycles rejected), points (`x y` per line) and constraints (`distance i j value`, `horizontal i j`, `vertical i j`, `perpendicular a b c d`, `fix i`). Solve moves the points, reports the remaining degrees of freedom and names conflicting constraint lines; unsolved points are replaced by the solution so the next edit starts from it. Create outline document writes the closed polyline on a plane through the origin with the given normal.

Window → Geometry → Section drawing cuts the active document's surface cells with a plane given by an origin and a normal and shows how many segments result. Export SVG writes the segments, fitted to the sheet, with a title block (title, revision); the file has no timestamp so repeated exports are byte-identical. Volume cells are not cut.

Window → Mesh → Size field edits point and line size sources (size, radius, growth) with a background size and evaluates them at the active document's nodes, reporting the size range, the worst gradation across edges (above 1.5 is flagged) and a rough cell count. Optionally the sizes are stored as the point data `size_field`; that is an undoable edit.

Window → Mesh → Acceptance checks the active document's per-cell quality metrics against criteria (metric, comparison, limit, allowed violating fraction). Each row shows pass or FAIL with the violating count and fraction, and "Select violating cells" puts them in the working selection. Its **Remesh the volume** button takes a method: [stuffing](remesh_volume.md) (the default), whose dihedral angles are bounded, or the cut (`session.remesh_volume(0.1, method="cut")`).

Window → Geometry → Shared topology merges nodes of the open documents within a tolerance, then reports the faces each pair of documents has in common and each document's outer faces. Faces are compared by their merged node set.

**Window → Mesh → Blocking** edits a table of hexahedral blocks with their i, j and k divisions and a list of linked edges (`block, axis, block, axis`). *Check links* names every pair whose divisions differ, *Propagate larger divisions* raises linked edges to the larger value until stable and reports the total cell count, and *Plan sweep layers* gives the geometric layer thicknesses that fill a sweep length exactly. Blocks are numbers only: there is no block geometry, vertex association to CAD or O-grid creation yet.

**Window → Geometry → Assembly** moves a document rigidly (a translation, optionally after a rotation about the X, Y or Z axis through the origin) and lists interfering pairs. Placement leaves connectivity and data untouched and is undoable (`session.place_document`). Interference compares axis-aligned bounding boxes only (`session.interference(tolerance)`), so it can report a pair that does not touch, for example two diagonal parts. Exact solid interference, mates and constraints between parts, and placement by picking faces are not built yet.

**Window → Mesh → Mesh surgery** finds the open boundary loops of the active surface and caps the selected ones (or all) with triangle fans. The caps are appended as a new last block, oriented opposite to their neighbours so the surface stays consistently oriented, which keeps every existing cell number and therefore every named selection set. The report names any set that did change, each repair is recorded in a repair log and *Undo last repair* restores the mesh. Fans suit small, near-planar holes; larger or curved holes need a better fill and are not covered yet. From Python: `session.boundary_loops()`, `session.fill_holes(loops)` and `session.repair_log()`.

**Window → Solver and studies → Solver deck** opens a keyword-deck inspector: *Open deck…* lists every `*KEYWORD` block with its parameters and line, shows the data lines of the selected block, names undefined references (a section pointing at a missing material, for example) and reports whether normalising the deck changes it. *Save normalised copy…* writes the canonical form. It reads and checks only; it does not edit the deck or run a solver.

### Replay an offline tutorial

In **Results → Tutorials**, choose an exercise and select **Start**. Activate **Use step command** with Space or click it to invoke the listed desktop command. Ribbon actions and console commands count when they produce the same result on the tutorial document. A command name in a comment cannot complete a step.

- For the plate, colour by block with `session.set_view(color_by="part:block")`, then measure an edge with `session.measure_nodes("distance", [0, 1])`.
- For repair, run **Clean**, then use **Sets** to save a nonempty selection on the cleaned model.
- For heat, choose a steady or transient heat problem and run **Preflight**. Inspect the reported issues. This offline exercise ends after validation and does not launch a solver.
- For the sensor exercise, open a series, record a node history and import measurements. Alternatively, press **Use offline sensor data** at each step to load a three-step example, record node 1 and import a local CSV.

The workspace remembers completed steps. **Remove tutorial data** removes only models created by the exercises and their selection sets. Start a new exercise in a disposable session if you want to keep an existing problem definition.

### Check a recorded solver sample

**Sample gallery** includes three closed-form examples and two bundled CalculiX 2.23 recordings. The heat transfer example opens the first increment at time 0.5 with temperature and flux. The static cantilever includes displacement, stress and strain. The **Source** column identifies each recording. Choose **Open**, **Verify the open copy** or **Reset to the original**. Reset discards edits to that sample. See the [offline examples notebook](../example/python/93_desktop_offline_examples.ipynb).

The release workflow packages the desktop GUI as a native `.AppImage` on Linux x86-64, a `.dmg` containing `meshioplusplus-gui.app` on macOS arm64, and a standalone `.exe` on Windows x86-64, then downloads each artifact on a fresh runner. It copies or mounts the package into a path with spaces, checks launch permissions, opens a fresh window, loads the pipeline vocabulary and a CAD icon, and saves and reopens a linked heat-transfer study. It also checks that missing CadQuery disables solid creation while mesh tools remain available. The offscreen check verifies the VTK grid and temperature array without drawing to a GPU or generating a project thumbnail.

**Help → Diagnostic bundle…** previews versions, rendering information and command counts before writing a ZIP. The optional command log redacts home folders. The bundle excludes model files and project data.

**Results → Workflow** turns recorded commands into a reusable workflow. Select log lines and *Promote selected*: quoted document names become roles, and any step that needs an interactive pick is reported so a saved selection can be bound instead. List input files, one per line, and *Run on inputs*: each file replays in its own session, a failure stops only that file, and steps whose code, input geometry and provider version are unchanged come from the cache, so editing a late step reruns only the downstream work. *Export recipe…* writes a headless script and names the steps that still need the desktop. Conditional branches and per-part iteration are not implemented yet.

**Results → Tools** opens form-driven calculators over several of these modules: a thermal case (Reynolds, Prandtl, film coefficient, Biot), boundary-layer sizing from a target y+, a fastener group under force and moment, a laminate stiffness summary, a material curve fit from strain and stress pairs, a solver capability check, a keyword deck check, sweep layer planning, solver log review, design plans, load combinations with time functions, parameter expressions, spectra, extension and shortcut conflict checks, log redaction, a rotation-flow streamline, a constrained sketch rectangle driven by parameter expressions, part interference, block division checks, feature suppression, idealisation screening, section hatching, derived-field recompute order, stress invariants and mode matching. The same calculations run headless through `meshioplusplus_gui.workflow_tools.run`.

The last 14 groups of roadmap section 21 each have a Qt-free core. `sketch_planes` builds planes from three points or a face normal and converts between local and world coordinates. `feature_tree` records feature dependencies, suppression and rollback and reports the first failure of a rebuild. `idealisation` flags thin walls, builds a midsurface and finds and sews small gaps. `shared_topology` merges coincident nodes across parts and separates conformal interfaces from the outer boundary. `section_drawing` cuts edges with a plane, measures dimensions and hatches regions. `blocking` checks and propagates linked block divisions and plans geometric sweep layers. `bl_design` sizes the first layer from a target y+ and counts layers for a thickness. `repair_history` finds boundary loops, fills holes, checks that named sets survive and replays a log. `solver_capability` lists what a problem type still needs. `connections` lays out fastener patterns and shares an in-plane force and moment over them. `thermal_setup` computes Biot, Reynolds and Nusselt numbers and stable time steps. `deck_inspect` parses keyword decks, finds undefined references and checks a normalised round trip. `paths` parametrises a path by arc length and moves a probe along it. `plot_composition` links panels through a shared cursor.

### Measure reference geometry

Open **Inspect → Measure**, choose *Distance*, *Angle* or *Radius* and click **Pick in view**. Pick distinct nodes on the active document in the main view with deformation off. The second node is the angle vertex. Three non-collinear nodes define a circle. To reproduce a measurement exactly, enter zero-based point indices and choose *Use indices*. The file IDs shown by Query can differ from these indices.

Give the measurement a label and optionally enter both tolerance limits. The length unit labels the mesh coordinates without rescaling them. Angles use degrees. A measurement outside the inclusive limits is flagged in the table. Moving or removing a reference node marks its measurement stale and hides the annotation. Undo restores it when the anchors match again. Save the project to keep dimensions, export the active document’s table as CSV or use *Clear All* to clear its measurements.

## Model inspection

The *Inspect* ribbon tab checks a model before it is solved.

- **Colour by part.** *Colour by* also offers `part:block`, `part:cell_type`, `part:region` (from the regions or cell sets of the file) and `part:material` (from the problem's section assignments), each with a legend in place of the colour bar.
- **IDs.** *Node IDs* and *Elem IDs* label the visible nodes or element faces on meshes of up to 5,000 of them; on a larger mesh only highlighted cells (a selection set) and their nodes are labelled. IDs are the file's own numbers when the reader keeps them (Nastran, Abaqus, Kratos MDPA, LS-DYNA, Radioss, MED, libMesh), else numbers from 1; the query readout, the results table and the markers use the same numbering.
- **Find.** *Find* (Ctrl+G) takes `node 412` or `cell 17`, marks and frames the entity and lists its values in the status bar: `session.find('node', 412)`.
- **Shrink and mesh checks.** *Shrink* draws each cell apart (`session.set_view(shrink=0.8)`); *Free edges* and *Non-manif.* draw the boundary and non-manifold edges in red, with their count in the display panel.

![A hexahedral and a tetrahedral part coloured by region with a legend, element IDs on the visible faces, and the free-edge check](/images/desktop-gui-inspection.png)

### Entity data table

Open **Inspect → Data** or the **Entity Table** tab under **Results → Calc**. The table follows the active document and time step. Choose **node** for coordinates or **element** for cell types and connectivity. The **id** column and connectivity use the IDs shown in the viewport. The **index** column gives the zero-based mesh position, with elements ordered by block.

![The element table filters 2,016 hexahedra to 168 matches above a temperature threshold, highlighted in the viewport](/images/desktop-gui-entities.png)

1. Choose a mesh region, a point or cell set, or a named selection. Search across columns, or choose a numeric column and enter inclusive **Min** and **Max** limits. Leave either bound blank for an open interval. Column headers sort the entire filtered table. The footer reports the count and finite minimum, mean and maximum of the chosen data column for selected rows or all matches.
2. Select **Colour by** for a supported field or component. Vectors have magnitude and component columns. Six- and nine-component tensors also have a von Mises column. With a time series open, select one or more rows and choose **History** to compare the field at those IDs across the series.
3. Click a row to mark the entity or double-click to frame it. **Inspect → Query** selects the corresponding row when you pick the active mesh in the viewport. **Highlight** outlines the selected elements or all matching elements if the selection is empty. **Clear mark** removes the overlay.
4. Choose **Create set** to save selected rows or, with no selection, all matches as a fixed selection in the active document. The set becomes available in the table filter and **Inspect → Sets**. Save the project to keep it.
5. **Copy rows** (`Ctrl+C`) copies the selected rows with headers. **Export** writes all matching rows in their current order. CSV is built in. Install `meshioplusplus-gui[excel]` for XLSX export. Large Excel IDs are written as text to preserve their digits.

The [FEM notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/82_desktop_fem_postprocessing.ipynb) demonstrates the same selection workflow using `EntityTable.from_mesh` and `session.define_selection`.

## Probing, tables and comparison

- **Time history.** With a series coloured by a node or cell field, *History* plots that value at the last queried node or cell (or one typed in) over every step, beside the line probes in the plot dock, with a dashed line at the current time: `session.time_history('cell', 24, 'cell:S', component='xx')`. The read shows progress and can be cancelled; the curves are saved with the project. The plot dock's *CSV…* writes every curve in long form (`plot,label,x,y`) through `session.export_plot_csv(path)`.
- **Slice.** The clip dock's *Mode* chooses *Clip* or *Slice*: a slice draws the section through the volume, coloured by the current field and component, with the model faint behind it. It follows the field, component and step.
- **Results table.** *Table* opens a dock with one row per region, block, cell type or material: count, minimum and maximum with their IDs, mean and sum of the chosen field and component (`session.results_table('cell:S', 'von_mises', 'region')`; the sum is a plain sum of the values, not a volume integral). *Copy* puts the table on the clipboard, *CSV…* writes it, and a double-click finds the row's maximum.
- **Compare.** *Compare* takes a result A, a reference B (or two steps of one series), a field and a component, and adds a document on B's mesh with `<field>_diff` (A − B) and `<field>_rel` (|A − B| / |B|). Matching meshes are compared entity by entity; otherwise A is interpolated onto B (node fields). The signed difference uses a diverging colour map on a symmetric range. The dialog shows A, B and both differences in four linked panes and reports max |A − B| with its ID and the RMS: `session.compare('candidate', 'reference', 'cell:S', component='xx')`.
- **Linked range.** The split view's *Link range* gives panes colouring by the same field one colour range, the union of theirs; a document with a fixed range keeps it.

The [FEM post-processing notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/82_desktop_fem_postprocessing.ipynb) runs these lines headless on a cantilever series: von Mises, the deformed shape and its extrema, two time histories, a results table per region and a step-to-step comparison.

![A slice through a bar coloured by stress, the results table per block, and two time histories in the plot dock](/images/desktop-gui-probing.png)

![Four linked panes: a candidate and a reference sharing one colour range, their signed difference on a diverging map, and the relative difference](/images/desktop-gui-compare.png)

## Saved scenes and layers

Open **Home → Scenes** (`Ctrl+Shift+B`) to work in the Model Tree. A scene records how to display the open documents. Several scenes can share the same meshes.

![A translucent mounting plate reveals the shaft and collar. The Model Tree shows layer colours, opacity and three saved scenes.](/images/desktop-gui-scenes.png)

1. Select a document or one of its fields in the tree. Checkboxes toggle visibility. **Solo** isolates the active document and **Show all** brings the others back. Double-click a document or press **F** to show and frame it, or frame its selected CAD entities. When the ribbon is narrow, the six camera directions share a **Views** menu.
2. Use **Solid** to replace field colouring with a uniform colour, **Edges** to choose a line colour and **Opacity** to see through the outer part. **Defaults** resets both colours and opacity. Use **Home → Clip** to inspect a cut or slice.
3. Choose **Save scene** and enter a name. Save the project to keep the scenes. The **•••** menu replaces, renames or deletes the selected scene.
4. Double-click a scene or press Enter to restore the primary camera, projection, section plane, active document and each recorded layer's visibility, style, field, component, range, deformation, filter and time step. **Camera only** keeps the current layers and section plane in place.

A scene uses each document's current geometry. It records source IDs and revision information without duplicating mesh data. A missing or replaced document is identified by name, and documents opened later keep their display settings. Time navigation requires the original open series. A portable project stores the mesh at the step saved with the project, so a scene that needs another step cannot restore that frame from the archive alone.

The [display notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/80_desktop_display.ipynb) compares two scenes. In the console, use `session.save_scene("Assembly")` for the layer settings, or pass `camera=scene.camera_state()` and `clip=scene.clip_plane_state()` when working with a renderer named `scene`. Use `session.apply_view_preset("Assembly")` to restore the saved scene.

## Projects, layers, selections and history

`session.save_project(path, portable=True)` writes a versioned declarative manifest (`project.mioproj.json`, or a `.zip` portable archive) with stable IDs, relative paths and SHA-256 checksums using atomic writes and optional `.autosave.json` recovery copies (`session.autosave_project`). Opening a project (`session.open_project`) leaves embedded scripts inert and reports missing or modified companions through `session.inspect_project` and `relinks=`.

The **Model Tree** dock (`session.model_tree(search=...)`) shows documents, element blocks, nested `/` regions, fields, time steps and display groups with counts and breadcrumbs. Overlapping display groups (`session.add_display_group`, `session.solo_group`, `session.save_view_preset`, `session.apply_view_preset`) and per-layer colours never mutate solver regions or IDs until an explicit `session.promote_group_to_region` or `session.export_visible_subset`. Reusable `SelectionSet` objects (`session.define_selection`, `session.combine_selections`, `preview_selection_remap`) support fixed source IDs, parametric queries (`bbox`, `material`, `field_range`, `connected`, `adjacent_ring`, `feature_angle`), boolean algebra, visible-only vs through-selection picking (`Scene.pick_elements(through=...)`), and remesh/renumbering remap previews.

Document edits support disposable previews (`session.preview_operation`, `apply_preview`, `cancel_preview`), single-step transactions (`begin_transaction` / `commit_transaction` / `rollback_transaction`), full **Undo** / **Redo**, named checkpoints (`session.checkpoint`), branching (`session.branch_from`), disk spillover for bounded memory, and revision diffing (`session.diff_revisions`) that marks dependent problem setups and anchored dimensions stale. The **Home** tab adds rear (`Back`), `Left` and `Bottom` orientations, named camera persistence (`store_named_camera` / `recall_named_camera`), presentation mode, and **dark**, **light** and **high-contrast** palettes for the window (`set_theme`). A new document of at most 20,000 cells opens with its edges drawn (`session.EDGES_MAX_CELLS`); a larger one opens without them, since its edges would darken the surface, and *Edges* toggles them either way (saved projects keep each document's own setting). The viewport draws on plain white with black edges and text in every palette but high contrast, which draws on black with white text; fields are coloured with the classic blue-to-red `rainbow` map by default (`rainbow_r` reverses it, and meshio++'s named maps such as `viridis` and `turbo` stay in *Colour map*). The colour bar sits in a strip of fixed width at the right of each view (or at the bottom, horizontal), and the scene is framed in the rest, so the bar never covers the model however narrow a split-view pane is.

## Preparation, problem setup, solver runs and reports

The headless `meshioplusplus_gui` modules cover the complete pre- and post-processing workflow from geometry preparation to verified engineering reports:

- **Diagnostics, measurements and quality:** `diagnostics.diagnose_mesh` and `preview_stitch_repair` group free edges, non-manifold edges, duplicates, slivers and normal flips while protecting named openings (ports); `measurements` provides anchored dimensions (distance, projected distance, angle, radius, path length, clearance), section properties, mass/inertia properties (refusing solid mass on open shells) and SVG/DXF/CSV export; `quality.review_quality` and `preview_local_edit` build quality histograms, sortable failure lists with original IDs and discipline `AcceptanceProfile`s, and protected repairs that preserve locked nodes and regions.
- **Geometry preparation and meshing:** `import_review` inspects files before loading, converts or relabels units and manages repeated `AssemblyManager` instances and parts lists; `construction` builds datum planes/points/axes, validates closed loops (rejecting open loops with highlighted endpoints), meshes perforated plates and extrudes surfaces; `design_handoff` compares geometry revisions, builds `CorrespondenceTable`s blocking ambiguous splits/ties and writes preparation manifests; `meshing`, `structured_mesh`, `boundary_layers` and `adaptation` add provider-aware recipes, pre-checked mapped quad/hex blocks, geometric boundary-layer stacks with throat collision checks, error-driven size fields, conservative transfer audits and partition round-trips.
- **Problem setup and multi-solver export/import:** `problem` and `ui/problem_dock.py` define versioned problem types (`linear_elasticity`, `steady_heat`, `transient_heat`, `modal`, `thermal_expansion`), a copy-into-case `MaterialLibrary`, solid/beam/shell `SectionAssignment`s with rotatable `LocalFrame`s, typed `BoundaryCondition`s with facet-normal load resultant integration, viewport BC glyph overlays (`Scene.sync_bc_glyphs`) and `TimeFunction`s, and `interfaces` adds tie/periodic/contact pairing previews and MPC dependency-cycle checks. `solver_export.export_kratos_case` and `multi_solver_export.export_solver_case` run preflight checks, stage deterministic cases for Kratos Multiphysics, CalculiX/Abaqus (`.inp`), OpenFOAM (`constant/polyMesh` + `0/` + `system/`), Elmer FEM (`.sif`), SU2 (`.su2`/`.cfg`), and FEBio (`.feb`) with `case_manifest.json`, diff against prior exports, and preserve unrelated user files. `solver_import.import_kratos_case` and `import_calculix_case` parse existing cases back into `ProblemDefinition` while preserving unrecognized solver sections.
- **Runs, remote jobs, automation, studies and reports:** `runner.LocalRunManager` executes solver profiles against immutable input snapshots with separate stdout/stderr logs, cancellation, persistent state, expected-output validation, segmented convergence parsing and completed-frame watching; `remote_runner` adds opt-in scheduler profiles, reconnect without resubmission and checksum-verified download resume; `automation` adds multi-document `OperationQueue`s, versioned `ExtensionRegistry` safe mode and headless study validation; `studies.ParameterStudy` and `mesh_convergence_estimate` run sweeps with independent failed-row retries and monotonic-only Richardson/GCI estimates.
- **Results, linked viewports, flow and reliability:** `result_catalogue` indexes frames, groups GiD/VTK/XDMF companions, disambiguates restart segments and preserves material-interface discontinuities when averaging is off; `viewports` provides linked 1/2/4-pane layouts, physical-time alignment and non-mutating clip/warp overlays; `calculator` evaluates typed expressions with unit compatibility and division-by-zero checks plus region reductions; `inspection` adds filterable/sortable `EntityTable`s and bent-path, circular and moving-mesh spatial vs material probes; `flow_vis` integrates RK4 streamlines and transient pathlines with explicit stopping reasons; `reports` aligns baseline/candidate results and composes self-contained HTML reports; `reliability` provides decimated full-ID proxies, strict LRU `BoundedFrameCache`s and `system_diagnostics`.

## Interactive studio docks

Use the ribbon, **Window** menu or **Find command** (`Ctrl+Shift+P`) to access the following panels and viewport controls.

- **Multi-viewport split canvas (`ui/viewport_grid.py`):** **Home → Split** cycles between 1-, 2- and 4-pane layouts backed by `ViewportLayout`. Every pane is a VTK view of its own; its *Show* box limits it to one document (new panes start on the open documents in order) without changing that document's visibility. With *Link cameras*, turning, panning or zooming any pane moves the others; with *Link time*, stepping the active series moves the series shown in other panes to the step nearest in physical time.
- **Clip Plane dock (`ui/viewport_grid.py`):** **Home → Clip** opens a non-mutating display clip plane controller with origin/normal spinboxes, X/Y/Z presets, invert, crinkle (whole-cell) mode, and a 3D plane gizmo in `Scene` that leaves the source mesh untouched.
- **Quality & Diagnostics inspector (`ui/quality_dock.py`):** **Inspect → Inspector** runs `review_quality` against built-in acceptance profiles, displays an interactive histogram (click a bin to highlight those cells in the viewport) and sortable failure table (double-click to focus), and diagnoses and repairs the mesh with the library's operations ([reports, repairs and holes](#reports-repairs-holes)).
- **Measurements dock (`ui/measurement_dock.py`):** **Inspect → Measure** computes anchored point-to-point distances, 3-point angles and radii, and mass/section properties, draws 3D leader-line and caption overlays in `Scene`, and exports dimensions to CSV.
- **Calculator & Entity Table (`ui/calculator_dock.py`):** **Results → Calc** evaluates typed field expressions (`evaluate_formula`), attaches and colours the derived field undoably with min/max/mean reductions, and shares a panel with the [entity data table](#entity-data-table).
- **Solver Runs monitor (`ui/run_monitor_dock.py`):** **Results → Runs** connects to `LocalRunManager` to track job status, cancel running jobs, inspect stdout/stderr logs and segmented convergence tables, and load completed VTU result frames into the session.
- **Presentation & Flow dock (`ui/presentation_dock.py`, `animation.py`):** **Results → Style** edits the scalar bar (custom title, units, log scale, discrete contour bands, out-of-range clamp colours, tick format, orientation), renders 3D arrow glyphs, symmetric tensor principal-stress crosses, and RK4 streamline/pathline polylines or tubes, exports harmonic modal phase (`cos(ωt)`), camera-keyframe flythrough, and 360° turntable animations to PNG sequences, GIF, or MP4/WebM, and controls rendering polish (shading presets, optional `vtkSSAOPass` ambient occlusion, and high-order Lagrange nonlinear subdivision).
- **Pipeline Graph editor (`ui/pipeline_graph_dock.py`):** **Tools → Graph** builds a visual operation DAG over `pipeline_steps.json` with non-mutating intermediate node previews, undoable full-graph execution through `session.apply`, and export to JSON pipelines or Python macros.
- **Assistant (`chat/`, `ui/assistant_dock.py`):** **Tools → Assistant** (`Ctrl+Shift+L`) is a chat about the open meshes. The model computes quality figures and field ranges, looks up operations and proposes `session.*` lines, each of which you allow or deny. It runs on Claude, on any OpenAI-compatible endpoint, or on offline rules, a keyword matcher with no AI. See [the assistant](#the-assistant).
- **Studies & Reports studio (`ui/study_report_dock.py`):** **Tools → Studies** displays `ParameterStudy` sweep matrices with failed-row retry and monotonic Richardson/GCI convergence readouts, and composes `EngineeringReport` HTML documents with live preview and export.
- **Local Mesh Edit dock (`local_edit.py`, `ui/mesh_edit_dock.py`):** **Mesh → Local edit** performs undoable vertex dragging (with optional surface snap and locked-node protection), triangle edge swap/split, bad-cell removal with fan hole-capping, and 3D spherical brush painting of sizing fields or region tags.

![Two linked panes: a temperature field on a hexahedral bar beside a tetrahedral cube](/images/desktop-gui-split2.png)

![Four linked panes, two limited to one document and two showing every visible document](/images/desktop-gui-split4.png)

## Problem setup and solver cases

The **Solve** tab holds the problem definition. *New* starts one (`session.new_problem('linear_elasticity', name='Beam')`); *Material*, *Section* and *Condition* add to it (`session.add_material('Steel_S355')`, `session.assign_section('solid', 'Steel_S355')`, `session.add_condition('clamp', 'displacement', 'fixed', [0, 0, 0])`), offering the document's regions, cell sets, point sets and selection sets by name; *Remove* in the Problem dock runs `session.remove_problem_item(...)`. Each is a logged line, so a set-up replays from a macro. *Show load glyphs* draws the conditions on the active document and *Preflight* lists blocking errors and warnings.

*Export* opens a dialog that picks the solver (Kratos, CalculiX, Abaqus, OpenFOAM, Elmer, SU2 or FEBio) and the folder, runs the same preflight with *Check*, and then runs `session.export_case('kratos', 'case/')` on the worker thread; a summary lists the files written, the changes since the previous export and anything the target cannot carry. *Import* reads a Kratos `ProjectParameters.json` or a CalculiX/Abaqus `.inp` back with `session.import_case(path)`: its mesh becomes a new document and its set-up the problem.

![The Export solver case dialog after Check, ready to write a Kratos case](/images/desktop-gui-solver-case.png)

## Selection sets

**Inspect → Sets** opens the Selection Sets dock over the session's `SelectionSet`s. A set is built *From* a query (`bbox`, `field_range`, `material`, `region`, `block`, `connected`, `adjacent_ring`, `feature_angle`) whose keys the dock fills from the active document (its bounds, its first field and that field's upper half, the cell last read with *Query* as the seed) or from the CAD faces and edges picked on the Inspect tab, and selects elements or nodes. *Create* runs `session.define_selection('hot', mode='query', query={'kind': 'field_range', 'field': 'T', 'lo': 2.5, 'hi': 4.0})`. The list shows each set's size, re-evaluated as the mesh changes; selecting a set outlines its cells in the viewport (a node set outlines the cells using its nodes, and a volume drawn as a surface outlines the boundary faces of the selected cells). *Combine* makes a new set from the selected one and a second (`session.combine_selections(name, a, b, op='union')`, also `intersection`, `subtract` and `invert`), *Make region* writes an element set into the mesh as a region and cell set, undoably (`session.promote_selection_to_region(name)`), so sections and conditions can use it, and *Delete* forgets it (`session.delete_selection(name)`). Selection sets are offered by name wherever the Problem dock asks for a region. The [selection sets and problem set-up notebook](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/81_desktop_selections_and_problem.ipynb) runs the same lines headless, through a CalculiX export and the assistant's command check.

![The Problem and Selection Sets docks, with the hot set highlighted on the bar](/images/desktop-gui-selection-problem.png)

## The assistant

**Tools → Assistant** or `Ctrl+Shift+L` opens a chat about the open meshes. Ask whether a mesh is good enough, or say what to do with it. The answer streams in, and every tool the model uses shows as a card with its arguments and result. Enter sends, Shift+Enter starts a new line, and **Stop** ends an answer.

![The assistant checks a mesh, answers with a table and asks before it smooths](/images/desktop-gui-assistant.png)

**Meshy**, the bunny above the message box, shows what the assistant is doing: thinking, writing, running a tool, waiting for your answer, done, or stopped by an error. It only mirrors the panel, moves only while the panel is on the screen and holds still with **Reduce motion**. Turn it off under **Settings → Preferences → Assistant**.

![Meshy's seven moods: idle, thinking, writing, working, asking, done and error](/images/meshy-moods.svg)

### Models

Install the `assistant` extra with `pip install "meshioplusplus-gui[assistant]"`. The picker below the conversation offers:

- **Claude.** Run `ant auth login`, or set `ANTHROPIC_API_KEY`. The default is `claude-opus-5-5`; `MESHIOPLUSPLUS_GUI_ASSISTANT_MODEL` overrides it. A request the model declines is tried again on the fallback model the API picks.
- **An OpenAI-compatible endpoint,** such as OpenAI, Ollama, LM Studio or vLLM. Enter its address, model names and key in **Settings → Preferences → Assistant**.
- **Offline rules.** A keyword matcher with no AI that knows quality checks, clean or repair, smoothing, surface or skin extraction and normal flipping. It needs no extra and sends nothing.

Keys are kept in the system keychain. Without one they are forgotten when the program closes; they are never written to a file.

### What it may do

| Tool | Asks first |
| --- | --- |
| Session summary, quality check, field statistics, operation list and help, problem check | No, they only read |
| A `session.*` line | Yes |
| A picture of the 3D view | Yes, it leaves your computer |
| A tool of an [MCP server](#assistant-extensions) | Yes, until you mark it as only reading |

**Allow** runs one call and **Deny** tells the model no. **Always in this chat** stops the question until the chat is closed; for `session.*` lines it holds for one method, so allowing `set_view` does not allow `apply`.

A line runs only if `assistant.check_command` admits it: one call of an allowed session method (operations through `session.apply` or `session.preview_operation`, views, selections, the problem, undo and redo; not files, projects, macros or the CLI) with literal arguments, naming an operation the forms offer that takes no file path. It goes through the window's command path, so it is logged, undoable and replays from a macro like any other action. An error goes back to the model.

### What is sent

Each question goes with a summary of the session: document names, point and cell counts, cell types, field, region and selection-set names, and the problem's items. When the model calls a reading tool, the numbers it computes go too, such as the least, mean and greatest value of a field or a quality metric. Coordinates and whole arrays are never sent. A line under each answer says where the question went and what went with it.

The last 50 chats are kept in `$XDG_CONFIG_HOME/meshioplusplus-gui`, with their attachments. The clock button opens, renames and deletes them.

### Attachments

Attach PNG, JPEG, WebP, GIF and PDF files with the paper clip, or paste or drop them. A message takes 4 pictures and 3 PDFs of up to 5 MB each; larger pictures are scaled down.

### Extensions {#assistant-extensions}

The extensions button in the panel's header opens two lists:

- **MCP servers** add tools. *Add server…* takes a program on this computer or an HTTP address. A server runs with your rights or receives what the assistant sends it, so add only ones you trust. Its *Tools* menu marks tools that only read.
- **Instructions, skills and templates** are Markdown files in the `assistant` folder of the settings; *Open folder…* creates and opens it. `instructions.md` goes with every chat, `skills/<name>/SKILL.md` is read when the model needs it, and `prompts/<name>.md` is a template that `/name` sends. None of them changes what a tool may do.

## Everyday workflow

- **Start page and recent files.** With no file on the command line the window opens on a start page with *Open mesh*, *Open series*, *Open project* and the recent projects (*File → Start page* reopens it; its check box turns it off). *File → Open recent* lists recent projects and meshes.
- **Projects.** *Save project* writes a portable `.zip` archive or a project folder (pick the filter); *Open project* takes either. Opening offers a newer autosave and, when assets moved or changed, a dialog to point each at its new file. While a project folder is open and documents have unsaved changes, the window autosaves a recovery copy every five minutes by default.
- **Unsaved changes.** A document is modified when its mesh differs from the one last read or written (`session.modified_documents()`; undoing back to that mesh clears it). Closing the window with modified documents offers to save them as a project, discard them or cancel.
- **Workspace.** The window's size, dock layout, theme, recent meshes and the start-page choice are kept in `$XDG_CONFIG_HOME/meshioplusplus-gui/workspace_prefs.json`; `meshioplusplus-gui --fresh` ignores and keeps them.
- **Command queue.** A command given while another runs waits and runs next; if the running one fails, the waiting ones are dropped and the error says how many.
- **Query.** *Inspect → Query* makes a click read the cell under the cursor into the status bar: its document, cell, block and type, the cell's point nearest the click, and every point and cell field there (the tooltip lists them all). A boundary drawn for a volume mesh reports the volume cell. Nothing is logged.
- **Screenshots.** *Snapshot* asks for a resolution multiplier and a transparent background and runs `session.screenshot('view.png', scale=2, transparent=True)`; without a window (`--headless`, a macro in Python) the same line renders off screen.

## Large text, right-to-left and typed numbers {#accessible-layout}

**Preferences → Appearance → Text size** scales the application font from 100 to 200 %; long forms keep scroll bars, and panels follow a right-to-left layout direction. **Reduce motion** turns dock animations off. Status lines in every panel start with a shape and a word (`● OK`, `▲ Warning`, `■ Error`), so colour is never the only cue, and **Analysis → Contrast** checks translucent labels against the model colours behind them. Numbers are typed and shown with a `.` whatever the system locale, and macros always write them that way.

## Engineering workflows {#engineering-workflows}

Each dock opens from the tool search or its ribbon group, and its actions call `Session` methods that are logged as Python lines.

| Dock | What it does |
| --- | --- |
| Sketch drawing, Design constraints | Datum and face sketches with construction entities and snapping, loop classification, named parameters, constraints with remaining freedom and conflicting relations, and design configurations. |
| CAD simplification, Mates and motion, Fluid passage | Feature inventory with keep rules and midsurfaces; occurrences, mates, clearance and motion sweeps; capped flow domains with leak paths and named patches. |
| Drawing sheet | Scaled views, sections, details, dimensions and title blocks, exported to PDF, SVG and DXF. |
| Sizing rules, Block editor, Layer inspection | Size sources with the winning rule at a point; multiblock editing with count propagation and O- and C-grids; layer probes, section ribbons and wall y-plus. |
| Patch repair, Failure clusters | Locked local repair patches committed as one undo step; failed-cell clusters, histogram brushing and budgeted adaptation. |
| Problem form, Material tables, Sections and layups | A form generated from a problem schema with a solver support matrix and deck diff; tabulated laws with plots and material frames; beam frames, shell faces and ply stacks. |
| Load schedule, Connections, Thermal and flow case | Draggable load functions with animated arrows; bolt patterns, opposed pads and result channels; inlet mapping with coverage and the mass balance. |
| Deck audit, Stage orchestration, Design exploration | Include tree and searchable deck text linked to model cells; job graphs with retry and recovery; sampled designs with scatter, parallel coordinates and the Pareto front. |
| Derived data, Integration points, Vortex views | Field expressions with unit checks, provenance and temporal operators; quadrature points, linked stress recovery methods and a map of where two of them differ; vorticity and vortex criteria. |
| Large model view | Estimate before opening, geometry-first loading, detail that follows the camera and a benchmark table. |

**Recovery difference.** The Integration points dock compares two ways of carrying samples to the nodes: the average over the cells around a node, and a polynomial fitted to the samples of the patch around it (superconvergent patch recovery, [Zienkiewicz and Zhu 1992](./references.md#zienkiewicz-and-zhu-1992)), one material at a time. *Map patch recovery against the average* stores both and their gap as `<field>:patch`, `<field>:average` and `<field>:difference`, and colours the model by the last: it is large where the stress varies faster than the cells resolve. A cell type without patch recovery is left out and reported, and *Show cells without patch recovery* selects those cells. In Python: `session.recovery_difference("stress", material="part")`.

**Netgen boundary layers.** With `pip install 'meshioplusplus-gui[cad,netgen-layers]'`, the Layer inspection dock meshes a CAD model with [Netgen](https://ngsolve.org/) (LGPL, run in a separate process) and grows prism layers on its wall faces. Excluded faces get none, symmetry faces take the neighbouring layers, the collision setting truncates or reduces growth, and the Grow setting picks the side. Netgen has no per-node growth directions, and Mmg grows no layers. In Python: `session.netgen_layers(0.02, 3, {0: "exclude", 2: "symmetry"}, strategy="truncate")`, with faces numbered as in the CAD selection.

### Operation reports, warnings, repairs and holes {#reports-repairs-holes}

**Operation reports.** The operation dialog has a **Show the operation's report** check box. It adds `return_report=True` to the logged `session.apply` line, and the **Operation report** dock lists every field of the report, with copy and save as JSON. Any other command that returns a report, such as `diagnose`, opens the same dock. A pipeline export leaves `return_report` out.

**Library warnings.** What the library writes as a warning while an operation runs, such as the named regions [`tet_to_poly`](./tet_poly.md) drops, appears at the top of the report dock and in the console. The desktop captures the process's standard error for the duration of the operation and writes it back afterwards; a windowed Windows program without a standard error captures nothing.

![The Operation report panel after tet_to_poly: the dropped regions as warnings above the report's fields](/images/desktop-gui-report.png)

**Diagnose and repair.** The **Diagnostics** tab of **Quality & Diagnostics** runs [`diagnose`](./diagnose.md) and lists each defect with its count and the operations that mend it; clicking a row marks the offending cells, edges or points. Choose a [repair operation](./repair.md) or the ladder, set its options and **Preview** the defects before and after on a copy. **Apply** runs it as one logged, undoable command.

![The Diagnostics tab: the defects of a holed plate, the fill_holes options and the counts before and after the repair](/images/desktop-gui-repair.png)

**Recognised holes.** The **Recognised holes** dock runs [`recognize_holes`](./recognize_holes.md) (`session.recognise_holes()`, which segments and fits a mesh first), lists the holes and their patterns, outlines the selected ones on the model and saves the report. **Edit as CAD pattern** opens the drilled plate as an editable [CAD feature](#cad-modeling).

![The Recognised holes panel listing four through holes and their 2 by 2 grid](/images/desktop-gui-holes.png)

![The drilled plate with the recognised holes outlined](/images/desktop-gui-holes-view.png)

Meshes with polyhedral cells are drawn by their boundary faces.

`Session.open_progressively(path)` yields the document with geometry only, then with its fields. A [recorded workflow](#replay-an-offline-tutorial) skips unchanged steps from its cache, never skips a step that writes a file, and exports to a headless script that can assert result digests.

## Precise selection {#precise-selection}

**Selections → Limit viewport picks** holds one filter for every gesture: what it picks (**element**, **part** for whole blocks, or **node** saved as the set `picked nodes`), its depth (**through** or **visible only**, where a ray from the camera must reach the cell's centroid, or near a corner for touching gestures), and the cell type, region, block and CAD filters. The effective filter is shown in the panel, in the status bar and as the viewport's tooltip. A window drag to the left, or a lasso drawn clockwise, also takes cells it only touches. In **Query** mode a click lists every cell under the pointer front to back with its document, block and original ID; **Next candidate** highlights them one at a time.

## Review a revised design {#review-a-revised-design}

**Geometry → Review** compares two open revisions of a part and checks which faces of its skin carry a condition. **Compare revisions** samples every face of both revisions (corners and centroid) against the exact surface of the other one, so a bore that moved inside an unchanged outer box shows up on both walls; a face whose region name exists in both revisions is compared with that region only. Each row jumps to the sampled cells and draws the line to the closest point. Accuracy is that of the samples, so a feature smaller than a face can fall between them.

The **face mappings** table lists every assigned region with what changed, the proposed targets and the conditions, dimensions and sizes attached to it. A split, a tie or a missing face blocks **Transfer assignments** until you approve it or name its targets; a split total force is shared by the targets' areas, **Undo transfer** restores the previous assignments and **Save decisions** records them with the hashes of both meshes.

**Boundary coverage** classifies the exterior facets of one load case into assigned, intentionally free, conflicting and unassigned patches with their areas and outward normals; a row highlights that patch only. **Contact coverage** reports the gap, penetration, unmatched area and reversed normals of a region pair, clips the view through it and saves the unmatched cells as a selection to repair.

## Layered result scenes {#layered-result-scenes}

The **Result layers** section of the same panel draws independent contour, threshold, slice and glyph layers over the documents. Every layer has its own source field, colour field, colour map, range, opacity and legend, so a temperature isosurface coloured by speed can sit beside a pressure cut. Layers can be locked, duplicated, reordered, shown alone (**Solo**) and hidden, and hidden derived data is dropped first when the layer memory passes its budget. A saved scene stores the layers, their legends and source revisions, and **Missing** names a field or document that is gone when the scene is reopened. The layer list lives in this panel, not in the model tree.

```python
session.add_result_layer("iso", "contour", "point:T", "point:speed", params={"levels": [300.0]})
session.add_result_layer("cut", "slice", "point:p", params={"origin": [0.5, 0.5, 0.5], "normal": [0, 0, 1]})
session.save_scene("comparison")
```
