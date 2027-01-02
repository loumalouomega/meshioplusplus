<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 24. Desktop GUI {#desktop-gui}

*Admission: something a user of the [desktop GUI](../gui.md) cannot do, or waits for, that the library or the window's own code already makes possible. A control that fails or does nothing is a [correctness debt](./01_correctness_debts.md) (1.4), not an item here. The section opened in January 2027 from a reading of the whole package; nothing was timed for it, so the items about speed start with a measurement.*

**Where the code is.** `packages/python/meshioplusplus-gui/src/meshioplusplus_gui/`, written below as `gui/`. `gui/session.py` holds the document state and imports no Qt or VTK (5,296 lines), `gui/render.py` the 3-D view (2,825), `gui/ui/main_window.py` the window (3,945). Every addition keeps that split: the rule in `Session` with a test that needs no display, the widget in `gui/ui/`. Tests are `tests/python/test_gui_*.py`. The order of the items is the recommended one.

### 24.1 Every action through the logged worker **M** {#gui-logged-actions}

- **State today.** `ToolDock.run` (`gui/ui/dock_kit.py`) sends a `Session` call through `MainWindow.run_command`: it appears in the session log as a Python line, can be undone, exported and replayed, and runs away from the interface thread. Docks written later call `Session` directly instead (among them acceptance, size field, streamlines, idealisation, topology, loads, recovery, layup, assembly, calculator, mesh editing and boundary layers), so their actions freeze the window while they run and are missing from the log, although [the GUI page](../gui.md) says that dock actions are logged. `Session.remesh_volume` also bypasses the path that reports progress and accepts a cancel.
- **Steps.**
  - **24.1.1 Find them all.** A test that walks `gui/ui/*_dock.py` with `ast` and lists every call that changes the session outside `run` or `run_command`, with the present ones as its baseline. **S**
  - **24.1.2 Move them.** One dock at a time through `ToolDock.run`, shrinking the baseline; a slot that needs the result reads it from the session when the command ends. **M**
  - **24.1.3 Cancel what cannot poll.** Operations without a progress callback run to the end whatever the user does. Offer to run the long ones in a child process, as Netgen layers already are, and kill it on cancel. **S**
  - **24.1.4 Split the largest classes while there.** `MainWindow.__init__` alone is 691 lines: each dock group registers itself from its own module.
- **Done when.** The baseline of 24.1.1 is empty, every dock action can be replayed from the log, and *Cancel* ends any operation within a second.

### 24.2 Installers with what the wheel has **S–M** {#gui-installer-features}

- **State today.** `cli.yml` builds the installers' core with `MESHIOPLUSPLUS_WITH_HDF5`, `_NETCDF` and `_OCCT` off and `MESHIOPLUSPLUS_PARALLEL_BACKEND=SEQ`, and `requirements/gui.*` has neither h5py nor netCDF4. Someone who downloads the AppImage, the `.dmg` or the `.exe` therefore has no HDF5 or netCDF format (CGNS, MED, VTKHDF, Exodus) and no CAD operation, and runs everything on one core, while `pip install meshioplusplus-gui` brings the full wheel and `meshioplusplus[occt]` the CAD kernel. [Download](../download.md) does not say so. This is read from the workflow; no installed package was tried: **verify first** with `meshioplusplus._core.__has_hdf5__` in the packaged console.
- **Steps.**
  - **24.2.1 Say it now.** A paragraph in [Download](../download.md) and a line in the window's *About* listing what the running core lacks. **XS**
  - **24.2.2 Start from the wheel.** Install the published or freshly built `meshioplusplus` wheel, and the `meshioplusplus-occt` one, in the PyInstaller environment instead of compiling a reduced core; Windows waits for 4.7.1 for the native HDF5 and netCDF. Record the size of each package before and after. **S**
  - **24.2.3 Check it where it ships.** `verify-gui` opens one file of each optional format and runs one CAD operation from the installed package. **S**
- **Done when.** The downloaded package lists the same readable formats as a `pip` installation with the `occt` extra on Linux and macOS, and `verify-gui` fails when it does not.

### 24.3 Import a pipeline, and re-run from an edited step **S–M** {#gui-pipeline-history}

- **State today.** *Tools → Pipeline* exports the logged operations as a [pipeline](../pipeline.md); nothing reads one back into the window. `gui/history.py` keeps the operation and the parameters of every revision, but the only thing to do with them is to step back. Needs 1.4.1 (the Pipeline Graph's steps) and gains most from 25.1 (the step cache).
- **Steps.** (1) Open a pipeline file as editable nodes of the Pipeline Graph, each form built from `pipeline_steps.json`; (2) *Edit and re-run from here* on a history entry: change a parameter and apply the later entries again as a new branch of the history; (3) stop at the first step that no longer applies and say which and why; (4) keep the unchanged steps' results through 25.1.
- **Done when.** A pipeline exported, closed and opened again gives the same digest, and changing step 2 of 5 re-runs steps 2 to 5 only.

### 24.4 Large meshes stay responsive **M** {#gui-large-meshes}

- **State today.** `Scene._update` (`gui/render.py`) builds the VTK grid on the interface thread. The interaction proxy (`build_decimated_proxy` in `gui/reliability.py`) keeps one cell in *n*, which shows a surface full of holes, and nothing changes the level of detail while the camera moves.
- **Steps.**
  - **24.4.1 Measure.** Time to first picture, frames per second while rotating and peak memory at 1, 5 and 20 million cells, with and without a field, in a script kept in `tools/`. **S**
  - **24.4.2 Draw the skin.** Extract the boundary once per revision with `extract_surface` away from the interface thread and hand VTK the surface; the volume's grid is built only when a cut, a threshold or a pick needs it. **S**
  - **24.4.3 A proxy without holes.** `decimate` the skin for the moving camera and swap in the full surface when it stops; picks are always answered from the full mesh. **S**
- **Done when.** A mesh of 5 million cells appears with the window still answering, and rotates at 20 frames a second or more on the machine of 24.4.1.

### 24.5 Recovery for every session **S** {#gui-recovery}

- **State today.** `MainWindow.autosave` writes a recovery copy only when the project was saved as a folder. A mesh opened and edited without a project, which is how most sessions begin, is lost when the process dies. Neither `faulthandler` nor an exception hook is installed, so a crash leaves no trace to report.
- **Steps.** (1) A recovery folder per running window under the user's data directory, with the log and the changed documents, written by the autosave timer and deleted on a clean exit; (2) offer it at the next start, listing what it holds; (3) `faulthandler` and `sys.excepthook` into a log file, with *Help → Copy the last crash* to paste in an issue; (4) a size limit, and nothing written when the user turns it off.
- **Done when.** Killing the process after an edit, in a session that was never saved, offers the edit at the next start.

### 24.6 Two-mesh operations and generators in the forms **S–M** {#gui-two-mesh-forms}

- **State today.** The operation forms (`gui/operations.py`) take the functions of `meshioplusplus.__all__` whose first parameter is `mesh`. That leaves out those that take two (`mesh_boolean`, `deviation`, `hausdorff_distance`, `register_rigid`, `mortar_interface`), those that take a series (`sequence_pod`, `sequence_dmd`) and those that take none (`uv_sphere`, `pipe` and the other primitives); `shrinkwrap` and `deform_cage` show their second mesh as a text box.
- **Steps.** (1) A document picker for every parameter annotated as a mesh, *second mesh* included, with the two drawn in different colours; (2) generators under *New*, each opening a document; (3) series operations on documents that have steps; (4) a test that every name of `__all__` is either in a form or in an exemption list with its reason, like `_NOT_TOOLS` of the [MCP server](../mcp.md).
- **Done when.** That test passes with no operation exempt for taking two meshes, and a boolean of two open documents needs no Python.

### 24.7 Options in Open and Save, file associations, reload **S–M** {#gui-open-save}

- **State today.** `Session.open` and `Session.save` pass keyword arguments to the readers and writers; the dialogs offer none of them, have no file filter, and the format follows the extension. The `.desktop` file has no `MimeType` nor `%F`, so no file manager offers the program; macOS's open-document event is not handled. A file that a solver or a script rewrites has to be closed and opened again.
- **Steps.** (1) Filters by format from `meshioplusplus.extension_to_filetypes`, and an *Options* button that lists what the reader or writer accepts (binary or ASCII, compression, format version, the region and field selection of [selective reads](../selective_read.md)); (2) associations: `MimeType` and `Exec=… %F` on Linux, `CFBundleDocumentTypes` and `QFileOpenEvent` on macOS, the installer's registry keys on Windows, for the extensions that are not some other program's; (3) `QFileSystemWatcher` on open files: reload by itself when the document has no edits, ask when it has; (4) the chosen options in the logged line, so that a replay uses them.
- **Done when.** A double click opens a `.vtu` in the installed program on the three systems, and saving a binary or an ASCII Gmsh file needs no console.

### 24.8 Show, hide and isolate regions **S–M** {#gui-region-visibility}

- **State today.** [Regions](../regions.md) are listed, edited and coloured, but not hidden: seeing the inside of an assembly takes a threshold or a cut. `layers.visible_cell_indices` already computes what would stay visible from the display groups; the view never asks (1.4.3).
- **Steps.** (1) Apply the visible cells in `Scene._update`; (2) check boxes in the model tree (`gui/ui/model_tree.py`) for regions, cell types and display groups, with *Isolate* and *Show all* on the context menu and a key each; (3) opacity per region; (4) the state in the project file, the screenshots and the exported views; (5) hidden cells can be neither picked nor boxed in.
- **Done when.** In a file with ten regions two clicks leave one of them on screen, and closing and opening the project keeps it so.

### 24.9 Smooth playback of time series **S** {#gui-playback}

- **State today.** Each step of a series is read from the file on the interface thread when it is shown (`MainWindow._on_step_requested`). `FrameCache` and `FrameScheduler` (`gui/large_models.py`) and `BoundedFrameCache` (`gui/reliability.py`) were written for this and no window uses them.
- **Steps.** (1) Keep one of the two caches, with a limit in bytes, and delete the other; (2) read ahead of the playhead in the worker, skipping frames instead of slowing down; (3) a fixed colour range over the whole series by default, computed in the background; (4) show what is cached on the time bar.
- **Done when.** The second pass over a series that fits in the cache reads nothing from the disk, and the window answers while the first pass loads.

### 24.10 Undo by memory, and a history panel **S** {#gui-undo}

- **State today.** `UNDO_DEPTH = 8` whatever the mesh: eight copies of a small mesh are too few to be useful, eight of a large one do not fit. `gui/history.py` already knows branches, which nothing shows. Needs 1.4.4, which makes the spilled copies free memory.
- **Steps.** (1) A budget in bytes in the preferences instead of a count, sharing the arrays that two revisions have in common; (2) a dock with the revisions as a tree: what was done, how many cells, a click to look and a button to return; (3) compare any two with the existing difference view; (4) 24.3's *re-run from here* lives in it.
- **Done when.** Thirty edits of a mesh of 10,000 cells can all be undone, and editing one of 10 million stays under the chosen budget.

### 24.11 GUI tests on Windows and macOS, with reference images **S–M** {#gui-test-matrix}

- **State today.** `tests/python/test_gui*.py` run on Linux with Python 3.12 only; Windows and macOS see the program first in `verify-gui`, which starts it and little else. No test compares a picture, so a view that draws nothing passes.
- **Steps.** (1) The Qt tests on `windows-2025` and `macos-15`, in the offscreen platform; (2) ten or so reference pictures of the view (a field, edges, a cut, regions, labels, a time step) rendered with software OpenGL, compared with a tolerance, and the difference uploaded when one fails; (3) a limit on the time to open and draw a medium mesh, wide enough for shared runners; (4) the packaged program runs one JSON macro in `verify-gui` (1.4.2).
- **Done when.** A change that stops drawing a field, or breaks the window on Windows only, fails its pull request.

### 24.12 Connect or remove the modules nothing uses **S** {#gui-unused-modules}

- **State today.** `remote_runner`, `import_review`, `result_catalogue`, `structured_mesh`, `construction`, `adaptation` and `workflow_cache` are imported by their tests and by nothing in the program, while [the GUI page](../gui.md) presents most of them as features. `remote_runner` has only a scheduler that simulates.
- **Steps.** For each module: give it a place in the window, or delete it with its tests and its paragraph. `import_review` belongs in 24.7, `workflow_cache` is replaced by 25.1, and `remote_runner` waits for 24.13. Then a test that every module of `gui/` is reachable from `gui/app.py`.
- **Done when.** That test passes and the page describes only what the window offers.

### 24.13 Choose what follows **S** {#gui-next}

- **State today.** Wanted and not started, each too large to take without a user asking: a box clip; the 3-D view as glTF or as vector graphics for a paper; volume rendering and line integral convolution; runs through SSH and Slurm in place of the simulated scheduler; a script editor beside the console; the interface in other languages (no text goes through Qt's translation today); SpaceMouse and touch gestures.
- **Decisions to take.** Which of them have a user. The code favours the box clip and the glTF export first: VTK has both, and `write` already knows [glTF](../formats/gltf.md). Translation is the one that gets dearer with time, since every new dock adds untranslated text: if it is ever wanted, wrap the strings first.
- **Done when.** Each of them is an item of its own or an entry of the [non-goals](./non_goals.md).

---

[← Back to Roadmap overview](../roadmap.md)
