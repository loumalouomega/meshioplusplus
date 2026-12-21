<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 20. Native GUI and desktop engineering review {#desktop-review}

Take a revised CAD part through boundary checks, refinement and verification of the governing load case. Build on the [native application](../gui.md) and its logged session commands, reusing the core operations below rather than reimplementing geometry or interpolation kernels in Python. Use recorded frames for regression tests so the review workflow can run without an installed solver.

### 20.2 CAD revision review **L**

- **State today.** `design_handoff.py` (`compare_geometry_revisions`, `build_correspondence`, `CorrespondenceTable`) compares bounding boxes and region correspondence. Matching bounds alone cannot reveal an internal bore that moved.
- **Steps.**
  - **20.2.1** Sample old and new faces in both directions (reusing core `hausdorff_distance` / `compute_sdf`). Draw signed deviation, closest points and uncovered areas, with an explicit sampling tolerance and a jump from each row to the face pair.
  - **20.2.2** List affected mesh sizes, dimensions and assignments under each changed face in `CorrespondenceTable`. Present split and merged faces for individual approval and save the decisions with both source hashes.
- **Done when.** Moving a bore without changing the outside box highlights both walls. Splitting a loaded face requires approval before its load transfers and undo restores the old mapping.

### 20.3 Boundary and contact coverage **M**

- **State today.** `interfaces.py` (`preview_interface_pairing`, `validate_constraints`) previews region pairs and checks MPC constraints. A reviewer also needs to locate small gaps, conflicts, and unassigned patches on the exterior skin.
- **Steps.**
  - **20.3.1** Classify exterior facets (via core `extract_surface`) by active load case, including intentionally free, conflicting and unassigned facets. Colour connected patches and list their areas and outward normals.
  - **20.3.2** Overlay paired contact normals, gaps, penetrations and unmatched area (reusing core `find_interface` / `region_adjacency`) in a section view. Let a row create a named selection for repair and rerun checks after remeshing.
- **Done when.** A unit cube with one unassigned side reports area 1, selecting that row highlights only that side, and flipping one contact partner identifies the reversed normal.

### 20.6 Layered result scenes **M**

- **State today.** `layers.py` (`DisplayGroup`, `ModelTreeNode`, `visible_cell_indices`, `build_model_tree`) manages visibility groups and the model tree, while `ViewState` still holds a single field filter per document. Analysts often want to see a contour of one field coloured by a second field alongside several clipped parts.
- **Steps.**
  - **20.6.1** Give each contour, threshold, slice and glyph layer its own source field, colour field, range, opacity and clipping scope. Share immutable grids, expose memory use and evict hidden derived data first.
  - **20.6.2** Extend [saved scenes](../gui.md#saved-scenes-and-layers) (`reports.SceneSpec`) and document solo to individual derived layers. Add drag ordering, lock and duplicate in the model tree. Carry source revisions, legends, camera and physical time into each exported report figure.
- **Done when.** A temperature isosurface coloured by speed reopens beside a pressure cut with independent legends. Hiding either layer preserves the other and a removed source is identified by name.

### Native GUI pre- and post-processing workflows {#native-gui}

See the [desktop workflow gallery](../gui-gallery.md) for the controls available today, including [workspace profiles and command discovery](../gui-gallery.md#group-1). The goal is to take a model from its first sketch to a reproducible engineering decision in the [native PySide application](../gui.md). A useful first exercise is a mounting plate with a loaded bore. Change the hole spacing, remesh only the affected area, rerun a recorded case and locate the element behind a changed stress peak. A second exercise follows a temperature sensor through a transient channel calculation.

The engineering items above cover physical units, revision correspondence, coverage checks, section equilibrium and result layers. Reuse those decisions, [remeshed envelopes](../gui.md#result-envelopes), [convergence studies](../gui.md#track-mesh-convergence) and the [review packages](../gui.md#review-a-result-or-limit-occurrence) in the workflows below, which extend the current ribbon, CAD history, selection sets, playback, line probes, group histories and [measurement comparisons](../gui.md#compare-simulation-and-measurements). Effort estimates describe the proposed work. Release dates remain open.

| Workflow | Open groups | First useful result |
| --- | --- | --- |
| Workspace and selection | [20.9](#gui-accessible-navigation-and-visual-consistency) · [20.10](#gui-precise-viewport-selection) · [20.11](#gui-project-recovery-and-revision-branches) | Recover a project and select the intended face without losing the previous view. |
| CAD and assemblies | [20.12](#gui-sketch-planes-and-geometric-construction) · [20.13](#gui-constraint-solving-and-design-parameters) · [20.14](#gui-feature-dependencies-and-solid-editing) · [20.15](#gui-surface-preparation-and-idealisation) · [20.16](#gui-assembly-placement-and-interference) · [20.17](#gui-fluid-domains-and-shared-topology) · [20.18](#gui-section-drawings-and-manufacturing-references) | Rebuild a constrained plate, inspect its fit and prepare a simulation copy. |
| Mesh preparation | [20.19](#gui-mesh-size-field-editor) · [20.20](#gui-structured-blocking-and-swept-mesh-setup) · [20.21](#gui-boundary-layer-design-and-inspection) · [20.22](#gui-mesh-surgery-and-repair-history) · [20.23](#gui-mesh-acceptance-and-adaptation-cycles) | Compare local sizes and repair a failed patch while preserving boundary sets. |
| Physics and assignments | [20.24](#gui-problem-type-and-solver-capability-editor) · [20.25](#gui-material-curves-and-orientation-fields) · [20.26](#gui-beams-shells-and-laminate-layups) · [20.27](#gui-load-paths-time-functions-and-combinations) · [20.28](#gui-connections-and-fastener-definitions) · [20.29](#gui-thermal-and-flow-case-preparation) | Inspect the physical effect of a section, a load schedule and a connection. |
| Solvers and studies | [20.30](#gui-solver-deck-inspection-and-round-trips) · [20.31](#gui-run-orchestration-and-diagnostic-navigation) · [20.32](#gui-design-exploration-and-uncertainty) | Trace a solver warning to its model object and retry only affected cases. |
| Field and spatial analysis | [20.33](#gui-field-expressions-and-derived-data-dependencies) · [20.34](#gui-integration-points-and-stress-recovery) · [20.36](#gui-flow-exploration-and-transport) | Resolve a discontinuity or interrogate a moving probe at its source. |
| Scale and maintainability | [20.42](#gui-large-models-and-progressive-loading) · [20.43](#gui-reusable-workflows-and-guided-automation) | Replay a large case with bounded resources, then teach the same workflow offline. |

**Shared implementation and test approach.** Paths below are relative to `packages/python/meshioplusplus-gui/src/meshioplusplus_gui/`. Start with a small failing example in `tests/python/test_gui_*.py` based on the group's exit criterion. Keep calculations testable without Qt and route edits through logged session commands. Exercise preview, cancellation, undo and replay where applicable. Round-trip persistent state through a project. Check the interaction in Qt and document it in the [desktop guide](../gui.md) with a reproducible graphical example.

**Provider boundaries.** Keep CAD modelling and constraint solving in the optional desktop stack. Use existing providers for volume generation and external solvers for analysis. Verify provider capabilities against a small fixture before designing controls around an optional feature. Where a group depends on an unimplemented operation in §§15–17, use its existing roadmap number for the kernel and track only the desktop integration here.

### 20.9 Accessible navigation and visual consistency **M** {#gui-accessible-navigation-and-visual-consistency}

- **State today.** The [desktop workspace](../gui.md#keyboard-inspection) has numbered ribbon shortcuts, focus return for modal dialogs, lookup by ID or coordinates, keyboard activation of entity rows and a navigable chart sample table. Analysis → Contrast previews simulated colour vision on the legend and checks viewport labels, text annotations and plotted curves against their configured backgrounds. Its results pair shapes with text. View → Recent messages lets keyboard users review the same selection IDs, field values and units, instructions, validation results and progress sent to Qt accessibility. Playback combines rapid updates.
- **Steps.**
  - **20.9.3** Extend shape and text status cues to the remaining docks. Check annotations against the underlying rendered geometry when their background is translucent.
  - **20.9.5** Exercise long translations, right-to-left labels, large text, fractional monitor scaling and reduced motion. Keep numerical input and macro serialisation independent of locale.
- **Done when.** Using only the keyboard at 200% scaling, open a field, select an element, inspect a plotted peak and export it. A screen reader announces the ID and value once, and all actions fit or remain in overflow.

### 20.10 Precise viewport selection **L** {#gui-precise-viewport-selection}

- **State today.** `ui/main_window.py` and `selection_ops.py` already implement screen rectangle (containment and crossing), lasso, and brush pick modes with throttled live preview (10 Hz, counting in the status bar and highlighting without changing the working selection until release), plus cell-type, named-region, block-number, and CAD B-rep face/edge filters (`filter_cell_types`, `face 3, edge 1`), [growth by rings or angle](../gui.md#selection-growth) with stops at seams, material changes and non-manifold junctions, shrink, invert, selection-only undo, promotion to named sets and temporary isolation of a working selection. Remaining: unified pointer/status-bar filter readout, visible-only versus through selection and depth-ordered coincident candidate cycling.
- **Steps.**
  - **20.10.1** Unify node, edge, face, element, part and CAD selection filters. Show the effective filter at the pointer and in the status bar.
  - **20.10.2** Check direction-dependent containment and crossing on partially visible elements across window, lasso, and brush picks.
  - **20.10.3** Separate visible-only from through selection. Cycle coincident candidates with a depth-ordered list that identifies document, block and original ID.
- **Done when.** On two overlapping plates with a folded flange, a front-only lasso selects one plate. Through selection finds both, growth stops at the fold and undo restores exactly the previous IDs.

### 20.12 Sketch planes and geometric construction **L** {#gui-sketch-planes-and-geometric-construction}

- **State today.** `ui/profile_dialog.py` — The polygon and revolve editors accept coordinate pairs. Extend the interactive editor to create reusable planar geometry on the part. `sketch_planes.py` already provides planes from points or normals, local and world transforms and snapping; the interface and viewport integration remain. The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.12.1** Start sketches on datum planes, planar faces or three picked points. Display local axes, normal direction and the transform back to model space.
  - **20.12.2** Draw construction lines, centre marks, circles, tangent arcs, slots and interpolating splines. Support typed relative, polar and absolute coordinates.
  - **20.12.3** Snap to projected vertices, intersections, midpoints, tangencies and the grid. Allow temporary snap overrides and show which relation will be recorded.
  - **20.12.4** Trim, extend, offset, split and mirror chains. Preview tiny segments, overlapping curves and open endpoints with a zoom-to-error list.
  - **20.12.5** Classify nested loops into islands and holes. Offer a section preview and select the intended domains before extrusion or revolution.
- **Done when.** Sketch a rounded slot with an inner island on a tilted face. The preview reports the correct loop nesting and area, and a deliberately open endpoint is selectable before a solid is built.

### 20.13 Constraint solving and design parameters **XL** {#gui-constraint-solving-and-design-parameters}

- **State today.** `solid.py` — Numeric feature parameters and ordered rebuilds already work. Driving dimensions need a dependency model and diagnostics when a system cannot be solved. `constraint_solver.py` already resolves parameter expressions and solves distance, horizontal, vertical, fixed and perpendicular sketch constraints with degree-of-freedom and conflict reports, and Window → Sketch edits named parameters, points and constraints as text, solves them and creates an outline document on a plane, with circular arcs given by three points, and previews the outline over the model in the viewport without adding a document; constraints also cover parallel, equal length, coincident points and the radius of an arc through three points; a line can be made tangent to an arc; the last click in the viewport can be added as a sketch point projected onto the plane; in the handles pick mode the sketch points can be dragged with the mouse (each moves in the plane of the view and is projected back onto the sketch plane, then the sketch is solved again); drawing the sketch with the mouse remains. The Tools dock also exposes a calculator for it.
- **Steps.**
  - **20.13.1** Add named variables, expressions and a dimension table that distinguishes driving values from measured references. Reuse the quantity rules of §20.1.
  - **20.13.2** Implement coincidence, horizontal, vertical, parallel, perpendicular, equal length, concentricity, tangency, symmetry and dimensional constraints in small tested increments.
  - **20.13.3** Show remaining degrees of freedom by sketch and entity. Drag an underconstrained sketch to illustrate its allowed motion.
  - **20.13.4** Identify a minimal conflicting subset where practical. Offer suppression of one relation, a solve preview and restoration of the last valid solution.
  - **20.13.5** Create named design configurations with per-configuration overrides. Show affected features, sets and downstream mesh recipes before switching.
- **Done when.** Constrain a rectangle with a centred hole, change its width through an expression and verify the centre remains fixed relative to the edges. A contradictory dimension highlights the conflict without losing the previous shape.

### 20.14 Feature dependencies and solid editing **L** {#gui-feature-dependencies-and-solid-editing}

- **State today.** `ui/cad_dock.py` — Feature suppression, reorder and rebuild are available. Users need to understand which references a proposed edit will invalidate. `feature_tree.py` already provides dependencies, suppression, rollback and rebuild failure reports, and Window → Features lists features with what they read and whether each is active, suppressed, blocked or rolled back, with suppress, roll-back and leaf-only delete; binding features to part geometry and viewport integration remain. The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.14.1** Add an adjustable history marker and a parent/child graph. Highlight the geometry contributed by a feature at the selected point in the history.
  - **20.14.2** Offer symmetric, up-to-face, through-all and offset termination for additive and subtractive features. Preview the retained side and direction.
  - **20.14.3** Add shell, draft, rib, countersink and variable-radius fillet editors where the configured CAD kernel supports them. Show capability and tolerance limits per tool.
  - **20.14.4** Pattern selected features along a path with spacing, orientation and skipped instances. Keep the pattern editable as one operation.
  - **20.14.5** Preview dependency-safe reorder and deletion. Offer replacement references for a lost edge or face and explain cycles before rebuild.
- **Done when.** Roll a housing back before its mounting ribs, alter wall thickness and rebuild. The hole pattern remains editable, and deleting its support lists every dependent operation before commit.

### 20.15 Surface preparation and idealisation **L** {#gui-surface-preparation-and-idealisation}

- **State today.** `diagnostics.py` — Mesh defect groups and protected openings are available. A simulation model often needs intentional simplification of the source CAD before tessellation. `idealisation.py` already provides thin-wall tests, midsurfaces and gap sewing, and Window → Surface preparation checks wall thickness against span, lists seam node pairs and sews them as an undoable edit that keeps point and cell data and extracts the midsurface of two matched faces with its local thickness as point data; selects the cells at seams so the viewport shows them; midsurfaces of faces that do not match pair each top node with the nearest bottom node; the thickness can be measured to the closest point on the other face's triangles rather than its nodes (`closest_on_triangles`; faces with other cell types are not supported). The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.15.1** Inventory small holes, short edges, sliver faces, narrow channels and blends relative to a target mesh size. Group repeated candidates by dimensions and neighbourhood.
  - **20.15.2** Allow keep rules for load faces, sealing surfaces, bolt seats and named ports. Show the reason a candidate is protected.
  - **20.15.3** Preview face removal with local healing, hole closure or virtual edge merging separately. Preserve the exact source for rollback.
  - **20.15.4** Add midsurface extraction for paired thin walls with thickness and offset maps. Mark ambiguous branches and transitions for manual trimming.
  - **20.15.5** Compare volume, wetted area, centroid and minimum clearance before and after each batch. Store approved tolerances and exceptions in the preparation recipe.
- **Done when.** On a thin enclosure with vent holes and a pressure port, remove only approved holes, leave the port open and recover the known wall thickness away from bends.

### 20.16 Assembly placement and interference **XL** {#gui-assembly-placement-and-interference}

- **State today.** `import_review.py` — AssemblyManager handles repeated parts and exploded offsets. Editable placement relationships and clearance checks should operate on instances. `interference.py` and the Window → Assembly dock already place documents rigidly (undoable) and list bounding-box interference; exact solid interference, mates and constraints, face-picked placement and clearance reports remain. The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.16.1** Add a component browser for definitions, occurrences, local transforms, visibility and suppression. Distinguish editing one instance from changing every copy.
  - **20.16.2** Provide a translation and rotation manipulator with numeric increments, datum snapping and a selectable pivot.
  - **20.16.3** Support grounded parts, coincident planes, concentric axes, offsets and angular mates. Show free motion and redundant relationships.
  - **20.16.4** Run broad-phase bounding checks followed by exact or tolerance-labelled interference tests. Report touching, positive clearance and penetration separately.
  - **20.16.5** Drive a permitted motion over a range and list the first sampled collision with a resumable refinement of the critical interval.
- **Done when.** Mate a pin to a clevis, sweep the hinge and find a known stop angle within the requested tolerance. Moving one washer leaves its sibling and source definition unchanged.

### 20.17 Fluid domains and shared topology **L** {#gui-fluid-domains-and-shared-topology}

- **State today.** `construction.py` — An enclosing flow domain can be constructed. Internal passage extraction needs seed selection, leak diagnosis and a durable mapping to boundary patches. `shared_topology.py` provides node merging, conformal interfaces and enclosures, and Window → Shared topology reports the shared and outer faces of the open documents; the active document's cells on a shared face can be put into the working selection, which the viewport highlights; the report also groups the edges used by one face only into leaks, one per hole in the combined shell; a button draws the leak edges over the model and typed seed points are classified as inside or outside the combined shell (shared walls ignored, with a warning when the shell leaks); a far-field box is sized in body lengths along a chosen flow direction with its blockage ratio; for each seed the nearest leak is reported and marked in the viewport; the leak path from a seed to the outside is drawn; the shell around each seed's innermost enclosing shell can be outlined to preview the cavity it keeps and shells inside another that no seed reaches are reported as trapped voids and the holes can be capped temporarily with fans in a separate `caps` document that closes the shell until it is closed (the hole nearest the last click can be capped alone, `nearest_leak`; picking several ports in one go remains); a typed flow vector aligns the far-field box with that direction.
- **Steps.**
  - **20.17.1** Cap selected ports temporarily and place interior or exterior seeds. Preview connected cavities, trapped voids and the domain that will be kept.
  - **20.17.2** Trace a leak from a seed to the outside and zoom to the smallest suspect opening. Offer local repair while preserving physical ports.
  - **20.17.3** Specify far-field extents in body lengths and align an enclosure with a chosen flow direction. Show blockage ratio as dimensions change.
  - **20.17.4** Imprint compatible interfaces between fluid and solid volumes with a preview of slivers and duplicate walls. Keep an explicit separate-interface option.
  - **20.17.5** Name inlet, outlet, wall and coupled patches from source faces. Export a patch inventory with orientation, area and source lineage.
- **Done when.** Extract a bent pipe with two ports and a sealed void. A deliberate seam shows a leak path, closing it recovers only the passage and each cap keeps its assigned name.

### 20.18 Section drawings and manufacturing references **M** {#gui-section-drawings-and-manufacturing-references}

- **State today.** `measurements.py` — The measurement helpers export geometry and dimensions. Build associative drawing sheets from these objects for preparation and verification. `section_drawing.py` already provides plane sections, dimensions, hatching and title data, and Window → Section drawing cuts the surface cells with a plane and exports the section lines with a title block as a deterministic SVG, optionally with the overall width and height as dimension lines and with closed outlines hatched at a chosen spacing (nested holes are hatched too, not left clear); feature dimensions typed as point pairs are drawn with their lengths; the cutting plane can be copied from the viewport's draggable clip plane; typed dimension points can snap to the nearest section corner; the last click in the viewport can be added as a dimension point in the section plane's coordinates (two clicks make one feature dimension, snapped to a corner when that box is ticked). The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.18.1** Place front, side, auxiliary and isometric views at declared scales. Align projections and choose first-angle or third-angle conventions.
  - **20.18.2** Draw section arrows, break lines and detail bubbles linked to the source cut. Hatch separate parts with independent orientations.
  - **20.18.3** Add ordinate dimensions, hole callouts, centrelines, fit notes and datum tags. Mark detached references after a geometry change.
  - **20.18.4** Provide reusable title blocks with revision, units, author-supplied notes and a parts list linked to assembly occurrences.
  - **20.18.5** Export vector sheets to PDF and SVG and model-space curves to DXF. Check page bounds, scale and unsupported annotations before writing.
- **Done when.** Print a two-view plate at 1:2 with a magnified hole detail. A 40 mm reference spans 20 mm on the sheet, the DXF retains 40 model units and a removed hole flags its callout.

### 20.19 Mesh size field editor **L** {#gui-mesh-size-field-editor}

- **State today.** `meshing.py` — MeshingRecipe and cell-count estimates provide a starting point for interactive spatial sizing. `size_field.py` already evaluates point and line size sources with gradation checks, and Window → Size field edits point and line sources, evaluates them on the open mesh (size range, gradation, cell estimate) and can store them as point data and marks the sources over the model (crosses for points, segments for lines); a source point can be set from the last click in the viewport, and a point source can be added at that click in one step; in the handles pick mode the markers can be dragged with the mouse (each end moves in the plane of the view through it, keeping its depth; the streamline seed rake's two ends are dragged the same way); the mesh and its size field can be written as a Medit `.mesh` and `.sol` pair for an external mesher such as MMG (`Session.export_size_field`; driving a provider directly from the field remains). The Analysis dock's Sizes tab already checks gradation.
- **Steps.**
  - **20.19.1** Paint target lengths on faces and volumes, place distance sources around points and curves, and define boxes or cylinders of influence.
  - **20.19.2** Derive candidate sizes from curvature, gap width and requested elements across a thickness. Expose lower bounds and growth limits.
  - **20.19.3** Combine sources by minimum, maximum, priority or smooth transition. Inspect the rule that controls the value at a picked location.
  - **20.19.4** Display size contours and section samples before meshing. Estimate cell count, memory and the change from the previous recipe.
  - **20.19.5** Translate supported controls into each provider's options. List approximations and unsupported fields before submitting a job.
- **Done when.** On two nearby bores, a gap rule wins in the ligament and curvature controls the outer arc. Moving one source updates its influence and the exported recipe reproduces the sampled sizes.

### 20.20 Structured blocking and swept mesh setup **XL** {#gui-structured-blocking-and-swept-mesh-setup}

- **State today.** `structured_mesh.py` — Mapped blocks, edge compatibility checks and order elevation exist. Build a visual block editor around them and consume §16.3 when its sweep kernel is available. `blocking.py` and the Window → Blocking dock already edit block divisions and linked edges, check and propagate them and plan sweep layers; block geometry, association to CAD vertices and edges, O-grids and the resulting mesh remain. The Tools dock (`ui/workflow_dock.py`) already exposes a calculator for it.
- **Steps.**
  - **20.20.1** Create a block from corners, opposite faces or a section stack. Split, merge and collapse blocks with a live connectivity diagram.
  - **20.20.2** Assign edge counts, one-sided bias, symmetric bias or spacing tables. Propagate equality constraints and show the shortest chain behind a count conflict.
  - **20.20.3** Offer O-grid and C-grid templates around holes and channels. Preview corner ordering, singular edges and seam placement.
  - **20.20.4** Map source loops to target loops, orient guide edges and preview intermediate sweep sections. Identify unsupported topology changes at the first failing station.
  - **20.20.5** Inspect block interfaces for duplicate points, hanging nodes and inconsistent periodic counts. Export a diagram of block IDs and edge distributions.
- **Done when.** Block an annulus into four sectors. Editing one circumferential count propagates to its opposite, a locked conflict is localised and shared interfaces have identical node coordinates and counts.

### 20.21 Boundary layer design and inspection **M** {#gui-boundary-layer-design-and-inspection}

- **State today.** `boundary_layers.py`, `bl_design.py`, and Window → Boundary layer solve the layer stack for any one of first height, total thickness, growth ratio, or layer count from the other three (reporting flat-plate Reynolds/skin-friction assumptions behind y+); preview collision rays in red with gap and clearance (`collision_rays`) and wall-normal growth sides; compare truncation, reduced growth, and exclusion strategies in a channel and explain transitions at neighbouring patches (`explain_neighbours`); assign wall/exclude/symmetry roles by name or viewport pick (`assign_roles`); grow layers into `<name>-layers` via the library's `boundary_layer` with optional `hold_on_plane` symmetry constraint; and inspect achieved first height, `achieved_y_plus` (`first_layer_y_plus`), `survival`, and wedge/hex `layer_thickness` by patch. Remaining: section-ribbon previews through tight corners, provider-backed strategy dispatch beyond native `boundary_layer`, overlaying solver-supplied wall y+ fields, and non-wedge/hex layer stacks.
- **Steps.**
  - **20.21.1** Pass painted wall-normal growth directions and exclusion/symmetry roles directly to external mesh providers (beyond the native `boundary_layer` extrude-against-normal option).
  - **20.21.3** Add section-ribbon previews through tight corners alongside the existing collision rays.
  - **20.21.4** Wire provider-specific local truncation, reduced growth, and exclusion options for supported volume meshers.
  - **20.21.5** Overlay solver-supplied wall y-plus results against the original target and extend `layer_thickness` beyond wedge/hex stacks.
- **Done when.** In a narrowing channel the preview locates the first collision. A local change preserves unaffected layers, and a section through the generated mesh verifies the surviving count and height.

### 20.22 Mesh surgery and repair history **L** {#gui-mesh-surgery-and-repair-history}

- **State today.** `local_edit.py` — Vertex moves, edge swaps, splits, capping and brush operations run individually. Multi-step repairs need local previews and a traceable change record. `repair_history.py` and the Window → Mesh surgery dock already find open loops, cap them with oriented fans that keep cell numbers and named sets, log each repair and undo it; sliver collapse, non-manifold repair, curvature-aware fills, patch re-meshing and viewport picking of a loop remain.
- **Steps.**
  - **20.22.1** Create a repair patch from a quality failure, seed element or free-edge loop. Lock its perimeter, CAD projections and assigned features independently.
  - **20.22.2** Drag vertices along a surface, an edge or a custom axis with a local Jacobian and minimum-angle preview. Offer tangent-plane smoothing for the selected ring.
  - **20.22.3** Preview collapse, reconnect, fill and local remesh alternatives on disposable copies. Rank candidates by worst quality, element count and geometric deviation.
  - **20.22.4** Display field, set and boundary-transfer effects for every affected ID. Require a decision for an unsupported transfer and retain rejected alternatives for comparison.
  - **20.22.5** Commit a repair sequence as one transaction with a before-and-after cut, changed entity list and an option to replay on an equivalent patch.
- **Done when.** Repair a distorted patch beside a fixed port. No protected node moves, the minimum quality improves and one undo restores original connectivity, labels and field values.

### 20.23 Mesh acceptance and adaptation cycles **L** {#gui-mesh-acceptance-and-adaptation-cycles}

- **State today.** `quality.py` — Quality profiles and adaptation helpers exist. Extend inspection across successive meshes without taking over the convergence estimates in §20.7. `acceptance.py` checks criteria and runs a bounded adaptation loop, and Window → Acceptance lists each criterion's pass/fail, violating count and fraction and selects the violating cells; each check is kept and a Trend button reports whether every metric's violating fraction is improving, worsening or flat across them; a Refine button runs the bounded adaptation loop on the open document, refining the violating cells until the criteria pass, progress stops or three cycles are used, as one undoable edit; a second button remeshes the surface to a chosen vertex count (ACVD clustering, undoable) and rechecks the criteria; the volume can be retetrahedralised at a chosen cell size (reporting how many cells span the thinnest side) and the surface remesh takes a gradation; the size-field dock refines the cells longer than the field asks for (`refine_to_size_field`, undoable, capped by a cell budget); a triangle surface can be decimated towards the field (`coarsen_to_size_field`, the face target summed from each cell's area over an equilateral triangle of the local size); a tetrahedral volume is coarsened the same way, from the volume of a regular tetrahedron of the local size; a surface or volume can be remeshed to the field in one step, finer or coarser (`remesh_to_size_field`, sizing the target from the same cell budget; it does not grade the new cells to follow the field point by point, which remains).
- **Steps.**
  - **20.23.1** Build a pass matrix by element family, region and metric. Distinguish missing metrics from passing cells and compare several acceptance profiles side by side.
  - **20.23.2** Cluster failed cells by shared faces and classify isolated outliers, thin bands and interface concentrations. Jump between clusters in severity order.
  - **20.23.3** Brush a histogram interval and inspect its connected components in a clipped view. Save a reproducible failure selection with the exact comparison operators.
  - **20.23.4** Create refinement and coarsening requests from a selected cluster or error field with a protected zone, cell budget and maximum iteration count.
  - **20.23.5** Replay each candidate through the same quality checks. Stop on stagnation, budget exhaustion or a protected-region regression and offer the best admissible revision.
- **Done when.** A mesh with two disjoint bad patches reports two clusters. Repair one, exhaust the budget on the other and recover the last acceptable mesh with its failure set intact.

### 20.24 Problem type and solver capability editor **L** {#gui-problem-type-and-solver-capability-editor}

- **State today.** `problem.py` — ProblemTypeSpec and the problem tree expose built-in analyses. A specialist needs a way to define a reusable form and validate it against a particular exporter. `solver_capability.py` already provides missing and unsupported requirements per problem type, and Window → Case readiness lists what the chosen problem needs, what is still missing, what a declared solver feature set lacks and what the case produces; reading the definitions from the open case and exporter validation remain. The Tools dock (`ui/workflow_dock.py`) already exposes a calculator for it.
- **Steps.**
  - **20.24.1** Define typed inputs, defaults, ranges, enumerations, conditional visibility and help text in a versioned declarative schema.
  - **20.24.2** Preview the generated form on a small model. Explain why a control is hidden or disabled and link each required field to the relevant entity type.
  - **20.24.3** Show a matrix of solver versions, element families, constitutive laws, stages and output requests with supported, approximate and unavailable states.
  - **20.24.4** Map approved options to exporter keys and inspect a dry-run deck diff. Keep unknown imported settings separate for explicit review.
  - **20.24.5** Provide a schema migration preview, sample case and compatibility tests for each published problem type. Preserve an older case when migration is cancelled.
- **Done when.** Define a heat case with a conditional convection coefficient. The field appears only when needed, missing data blocks export and an older solver profile identifies the exact unsupported setting.

### 20.25 Material curves and orientation fields **L** {#gui-material-curves-and-orientation-fields}

- **State today.** `problem.py` — MaterialLibrary copies properties into cases and LocalFrame stores directions. Extend assignment to experimentally tabulated laws and spatially varying orientations. `material_curves.py` already validates curves, measures modulus and offset yield and fits a bilinear law, and Window → Material curve loads or pastes a table, reports the modulus, yield and hardening slope and plots the fit and adds it to the current problem as a bilinear material with optional temperature tables, and Window → Laminate stores a per-cell fibre direction on surface meshes; the directions are drawn as arrows at the cell centroids (Hide fibre arrows removes them); a circumferential field about an axis varies the direction per cell; a direction can also be given by three arithmetic expressions in the cell centroid's x, y and z or interpolated from typed sample rows (x y z dx dy dz, inverse-distance weighted; `expression_reference`, `table_reference`; the samples can be loaded from a text or CSV file). The Tools dock (`ui/workflow_dock.py`) already exposes a calculator for it.
- **Steps.**
  - **20.25.1** Import temperature, strain or frequency tables with named axes, unit mapping, source revision and validity limits. Plot raw data beside the interpolation rule.
  - **20.25.2** Detect duplicate abscissae, gaps and extrapolation. Let users choose rejection, clamping or an explicitly supported extension and record the choice.
  - **20.25.3** Validate elastic symmetry, admissible constants and positive definiteness where applicable. Explain an invalid entry in terms of its row and component.
  - **20.25.4** Construct material frames from a cylindrical axis, a reference edge, a surface tangent or a supplied direction field. Display discontinuities and degenerate bases.
  - **20.25.5** Compare library revisions against case copies and update selected assignments with an impact preview. Mark affected runs for regeneration.
- **Done when.** Wrap an orthotropic material around a cylinder. Directions remain tangent across the seam, an invalid stiffness matrix is rejected and evaluating halfway between two temperatures gives the expected interpolated value.

### 20.26 Beams, shells and laminate layups **L** {#gui-beams-shells-and-laminate-layups}

- **State today.** `problem.py` — SectionAssignment supports structural sections. Engineers need visual checks of section orientation, physical offsets and stacking order. `laminate.py` already builds ABD matrices, ply stresses and Tsai-Wu indices; Window → Laminate edits a ply table with material and strength values and reports the ABD coupling, per-ply stresses and Tsai-Wu indices; `beam_sections.py` computes the area, centroid, second moments and principal axis of common and custom profiles (hollow ones too) and a ply stack-up report (z levels, mass per area, local drops); Window → Beam section shows the scaled outline with its centroid and the section properties; `chain_frames` propagates the section frame along a node chain by parallel transport, reports the twist at each member and flags abrupt twists and reversed or zero-length members; the Beam section dock can take the chain from the active model's line cells (`order_chain` refuses a branch, a loop or several pieces) and draw the frames in the viewport; `shell_surfaces` places top and bottom surfaces at the physical thickness for a bottom, middle, top or fractional offset and `reverse_patch` finds the connected patch a normal reversal would flip (no dock or drawing yet); `check_releases` finds hinge mechanisms and members that release too much; Window → Laminate draws the plies bottom to top at their thickness with the fibre angle and the failed plies outlined; Window → Beam section checks typed end releases for mechanisms, propagates typed chain frames with their twists and shows a shell's surface heights for an offset; the frames can be drawn in the viewport (the member, its up and side axes); the shell thickness can be drawn on the active model (top and bottom edges with a post at every node). A seed cell number reverses (or previews) the connected patch of shell cells around it as one undoable edit (`Session.reverse_shell_patch`); the seed can be set to the shell face nearest the last click in the viewport. The Tools dock (`ui/workflow_dock.py`) already exposes a calculator for it.
- **Steps.**
  - **20.26.1** Edit common and custom beam profiles with a scaled cross-section preview, centroid, principal axes and section properties from the existing geometry helpers.
  - **20.26.2** Show beam roll, insertion points, releases and offsets along chains. Propagate a start frame and flag abrupt twists or reversed members.
  - **20.26.3** Draw shell top and bottom surfaces at physical thickness. Compare mid-plane offsets and offer a connected-patch normal reversal preview.
  - **20.26.4** Create ply stacks with material, angle, thickness, symmetry, repetition and local drop regions. Display total thickness, mass per area and fibre directions.
  - **20.26.5** Map section points and ply identifiers to imported stresses. Keep unsupported laminate exports explicit and preserve the original stack with the case.
- **Done when.** A symmetric four-ply coupon displays the expected thickness and ply order on both sides. Reversing shell orientation exposes the changed top face and a beam roll of 90° swaps its displayed principal axes.

### 20.27 Load paths, time functions and combinations **L** {#gui-load-paths-time-functions-and-combinations}

- **State today.** `ui/problem_dock.py` — Conditions, stage editing, time functions and load glyphs exist. A coordinated timeline should explain the effective loading of a specific case. `load_functions.py` already evaluates time functions and combinations, and Window → Load functions edits table, ramp, step and sine functions with a preview and combines point-field loads with factors and functions at a chosen time into an undoable result field; a resultant force can be spread over the line cells of a named region with a uniform, linear or parabolic profile as nodal loads whose sum is reported against the resultant (`distribute_resultant`, `Session.distribute_load`, from the Load functions dock; a region of triangles or quadrilaterals takes the same profiles over its area, along its longest side (`distribute_over_faces`); stages and output intervals (typed in the dock, one `name start end every` per line, with the times each produces listed) can be laid on one time axis that reports overlaps, gaps and outputs outside the stages, with each saved function's value just before and after every stage boundary (`case_timeline`, `boundary_values`, from the Load functions dock); imposed motions (a linear ramp to a value over an interval) share that axis and are listed at each boundary; a scrubber over that axis shows every function's factor and motion at the chosen time and steps to the previous or next stage boundary exactly); the effective factor of every saved function at typed times can be written as a CSV audit table (`audit_table`; comparing it with a generated deck remains). The Tools dock also exposes a calculator for it.
- **Steps.**
  - **20.27.1** Edit ramp, step, cyclic and tabulated functions with draggable knots, typed values, continuity flags and explicit behaviour outside the table.
  - **20.27.2** Arrange stage activation, imposed motion and output intervals on a shared time axis. Scrub directly to a stage boundary and inspect values on either side.
  - **20.27.3** Distribute a specified resultant across a selected edge or surface using a user-defined spatial profile. Display nodal equivalents and the recovered total.
  - **20.27.4** Build a combination matrix with named factors and mutually exclusive actions. Restrict superposition to explicitly compatible linear cases.
  - **20.27.5** Animate load directions and magnitudes independently of result playback. Export a time-sampled audit table and compare it with the generated deck.
- **Done when.** Ramp a load to 100 N, hold and unload it over three stages. Scrubbing reproduces the corner values, the distributed total stays within tolerance and a nonlinear combination is flagged.

### 20.28 Connections and fastener definitions **L** {#gui-connections-and-fastener-definitions}

- **State today.** `interfaces.py` — Pair previews and dependency-cycle checks cover parts of interface setup. Add editable engineering connectors and their solver-specific representations. `connections.py` provides fastener patterns and rigid-plate load sharing, and Window → Fasteners lays out a circular or listed pattern, shares an in-plane force and moment, names the critical fastener with its bearing stress and preload and adds the positions as a point document; `connectors.py` defines spring, damper and rigid connectors with a local basis and released DOFs, writes CalculiX and Abaqus-style deck lines for them (not yet checked against the solvers) and traces duplicate attachments, over-constrained nodes and rigid links across restrained DOFs; Window → Connectors lists them, shows the conflicts and the deck lines for the chosen solver; Draw the connectors puts each one, with its local basis, on the active model's nodes, and a displacement point field gives each connector's axial and shear relative motion and spring force in its local basis; naming several displacement fields plots each connector's axial and shear motion over them (`channel_series`), or, with no fields named, follows the displacement field over the opened result series against its times. The Tools dock (`ui/workflow_dock.py`) already exposes a calculator for it.
- **Steps.**
  - **20.28.1** Recognise candidate coaxial holes and opposed pads. Show diameter, separation and axis mismatch before grouping a bolt pattern.
  - **20.28.2** Place springs, dampers, rigid links and reference points with an explicit local basis and released degrees of freedom. Draw each connection at a selectable scale.
  - **20.28.3** Specify fastener preload, activation stage and load distribution over a chosen footprint. Show how a solver represents each connector.
  - **20.28.4** Preview dependent degrees of freedom as a graph. Trace a conflicting release or restraint to its source and highlight duplicate attachments.
  - **20.28.5** Associate connector result channels with the original definition. Plot axial force, shear and relative motion in the same local basis after a run.
- **Done when.** On a two-plate model, identify four aligned holes and exclude a fifth offset hole. A released rotation stays free in the deck, and a supplied force history reopens against the correct fastener.

### 20.29 Thermal and flow case preparation **XL** {#gui-thermal-and-flow-case-preparation}

- **State today.** `ui/problem_dock.py` — Heat stages and solver adapters provide a base for guided setup of supported thermal and flow boundary data. `thermal_setup.py` provides dimensionless numbers and stable time steps, and Window → Thermal setup chains them from physical inputs (Reynolds, Prandtl, Nusselt, film coefficient, Biot, explicit step limit, time constant) with lumped-model and regime advice; assigning the results to boundary conditions and viewport integration remain. The Tools dock (`ui/workflow_dock.py`) already exposes a calculator for it.
- **Steps.**
  - **20.29.1** Offer a patch editor for inlet profiles, outlets, walls and symmetry. Filter controls by the selected solver and show local normal conventions.
  - **20.29.2** Map tabulated inlet data to patch coordinates. Preview interpolation coverage, unmapped points and the change in integrated flow before accepting.
  - **20.29.3** Define volumetric heat generation, convection films and ambient schedules with separate unit checks for temperature differences and absolute temperatures.
  - **20.29.4** Build a thermal-to-structural handoff between recorded stages. Specify the source time, reference temperature, interpolation support and uncovered destination nodes.
  - **20.29.5** Provide a balance worksheet for supplied mass and energy fluxes. Show sign, patch ownership and missing contributions without inferring quantities from ambiguous field names.
- **Done when.** A heated channel with recorded inlet and outlet data reproduces its imposed flow and heat balance. A shifted inlet profile leaves an explicit uncovered strip and a uniform temperature transfer remains uniform.

### 20.30 Solver deck inspection and round trips **L** {#gui-solver-deck-inspection-and-round-trips}

- **State today.** `solver_import.py` — Solver import and export adapters stage cases. Add a linked source view so a user can audit how model entities became solver records. `deck_inspect.py` already provides keyword deck parsing, reference checks and round trips; the interface and viewport integration remain. The Window → Solver deck dock (`ui/deck_dock.py`) already lists blocks, undefined references and round-trip status for keyword decks.
- **Steps.**
  - **20.30.1** Display a tree of include files and a searchable text view with paths relative to the case root. Preserve the source location of each mapped record.
  - **20.30.2** Synchronise selection between a deck line, mesh entities and problem tree objects. Show original and exported numbering side by side.
  - **20.30.3** Classify records as editable, preserved verbatim, expanded or unsupported. Explain any information loss before a rewritten deck is saved.
  - **20.30.4** Compare two staged decks by semantic changes in sets, material tables, conditions and controls. Make whitespace and renumbering differences optional.
  - **20.30.5** Offer an isolated export and re-import check with counts, connectivity, quantities and region membership. Link each discrepancy to its originating form.
- **Done when.** Round-trip a small deck with a nested include, renumbered nodes and an unknown card. The unknown card remains identifiable and a changed load is the only semantic change in the supported records.

### 20.31 Run orchestration and diagnostic navigation **L** {#gui-run-orchestration-and-diagnostic-navigation}

- **State today.** `ui/run_monitor_dock.py` — LocalRunManager and RemoteJobManager already keep run records and support cancellation and reconnection. Add dependency-aware supervision across several stages. `solver_log.py` already links log lines to model objects and selects cases to retry, and Window → Solver log parses a pasted or loaded log into a filterable diagnostics table and selects the mentioned elements in the active document and names the cases whose elements, nodes or materials the errors and warnings mention; a per-case status table (failed, suspect or clean from the parsed log) is shown; Window → Job graph orders named stages by their declared inputs, rejects unknown inputs and cycles and schedules them under CPU, memory, scratch and licence limits, saying which resource or dependency holds each queued job; `restart_check.py` compares a parent run's solver version, model checksum, checkpoint files and controls with the current setup and names a fork label and Window → Restart shows the verdict, problems and changed controls; the planner also honours scratch-space and licence-seat limits; the Solver log dock plans automatic reruns of failed cases, capped at two runs each, and reports the ones it gives up on; the dock can load the log of the run selected in the Solver Runs dock and relaunch it as a new run (`<id>_retryN`) from a fresh copy of its input, leaving the parent intact; a button relaunches the runs whose id is a case the rerun plan names; a button retries every failed run that has attempts left (three in total per original run, `LocalRunManager.rerun_failed`); the Solver Runs dock can retry failed runs automatically on each refresh, within the same attempt limit, and its table already refreshes on a timer; the Job graph's State column follows the runs bound to each stage (a run whose id is the stage name or starts with it) every second, showing waiting, ready, running, complete, failed or blocked stages and the share complete, so a stage downstream of a failure reads blocked; a stage written `run <profile> <input>` is started by the "Launch the ready stages" button once its inputs are complete, using its name as the run id. The Tools dock also exposes a calculator for it.
- **Steps.**
  - **20.31.1** Represent mesh generation, validation, solver stages, transfer and report generation as a directed job graph. Show required inputs and declared outputs for every edge.
  - **20.31.2** Schedule independent cases within CPU, memory, scratch space and optional licence limits. Explain the resource or dependency holding a queued job.
  - **20.31.3** Link recognised warning messages to deck lines, element IDs, boundary sets and time increments. Keep the unparsed log accessible alongside explanations.
  - **20.31.4** Add a restart chooser that checks solver version, model checksum, checkpoint completeness and changed controls. Fork a new run instead of overwriting its parent.
  - **20.31.5** Compare estimated and actual resource use by stage. Recover the queue after application restart and confirm external job identity before resuming monitoring.
- **Done when.** A simulated three-stage run fails during transfer. Independent work continues, the dependent solve stays blocked and retrying the repaired stage launches the remaining job exactly once.

### 20.32 Design exploration and uncertainty **XL** {#gui-design-exploration-and-uncertainty}

- **State today.** `studies.py` — ParameterStudy runs a sweep and retries failed rows. Extend its design and interpretation tools separately from mesh convergence in §20.7. `design_exploration.py` already provides factorial and Latin hypercube plans, summaries, sensitivities and selective reruns, and Window → Study generates a plan from named parameter ranges, exports it as CSV and reads responses back into a summary and ranked sensitivities; solver orchestration and selective reruns from the UI remain. The Tools dock also exposes a calculator for it.
- **Steps.**
  - **20.32.1** Bind parameters to sketch dimensions, material entries, mesh settings and solver controls with declared ranges, categorical choices and feasibility rules.
  - **20.32.2** Generate factorial, Latin hypercube and seeded random designs. Show projected sample coverage, repeated points and resource estimates before submission.
  - **20.32.3** Define response expressions, admissibility limits and objectives. Track invalid geometry, failed runs, missing outputs and valid extreme values as distinct outcomes.
  - **20.32.4** Link scatter plots, parallel coordinates and a Pareto front to the case table and corresponding model views. Allow pinning a baseline and inspecting a candidate diff.
  - **20.32.5** Add sensitivity rankings and percentile bands with sample counts, method assumptions and repeatable seeds. Flag undersampled or strongly correlated inputs.
- **Done when.** Use a recorded two-parameter response with a known optimum. The same seed reproduces the design, failed rows stay visible and a dominated case never enters the feasible Pareto set.

### 20.33 Field expressions and derived data dependencies **L** {#gui-field-expressions-and-derived-data-dependencies}

- **State today.** `calculator.py` — The typed calculator evaluates expressions and attaches arrays. Persistent derived quantities need dependencies, invalidation and an explanation of where each sample came from. `field_graph.py` already tracks derived-field dependencies and stale sets, and Window → Derived fields defines point fields from safe array expressions (`sqrt(ux**2 + uy**2)`), shows which are stale and why, and recomputes them as one undoable edit; a derived field can be a point or a cell field (cell fields are read from and written to every block) and any one sample reports its expression, the input values at that entity and its stored value (`DerivedFieldDock.provenance`; showing it from a picked entity remains). The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.33.1** Build an expression editor with field completion, tensor component hints, dimensional checks and a preview for the picked entity.
  - **20.33.2** Display the association and frame of each operand. Require an explicit projection or averaging rule when mixing nodes, cells and integration points.
  - **20.33.3** Save named expressions as a dependency graph. Detect cycles, invalidate affected results on edits and defer evaluation of hidden fields.
  - **20.33.4** Support rolling differences, rates and cumulative integrals on physical times with declared gap and restart policies. Show the samples used by a temporal operator.
  - **20.33.5** Add a provenance panel and a command to freeze a derived field into an independent array. Preserve both the recipe and the chosen revision.
- **Done when.** Differentiate a quadratic history at irregular times using a quadratic stencil. Interior samples match the analytic derivative, a missing neighbour is identified and changing one source invalidates only its descendants.

### 20.34 Integration points and stress recovery **L** {#gui-integration-points-and-stress-recovery}

- **State today.** `result_catalogue.py` — The catalogue distinguishes field associations and material interfaces. Add a dedicated inspector for raw solver samples and recovered quantities. `stress_recovery.py` already averages nodal values with spread and computes von Mises and principal values; Window → Nodal recovery averages a scalar cell field to the nodes as undoable point data with a jump index and selects the cells around nodes where averaging hides a jump; the raw integration-point samples stored as cell data of shape (cells, samples[, components]) can be inspected for one cell with their mean and relative spread (`sample_report`, `Session.integration_samples`, from the Nodal recovery dock; the jump index can be coloured over the model from 0 to 1 in the viewport; the integration-point stress tables of a CalculiX `.dat` file can be read into that cell data (`solver_samples`, written from the solver's documented layout and not yet compared with a real run); a plain `.csv`, `.tsv` or `.txt` table of `element, point, components` rows (with an optional header and `time` column) loads the same way, which any solver's post-processing can write; native readers for other solvers' own result files remain). The Tools dock already exposes a calculator for it.
- **Steps.**
  - **20.34.1** Show quadrature points at their mapped locations with parent element, local coordinates, weights, section point and original component conventions.
  - **20.34.2** Compare raw, element-averaged, extrapolated and nodally averaged values in linked panes. Identify the selected method on legends and exports.
  - **20.34.3** Control averaging across parts, materials, sharp features and discontinuities. Inspect contributing cells, weights and excluded neighbours at a node.
  - **20.34.4** Plot through-thickness results at a picked shell or a path of solids. Preserve side, layer, ply and normal direction when switching cases.
  - **20.34.5** When available, consume the recovery estimator in §15.10 to map differences and mark unsupported element families. Keep raw samples available for comparison.
- **Done when.** Two adjacent materials with different constant stresses retain the jump by default. Inspecting their common node shows both contributions, and a linear patch recovers the prescribed gradient within tolerance.

### 20.36 Flow exploration and transport **L** {#gui-flow-exploration-and-transport}

- **State today.** [Streamlines](../gui.md#inspect-flow-trajectories) previews dragged and clipped seed sets, integrates steady and transient tracks, samples a second scalar, colours tubes and ribbons, and inspects samples and exit groups. The dock attaches vorticity magnitude, Q and λ₂ with the velocity association, derivative method and skipped or fallback cell counts. Linked views remain.
- **Steps.**
  - **20.36.5** Add linked vorticity and vortex-criterion views when §15.7 is available. Preserve the velocity association, derivative method and missing boundary support.
- **Done when.** A uniform flow produces straight tracks with known transit times. In a rotating field the expected circular path closes within tolerance and a particle leaving the domain records the correct exit patch.

### 20.42 Large models and progressive loading **XL** {#gui-large-models-and-progressive-loading}

- **State today.** `reliability.py` — DecimatedProxy and BoundedFrameCache provide building blocks. Make the active resolution and cost of a view visible and controllable. `large_models.py` already provides memory estimates, a budgeted cache with eviction reasons and stale-read handling; the Memory tab's resolution badge states how many cells the decimated proxy draws, the stride and the memory of both; a Refine button steps the proxy budget through progressive levels up to full detail and shows each level in the viewport as a decimated stand-in document (`session.show_proxy`) that is swapped for the real document at full detail; a benchmark table times the proxy build, cell centroids, quality metrics and point bounds of the active document, plus a frame render, a pick at the view centre and an STL write-and-read round trip of triangle meshes (best and mean of repeated runs); the best times can be recorded to a JSON baseline with the machine's description and later runs are marked slower, faster or new against it (with a warning on a different machine); the benchmark also reports the application's peak memory; a list of files can be read on a worker thread while the interface stays usable, each finished file opening as a document in request order and a cancel dropping files not yet read and the result of a read in flight (`BackgroundLoader`); showing coarse levels while a single file is still being read needs reader support and remains. The Analysis dock's Memory tab already shows the pre-open estimate.
- **Steps.**
  - **20.42.1** Show a pre-open estimate for geometry, connectivity, fields, GPU copies and transient caches. Let users request a subset of blocks, fields and time steps where the reader supports it.
  - **20.42.2** Display coarse geometry first with a persistent resolution badge. Refine visible blocks after camera motion and retain source IDs for precise picking.
  - **20.42.3** Prioritise the current frame over speculative reads. Cancel stale work on dataset changes, coalesce rapid seeks and show cache occupancy and eviction reasons.
  - **20.42.4** Run exact measurements, selections, reductions and exports against original data. Explain when a missing source prevents an exact answer.
  - **20.42.5** Add a reproducible benchmark panel for first image, interaction latency, peak memory and read volume. Compare against recorded baselines on a declared machine.
- **Done when.** On a generated multi-block sequence, scrub backwards while reads complete out of order. Only the requested frame becomes active, memory stays within the configured cache budget and a proxy pick recovers the full-resolution ID.

### 20.43 Reusable workflows and guided automation **L** {#gui-reusable-workflows-and-guided-automation}

- **State today.** `ui/pipeline_graph_dock.py` — The command log, operation queue and pipeline graph capture individual steps. Turn a recorded session into a parameterised workflow that another analyst can inspect. `workflow_cache.py` and `workflow.py` already promote logged commands into roles, replay them over files with per-file isolation, a checksum cache with invalidation reasons and a headless recipe export, behind the Results → Workflow dock; a step can run once per part, over every document open at that point (`Step.each`, with `{part}` for the document name, expanded in the dry run, the replay and the headless recipe); a declared check already stops its input's branch; the Workflow builder marks steps to repeat for every part and shows the number of commands in the resolved order; an interactive pick step can be bound to the element ids of a saved selection set so a replay needs no pick (`Workflow.bind_selection`); a workflow can declare that its inputs are surfaces, volumes or point clouds, and a fixture of another kind fails on load without running a step (`input_problem`); the same kinds can be required of the result after the last step; a step can also require a kind of result before the next one runs (`Step.result_type`, set from the builder as `step=kind`).
- **Steps.**
  - **20.43.1** Promote selected commands into typed inputs, intermediate results and outputs. Replace hard-coded document names with explicit source roles.
  - **20.43.2** Provide a dependency preview, input validation and dry-run estimates. Mark commands that require an interactive pick and allow binding a saved selection instead.
  - **20.43.3** Add conditional branches for declared checks, per-part iteration and explicit stop or continue policies. Show the resolved execution order before a batch.
  - **20.43.4** Cache deterministic steps by input checksum, parameters and provider version. Expose why a cache entry is invalid and allow rerunning only downstream work.
  - **20.43.5** Export the supported subset as a headless recipe with test inputs and expected outputs. Report any steps that still need the desktop.
- **Done when.** Record a repair, mesh check and export on one part and replay it on ten fixtures. A bad input stops only its own branch and changing an export option leaves the meshing cache intact.

### 20.46 Native desktop installers, code signing, and update channels **M** {#gui-native-installers-and-signing}

`.github/workflows/cli.yml` packages the desktop GUI as a standalone Linux `.AppImage`, macOS `.dmg` (wrapping `meshio++-gui.app`), and Windows standalone `.exe`. Without code signing, macOS Gatekeeper and Windows SmartScreen warn users on first launch, and users have no package-manager install or in-place update path.

- **State today.** `.github/workflows/cli.yml` (`gui` and `verify-gui` jobs) builds and smoke-tests unsigned `meshioplusplus-gui-<version>-linux-x86_64.AppImage`, `meshioplusplus-gui-<version>-macos-arm64.dmg`, and `meshioplusplus-gui-<version>-windows-x86_64.exe` artifacts. No signing certificates, notarization steps, winget/Homebrew Cask manifests, or `.zsync` AppImage update metadata exist yet.
- **Key files.** `.github/workflows/cli.yml`, `packages/python/meshioplusplus-gui/pyproject.toml`, `doc/gui.md`.
- **Steps.**
  - **20.46.1 Code signing and notarization.** Sign the Windows `.exe` with Authenticode (e.g. SignPath OSS or Azure Trusted Signing via GitHub OIDC) and sign + notarize the macOS `.app` and `.dmg` (`codesign --options runtime`, `xcrun notarytool submit --wait`, `xcrun stapler staple`) in `cli.yml`, gated cleanly on repository secrets so forks continue to build unsigned artifacts.
  - **20.46.2 Package-manager manifests and update metadata.** Publish a winget manifest (and optional MSIX/Inno Setup installer) for Windows, a Homebrew Cask formula for the macOS `.dmg`, and embed `gh-releases-zsync` update info (`-u`) + `.zsync` sidecar files in the Linux `.AppImage` release.
- **Done when.** Signed macOS `.dmg` passes `spctl --assess --type open --context context:primary-signature`, signed Windows `.exe` passes `signtool verify /pa`, and Linux `.AppImage` ships with a valid `.zsync` delta-update manifest on GitHub Releases.

---

[← Back to Roadmap overview](../roadmap.md)
