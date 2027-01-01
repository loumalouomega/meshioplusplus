# Surface repair

`repair(mesh, fix_orientation=…, fill_holes=…, split_non_manifold=…)` fixes the three surface defects [`clean`](/clean) does not touch: triangles that disagree about which side is out, holes, and pinched (bowtie) vertices. It is a mesh **operation**, not a file format, uses only standard C++, and runs under every mesh backend. [`diagnose`](/diagnose) lists what there is to repair, and what is left afterwards.

```python
import meshioplusplus as mp

mesh = mp.read("scan.stl")

out = mp.repair(mesh)                                   # every pass, the defaults
out = mp.repair(mesh, fill_holes=False)                 # orientation and bowties only
out = mp.repair(mesh, max_hole_edges=0)                 # fill every hole, however large
out = mp.repair(mesh, weld_tolerance=1e-9)              # weld coincident points first

out, report = mp.repair(mesh, return_report=True)
report["quality_before"], report["quality_after"]       # what was wrong, what remains
report["num_flipped"], report["num_holes_filled"], report["num_vertices_split"]
```

`clean` is still the place for welding, dropping degenerate and duplicate cells and pruning orphans; `repair` composes it through `weld_tolerance` rather than duplicating it. The two are complementary and it is normal to run both.

## What it does, in order

Weld (opt-in) → triangulate → split bowties → orient → fill holes → orient outward.

The order is not arbitrary. **Splitting comes before orienting** because a pinched boundary vertex has boundary degree four, and a loop through it cannot be traced; splitting first turns a hole that would be skipped into one that is filled. **Orienting comes before filling** because a fill inherits its winding from the one triangle on each boundary edge, which only means something once that neighbourhood agrees with itself. **Orienting outward comes last** because a sphere with a hole in it has no enclosed volume to take the sign of until the hole is closed.

## Orientation: the topological rule, not a normal test

Two triangles sharing an edge agree about which side is out **iff they traverse that edge in opposite directions**. That is the rule here, propagated by a breadth-first walk per connected component, and it is exact.

The obvious alternative — comparing the two triangles' normals and flipping when the dot product is negative — is what NVIDIA PhysicsNeMo's `fix_orientation` does, and it is a local-flatness approximation: on any crease sharper than 90 degrees it flips a triangle that was already correct. A strip folded at 150 degrees is consistently wound and `repair` leaves it entirely alone; a normal test rewinds half of it. That case is pinned by a test.

Boundary edges and non-manifold edges are walls the walk does not cross, so each connected component is oriented independently. Within a component, whichever of the two consistent assignments needs **fewer flips** wins, so a mostly-correct mesh is barely touched. A component with no consistent assignment at all (a Möbius strip) is counted in `num_unorientable` and given the walk's best effort rather than refused.

`orient_outward` then flips whole any **closed** component whose signed volume is negative, so an inside-out closed surface comes back outward. Nested cavities are not detected by this flag: every closed component is oriented outward on its own.

`orient` replaces the two flags with one word. `"none"` leaves the winding alone, `"consistent"` makes neighbours agree, and `"outward"` also decides the side of every component with the cavities in mind: a closed component inside an odd number of others is the wall of a cavity and faces inward, and an open one faces the way the winding number says. Two nested spheres then enclose the volume of the shell.

## Holes: filled to agree with their neighbours

Each traceable boundary loop of at most `max_hole_edges` edges (`<= 0` means no limit) gets one new point at the loop's centroid and one triangle per loop edge. The fan is wound **against** the one triangle on each boundary edge, so the shared edge ends up used twice in opposite directions and the filled surface is consistent. Upstream winds the fan from the loop's own traversal instead, which can leave the fill disagreeing with the surface it closes.

A loop through a vertex whose boundary degree is not two cannot be traced; it is counted in `num_holes_detected` and `num_holes_skipped` and left open, never guessed at. This is the case `split_non_manifold` usually turns into two traceable loops.

The default fill (`fill_style="fan"`) is flat and unsmoothed: it closes the surface, it does not reconstruct what was missing.

## Faired fills

`fill_style="flat"` and `"curved"` (roadmap 7.8.6) fill a hole after [Liepa (2003)](./references.md#liepa-2003): the minimum-area triangulation of the loop (dynamic programming over its vertices, O(n³) in the loop's length, ties to the lowest split vertex), refined to the rim's edge density (a triangle is split at its centroid while √2 times the centroid's distance to each corner exceeds both the centroid's spacing and that corner's, a rim vertex's spacing the mean length of its surface edges; after each pass the patch's interior edges are flipped to the Delaunay criterion), then faired with the rim fixed. `"flat"` solves the membrane (each new point the mean of its neighbours, the uniform Laplacian); `"curved"` the thin plate (the umbrella vectors of the new points and of the rim, whose rings run into the surrounding surface, minimised in least squares), so the patch continues the surface's curvature. Both systems are solved by the core's conjugate gradients (`detail/sparse_solve.hpp`); the patch is the core-private `detail/hole_fill.hpp`. A hole cut at the pole of a sphere is closed by a curved patch whose points lie within 1% of the radius (`tests/cpp/test_repair.cpp`, `tests/python/test_scan_edit.py`). The added points take the mean of their loop's `point_data` rows, as a centroid does; `num_points_added` counts them. A triangular hole is one triangle in either style. `max_hole_edges` still bounds the loops filled, so a scan's larger holes need it raised (or `0`).

## Bowties: split, not merged

A vertex whose incident triangles form more than one edge-connected group is a pinch — two sheets of surface touching at a point. Each group after the first gets a duplicate of the vertex at exactly the same position, so the geometry is unchanged and the sheets become separate components. `num_vertices_split` counts the vertices, `num_points_added` the copies.

Non-manifold **edges** (used by three or more triangles) are a different problem and are not addressed here: splitting one is a topology decision with no single right answer. [`split_non_manifold`](./split_non_manifold.md) makes it. They are counted in `quality_after` and the orientation walk does not cross them.

## Both verdicts are reported

`quality_before` and `quality_after` each carry the four counts [`sample_distance`](/sdf) reports — boundary edges, non-manifold edges, inconsistently wound pairs, degenerate triangles — plus `watertight`. Reporting both is the point: it says what was fixed *and* what remains, and the "after" figure is computed from the output itself by the same predicate, so it cannot flatter the result. Neither verdict looks for triangles that cross each other — a watertight surface can still intersect itself, and `repair` does not untangle it: [`find_intersections`](/find_intersections) is that check and [`resolve_self_intersections`](./resolve_self_intersections.md) the remedy.

## Arrays

Nothing is attached unless `record_provenance=True`, which adds two Int64 arrays:

| Array | Location | Meaning |
| --- | --- | --- |
| `repair:parent_point` | point | the input point each output point came from; `-1` for a hole centroid or a point a faired fill added |
| `repair:hole` | cell | `-1` for an input triangle, the hole's ordinal for a fill triangle |

## Output shape

All-triangle at the surface, with blocks 1:1 with the input (a quad block becomes a triangle block of twice the rows). Lower-dimensional blocks — the boundary `line` blocks a gmsh surface routinely carries — ride along verbatim. Fill triangles land in **one trailing `triangle` block**, added only when there is one, so an already-closed input keeps its block count.

Points are the originals, then the split copies, then the hole centroids (or a faired fill's points, hole by hole). `point_data` copies inherit their source's row and centroids get the mean of their loop's rows, dtype preserved; the fill block's `cell_data` rows are NaN for float arrays and 0 for integer ones. Point and Cell regions survive — a split copy joins its source's regions — and so do Side regions (since v16.27.0): rewinding a triangle renumbers its edges, so each edge is found again by its nodes.

## The repair ladder {#the-repair-ladder}

![A soup of loose triangles with two holes, every edge red, and the closed sphere the ladder makes of it, new cells green](/images/repair_ladder.png)

`repair` does three things once. `repair_ladder` runs every repair operation of meshio++ in order, repeats them while that helps, and gives the [`diagnose`](./diagnose.md) report before and after:

```python
out, report = mp.repair_ladder(mesh, return_report=True)
report["fully_repaired"]                 # the verdict afterwards is "clean"
report["before"]["verdict"], report["after"]["verdict"]
[(s["round"], s["step"]) for s in report["steps"]]

out = mp.repair_ladder(mesh, steps=["clean", "stitch", "fill_holes"], max_rounds=1)
out = mp.repair(mesh, steps="auto")      # the same ladder through `repair`
```

| Step | What it does |
|---|---|
| `clean` | [`clean`](./clean.md): weld within `weld_tolerance`, drop degenerate and duplicate cells |
| `split_non_manifold` | [cut](./split_non_manifold.md) non-manifold edges and points |
| `orient` | make neighbours agree (`orient="consistent"` above) |
| `stitch` | [join borders](./stitch.md) and cut T-junctions |
| `fill_holes` | [close holes](./fill_holes.md) |
| `orient_outward` | turn closed bodies outward and the walls of cavities inward |
| `remove_degenerate_faces` | [remove needles and caps](./remove_degenerate_faces.md) |
| `resolve_self_intersections` | only when asked: [cut out self-intersections](./resolve_self_intersections.md) |
| `remove_islands` | only when asked: [drop small components](./remove_islands.md) |
| `remove_orphans` | drop points that no cell uses |

One step can make work for another: a weld makes cells degenerate, a patch needs an orientation. So the round is repeated while `diagnose` counts fewer defects than before, at most `max_rounds` times. A round that leaves more defects than it found is taken back. A mesh without defects passes through unchanged.

| Option | Default | Meaning |
|---|---|---|
| `steps` | `None` | the steps of a round, in order: clean, split_non_manifold, orient, stitch, fill_holes, orient_outward, remove_degenerate_faces, resolve_self_intersections, remove_islands, remove_orphans; the default ones when not given |
| `max_rounds` | `3` | rounds at most |
| `weld_tolerance` | `1e-09` | the distance within which points are joined |
| `relative` | `True` | weld_tolerance is a fraction of the bounding-box diagonal |
| `check_intersections` | `True` | count self-intersections in the diagnoses |
| `resolve_self_intersections` | `False` | add that step to the default ones |
| `remove_islands` | `False` | add that step to the default ones |
| `stitch_tolerance` | `1e-06` | stitch's tolerance, as a fraction of the bounding-box diagonal |
| `max_hole_edges` | `100` | the most edges a hole may have to be closed; 0 for no limit |
| `max_hole_size` | `0.1` | the largest hole to close, as a fraction of the mesh's bounding-box diagonal; 0 for no limit |
| `fill_style` | `"curved"` | how a hole is filled: fan, flat or curved |
| `keep_boundaries` | `None` | regions whose holes stay open: side regions, cell regions of lines or point regions |
| `needle_ratio` | `0.01` | a triangle whose shortest edge is below this fraction of its longest is a needle |
| `cap_angle` | `177` | a triangle with an angle of at least this, in degrees, is a cap |
| `feature_angle` | `30` | the angle of an edge that remove_degenerate_faces keeps, in degrees |
| `ring` | `1` | rings of faces that resolve_self_intersections removes |
| `min_island_diagonal` | `0.01` | remove_islands drops the components below this fraction of the mesh's bounding-box diagonal |
| `fill_value` | `None` | the floating-point data of the new cells; NaN when not given |
| `region_for_new_cells` | `None` | the cell region the new cells join |
| `record_parent_ids` | `False` | attach repair:parent_cell and repair:source_point |
| `fallback` | `"none"` | what to do when the rounds leave defects: none, local (wrap the places that have some) or full (wrap the whole surface) |
| `fallback_cell_size` | `0.01` | the lattice cells of the fallback, as a fraction of the bounding-box diagonal |
| `fallback_sharp_edges` | `False` | put points on the edges and corners of the input in the fallback |

`steps` replaces the list, and then `resolve_self_intersections` and `remove_islands` are not needed. The report holds `before` and `after`, one entry per step with its `round`, `step` and `report`, the `rounds` and `fully_repaired`. On the command line `meshioplusplus repair-ladder IN OUT` exits with 0 when the surface is clean afterwards, 1 when something is left (the output is written all the same) and 2 when it could not run.

**What it leaves.** A border wider than `max_hole_size` stays open, so an open sheet is never `fully_repaired`. Volume cells pass through: mirrored ones need [`fix_cell_orientation`](./fix_cell_orientation.md), tangled ones [`untangle`](./untangle.md). Needles and caps are removed but are no defect to `diagnose`. A surface past mending is what `fallback` is for.

**The fallback.** `fallback="local"` hands what the rounds leave to [`wrap(local=True)`](./wrap.md#local-repair), which rebuilds the places with defects and keeps every other cell. `fallback="full"` replaces the whole surface by a [wrap](./wrap.md) that takes the data and cell regions of the nearest input; it cannot be combined with `keep_boundaries` and needs a mesh of surface cells alone. Holes up to `max_hole_size` are closed. The outcome is kept only when it has fewer defects than the rounds left, needles and caps not counted, and the report shows it as a step `wrap`. Otherwise that step carries the warning that the wrap was taken back. `fallback_cell_size` is the size of its cells and decides its cost.

```python
out = mp.repair_ladder(bodies, fallback="local")                         # two bodies that cross become one
out = mp.repair_ladder(scan, fallback="full", fallback_cell_size=0.005)  # a new surface, if need be
```

| Surface | Call |
| --- | --- |
| Python | `repair_ladder(mesh, *, steps=None, max_rounds=3, weld_tolerance=1e-09, relative=True, check_intersections=True, resolve_self_intersections=False, remove_islands=False, stitch_tolerance=1e-06, max_hole_edges=100, max_hole_size=0.1, fill_style="curved", keep_boundaries=None, needle_ratio=0.01, cap_angle=177, feature_angle=30, ring=1, min_island_diagonal=0.01, fill_value=None, region_for_new_cells=None, record_parent_ids=False, fallback="none", fallback_cell_size=0.01, fallback_sharp_edges=False, return_report=False)` |
| Both CLIs | `meshioplusplus repair-ladder IN OUT [--steps A,B] [--max-rounds N] [--weld-tolerance X] [--absolute] [--no-check-intersections] [--resolve-self-intersections] [--remove-islands] [--stitch-tolerance X] [--max-hole-edges N] [--max-hole-size X] [--fill-style fan\|flat\|curved] [--keep-boundaries A,B] [--needle-ratio X] [--cap-angle X] [--feature-angle X] [--ring N] [--min-island-diagonal X] [--fill-value X] [--region-for-new-cells NAME] [--record-parent-ids] [--fallback NAME] [--fallback-cell-size X] [--fallback-sharp-edges] [--json] [--quiet]` |
| Pipeline | `{"Op": "RepairLadder"}` with the keys `Steps`, `MaxRounds`, `WeldTolerance`, `Relative`, `CheckIntersections`, `ResolveSelfIntersections`, `RemoveIslands`, `StitchTolerance`, `MaxHoleEdges`, `MaxHoleSize`, `FillStyle`, `KeepBoundaries`, `NeedleRatio`, `CapAngle`, `FeatureAngle`, `Ring`, `MinIslandDiagonal`, `FillValue`, `RegionForNewCells`, `RecordParentIds`, `Fallback`, `FallbackCellSize`, `FallbackSharpEdges`; the counters are the counts above in CamelCase |
| C | `mio_repair_ladder_opts_init(&o); mio_mesh* out = mio_repair_ladder(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%repair_ladder(report_json, ..., stat=ierr)` |
| Julia | `r = repair_ladder(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_repair_ladder(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.repair_ladder(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::repair_ladder(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.repairLadder(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `repair_ladder(input_path, output_path, ...)` |

## No numpy fallback

`repair` is C++-core only. The outward-orientation pass decides on the sign of a rounded enclosed volume, and a second, independently written implementation could land on the other side of that branch for a near-degenerate component and then diverge macroscopically rather than in the last bit. It is on by default, so a twin would have to exclude the default path to be safe. Without the compiled core the module raises `NotImplementedError` naming the reason — the same policy [`subdivide`](/subdivide) and [`agglomerate`](/agglomerate) already state.

## Pipeline

`Repair` is a settings-pipeline step, with the keys `FixOrientation`, `OrientOutward`, `FillHoles`, `SplitNonManifold`, `MaxHoleEdges`, `WeldTolerance`, `RecordProvenance`, `FillStyle` (`"fan"`), `Orient` (`""`: the two flags), `MaxHoleSize` (0: no limit) and `Refine` (true). The report carries the counters, and two warnings say what could not be fixed: an unorientable component, and non-manifold edges that remain.

## CLI

```sh
meshioplusplus repair IN OUT \
    [--no-fix-orientation] [--no-orient-outward] \
    [--no-fill-holes] [--no-split-non-manifold] \
    [--max-hole-edges N] [--weld-tolerance T] \
    [--record-provenance] [--fill-style fan|flat|curved] \
    [--orient none|consistent|outward] [--max-hole-size F] [--no-refine] [--quiet]
```

Both CLIs produce byte-identical files. See the [CLI reference](/cli).

## Other languages

```c
mio_repair_opts opts;
mio_repair_opts_init(&opts);
opts.max_hole_edges = 0;                /* no limit */
opts.fill_style = MIO_REPAIR_FILL_CURVED; /* roadmap 7.8.6 */
mio_repair_report report;
mio_mesh* out = mio_repair(mesh, &opts, &report);
report.num_flipped;
```

```fortran
type(mio_mesh) :: out
integer(int64) :: nflip
logical :: wt
out = m%repair(num_flipped=nflip, watertight_after=wt)
```

```julia
r = repair(mesh; max_hole_edges=0)
r.mesh, r.num_flipped, r.quality_after.watertight
```

```r
r <- mio_repair(mesh, max_hole_edges = 0)
r$mesh; r$num_flipped; r$quality_after$watertight
```

```js
const r = mod.repair(mesh);
r.mesh; r.numFlipped; r.qualityAfter.watertight;
```

Every binding takes `fill_style` (`fill_style=` in Fortran, Julia and R, `'fill_style'` in Octave/MATLAB, the trailing `fillStyle` in WASM, `--fill-style` in both CLIs, `fill_style` in the MCP tool), and likewise `orient`, `max_hole_size` (a fraction of the bounding-box diagonal above which a hole stays open) and `refine` (`false` keeps `"flat"` and `"curved"` patches from adding points). The index maps the C++ result carries (`mPointMap`, `mCellMaps`) are not exposed on the flat ABI — the same gap [`smooth`](/smooth)'s frozen mask has.
