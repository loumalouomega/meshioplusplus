# Decimation (QEM edge collapse)

`meshioplusplus.decimate(mesh, ratio=0.25)` reduces a **surface** mesh's face count by greedy quadric-error-metric edge collapse, preserving shape, boundaries and features. It is the resolution-*reducing* inverse of [refine](/refine), completing the pair, and — like the other mesh operations — uses only standard C++/numpy, so it runs under every mesh backend.

```python
import meshioplusplus

mesh = meshioplusplus.read("scan.stl")

# keep 25% of the faces
coarse = meshioplusplus.decimate(mesh, ratio=0.25)

# or stop at an absolute face count / an error budget
coarse = meshioplusplus.decimate(mesh, target_faces=5000)
coarse = meshioplusplus.decimate(mesh, max_error=1e-6)

# or the lightest mesh within 0.05 of the scan, at most 50,000 faces
coarse = meshioplusplus.decimate(mesh, max_deviation=0.05, max_faces=50_000)

coarse, report = meshioplusplus.decimate(mesh, ratio=0.25, return_report=True)
print(report["faces_removed"], report["collapses_rejected"])
```

Both CLIs expose it as a verb:

```bash
meshioplusplus decimate scan.stl coarse.stl --ratio 0.25
meshioplusplus decimate scan.stl coarse.stl --target-faces 5000 --placement midpoint
meshioplusplus decimate scan.stl coarse.stl --max-deviation 0.05 --max-faces 50000
```

![A refined sphere before and after decimation to a quarter of its faces](/images/decimate_before_after.png)

## The algorithm in a paragraph

Every vertex accumulates a 4×4 symmetric **quadric**: the sum, over its incident triangles, of the squared-distance-to-plane form of each triangle's plane, weighted by area (Garland & Heckbert, SIGGRAPH '97). Collapsing an edge merges its two endpoints into one surviving vertex whose *error* is the summed endpoint quadric evaluated at the surviving position — geometrically, the weighted squared distance to all the planes the two vertices have ever represented. The cheapest edge is collapsed, its quadrics are summed onto the survivor, the survivor's edges are re-scored, and the loop repeats until the stopping criterion is met. Cheap collapses are the ones that don't change the shape; expensive ones are at corners and creases — so error-ordered greedy collapse removes detail exactly where the surface is flat.

## Scope: surfaces in, triangles out

The operating type is `triangle`. `quad` and rectangular `polygon` blocks are **triangulated first** (via [`convert_cells`](/convert_cells)' simplexify), so the output is all-triangle even when the input was not; the block structure stays 1:1 with the input (a block may come back with zero faces).

Everything else raises **by name** rather than guessing:

- a mesh with **3D volume cells** points at `extract_surface` — QEM decimation of a *volume* mesh (tetra-collapse validity, no boundary-shape objective) is a different and much harder problem, deliberately out of scope rather than silently skinned;
- **higher-order** cells (`triangle6`, …) point at `linearize`;
- **ragged** polygon/polyhedron blocks;
- **`line`/`vertex`** blocks mixed in with the surface (their nodes would dangle after the collapse).

## Stopping criteria

Exactly one of the four must be given (`max_faces` alone counts as one):

| criterion | meaning |
|---|---|
| `ratio` | fraction of the (triangulated) faces to KEEP, in `(0, 1]` |
| `target_faces` | absolute face count to stop at |
| `max_error` | collapse only while the cheapest candidate's quadric error is at most this (squared distance times area: the fourth power of the mesh unit) |
| `max_deviation` | the largest distance the result may lie from the input, held two-sided on a `coverage` share of samples (default 0.999): the lightest mesh within it (roadmap 7.8.5; C++ core only) |
| `max_faces` | at most this many faces: a cap on any of the above, and alone the target (C++ core only) |

A collapse removes one or two faces, so `ratio`/`target_faces` land **within one collapse** of the request. When pinning leaves no collapsible edge before the target is reached, the run warns and returns normally — the report tells the truth.

### Deviation-bounded decimation

`max_error` bounds a quadric error, squared distances weighted by the faces' areas, not a distance a user can state (scaling a mesh by `s` scales it by `s⁴`); `max_deviation` is that distance. The core searches the face count deterministically: a run at the input's own face count (or `max_faces`, when that is lower), a run with `max_error = max_deviation²` (a cheap first guess; the areas in the quadric make it a loose or a tight one depending on the mesh's unit, which changes the number of runs and not the result), then bisection over full runs to within 1% of the fewest faces that keep the deviation. Each candidate is measured two-sided as [`hausdorff_distance`](/hausdorff) measures (the input's vertices to the result, the result's vertices and 2 × 2 face samples per triangle to the input, the input's distance query built once), and the `coverage` quantile of all those sample distances must be at most `max_deviation`; the result is the lightest candidate that passed. The report adds `deviation` (that quantile), `deviation_met` and `rounds` (the runs it took). When `max_faces` forbids the deviation, the result is the run at the cap with `deviation_met` false (the pipeline step warns). A 20,000-face sphere decimated within 0.005 takes about 13 runs; the result's measured Hausdorff distance stays within a few times the bound on the remaining 0.1% (`tests/cpp/test_decimate.cpp`). The numpy twin does not reproduce the search and raises `NotImplementedError` naming the core.

## Placement, and how data follows

`placement=` decides where the surviving vertex goes:

- **`optimal`** (default) — the minimizer of the summed quadric (a 3×3 solve), falling back to the edge midpoint when the system is ill-conditioned (`|det| ≤ 1e-12 · max|A|³`). On an *exactly planar* patch the system is singular by construction — the quadric is flat along the plane — so flat geometry effectively runs on midpoints; that is expected, not a defect.
- **`midpoint`** — always the edge midpoint.
- **`endpoint`** — the endpoint with the lower quadric error (tie → the lower vertex id).

Float-kind `point_data` at the survivor is blended between the two endpoints at the parameter `t` obtained by **projecting the placed point onto the edge, clamped to `[0, 1]`**. That `t` is exact for `midpoint`/`endpoint` and an *approximation* for `optimal` — the optimal point need not lie on the edge. Blended arrays keep their float dtype (the run accumulates in Float64 with one cast at the end). **Integer** `point_data` takes the survivor's own value — a blended material id is meaningless. Each surviving face keeps its own `cell_data` row; `field_data` passes through; `point_sets`/`cell_sets` are remapped through the returned maps in the Python shim.

## What is pinned

Mirroring [`smooth`](/smooth)'s vocabulary and defaults, a pinned vertex never moves and is never removed:

- **`preserve_boundary`** (default on) — boundary vertices, by the classic once-used-edge test (an edge used by exactly one triangle is boundary). An edge between two pinned vertices never enters the queue, which is what keeps an open patch's **outline exactly intact**; a collapse toward a pinned vertex keeps that vertex's own position regardless of `placement`.
- **`preserve_features`** (default on, `feature_angle=30`) — the endpoints of every [feature edge](/feature_edges): an edge whose two faces' **normals** differ by more than the angle (the `vtkFeatureEdges` convention), or one used by three or more faces. That is what keeps a cube's corners and creases sharp. Only the two faces sharing an edge are compared (since v16.23.0; before, any two faces around a vertex were, which pinned every vertex of a coarsely tessellated sphere). Conservative: crease vertices are fully pinned rather than allowed to slide along the crease.
- **`frozen`** — an optional index array, or the name of one of `mesh.point_sets`.

## Validity guards

Each guard **rejects the individual collapse** (counted in the report's `collapses_rejected`) rather than aborting:

- the **link condition** — the vertices adjacent to both endpoints must be exactly the opposite vertices of the faces on the edge, and an edge used by more than two faces is non-manifold and never collapsible. This is what guarantees the output cannot become non-manifold or change topology (no pinched surfaces, no merged sheets).
- **normal-flip rejection** — a surviving incident face whose normal would turn by 90° or more (`n_before · n_after ≤ 0`) rejects the collapse. Like `smooth`'s inversion guard this is strictly *do no harm*: a face that is already degenerate imposes no constraint, and a survivor collapsing to zero area is caught by the same test.

## Determinism

Setup is parallel with a fixed floating-point order (each vertex sums its quadric in ascending incident-face index); the greedy loop is **serial** — QEM is inherently sequential — driven by a priority queue with the total order *(error, lower endpoint id, higher endpoint id)* and lazy version-stamped deletion. Output is **byte-identical** across the three mesh backends, across thread counts, and across the C++-core/numpy-fallback boundary: the pure Python fallback is an expression-for-expression twin, pinned by `tests/python/test_decimate.py::test_cpp_matches_python`.

## Other language surfaces

- **C API** — `mio_decimate(...)` returning an opaque `mio_decimate_result` (mesh borrow/take, zero-copy point/cell maps, counter getters); `mio_decimate_opts`/`mio_decimate_ex` add `frozen`/`num_frozen` (0-based point ids, range-checked) and `max_deviation`, `coverage` and `max_faces` (zero unset, from the reserved tail; `mio_decimate_result_deviation` reads the deviation, whether it was met and the rounds), the same `mio_refine_opts`/`_ex` pattern `mio_smooth_ex` uses. Unlike `mio_smooth_ex`, there is no "all defaults" fast path (a stopping criterion is always required), so `mio_decimate_ex(mesh, NULL)` is an error rather than `mio_decimate`'s own defaults.
- **Fortran** — `coarse = m%decimate(ratio=0.25_real64, faces_removed=n, ..., frozen=ids, max_deviation=, coverage=, max_faces=, deviation=, deviation_met=, rounds=)` with optional counter out-args, a 1-based `point_map`, and a 1-based `frozen` point-id array (shifted to 0-based across the ABI).
- **WASM** — `decimate(mesh, ratio, targetFaces, maxError, placement, preserveBoundary, preserveFeatures, featureAngle, frozen, returnMaps, bounds)` → `{mesh, facesRemoved, pointsRemoved, collapsesRejected, maxErrorApplied}`, with `deviation`, `deviationMet` and `rounds` when `bounds` (`{maxDeviation, coverage, maxFaces}`) sets one (`frozen`: an optional array of 0-based point ids to pin outright; an out-of-range id throws naming it; `returnMaps`: also attaches `pointMap`/`cellMaps`), also available as a `convertSurfaceOps` pipeline op (`{op: "decimate"}`, defaulting to `ratio: 0.5`).
- **CLI** — the `decimate` verb in both the Python and the native CLI (see [CLI](/cli)), with `--max-deviation`, `--coverage` and `--max-faces`.
- **Julia, R, Octave/MATLAB** — `max_deviation`, `coverage` and `max_faces` keywords, the report gaining `deviation`, `deviation_met` and `rounds`; the `Decimate` [pipeline](/pipeline) step's `MaxDeviation`, `Coverage` and `MaxFaces` keys (counters `Deviation`, `DeviationMet`, `Rounds`); the MCP tool `decimate`'s `max_deviation`, `coverage` and `max_faces`.

The returned maps make the result composable: `point_map` sends every input point to its **survivor's** output index (collapsed points map to the survivor, not −1 — usable for remapping external per-point arrays), and the per-input-block `cell_maps` send each input cell to its first surviving triangle (−1 when none survived).
