# Size-field surface remeshing (`adapt_surface`)

`adapt_surface` replaces a surface's triangles by well-shaped ones, sized by the curvature, without leaving a given distance of the input. It keeps corners, ridges, open borders, materials, regions and side regions. It is the surface counterpart of [`adapt_volume`](adapt_volume.md), with its option names, guards, refusal counters and report, and it is the step to run between a scan or a CAD export and any mesher that keeps the skin's triangles: [`tetrahedralize`](tetrahedralize.md) can be no better than the surface it is given.

```python
import meshioplusplus as mp

skin = mp.read("part.stl")
out, report = mp.adapt_surface(skin, return_report=True)
print(report["num_triangles_before"], report["num_triangles_after"])
print(report["min_angle_after"], report["max_deviation"], report["warnings"])

mp.adapt_surface(skin, hausd=0.05, hmax=2.0, hgrad=1.2)   # a tighter bound, a finer cap
```

```bash
meshioplusplus adapt-surface part.stl out.vtu --hausd 0.05 --hmax 2 --json
```

## Where it sits

| Operation | What sets the resolution | Distance to the input | Regions, materials |
|---|---|---|---|
| `adapt_surface` | a size field (curvature, `size_array`, gradation) | bounded by `hausd`, measured, reported | kept |
| [`remesh`](remesh.md) | a vertex budget | not bounded | dropped |
| [`decimate`](decimate.md) | a face budget or an error | the quadric error | kept |
| [`remesh_quads`](remesh_quads.md) | a target edge length, for quadrilaterals | not bounded | dropped |

## The size field

Every vertex gets a target edge length `h`:

- `sizing="geometry"` (the default): the edge of the equilateral triangle inscribed in a sphere of the local curvature radius `R` that lies `ε = hausd / 2` inside it, `h = sqrt(6 ε R - 3 ε²)` ([Dunyach et al. 2013](./references.md#dunyach-et-al-2013)), and `hmax` where the surface is flat. The curvature is the largest eigenvalue of the normal-cycle tensor of the patch around the vertex ([Cohen-Steiner and Morvan 2003](./references.md#cohen-steiner-and-morvan-2003)), averaged over its neighbours, and on a ridge also the turn of the ridge. A corner's size is no larger than the way to the next corner, and a ridge vertex's no larger than its ridge.
- `sizing="input"`: the mean length of the vertex's own edges.

`size_array` bounds both from above, `hmin` (default: `hausd`) and `hmax` (default: an eighth of the bounding-box diagonal) clamp the result, and `h(v) <= h(u) + (hgrad - 1) |uv|` is then enforced along every edge from the smallest sizes up.

## The cycle

1. **Split** the edges longer than 4/3 in the metric, longest first, at the metric midpoint. The new vertex goes back onto its patch or ridge when the guards allow it, and stays on the edge otherwise.
2. **Collapse** the edges shorter than 4/5, shortest first.
3. **Flip** an edge when that raises the least angle of its two triangles.
4. **Relax**: a surface vertex moves towards the centroid of its star, each triangle weighted by its area over the squared size, in the tangent plane and back onto its patch; a ridge vertex moves along its chain.

The cycle is [Botsch and Kobbelt's (2004)](./references.md#botsch-and-kobbelt-2004). It stops when it changes fewer than 1% of the triangles, or after `max_iterations` (10). A last phase then works on the triangles below `min_angle` (30 degrees) alone, after [Hu et al. (2017)](./references.md#hu-et-al-2017): the first of a collapse, a flip, a move or a split that raises the least angle around it is taken, for at most 12 rounds.

## The guards

Every edit is checked before it is made; the report counts the refusals by the first guard that refused.

| Guard | Refused when | Counter |
|---|---|---|
| Class | a corner or a frozen vertex would move or go, a ridge vertex would leave its chain, a surface vertex its patch | `num_rejected_by_class` |
| Link | the edit would make an edge or a vertex non-manifold, or double a triangle | `num_rejected_by_link` |
| Inversion | a triangle would be flat | `num_rejected_by_inversion` |
| Length | a collapse would make an edge longer than 4/3 | `num_rejected_by_length` |
| Quality | a triangle's least angle would fall below 20 degrees and below what was there | `num_rejected_by_quality` |
| Normal | a triangle would face against the input under it, or turn by more than `max_normal_deviation` (30 degrees) from both the triangle it replaces and the input | `num_rejected_by_normal` |
| Hausdorff | a new triangle would lie farther than `0.9 hausd` from its patch of the input, or a piece of the input it covered would no longer be that close to it | `num_rejected_by_hausdorff` |
| Intersection (`avoid_intersections`, off by default) | a new triangle would meet one it shares no vertex with, or cross one it does | `num_rejected_by_intersection` |

## What is a ridge

An edge is a ridge when it lies on an open border, has more than two triangles, separates two input blocks, materials or cell regions, carries a `line` cell or a side region's edge, is wound against its neighbour, or (with `preserve_features`) turns by more than `feature_angle`. The height of the triangles matters for the last: a triangle thinner than `hausd` counts as turned like the thicker one beside it, across an edge without a fold where there is one, nor does a connected run of folds shorter than 25 `hausd`, since in a scan those are noise and the distance bound holds without them. A vertex where ridges end or meet, where a chain turns by more than `corner_angle`, or whose triangles form more than one fan is a corner and never moves.

## What survives

Floating-point `point_data` is interpolated from the input, integer `point_data` is that of the nearest input point, and `cell_data` and the cell regions come from the input cell under each new triangle. Side regions, point regions, `line` and `vertex` cells are carried along the ridges they are on. The output has one `triangle` block per input block of faces; quadrilaterals and polygons are cut into triangles first. `preserve_boundary=True` leaves the open border's points and edges bit for bit.

## Guarantees and limits

- The output is within `hausd` of the input and the input within `hausd` of the output. The guard samples the triangles, so `max_deviation` measures the result, and a miss is named in `warnings`.
- No edit makes a closed or manifold input open or non-manifold.
- Below `min_angle`, the report separates the triangles at a corner of the input that is itself sharper (`num_below_at_sharp_corners`), which no remesher can mend without moving the corner, from the rest, which `warnings` counts.
- `hausd` bounds the distance to the input, not self-intersection: two sheets closer together than twice `hausd` may touch. [`find_intersections`](find_intersections.md) finds that, and `avoid_intersections=True` keeps it from happening: an edit whose triangles would pass through others is refused and counted in `num_rejected_by_intersection`. The test is exact. It keeps apart what is apart: faces that cross in the input still do.
- Every pass is serial in a fixed order: the output is byte-identical across mesh backends, parallel backends and thread counts.
- C++-core only, with no numpy fallback, as for `adapt_volume`.

## Measured

`tools/adapt_surface_bench.py` (`benchmark/adapt_surface.csv`) runs each surface at the defaults (`hausd` 1e-3 of the diagonal), then Mmg 5.8's `mmgs_O3` with the same `hmin`, `hmax`, `hgrad`, `hausd` and ridge angle as a separate program, and [`remesh`](remesh.md) with `metric="quadric"` at the number of points `adapt_surface` came to, all on one thread. The fandisk is a CAD part outside this repository (`--extra`). The deviation is the two-sided distance to the input as a fraction of the diagonal; the bound is 1.0e-3.

| Surface | Method | Triangles | Least angle | Mean least angle | Under 20° | Under 30° | Deviation | Seconds |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| sphere | input | 20,480 | 54.0 | 55.8 | 0.00% | 0.00% |  |  |
| sphere | `adapt_surface` | 3,400 | 32.8 | 50.5 | 0.00% | 0.00% | 0.71e-3 | 2.64 |
| sphere | `mmgs` | 4,030 | 36.1 | 51.5 | 0.00% | 0.00% | 0.66e-3 | 0.29 |
| sphere | `remesh` | 3,400 | 33.9 | 49.7 | 0.00% | 0.00% | 0.48e-3 | 0.07 |
| uv sphere | input | 9,024 | 3.7 | 31.5 | 21.28% | 38.30% |  |  |
| uv sphere | `adapt_surface` | 3,406 | 32.2 | 48.2 | 0.00% | 0.00% | 0.79e-3 | 1.16 |
| uv sphere | `mmgs` | 4,326 | 34.5 | 53.2 | 0.00% | 0.00% | 0.79e-3 | 0.26 |
| uv sphere | `remesh` | 3,406 | 23.8 | 45.8 | 0.00% | 2.50% | 0.70e-3 | 0.05 |
| torus | input | 1,024 | 21.9 | 27.0 | 0.00% | 75.00% |  |  |
| torus | `adapt_surface` | 8,052 | 30.6 | 46.2 | 0.00% | 0.00% | 0.89e-3 | 0.97 |
| torus | `mmgs` | 6,964 | 24.6 | 46.0 | 0.00% | 0.55% | 2.86e-3 | 0.21 |
| torus | `remesh` | 8,052 | 20.2 | 47.5 | 0.00% | 0.81% | 1.12e-3 | 0.29 |
| cylinder | input | 1,152 | 1.3 | 35.2 | 16.32% | 26.39% |  |  |
| cylinder | `adapt_surface` | 4,956 | 31.4 | 47.3 | 0.00% | 0.00% | 0.54e-3 | 0.94 |
| cylinder | `mmgs` | 9,092 | 24.8 | 51.7 | 0.00% | 0.08% | 0.43e-3 | 0.30 |
| cylinder | `remesh` | 4,956 | 6.2 | 28.2 | 52.20% | 62.11% | 0.58e-3 | 0.21 |
| box | input | 1,728 | 45.0 | 45.0 | 0.00% | 0.00% |  |  |
| box | `adapt_surface` | 354 | 32.4 | 48.7 | 0.00% | 0.00% | 0.00e-3 | 0.14 |
| box | `mmgs` | 580 | 18.0 | 47.8 | 0.17% | 3.28% | 0.00e-3 | 0.15 |
| box | `remesh` | 354 | 0.0 | 44.1 | 1.13% | 5.65% | 33.07e-3 | 0.01 |
| bunny | input | 112,402 | 0.0 | 32.2 | 24.31% | 40.32% |  |  |
| bunny | `adapt_surface` | 37,136 | 20.7 | 49.6 | 0.00% | 0.04% | 0.90e-3 | 22.62 |
| bunny | `mmgs` | 47,384 | 0.0 | 49.8 | 0.42% | 0.70% | 1.45e-3 | 1.95 |
| bunny | `remesh` | 37,136 | 0.7 | 47.8 | 0.04% | 0.44% | 3.59e-3 | 14.15 |
| fandisk | input | 734 | 1.8 | 10.5 | 99.73% | 100.00% |  |  |
| fandisk | `adapt_surface` | 1,864 | 25.2 | 47.2 | 0.00% | 0.11% | 0.89e-3 | 0.72 |
| fandisk | `mmgs` | 8,024 | 7.0 | 48.2 | 0.07% | 0.98% | 21.68e-3 | 0.33 |
| fandisk | `remesh` | 1,864 | 13.7 | 44.9 | 0.38% | 3.97% | 9.80e-3 | 0.20 |

- `adapt_surface` stays within the bound on every surface. Mmg passes it on the torus, the bunny and the fandisk (the last by 22 times); its bound is a target, not a check.
- The least angle is at or above `min_angle` on the closed forms and on the box; on the two spheres Mmg's is 2 to 3 degrees higher, everywhere else `adapt_surface`'s is. The triangle count of `adapt_surface` is 0.23 to 0.84 times Mmg's, except on the torus (1.16 times), where Mmg is over the bound.
- The bunny, a scan with 112 402 triangles of which some have no area, ends at 20.7 degrees: 14 of 37 136 triangles are below 30, and none below 20. They lie between folds closer to each other than the target size, where neither end may move; `warnings` counts them. With `feature_angle=60` the noise is no feature any more and none is left (least angle 30.1 degrees); a smaller `hausd` makes it worse, since more of the noise counts (3.4 degrees at 5e-4).
- The fandisk's two triangles below 30 degrees are at corners of the part that are sharper than that.
- It costs 1 to 12 times Mmg's time in the table, which was measured before the envelope learnt to reject an edit by a bound on its distance. The bunny takes 28% of that time since, with the same result: 14.3 s became 4.0 s on one machine with four threads. `remesh` at the same number of points is faster and not bounded.

![A cylinder of needle triangles and the Stanford bunny, before and after adapt_surface, coloured by least angle](/images/generators_adapt_surface.png)

## Everywhere else

| Surface | Call |
|---|---|
| C++ | `AdaptSurfaceResult r = adapt_surface(mesh, options);` (`operations/adapt_surface.hpp`) |
| Both CLIs | `meshioplusplus adapt-surface IN OUT [--hausd D] [--hmax H] [--min-angle A] ... [--json]` ([CLI](cli.md#meshioplusplus-adapt-surface)) |
| Pipeline | `{"Op": "AdaptSurface", "Hausd": 0.05, "Hmax": 2}` ([pipelines](pipeline.md)) |
| C | `mio_adapt_surface_opts_init(&o); mio_mesh* out = mio_adapt_surface(mesh, &o, &report);` ([C API](c_api.md)) |
| Fortran | `out = m%adapt_surface(hausd=0.05d0, report=rep, stat=ierr)` ([Fortran](fortran.md)) |
| Julia | `r = adapt_surface(mesh; hausd=0.05)` ([Julia](julia.md)) |
| R | `r <- mio_adapt_surface(mesh, hausd = 0.05)` ([R](r.md)) |
| Octave / MATLAB | `r = mio.adapt_surface(mesh, 'hausd', 0.05)` ([Octave](octave.md)) |
| Rust | `meshioplusplus_sys::mio_adapt_surface` ([Rust](rust.md)) |
| WASM | `m.adaptSurface(mesh, {hausd: 0.05})` ([WASM](wasm.md)) |
| MCP | tool `adapt_surface(input_path, output_path, hausd, hmax, ...)` ([MCP](mcp.md)) |

`frozen` is an option of the C++ and Python calls and of the C API.

## Attribution

Implemented from published descriptions only: Botsch and Kobbelt, "A Remeshing Approach to Multiresolution Modeling", *SGP* 2004 (the cycle and its 4/5 and 4/3 thresholds); Dunyach, Vanderhaeghe, Barthe and Botsch, "Adaptive Remeshing for Real-Time Mesh Deformation", *Eurographics Short Papers* 2013 (sizes from the curvature and a chord error, the sized relaxation); Hu, Yan, Bao, Alliez and Benes, "Error-Bounded and Feature Preserving Surface Remeshing with Minimal Angle Improvement", *IEEE TVCG* 23(12), 2017 (the last phase); Cohen-Steiner and Morvan, "Restricted Delaunay Triangulations and Normal Cycle", *SoCG* 2003 (the curvature). Mmg is LGPL: it is only run, as a separate program, for the comparison.
