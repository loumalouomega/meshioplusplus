# Fill holes

`fill_holes(mesh)` closes the holes of a surface with patches that match their rim: triangulated so that the surface bends least, refined to the density of the rim and faired. [`repair(fill_holes=True)`](./repair.md) uses the same patches with its own, older limits.

```python
import meshioplusplus as mio

out = mio.fill_holes(mesh)                             # holes up to a tenth of the mesh's size
out = mio.fill_holes(mesh, max_hole_size=0.0)          # of any size
out = mio.fill_holes(mesh, fill_style="flat", refine=False)
out = mio.fill_holes(mesh, keep_boundaries=["inlet"], region_for_new_cells="patch")
out, report = mio.fill_holes(mesh, return_report=True)
report["num_holes"], report["num_holes_filled"], report["skipped"]
```

```sh
meshioplusplus fill-holes in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

![A sphere with a cap cut off, its border red, and the same sphere with a curved patch, green](/images/repair_fill_holes.png)

## Which holes

The border is walked cell fan by cell fan, and a walk that meets a point twice is cut there into simple loops, so two holes that touch in a point are two holes. A loop stays open, and is listed in `skipped` with the reason, when it

- has more edges than `max_hole_edges` or a longer bounding-box diagonal than `max_hole_size`: an open sheet is not closed by accident;
- is made of the edges of a region in `keep_boundaries`;
- has no width, being a seam, which [`stitch`](./stitch.md) closes;
- passes cells that disagree about their side, or a non-manifold edge.

`defects_remain` is true when a hole was left that no region keeps open.

## The patch

1. **Triangulation**, after Liepa: of all triangulations of the loop, the one whose largest dihedral angle, the rim's included, is smallest, and of those the one of least area. Dynamic programming over the loop, O(n³) in its n edges and O(n²) in memory, which is why `max_hole_edges` exists. An edge that would get a third cell is never made. If that rules out every triangulation, the hole gets a fan, with a warning.
2. **Refinement** (`refine`): a triangle is split at its centre while it is large against the edges at the rim, and the edges inside the patch are flipped to the Delaunay criterion. `density` above √2 gives more triangles.
3. **Fairing** of the new points with the rim fixed: `"curved"` a thin plate that continues the curvature around the hole, `"flat"` a membrane. `"fan"` skips all three steps for a fan round the centre of the rim.

On a unit sphere without a polar cap (a rim of 36 edges, 37° from the pole) the curved patch stays within 4.9% of the radius of the round sphere at the default density and within 3% at `density=2`; the fan is off by a multiple of that. The square hole of a cube is closed flat, to 1e-12 of its volume.

Blocks of volume cells, lines and vertices pass through untouched and are listed in `skipped`. A second-order surface cell is refused; [`convert_cells(mode="linearize")`](./convert_cells.md) makes it linear.

## Options

| Option | Default | Meaning |
|---|---|---|
| `max_hole_edges` | `100` | the most edges a hole may have to be closed; 0 for no limit |
| `max_hole_size` | `0.1` | the longest bounding-box diagonal of a hole to close; 0 for no limit |
| `relative` | `True` | max_hole_size is a fraction of the mesh's bounding-box diagonal |
| `fill_style` | `"curved"` | how a hole is filled: fan, flat or curved |
| `refine` | `True` | refine the patch to the density of the rim |
| `density` | `sqrt(2)` | the higher, the finer the patch |
| `keep_boundaries` | `None` | regions whose holes stay open: side regions, cell regions of lines or point regions |
| `fill_value` | `None` | the floating-point data of the new cells; NaN when not given |
| `region_for_new_cells` | `None` | the cell region the new cells join |
| `record_parent_ids` | `False` | attach repair:parent_cell and repair:source_point |

## Data and regions

The new cells are one `triangle` block at the end, and the Int8 cell array `repair:created` is 1 on them and 0 elsewhere. Their floating-point data is `fill_value`; their integer data is that of the cell across their longest rim edge, or of the nearest new cell that has one. A new point blends the point data of the corners it was placed between. `region_for_new_cells` adds the new cells to a Cell region, made if it does not exist. `record_parent_ids` attaches two Int64 arrays: `repair:parent_cell`, the input cell each cell came from (block after block, -1 for a new one), and `repair:source_point`, the input point each point came from (-1 for a new one).

## Report

The counts are `num_holes`, `num_holes_filled`, `num_holes_skipped`, `num_faces_added`, `num_points_added`, `num_boundary_edges_before`, `num_boundary_edges_after`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- A hole with an island in it is two loops, and each is closed by itself.
- The patch is not tested against the rest of the surface: check a deep or folded hole with [`find_intersections`](./find_intersections.md).
- A curved patch over a large part of a body is a guess. [`wrap`](./wrap.md) closes such a surface too.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `fill_holes(mesh, *, max_hole_edges=100, max_hole_size=0.1, relative=True, fill_style="curved", refine=True, density=sqrt(2), keep_boundaries=None, fill_value=None, region_for_new_cells=None, record_parent_ids=False, return_report=False)` |
| Both CLIs | `meshioplusplus fill-holes IN OUT [--max-hole-edges N] [--max-hole-size X] [--absolute] [--fill-style fan\|flat\|curved] [--no-refine] [--density X] [--keep-boundaries A,B] [--fill-value X] [--region-for-new-cells NAME] [--record-parent-ids] [--json] [--quiet]` |
| Pipeline | `{"Op": "FillHoles"}` with the keys `MaxHoleEdges`, `MaxHoleSize`, `Relative`, `FillStyle`, `Refine`, `Density`, `KeepBoundaries`, `FillValue`, `RegionForNewCells`, `RecordParentIds`; the counters are the counts above in CamelCase |
| C | `mio_fill_holes_opts_init(&o); mio_mesh* out = mio_fill_holes(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%fill_holes(report_json, ..., stat=ierr)` |
| Julia | `r = fill_holes(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_fill_holes(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.fill_holes(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::fill_holes(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.fillHoles(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `fill_holes(input_path, output_path, ...)` |

## Reference

P. Liepa, *Filling holes in meshes*, Symposium on Geometry Processing 2003, 200–206, [doi:10.2312/SGP/SGP03/200-206](https://doi.org/10.2312/SGP/SGP03/200-206). Implemented from the published description only; no upstream code was read or vendored.
