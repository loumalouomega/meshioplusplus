# Resolve self-intersections

`resolve_self_intersections(mesh)` cuts out the cells of a surface that pass through each other and closes what that leaves with patches. It mends folds and spikes. It is **not a union of bodies**.

```python
import meshioplusplus as mio

out, report = mio.resolve_self_intersections(mesh, return_report=True)
report["num_pairs_before"], report["num_pairs_after"]
report["warnings"]          # why pairs are left, if any are
```

```sh
meshioplusplus resolve-self-intersections in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

![Two overlapping spheres; after resolve_self_intersections they are two closed bodies, the new cells green; wrap makes one body of them](/images/repair_intersections.png)

## How

In rounds: the cells of the pairs that [`find_intersections`](./find_intersections.md) finds exactly are removed, with `ring` rings of cells around them and the small pieces that come off; [`split_non_manifold`](./split_non_manifold.md) parts the points left with several fans; and [`fill_holes`](./fill_holes.md) closes the holes with curved patches. A round that does not lower the number of pairs, or that leaves a hole, is taken back and tried again: first with flat patches, which do not bulge into what is next to them, then with a wider ring. After three of those, or `max_iterations` rounds, the operation stops and reports the pairs that remain, so it always ends.

Holes that the surface had before stay open.

## When not to use it

A component that would lose more than half of its cells is left alone, and the warning says so. For bodies that overlap in earnest use [`mesh_boolean`](./mesh_boolean.md) on closed bodies, [`wrap`](./wrap.md) on anything, or [`tetrahedralize(backend="ftetwild")`](./tetrahedralize.md) followed by [`extract_surface`](./extract_surface.md).

Blocks of volume cells, lines and vertices pass through untouched and are listed in `skipped`. A second-order surface cell is refused; [`convert_cells(mode="linearize")`](./convert_cells.md) makes it linear.

## Options

| Option | Default | Meaning |
|---|---|---|
| `ring` | `1` | rings of faces to remove round the intersecting ones |
| `max_iterations` | `10` | rounds at most |
| `max_hole_edges` | `100` | the most edges a hole may have to be closed; 0 for no limit |
| `fill_value` | `None` | the floating-point data of the new cells; NaN when not given |
| `region_for_new_cells` | `None` | the cell region the new cells join |
| `record_parent_ids` | `False` | attach repair:parent_cell and repair:source_point |

## Data and regions

As in `fill_holes`: new cells are flagged in `repair:created`, their floating-point data is `fill_value` and their other data comes from their neighbours. `record_parent_ids` attaches two Int64 arrays: `repair:parent_cell`, the input cell each cell came from (block after block, -1 for a new one), and `repair:source_point`, the input point each point came from (-1 for a new one).

## Report

The counts are `num_pairs_before`, `num_pairs_after`, `num_faces_removed`, `num_faces_added`, `num_points_added`, `iterations`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- Geometry is lost where the surface was wrong. On a coarse mesh that can be a visible part of it: with `ring=0`, two overlapping cubes of twelve triangles each lose the corners that overlap.
- The outcome of a cut depends on the patches, so a pair can be left that a smaller `ring` or a finer mesh would resolve.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `resolve_self_intersections(mesh, *, ring=1, max_iterations=10, max_hole_edges=100, fill_value=None, region_for_new_cells=None, record_parent_ids=False, return_report=False)` |
| Both CLIs | `meshioplusplus resolve-self-intersections IN OUT [--ring N] [--max-iterations N] [--max-hole-edges N] [--fill-value X] [--region-for-new-cells NAME] [--record-parent-ids] [--json] [--quiet]` |
| Pipeline | `{"Op": "ResolveSelfIntersections"}` with the keys `Ring`, `MaxIterations`, `MaxHoleEdges`, `FillValue`, `RegionForNewCells`, `RecordParentIds`; the counters are the counts above in CamelCase |
| C | `mio_resolve_self_intersections_opts_init(&o); mio_mesh* out = mio_resolve_self_intersections(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%resolve_self_intersections(report_json, ..., stat=ierr)` |
| Julia | `r = resolve_self_intersections(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_resolve_self_intersections(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.resolve_self_intersections(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::resolve_self_intersections(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.resolveSelfIntersections(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `resolve_self_intersections(input_path, output_path, ...)` |

## Reference

M. Attene, *A lightweight approach to repairing digitized polygon meshes*, The Visual Computer 26 (2010) 1393–1406, [doi:10.1007/s00371-010-0416-3](https://doi.org/10.1007/s00371-010-0416-3), for removing and refilling in rounds. Implemented from the published description only; no upstream code was read or vendored.
