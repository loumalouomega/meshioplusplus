# Stitch borders and T-junctions

`stitch(mesh)` closes the seams of a surface: it joins border edges that lie on each other, and cuts the long side of a T-junction so that it can be joined. Unlike a weld ([`clean`](./clean.md)), which joins any two points that are close, it joins points only at the two ends of a seam, so it can take a larger tolerance without collapsing thin parts.

```python
import meshioplusplus as mio

out = mio.stitch(mesh)                                     # 1e-6 of the bounding-box diagonal
out = mio.stitch(mesh, tolerance=0.05, relative=False)     # a length
out, report = mio.stitch(mesh, return_report=True)
report["num_edges_stitched"], report["num_t_junctions_split"], report["num_pairs_refused"]
```

```sh
meshioplusplus stitch in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

![Two plates with four and six edges along the line they share: open before, joined after](/images/repair_stitch.png)

## How

**Pairs.** Two border edges are joined when each end of one is within the tolerance of the opposite end of the other and their cells walk them in opposite directions. The closest go first, then those of the lower cells, and the lower point of each pair stays, with its position and data. A join is refused, and counted in `num_pairs_refused`, when it would bring two corners of one cell together, give an edge a third cell, or lay two cells on each other. Edges that run the same way are counted in `num_same_direction` and not joined: orient the surface first.

**T-junctions.** A border edge with a point of another border on it, within the tolerance, where that other border runs back along it, is cut there: a triangle into a fan from its opposite corner, a polygon by a further corner in its ring.

Both repeat until neither finds anything to do. Candidates come from a bucket grid, so the work is close to linear in the number of border edges.

Blocks of volume cells, lines and vertices pass through untouched and are listed in `skipped`. A second-order surface cell is refused; [`convert_cells(mode="linearize")`](./convert_cells.md) makes it linear.

## Options

| Option | Default | Meaning |
|---|---|---|
| `tolerance` | `1e-06` | how far apart two points may be to be joined |
| `relative` | `True` | tolerance is a fraction of the bounding-box diagonal |
| `t_junctions` | `True` | cut edges where a boundary point lies on them |
| `only_within_component` | `False` | join only edges of one connected component |
| `record_parent_ids` | `False` | attach repair:parent_cell and repair:source_point |

## Data and regions

The parts of a cut triangle keep its cell data and its Cell and Side regions. Points that are joined away leave the mesh; the Point regions they were in name the point that stayed. `record_parent_ids` attaches two Int64 arrays: `repair:parent_cell`, the input cell each cell came from (block after block, -1 for a new one), and `repair:source_point`, the input point each point came from (-1 for a new one).

## Report

The counts are `num_boundary_edges_before`, `num_boundary_edges_after`, `num_edges_stitched`, `num_points_merged`, `num_t_junctions_split`, `num_pairs_refused`, `num_same_direction`, `rounds`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- A gap wider than the tolerance stays open; [`fill_holes`](./fill_holes.md) closes it when it is a loop.
- A seam between two bodies that only touch is joined as well. `only_within_component=True` prevents that.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `stitch(mesh, *, tolerance=1e-06, relative=True, t_junctions=True, only_within_component=False, record_parent_ids=False, return_report=False)` |
| Both CLIs | `meshioplusplus stitch IN OUT [--tolerance X] [--absolute] [--no-t-junctions] [--only-within-component] [--record-parent-ids] [--json] [--quiet]` |
| Pipeline | `{"Op": "Stitch"}` with the keys `Tolerance`, `Relative`, `TJunctions`, `OnlyWithinComponent`, `RecordParentIds`; the counters are the counts above in CamelCase |
| C | `mio_stitch_opts_init(&o); mio_mesh* out = mio_stitch(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%stitch(report_json, ..., stat=ierr)` |
| Julia | `r = stitch(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_stitch(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.stitch(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::stitch(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.stitch(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `stitch(input_path, output_path, ...)` |

## Reference

The behaviour follows what the documentation of comparable border-stitching functions describes; the method is meshio++'s own. No code of another library was read. Implemented from the published description only; no upstream code was read or vendored.
