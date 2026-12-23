# Split non-manifold edges and points

`split_non_manifold(mesh)` cuts a surface apart where it is not a manifold: at edges that three or more cells use, and at points whose cells form more than one fan. Nothing moves and no cell is added or removed; only copies of points are made, each at the place of its original. [`diagnose`](./diagnose.md) counts both defects.

```python
import meshioplusplus as mio

out, report = mio.split_non_manifold(mesh, return_report=True)
report["num_non_manifold_edges_before"], report["num_points_added"]
out = mio.split_non_manifold(mesh, edges=False)     # bowtie points only
```

```sh
meshioplusplus split-non-manifold in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

## How

**Edges.** The cells around an edge of more than two uses are ordered by their angle about it, compared with the exact orientation predicate, and paired: always the two that walk the edge in opposite directions and enclose the smallest angle among those not yet paired. When two angles agree to 1e-9, the pair with the solid between them goes first, then the one with the lower cell. Each pair becomes a sheet of its own and a cell left over becomes a border.

**Points.** The cells at a point, joined across the edges above, form fans. The fan with the lowest cell keeps the point and every other fan gets a copy, appended after the existing points. Where both ends of an edge lie in one fan each, the pair is cut out of its surroundings, which opens edges next to it; `num_edges_cut` counts them.

Afterwards the surface has no non-manifold edge or point, so a second run changes nothing. The work is linear in the number of cells, plus a sort of the cells at each non-manifold edge.

Blocks of volume cells, lines and vertices pass through untouched and are listed in `skipped`. A second-order surface cell is refused; [`convert_cells(mode="linearize")`](./convert_cells.md) makes it linear.

## Options

| Option | Default | Meaning |
|---|---|---|
| `vertices` | `True` | split the points whose faces form several fans |
| `edges` | `True` | split the edges used by more than two faces |
| `record_parent_ids` | `False` | attach repair:parent_cell and repair:source_point |

## Data and regions

A copy takes the point data of its original and joins its Point regions. Cell data, Cell regions and Side regions are untouched. `record_parent_ids` attaches two Int64 arrays: `repair:parent_cell`, the input cell each cell came from (block after block, -1 for a new one), and `repair:source_point`, the input point each point came from (-1 for a new one).

## Report

The counts are `num_non_manifold_edges_before`, `num_non_manifold_vertices_before`, `num_non_manifold_edges_after`, `num_non_manifold_vertices_after`, `num_vertices_split`, `num_points_added`, `num_edges_cut`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- Three sheets on one edge have no single right answer. The smallest angle keeps closed bodies closed where the winding is right, so run [`repair(orient="consistent")`](./repair.md) first on a surface whose cells disagree.
- The copies lie on their originals. A later [`clean(weld=True)`](./clean.md) or a save to STL joins them again.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `split_non_manifold(mesh, *, vertices=True, edges=True, record_parent_ids=False, return_report=False)` |
| Both CLIs | `meshioplusplus split-non-manifold IN OUT [--no-vertices] [--no-edges] [--record-parent-ids] [--json] [--quiet]` |
| Pipeline | `{"Op": "SplitNonManifold"}` with the keys `Vertices`, `Edges`, `RecordParentIds`; the counters are the counts above in CamelCase |
| C | `mio_split_non_manifold_opts_init(&o); mio_mesh* out = mio_split_non_manifold(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%split_non_manifold(report_json, ..., stat=ierr)` |
| Julia | `r = split_non_manifold(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_split_non_manifold(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.split_non_manifold(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::split_non_manifold(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.splitNonManifold(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `split_non_manifold(input_path, output_path, ...)` |

## Reference

M. Attene, *A lightweight approach to repairing digitized polygon meshes*, The Visual Computer 26 (2010) 1393–1406, [doi:10.1007/s00371-010-0416-3](https://doi.org/10.1007/s00371-010-0416-3), for cutting at non-manifold edges. Implemented from the published description only; no upstream code was read or vendored.
