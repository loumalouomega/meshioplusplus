# Remove needles and caps

`remove_degenerate_faces(mesh)` removes the needles and caps of a surface by collapsing and flipping edges. A *needle* has a shortest edge far below its longest; a *cap* has an angle near 180°. Both spoil normals, curvature and volume meshes built on the surface, although it is closed and correct.

```python
import meshioplusplus as mio

out, report = mio.remove_degenerate_faces(mesh, return_report=True)
report["num_needles_before"], report["num_needles_after"], report["num_caps_after"]
out = mio.remove_degenerate_faces(mesh, needle_ratio=0.05, cap_angle=170)
```

```sh
meshioplusplus remove-degenerate-faces in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

## How

- A needle's short edge is **collapsed** to its midpoint, or to the end that a border or a feature holds.
- A cap's long edge is **flipped**, which makes two triangles of the cap and the cell across it. Where that would turn a cell over, or where the edge is a feature, the cap's flat corner first moves onto the edge. A cap on the border is removed, with its corner moved onto the border.

Every step is refused when it would change the topology (the link condition), turn a neighbour over or lose a feature. Passes run needles first, the shortest edge first, and repeat until nothing is left, nothing changes or `max_iterations` is reached. What stays is counted in `num_needles_after` and `num_caps_after` and listed in `examples["remaining_cells"]`.

Quads and polygons are cut into triangles, but only when there is something to remove.

Blocks of volume cells, lines and vertices pass through untouched and are listed in `skipped`. A second-order surface cell is refused; [`convert_cells(mode="linearize")`](./convert_cells.md) makes it linear.

## Options

| Option | Default | Meaning |
|---|---|---|
| `needle_ratio` | `0.01` | a triangle whose shortest edge is below this fraction of its longest is a needle |
| `cap_angle` | `177` | a triangle with an angle of at least this, in degrees, is a cap |
| `max_iterations` | `10` | rounds at most |
| `preserve_boundary` | `True` | keep the boundary where it is |
| `preserve_features` | `True` | keep the edges where the faces meet at more than feature_angle |
| `feature_angle` | `30` | the angle of a feature edge, in degrees |
| `record_parent_ids` | `False` | attach repair:parent_cell and repair:source_point |

## Data and regions

A collapse blends the floating-point data of the two points like [`decimate`](./decimate.md); integers keep the first point's value. The cells that stay keep their data. `record_parent_ids` attaches two Int64 arrays: `repair:parent_cell`, the input cell each cell came from (block after block, -1 for a new one), and `repair:source_point`, the input point each point came from (-1 for a new one).

## Report

The counts are `num_needles_before`, `num_caps_before`, `num_needles_after`, `num_caps_after`, `num_edges_collapsed`, `num_edges_flipped`, `num_faces_removed`, `num_points_removed`, `iterations`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- A body that is thin everywhere, such as a flat tetrahedron, has no edge that may go and stays as it is.
- The surface moves by about the thickness of the cells removed. No distance is guaranteed.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `remove_degenerate_faces(mesh, *, needle_ratio=0.01, cap_angle=177, max_iterations=10, preserve_boundary=True, preserve_features=True, feature_angle=30, record_parent_ids=False, return_report=False)` |
| Both CLIs | `meshioplusplus remove-degenerate-faces IN OUT [--needle-ratio X] [--cap-angle X] [--max-iterations N] [--no-preserve-boundary] [--no-preserve-features] [--feature-angle X] [--record-parent-ids] [--json] [--quiet]` |
| Pipeline | `{"Op": "RemoveDegenerateFaces"}` with the keys `NeedleRatio`, `CapAngle`, `MaxIterations`, `PreserveBoundary`, `PreserveFeatures`, `FeatureAngle`, `RecordParentIds`; the counters are the counts above in CamelCase |
| C | `mio_remove_degenerate_faces_opts_init(&o); mio_mesh* out = mio_remove_degenerate_faces(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%remove_degenerate_faces(report_json, ..., stat=ierr)` |
| Julia | `r = remove_degenerate_faces(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_remove_degenerate_faces(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.remove_degenerate_faces(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::remove_degenerate_faces(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.removeDegenerateFaces(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `remove_degenerate_faces(input_path, output_path, ...)` |

## Reference

M. Botsch and L. Kobbelt, *A robust procedure to eliminate degenerate faces from triangle meshes*, Vision, Modeling and Visualization 2001, 283–290, for the two classes and their remedies. Implemented from the published description only; no upstream code was read or vendored.
