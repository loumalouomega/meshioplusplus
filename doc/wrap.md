# Wrap a surface

`wrap(mesh)` makes a new closed manifold surface round whatever a surface encloses. It is for input past mending: triangle soups, bodies that overlap, holes of any size. Options keep its [sharp edges](#sharp-edges), [close gaps](#closing-gaps), [carry data over](#data-and-regions), or [rebuild only the places with defects](#local-repair) and leave every other cell as it is.

```python
import meshioplusplus as mio

out = mio.wrap(soup)                                    # cells of 1% of the diagonal
out = mio.wrap(soup, cell_size=0.005)                   # finer
out = mio.wrap(sheet, cell_size=0.01, offset=0.02)      # an open sheet becomes a plate
out = mio.wrap(part, sharp_edges=True)                  # corners and edges stay sharp
out = mio.wrap(part, close_gaps=0.02)                   # slots up to 2% of the diagonal are filled
out = mio.wrap(part, transfer_data=True)                # data and cell regions of the nearest input
out = mio.wrap(part, local=True, cell_size=0.005)       # only round holes, fins and intersections
```

```sh
meshioplusplus wrap in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

![Two overlapping spheres joined with new cells, green, only round the seam; a cube wrapped with ragged edges, and with sharp ones](/images/repair_wrap_local_sharp.png)

## How

1. The generalised winding number says of any point how far the input goes round it: 1 inside a closed body, 0 outside, something between near a hole. With `offset`, every point within that distance of the input counts as inside too.
2. An octree with cells of `cell_size` at the input and coarser ones away from it is cut into tetrahedra, and the surface is taken where the absolute winding number passes `isovalue`, one point per lattice edge that crosses. Such a surface is closed and manifold by construction.
3. Without an `offset` and with `project`, the points near the input move onto it as far as no triangle turns over.

The lattice is what costs. Its size grows with the area of the input over `cell_size` squared, and `max_cells` stops a cell size chosen too small before it fills the memory.

The 2-D cells are wrapped, or the boundary of the volume cells of a mesh that has any.

## Sharp edges {#sharp-edges}

Without `sharp_edges`, edges and corners come out rounded to the size of a cell. With it, each lattice tetrahedron whose crossings lie on faces more than `feature_angle` apart gets one more point, where the planes of these faces meet, and the triangles there are turned to run along the edge. The corners of a wrapped cube are then its corners. This covers the edges where two bodies cross as well as those of the input. A smooth surface gets no such point. `num_feature_points` counts them; it can be 0 on a part whose edges lie on the lattice, since the points are there already.

With an `offset` the surface of the grown body is round outside a convex edge, so only its inner corners are sharp.

## Closing gaps {#closing-gaps}

`close_gaps` fills slots, cracks and the space between parts where the surface faces itself across no more than that width, and leaves the rest where it was: nothing gets thicker, and an inner corner is not rounded. It is a morphological closing: the body is grown by half the width and shrunk again, and of what that fills only the places between two facing pieces of the input are kept.

![Three pillars on a base: the wide gap stays, the narrow one is filled with close_gaps](/images/repair_wrap_close_gaps.png)

The width is in the units of `cell_size` and should be at least two cells; the report warns when it is less. Half of it plus the `offset` may be at most 63 cells. The cost grows with the width over the cell size.

## Local repair {#local-repair}

`local` keeps the mesh and rebuilds the places with defects: open borders, non-manifold edges and points, and cells that intersect. Each place, with `rings` rings of cells round it, is cut out. The part of the wrap that lies there replaces it, and a strip of triangles joins the two borders. Every other cell keeps its points, its data and its regions, bit for bit, and a mesh without defects comes back unchanged.

- Holes whose bounding box has a diagonal above `max_hole_size` stay open and are listed in `skipped`, as are those on a boundary named in `keep_boundaries`, which are no defect.
- Where borders do not match, or new cells would cut old ones, the place is tried again with one more ring, up to three times. Then it stays as it was and `skipped` says so. A round that leaves more defects or new holes is not kept, so a few defects can be left where bodies cross at a shallow angle or close to a border.
- New cells carry `repair:created` 1. Their integer data comes from a neighbour, and with `transfer_data` their other data too.
- `cell_size` should not be much above the edges of the surface. `sharp_edges` and `close_gaps` work here too; `offset` does not.
- Bodies whose edges coincide exactly along the whole seam do not cross for [`diagnose`](./diagnose.md) and are left alone. Weld them with [`clean`](./clean.md) first, as `repair_ladder` does: the seam then counts as non-manifold.

## Options

| Option | Default | Meaning |
|---|---|---|
| `cell_size` | `0.01` | the size of the lattice cells at the input |
| `offset` | `0` | everything within this distance of the input counts as inside |
| `relative` | `True` | cell_size and offset are fractions of the bounding-box diagonal |
| `isovalue` | `0.5` | the winding number that counts as inside, between 0 and 1 |
| `project` | `True` | move the points onto the input where it is near (not with an offset) |
| `max_cells` | `20000000` | the most lattice cells to make |
| `sharp_edges` | `False` | put points on the edges and corners of the input |
| `feature_angle` | `30` | the least angle between two faces that makes the edge between them sharp, in degrees |
| `close_gaps` | `0` | fill the gaps up to this width without making the rest thicker; 0 for none; in the units of cell_size |
| `transfer_data` | `False` | give the new cells and points the data and the cell regions of the nearest input |
| `local` | `False` | rebuild only the places with defects and keep every other cell |
| `rings` | `1` | with local: rings of cells round a defect to rebuild as well |
| `max_hole_size` | `0.1` | with local: the longest bounding-box diagonal of a hole to close, in the units of cell_size; 0 for no limit |
| `keep_boundaries` | `None` | with local: regions whose holes stay open: side regions, cell regions of lines or point regions |

## Data and regions

The output is a new mesh without data or regions, as in [`remesh`](./remesh.md), unless `transfer_data` or `local` is set. With `transfer_data` each new cell takes the data and the cell regions of the nearest input cell. Floating-point point data is interpolated in that cell, and an integer comes from its nearest corner. Cells more than one lattice cell from the input, as those that close a hole, are flagged in `repair:created` and counted in `num_faces_far`. Point and side regions are dropped with a warning. A volume mesh cannot have its data carried over this way; [`interpolate`](./interpolate.md) does that.

## Report

The counts are `num_points`, `num_faces`, `num_components`, `num_projected`, `num_projection_refused`, `num_lattice_cells`, with `sharp_edges` also `num_feature_points` and with `transfer_data` `num_faces_far`. With `local` they are `num_places`, `num_places_left`, `num_faces_removed`, `num_faces_added`, `num_points_added`, `num_defects_before`, `num_defects_after`, `iterations`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- Sharp edges are rounded to the size of a cell unless `sharp_edges` is set, which can leave a few flat triangles beside an edge, and cut a corner off where the points on its edges would make triangles cross; [`remove_degenerate_faces`](./remove_degenerate_faces.md) takes most of them out.
- Whether a point is inside is asked of the winding number, which needs faces that mostly agree about their side. A soup whose triangles face at random needs an `offset`.
- An open sheet encloses nothing: without an `offset` the result is empty, with a warning.
- A surface whose triangles are all flat has no area: the result is empty, with a warning.
- A gap narrower than a cell can be closed, and a wall thinner than a cell can be lost.
- The surface is manifold in its connectivity. Projection may bring two sheets close enough to touch; [`diagnose`](./diagnose.md) tells.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `wrap(mesh, *, cell_size=0.01, offset=0, relative=True, isovalue=0.5, project=True, max_cells=20000000, sharp_edges=False, feature_angle=30, close_gaps=0, transfer_data=False, local=False, rings=1, max_hole_size=0.1, keep_boundaries=None, return_report=False)` |
| Both CLIs | `meshioplusplus wrap IN OUT [--cell-size X] [--offset X] [--absolute] [--isovalue X] [--no-project] [--max-cells N] [--sharp-edges] [--feature-angle X] [--close-gaps X] [--transfer-data] [--local] [--rings N] [--max-hole-size X] [--keep-boundaries A,B] [--json] [--quiet]` |
| Pipeline | `{"Op": "Wrap"}` with the keys `CellSize`, `Offset`, `Relative`, `Isovalue`, `Project`, `MaxCells`, `SharpEdges`, `FeatureAngle`, `CloseGaps`, `TransferData`, `Local`, `Rings`, `MaxHoleSize`, `KeepBoundaries`; the counters are the counts above in CamelCase |
| C | `mio_wrap_opts_init(&o); mio_mesh* out = mio_wrap(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%wrap(report_json, ..., stat=ierr)` |
| Julia | `r = wrap(mesh; ...)`; `r.mesh`, `r.report_json`. `local` is a reserved word there: the option is `local_only` |
| R | `r <- mio_wrap(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.wrap(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::wrap(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.wrap(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `wrap(input_path, output_path, ...)` |

## Reference

A. Jacobson, L. Kavan and O. Sorkine-Hornung, *Robust inside-outside segmentation using generalized winding numbers*, SIGGRAPH 2013, [doi:10.1145/2461912.2461916](https://doi.org/10.1145/2461912.2461916); G. Barill et al., *Fast winding numbers for soups and clouds*, SIGGRAPH 2018, [doi:10.1145/3197517.3201337](https://doi.org/10.1145/3197517.3201337). The idea of remeshing a soup over an octree is that of J. Huang, Y. Zhou and L. Guibas, *ManifoldPlus*, [arXiv:2005.11621](https://arxiv.org/abs/2005.11621), and that of an offset comes from alpha wrapping. Sharp edges: L. Kobbelt et al., *Feature sensitive surface extraction from volume data*, SIGGRAPH 2001, [doi:10.1145/383259.383265](https://doi.org/10.1145/383259.383265), with the error function of T. Ju et al., *Dual contouring of Hermite data*, SIGGRAPH 2002, [doi:10.1145/566654.566586](https://doi.org/10.1145/566654.566586). The strip between two borders: H. Fuchs, Z. Kedem and S. Uselton, *Optimal surface reconstruction from planar contours*, Commun. ACM 20(10), 1977, [doi:10.1145/359842.359846](https://doi.org/10.1145/359842.359846). Implemented from the published description only; no upstream code was read or vendored.
