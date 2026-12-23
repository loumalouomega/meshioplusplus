# Wrap a surface

`wrap(mesh)` makes a new closed manifold surface round whatever a surface encloses. It is for input past mending: triangle soups, bodies that overlap, holes of any size.

```python
import meshioplusplus as mio

out = mio.wrap(soup)                                    # cells of 1% of the diagonal
out = mio.wrap(soup, cell_size=0.005)                   # finer
out = mio.wrap(sheet, cell_size=0.01, offset=0.02)      # an open sheet becomes a plate
out = mio.interpolate(soup, out)                        # bring data over
```

```sh
meshioplusplus wrap in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

## How

1. The generalised winding number says of any point how far the input goes round it: 1 inside a closed body, 0 outside, something between near a hole. With `offset`, every point within that distance of the input counts as inside too.
2. An octree with cells of `cell_size` at the input and coarser ones away from it is cut into tetrahedra, and the surface is taken where the absolute winding number passes `isovalue`, one point per lattice edge that crosses. Such a surface is closed and manifold by construction.
3. Without an `offset` and with `project`, the points near the input move onto it as far as no triangle turns over.

The lattice is what costs. Its size grows with the area of the input over `cell_size` squared, and `max_cells` stops a cell size chosen too small before it fills the memory.

The 2-D cells are wrapped, or the boundary of the volume cells of a mesh that has any.

## Options

| Option | Default | Meaning |
|---|---|---|
| `cell_size` | `0.01` | the size of the lattice cells at the input |
| `offset` | `0` | everything within this distance of the input counts as inside |
| `relative` | `True` | cell_size and offset are fractions of the bounding-box diagonal |
| `isovalue` | `0.5` | the winding number that counts as inside, between 0 and 1 |
| `project` | `True` | move the points onto the input where it is near (not with an offset) |
| `max_cells` | `20000000` | the most lattice cells to make |

## Data and regions

**None is kept.** The output is a new mesh without data or regions, as in [`remesh`](./remesh.md); [`interpolate`](./interpolate.md) brings data over.

## Report

The counts are `num_points`, `num_faces`, `num_components`, `num_projected`, `num_projection_refused`, `num_lattice_cells`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- Sharp edges are rounded to the size of a cell.
- An open sheet encloses nothing: without an `offset` the result is empty, with a warning.
- A gap narrower than a cell can be closed, and a wall thinner than a cell can be lost.
- The surface is manifold in its connectivity. Projection may bring two sheets close enough to touch; [`diagnose`](./diagnose.md) tells.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `wrap(mesh, *, cell_size=0.01, offset=0, relative=True, isovalue=0.5, project=True, max_cells=20000000, return_report=False)` |
| Both CLIs | `meshioplusplus wrap IN OUT [--cell-size X] [--offset X] [--absolute] [--isovalue X] [--no-project] [--max-cells N] [--json] [--quiet]` |
| Pipeline | `{"Op": "Wrap"}` with the keys `CellSize`, `Offset`, `Relative`, `Isovalue`, `Project`, `MaxCells`; the counters are the counts above in CamelCase |
| C | `mio_wrap_opts_init(&o); mio_mesh* out = mio_wrap(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%wrap(report_json, ..., stat=ierr)` |
| Julia | `r = wrap(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_wrap(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.wrap(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::wrap(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.wrap(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `wrap(input_path, output_path, ...)` |

## Reference

A. Jacobson, L. Kavan and O. Sorkine-Hornung, *Robust inside-outside segmentation using generalized winding numbers*, SIGGRAPH 2013, [doi:10.1145/2461912.2461916](https://doi.org/10.1145/2461912.2461916); G. Barill et al., *Fast winding numbers for soups and clouds*, SIGGRAPH 2018, [doi:10.1145/3197517.3201337](https://doi.org/10.1145/3197517.3201337). The idea of remeshing a soup over an octree is that of J. Huang, Y. Zhou and L. Guibas, *ManifoldPlus*, [arXiv:2005.11621](https://arxiv.org/abs/2005.11621), and that of an offset comes from alpha wrapping. Implemented from the published description only; no upstream code was read or vendored.
