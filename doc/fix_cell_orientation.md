# Mirrored volume cells

`fix_cell_orientation(mesh)` turns volume cells that are inside out the right way round by renumbering their nodes. A solver rejects such a cell for its negative Jacobian although its shape is good; readers of formats with another node order and mirrored copies of a mesh are the usual source.

```python
import meshioplusplus as mio

out, report = mio.fix_cell_orientation(mesh, return_report=True)
report["num_flipped"], report["num_tangled"]
out = mio.fix_cell_orientation(mesh, types=["tetra", "tetra10"])
```

```sh
meshioplusplus fix-cell-orientation in.vtu out.vtu --json     # exit status 0 done, 1 some of it is left, 2 could not run
```

## Mirrored or tangled

The Jacobian determinant is taken at every corner of a cell, with the corner frames of its type.

| Corners | The cell is | What happens |
|---|---|---|
| all positive | right | nothing |
| all negative | *mirrored* | its nodes are renumbered by the mirror permutation of its type |
| of both signs | *tangled* | left alone, counted and listed in `examples["tangled_cells"]`; [`untangle`](./untangle.md) moves its points |
| none with a sign | flat | left alone and counted in `num_flat` |

Covered are `tetra`, `pyramid`, `wedge` and `hexahedron` with their quadratic forms, which are judged by their corners. Their mid-side nodes are renumbered along, so each stays on its edge. The permutations are those [`flip_normals`](./flip_normals.md) uses.

## Options

| Option | Default | Meaning |
|---|---|---|
| `types` | `None` | the cell types to look at; all when not given |

## Data and regions

Points, cell order, point data and cell data stay as they are. The entries of a Side region move to the facet that the renumbering makes of theirs.

## Report

The counts are `num_cells_checked`, `num_mirrored_before`, `num_mirrored_after`, `num_flipped`, `num_tangled`, `num_flat`. Then come `defects_remain`, whether some of what the operation mends is left; `examples`, ids of up to 100 offenders of a kind; `skipped`, the blocks and places passed over, each a `what` and a `reason`; and `warnings`. Every interface gives the same JSON; ids are 0-based and cells are counted block after block. The result does not depend on the number of threads or the mesh backend.

## Limits

- A polyhedron and other types are listed in `skipped`: the winding of a polyhedron's faces is free.
- Tangled cells need `untangle`; the operation exits with 1 on the command line when there are any.

There is no numpy twin: the decisions are exact predicates that a second implementation would have to repeat to the last bit. Without the compiled core the call raises `NotImplementedError`.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `fix_cell_orientation(mesh, *, types=None, return_report=False)` |
| Both CLIs | `meshioplusplus fix-cell-orientation IN OUT [--types A,B] [--json] [--quiet]` |
| Pipeline | `{"Op": "FixCellOrientation"}` with the keys `Types`; the counters are the counts above in CamelCase |
| C | `mio_fix_cell_orientation_opts_init(&o); mio_mesh* out = mio_fix_cell_orientation(mesh, &o);`, then `mio_repair_report_json` |
| Fortran | `out = m%fix_cell_orientation(report_json, ..., stat=ierr)` |
| Julia | `r = fix_cell_orientation(mesh; ...)`; `r.mesh`, `r.report_json` |
| R | `r <- mio_fix_cell_orientation(mesh, ...)`; `r$mesh`, `r$report_json` |
| Octave / MATLAB | `r = mio.fix_cell_orientation(mesh, ...)`; `r.mesh`, `r.report_json` |
| Rust | `ops::fix_cell_orientation(&mesh, \|o\| { ... })?` returns the mesh and the JSON text |
| WebAssembly | `m.fixCellOrientation(mesh, { ... })` returns `{ mesh, report }`, the options in camelCase |
| MCP | tool `fix_cell_orientation(input_path, output_path, ...)` |

## Reference

The corner Jacobians are those of the Verdict library's manual (C. Stimpson et al., Sandia report SAND2007-1751) and of P. Knupp's work on hexahedral untangling ([OSTI 771515](https://www.osti.gov/biblio/771515)). Implemented from the published description only; no upstream code was read or vendored.
