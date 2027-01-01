# Curved cells: proof and untangling — `check_curved_jacobian` and `untangle_curved`

A curved cell is folded where the determinant of its Jacobian is not positive, and that can happen between the points a solver, or [`compute_quality`](./mesh_quality.md), looks at. High-order solvers stop on such a cell. `check_curved_jacobian` decides the sign over the whole cell. `untangle_curved` moves nodes until the cells are proved valid ([design](./untangle_curved_plan.md)).

```python
import meshioplusplus as mp

checked, report = mp.check_curved_jacobian(mesh, return_report=True)
print(report["num_invalid"], "folded,", report["num_undecided"], "undecided")

mended, report = mp.untangle_curved(mesh, return_report=True)
print(report["num_invalid_before"], "->", report["num_invalid_after"])
```

**Cells.** Triangles, quads, tetrahedra, hexahedra and wedges of orders 1 to 4: the linear types, `triangle6`, `quad8`, `quad9`, `tetra10`, `hexahedron20`, `hexahedron27`, `wedge15`, `wedge18`, the fixed types of orders 3 and 4 such as `tetra20` and `hexahedron64`, and the `VTK_LAGRANGE_*` and `VTK_BEZIER_*` cells. Pyramids, polyhedra, higher orders and curves are skipped and counted.

## `check_curved_jacobian`

The determinant is a polynomial. Its Bernstein coefficients bound it from both sides, and those at the corners are its values there. A cell whose coefficients are all positive is valid everywhere; one with a point where the determinant is not positive is folded; in between, the cell is split in two and each part judged again (A. Johnen, J.-F. Remacle and C. Geuzaine, *J. Comput. Phys.* 233, 2013). The round-off of the change of basis is estimated, and a sign within it is left undecided.

A surface cell's determinant is taken against the normal of the cell with straight sides, or against +z in a 2-D mesh.

| cell data | |
| --- | --- |
| `curved:bound` | the proved lower bound of the determinant |
| `curved:sampled` | the least determinant met |
| `curved:scaled` | the bound over the largest coefficient: 1 for a cell whose determinant is constant |
| `curved:status` | 1 valid, 0 undecided, -1 folded, -2 not checked |

| option | default | |
| --- | --- | --- |
| `attach` | `True` | attach the four `curved:*` cell data |
| `tighten` | `False` | close the gap between the two bounds of valid cells to a hundredth, instead of stopping at the proof |
| `max_parts` | `4096` | parts a cell may be split into before it is left undecided |

| field | |
| --- | --- |
| `num_checked` | cells checked |
| `num_valid` | cells proved valid |
| `num_invalid` | cells proved folded |
| `num_undecided` | cells neither proved |
| `num_skipped` | surface and volume cells of a type or order not covered |
| `worst_cell` | the cell with the least `curved:scaled`, from 0, or -1 |
| `min_bound` | the least proved lower bound of a determinant |
| `min_sampled` | the least determinant found at a point |
| `min_scaled` | the least bound over its cell's largest determinant |
| `warnings` | what the call has to say, as text |

## `untangle_curved`

Each node moves to lower an energy of the cells around it: a log barrier on every Bernstein coefficient, which grows without bound as one nears a floor, and a term that draws the determinant towards that of the cell with straight sides. The floor starts below the worst coefficient and rises with it (T. Toulorge, C. Geuzaine, J.-F. Remacle and J. Lambrechts, *J. Comput. Phys.* 254, 2013). Nodes on edges, on faces and inside cells move first; then, with `move_corners`, the inner corners too. Only nodes within `rings` cells of one that falls short move.

The nodes are coloured so that no two of a colour share a cell, and each colour is swept in parallel. The result is the same for any number of threads and any backend.

`fix_boundary` keeps the points on the boundary, so the geometry stays. `frozen` keeps more: one entry per point.

| option | default | |
| --- | --- | --- |
| `fix_boundary` | `True` | keep the points on the mesh's boundary |
| `frozen` | `none` | more points to keep: one entry per point, nonzero keeps it |
| `move_corners` | `True` | move inner corners too, once the other nodes have settled |
| `target` | `0.1` | the least Bernstein coefficient to reach, as a part of the straight cell's determinant; in [0, 1) |
| `max_iterations` | `100` | sweeps at most for each of the two rounds |
| `rings` | `1` | rings of cells around one short of the target whose nodes move |

| field | |
| --- | --- |
| `num_checked` | cells checked |
| `num_skipped` | cells not covered, left alone |
| `num_invalid_before` | cells not proved valid, before |
| `num_invalid_after` | cells not proved valid, after |
| `num_moved` | points moved |
| `iterations` | sweeps run |
| `min_scaled_before` | the least `curved:scaled`, before |
| `min_scaled_after` | the least `curved:scaled`, after |
| `max_displacement` | the farthest a point moved |
| `warnings` | what the call has to say, as text |

![Quadratic triangles with 44 folded before and none after untangle_curved](/images/curved_untangle_curved_bar.png)

## Where else it runs

- [`mesh_cad_surface`](./mesh_cad.md) with `order` 2 or 3 and `untangle` moves the nodes of folded elements over their CAD face by the same barrier, and meshes smaller where that does not do.
- [`boundary_layer`](./boundary_layer.md#curved-surfaces) grows quadratic layers from a quadratic surface, checked and mended here.

## Checks

`tetra10`, `hexahedron20`, `hexahedron27` and `wedge18` boxes with their inner nodes thrown about come out with every cell proved valid and the skin untouched, to the same bits for any number of threads (`tests/cpp/test_untangle_curved.cpp`, `tests/python/test_untangle_curved.py`). A bar of 324 quadratic tetrahedra with 266 folded is mended in 8 sweeps.

The notebook [`107_curved_swept_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/107_curved_swept_meshes.ipynb) draws it.

## Bindings

| surface | entry |
| --- | --- |
| Python | `meshioplusplus.check_curved_jacobian(mesh, *, attach=True, tighten=False, max_parts=4096, return_report=False)`; `meshioplusplus.untangle_curved(mesh, *, fix_boundary=True, frozen=None, move_corners=True, target=0.1, max_iterations=100, rings=1, return_report=False)`; no numpy twin |
| C++ | `check_curved_jacobian(const Mesh&, const CheckCurvedJacobianOptions&)` → `CheckCurvedJacobianResult`; `untangle_curved(const Mesh&, const UntangleCurvedOptions&)` → `UntangleCurvedResult` (`operations/untangle_curved.hpp`) |
| C | `mio_check_curved_jacobian(mesh, opts, report)` with `mio_check_curved_jacobian_opts` (48 bytes) and `mio_check_curved_jacobian_report` (112 bytes); `mio_untangle_curved(mesh, opts, report)` with `mio_untangle_curved_opts` (80 bytes) and `mio_untangle_curved_report` (112 bytes); `mio_<op>_opts_init` sets the defaults and `mio_<op>_warnings` reads the warnings |
| Fortran | `mesh%check_curved_jacobian(attach, tighten, max_parts, report, stat, errmsg)`; `mesh%untangle_curved(fix_boundary, frozen, move_corners, target, max_iterations, rings, report, stat, errmsg)` |
| Julia | `check_curved_jacobian(mesh; attach, tighten, max_parts)`; `untangle_curved(mesh; fix_boundary, frozen, move_corners, target, max_iterations, rings)` |
| R | `mio_check_curved_jacobian(mesh, attach, tighten, max_parts)`; `mio_untangle_curved(mesh, fix_boundary, frozen, move_corners, target, max_iterations, rings)` |
| Octave / MATLAB | `mio.check_curved_jacobian(mesh, 'option', value, ...)`; `mio.untangle_curved(mesh, 'option', value, ...)` |
| Rust | `ops::check_curved_jacobian(&mesh, &ops::CheckCurvedJacobianOptions { .. })`; `ops::untangle_curved(&mesh, &ops::UntangleCurvedOptions { .. })` |
| WASM | `checkCurvedJacobian(mesh, {attach, tighten, maxParts})`; `untangleCurved(mesh, {fixBoundary, frozen, moveCorners, target, maxIterations, rings})` |
| CLI | `check-curved-jacobian INFILE OUTFILE [--no-attach] [--tighten] [--max-parts N] [--json]`; `untangle-curved INFILE OUTFILE [--no-fix-boundary] [--frozen NAME] [--no-move-corners] [--target X] [--max-iterations N] [--rings N] [--json]`, both CLIs |
| MCP | `check_curved_jacobian(input_path, output_path, attach, tighten, max_parts)`; `untangle_curved(input_path, output_path, fix_boundary, frozen_data, move_corners, target, max_iterations, rings)` |
| Pipeline | `CheckCurvedJacobian` with `Attach`, `Tighten`, `MaxParts`; `UntangleCurved` with `FixBoundary`, `MoveCorners`, `Target`, `MaxIterations`, `Rings` |

In the CLIs `frozen` names a point array whose nonzero entries are kept; MCP calls it `frozen_data`, and the pipeline step does not take it. In WebAssembly it is a list of 0-based point ids.

## Limitations

- A folded boundary cannot be mended with the boundary fixed. Turning `fix_boundary` off moves its points in space, off the geometry they lie on.
- The nodes of an interface between two materials move like any other inner node; freeze them to keep it.
- Pyramids are not covered: their Jacobian is not a polynomial.
- Bézier cells with weights are judged as if the weights were 1.
