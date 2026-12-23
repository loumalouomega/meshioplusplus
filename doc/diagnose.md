# Diagnose

`diagnose(mesh)` says what is wrong with a mesh, in one report: the defects of its surface, the defects of its volume cells, its quality, and a verdict on whether meshio++ can repair it. It changes nothing. Call it before a [`repair`](./repair.md) to see what there is to do, and after it to check that it was done.

```python
import meshioplusplus as mio

report = mio.diagnose(mio.read("scan.stl"))
report["verdict"]                          # "repairable"
report["surface"]["num_boundary_edges"]    # 42
report["surface"]["num_boundary_loops"]    # 3
report["examples"]["boundary_edges"][:2]   # [[17, 18], [17, 121]]
```

```sh
meshioplusplus diagnose scan.stl           # exit status 0 clean, 1 not, 2 could not examine
meshioplusplus diagnose scan.stl --json
```

![A sphere with two holes, red, and a patch of triangles that face the other way, orange; beside it the same sphere after clean and repair](/images/repair_diagnose.png)

## The verdict

| Verdict | Meaning |
|---|---|
| `clean` | no defect was found |
| `repairable` | defects were found, and a meshio++ operation fixes each kind |
| `defective` | at least one kind has no operation that fixes it yet |

Unreferenced points, duplicate points, needles and caps are reported but are not defects by themselves, so a CAD export with slivers can still be clean. Duplicate points that keep cells apart leave open edges, and those count; the ones [`repair`](./repair.md) makes where it parts two bodies that touch in a point are wanted. A border is a defect: a surface that is meant to be open is never `clean`, and `--fail-on` (below) is the gate for it. A check that did not run counts for nothing and is listed in `skipped`.

## The surface section

`report["surface"]` covers the 2-D cells, `None` when there are none. They are examined as they are stored: nothing is welded, quads and polygons are not triangulated, and higher-order cells count by their corners, with a warning. An STL file is a set of loose triangles and is reported as one, with duplicate points and every edge open; [`clean(mesh, weld=True)`](./clean.md) first gives the report of the welded surface.

| Key | What it counts | Mended by |
|---|---|---|
| `num_unreferenced_points` | points no cell uses | not a defect; [`clean`](./clean.md) |
| `num_duplicate_points` | points within the tolerance of an earlier one | not a defect by itself; `clean(weld=True)` |
| `num_degenerate_cells` | cells that name a point twice | `clean` |
| `num_zero_area_cells` | the other cells no thicker than the tolerance | `clean(degenerate_area=...)`, `remove_degenerate_faces` |
| `num_needles` | triangles whose shortest edge is below `needle_ratio` times their longest | not a defect; [`remove_degenerate_faces`](./remove_degenerate_faces.md) |
| `num_caps` | triangles that are no needle and have an angle above `cap_angle` | not a defect; `remove_degenerate_faces` |
| `num_duplicate_cells` | cells on the points of an earlier cell of their block | `clean` |
| `num_boundary_edges`, `num_boundary_loops` | edges of one cell, and the closed walks they form | [`fill_holes`](./fill_holes.md), `repair`; [`stitch`](./stitch.md) where two borders meet |
| `num_non_manifold_edges` | edges of three or more cells | [`split_non_manifold`](./split_non_manifold.md); `clean` where duplicate cells cause them |
| `num_non_manifold_vertices` | points whose cells form more than one fan | `split_non_manifold`, `repair` |
| `num_inconsistent_edges` | edges both cells walk the same way, so that one of them is turned | `repair` |
| `num_unorientable_components` | components no turning makes consistent, such as a Möbius strip | nothing |
| `num_inside_out_components` | closed components that face the wrong way | [`repair(orient="outward")`](./repair.md) |
| `num_self_intersecting_pairs` | pairs of cells that meet beyond the corners they share, `None` when not checked | [`resolve_self_intersections`](./resolve_self_intersections.md) |
| `num_t_junctions` | points inside an edge of a cell that does not use them | `stitch` |

The rest describes the surface: `num_points`, `num_cells`, `num_edges`, `num_components` (cells joined over edges of two cells), `component_sizes` and `boundary_loop_lengths` (largest first), `euler_characteristic` (points used, minus edges, plus cells), `genus` (summed over the components, `None` unless all are closed, manifold and orientable), `is_manifold`, `is_oriented`, `is_watertight` (every edge has two cells that walk it in opposite directions) and `signed_volume` (of the closed, consistently wound components together, `None` without one).

A closed component should face outward, unless it lies inside an odd number of others: then it is the wall of a cavity and should face inward. `num_inside_out_components` takes that into account, so a hollow body with its cavity facing inward is clean. The depth of a component is found by the winding number of the others at its extreme points, in close to linear time.

![A hollow sphere cut open, both borders red; two spheres that pass through each other, the triangles that meet in purple](/images/repair_diagnose_inside.png)

## The volume section

`report["volume"]` covers the 3-D cells, `None` when there are none.

| Key | What it counts | Mended by |
|---|---|---|
| `num_inverted_cells` | per cell type, cells of negative volume; for a polyhedron, whose winding is free, those whose faces do not close | [`fix_cell_orientation`](./fix_cell_orientation.md) turns a mirrored cell; [`untangle`](./untangle.md) moves the points of others |
| `num_tangled_cells` | cells whose corners disagree about the sign | nothing certain; `untangle` may |
| `num_zero_volume_cells` | cells no thicker than the tolerance | `clean(degenerate_area=...)` |
| `num_non_conforming_faces` | faces of three or more cells, and pairs of faces that overlap without matching | nothing yet |
| `num_unwelded_faces` | pairs of faces on coincident points with different ids | `clean(weld=True)` |
| `num_hanging_nodes` | points on a face of a cell that does not use them | nothing yet |
| `min_scaled_jacobian` | per cell type, the least [scaled Jacobian](./mesh_quality.md) of a corner; `None` for a polyhedron | |

A mirrored cell and a tangled one both have corners of negative sign. The first has nothing else, so renumbering its nodes mends it; the second needs its points moved. The four corners of a tetrahedron always agree, so a tetrahedron is never tangled.

The faces are compared by [`check_conformity`](./check_conformity.md), the self-intersections by [`find_intersections`](./find_intersections.md) and the `quality` section is [`compute_quality`](./mesh_quality.md)'s summary, so each count is the one those operations give. A value that is not a number, such as the mean of a metric no cell has, is `None`.

## Options

| Option | Default | Meaning |
|---|---|---|
| `tolerance` | `1e-9` | the length below which two things coincide: points no farther apart are duplicates, a cell no thicker has zero area or volume, a point no farther from an edge or face lies on it |
| `relative` | `True` | `tolerance` is a fraction of the diagonal of the box of the points that cells use; `False` makes it a length |
| `check_intersections` | `True` | count self-intersections, exactly and without a tolerance; by far the most expensive check |
| `quality` | `True` | add the quality summary |
| `needle_ratio` | `0.01` | see `num_needles` |
| `cap_angle` | `177` | in degrees, see `num_caps` |
| `max_listed` | `100` | entries kept in each list; the counts cover everything |

## The rest of the report

- `examples` holds the ids of the first `max_listed` offenders of each kind, always under every key: `unreferenced_points`, `duplicate_points`, `degenerate_cells`, `zero_area_cells`, `needles`, `caps`, `duplicate_cells`, `boundary_edges`, `non_manifold_edges`, `non_manifold_vertices`, `inconsistent_edges`, `unorientable_components`, `inside_out_components`, `self_intersecting_pairs`, `t_junctions`, `inverted_cells`, `tangled_cells`, `zero_volume_cells`, `hanging_nodes`. Cells are given by their global id (block after block), a component by its first cell, an edge by its two points and a pair by its two cells.
- `skipped` lists the checks that did not run and the blocks whose cell type cannot be examined, as `{"what", "reason"}`.
- `warnings` holds what qualifies the result.

## As a gate

Without `--fail-on` the command exits 1 unless the verdict is `clean`. `--fail-on KEY[,KEY...]` narrows the gate to the counts it names, whatever the verdict; needles and caps can be named too. An unknown key, or one whose check was turned off, is an error (exit status 2).

```sh
# An open sheet: its border is wanted, anything else is not.
meshioplusplus diagnose sheet.stl --fail-on num_non_manifold_edges,num_inconsistent_edges,num_self_intersecting_pairs
```

The `Diagnose` [pipeline](./pipeline.md) step is the same gate: it stops the pipeline unless the verdict is `clean`, or the counts in `FailOn` are zero, and with `Require` false only reports. Its counters are `Verdict` (0 clean, 1 repairable, 2 defective) and `NumFailed`.

## Limits

- The verdict names what an operation is for, not what it will do on this mesh: `fill_holes` leaves a hole above its size limits open, `resolve_self_intersections` leaves pairs it cannot place, and `clean` drops a cell only below its own measure, 1e-14 unless `degenerate_area` says otherwise. [`repair_ladder`](./repair.md#the-repair-ladder) runs the operations in order and gives this report before and after.
- `repair` by default turns every closed component outward, a cavity's wall included; with `orient="outward"` it turns the cavity's wall inward, as this report wants it.
- Contact counts as intersection: a point of one cell on the inside of another is a self-intersecting pair, so a T-junction in a flat surface is usually reported as both.
- T-junctions are only looked for on a surface that has an open edge; the edge a point sits on without being used is open by definition.
- Pairs of overlapping *components* that do not nest are not told apart from separate bodies, except by the self-intersections between them.

## Where it is

| Where | Name |
|---|---|
| Python | `meshioplusplus.diagnose(mesh, *, ...)`, C++ core only |
| CLI | `diagnose INFILE [--tolerance T [--absolute]] [--no-intersections] [--no-quality] [--needle-ratio R] [--cap-angle DEG] [--max-listed N] [--fail-on KEY[,KEY...]] [--json]`, in both command lines, which print the same bytes |
| Pipeline | the `Diagnose` step |
| MCP | the `diagnose` tool |
| C++ | `diagnose`, `diagnose_report_json`, `diagnose_summary`, `diagnose_failures` in `meshioplusplus/operations/diagnose.hpp` |
| C | `mio_diagnose`, `mio_diagnose_report_json` ([C API](c_api.md)) |
| Fortran, Julia, R, Octave / MATLAB, Rust | the verdict with the report as JSON text ([Fortran](fortran.md), [Julia](julia.md), [R](r.md), [Octave](octave.md), [Rust](rust.md)) |
| WASM | `diagnose(mesh, options)`, the report as an object ([WASM](wasm.md)) |

The ids in the report are 0-based in every language.

## How it works

The edges and the fans of cells around each point are found by sorting, not hashing, and the components by union-find, so the report is the same on every mesh backend, parallel backend and thread count. The predicates are exact ([Shewchuk's](./find_intersections.md)); the winding number is the fast one of Barill, Dickson, Schmidt, Levin and Jacobson (*Fast Winding Numbers for Soups and Clouds*, 2018). Time grows close to linearly with the number of cells.
