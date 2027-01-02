# Sweeping along a rail and through sections — `sweep_path` and `loft`

`sweep_path` carries a profile along a curved line, the way a pipe, a cable or a tendon follows its axis. `loft` joins two or more sections of the same connectivity, the way a duct changes shape or a blade its chord. Both take the profiles [`extrude`](./extrude.md) takes and give the cells it gives: `triangle` and `quad` cells sweep into `wedge` and `hexahedron` cells, or, when the mesh has none, `line` cells into `quad` cells.

```python
import numpy as np
import meshioplusplus as mp

t = np.linspace(0, np.pi, 41)
rail = np.column_stack([3 * np.cos(t), 3 * np.sin(t), t])
pipe, report = mp.sweep_path(mp.annulus(0.4, 0.5, ntheta=24, nr=2), rail, return_report=True)

duct = mp.loft([square, circle, square_again], subdivisions_per_span=8)
```

## `sweep_path`

The rail is an `n x 3` array of points, or a mesh with one chain of `line` cells, such as a branch of `extract_skeleton`. The profile's `x` and `y` run along the frame's normal and binormal and its `z` along the tangent, so a profile drawn about the origin in the xy plane rides on the rail. With `in_place` the profile already stands at the rail's first point, and is carried rigidly from there.

**Frames that do not twist.** Each station's frame is the one before turned by the smallest rotation that takes one tangent to the next (discrete parallel transport: R. L. Bishop, *Amer. Math. Monthly* 82, 1975; A. J. Hanson and H. Ma, Indiana University TR425, 1995). A Frenet frame is undefined on a straight piece and flips at an inflection; this one passes through both unchanged. At a corner of a polyline the tangent bisects its two segments. With `smooth_rail` the rail is the cubic spline through the points, and the tangent its own.

**Closed rails.** With `closed` the rail returns to its start. The frame comes back turned by an angle, the `holonomy`, which is taken out evenly along the length, so the last level is the first and the ends weld.

`twist` turns the profile about the rail and `scale_start` to `scale_end` scale it, both linearly in arc length. `subdivisions` adds levels inside every segment of the rail.

| option | default | |
| --- | --- | --- |
| `smooth_rail` | `False` | run the cubic spline through the rail's points instead of the polyline |
| `subdivisions` | `0` | levels added inside every rail segment |
| `scale_start` | `1` | the profile's scale at the rail's start |
| `scale_end` | `1` | the profile's scale at the rail's end |
| `twist` | `0` | the profile's turn about the rail from start to end, in degrees |
| `closed` | `False` | join the rail's end to its start |
| `cap_ends` | `True` | close the ends of a swept closed loop of lines with triangles |
| `up` | `(0, 0, 0)` | the direction the profile's x axis starts out nearest to; zero picks an axis |
| `in_place` | `False` | the profile already stands at the rail's first point |
| `allow_folded` | `False` | return folded cells, counted, instead of refusing them |
| `record_layers` | `False` | attach `sweep_path:layer` cell data |
| `max_cells` | `20000000` | refuse more profile cells times layers; 0 or less has no limit |

![A pipe of wedges and hexahedra swept along a trefoil, coloured by layer](/images/curved_sweep_trefoil.png)

## `loft`

Point `i` of every section is the same material point, and the cells must be the same. Each point runs along a curve through its places: straight lines (`linear`), a Catmull-Rom curve (`catmull-rom`, C1) or a cubic spline (`bspline`, C2). The curve's parameter is the sections' mean distance apart. Sections that are single closed loops of lines need only as many points: the start and the sense of each loop are turned to lie nearest the loop before it. Floating-point point data that every section has is interpolated along with the points; other data comes from the first section.

| option | default | |
| --- | --- | --- |
| `subdivisions_per_span` | `4` | layers between two consecutive sections |
| `interpolation` | `"catmull-rom"` | the curve through each node's places: "linear", "catmull-rom" or "bspline" |
| `closed` | `False` | join the last section to the first |
| `cap_ends` | `True` | close the ends of a swept closed loop of lines with triangles |
| `allow_folded` | `False` | return folded cells, counted, instead of refusing them |
| `record_layers` | `False` | attach `loft:layer` cell data |
| `max_cells` | `20000000` | refuse more section cells times layers; 0 or less has no limit |

![A loft through four sections, from a square to a circle along a bend](/images/curved_loft_duct.png)

## Output

Cells come layer by layer, with the point, cell and field data and the regions of the profile carried as `extrude` carries them, and side regions `bottom`, `top` and `side`; a closed sweep has only `side`. An open sweep of a closed loop of lines (a tube) is closed at both ends by triangles, in the cell regions `bottom` and `top`, unless `cap_ends` is off.

A profile wider than the rail's radius of curvature sweeps through itself. A cell with a corner whose Jacobian is not positive is refused by its layer, or counted in `num_folded` with `allow_folded`.

The report of `sweep_path`; `loft` has the same but `holonomy`, and its `length` is the sections' summed mean distance:

| field | |
| --- | --- |
| `num_layers` | layers swept |
| `num_cells` | cells made |
| `num_hexahedra` | hexahedra |
| `num_wedges` | wedges |
| `num_quads` | quads, from a curve |
| `num_cap_triangles` | triangles closing the ends of a tube |
| `num_flipped` | profile cells turned to face the sweep |
| `num_folded` | cells with a corner that is not positive |
| `length` | the rail's length |
| `holonomy` | the turn, in degrees, a closed rail leaves, spread along it |
| `min_scaled_jacobian` | the least scaled Jacobian of a volume cell |
| `warnings` | what the call has to say, as text |

## Checks

A disk with a triangle core and rings of quads swept along a closed trefoil of 160 points gives 11,520 wedges and 7,680 hexahedra. [`check_conformity`](./check_conformity.md) finds no facet of more than two cells, every volume is positive, and a turn of 127.5 degrees is taken out. Along an S-bend in a plane, across its inflection, a point's distance to the plane is kept to 1e-12. `tests/cpp/test_sweep_path.cpp` holds a straight rail to `extrude` to 1e-12.

The notebook [`107_curved_swept_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/107_curved_swept_meshes.ipynb) draws it.

## Bindings

| surface | entry |
| --- | --- |
| Python | `meshioplusplus.sweep_path(mesh, rail, *, smooth_rail=False, subdivisions=0, scale_start=1, scale_end=1, twist=0, closed=False, cap_ends=True, up=(0, 0, 0), in_place=False, allow_folded=False, record_layers=False, max_cells=20000000, return_report=False)`; `meshioplusplus.loft(sections, *, subdivisions_per_span=4, interpolation="catmull-rom", closed=False, cap_ends=True, allow_folded=False, record_layers=False, max_cells=20000000, return_report=False)`; no numpy twin |
| C++ | `sweep_path(const Mesh&, const SweepPathOptions&)` → `SweepPathResult`; `loft(const std::vector<const Mesh*>&, const LoftOptions&)` → `SweepPathResult` (`operations/sweep_path.hpp`) |
| C | `mio_sweep_path(mesh, rail, opts, report)` with `mio_sweep_path_opts` (136 bytes) and `mio_sweep_path_report` (128 bytes); `mio_loft(sections, num_sections, opts, report)` with `mio_loft_opts` (72 bytes) and `mio_loft_report` (120 bytes); `mio_<op>_opts_init` sets the defaults and `mio_<op>_warnings` reads the warnings |
| Fortran | `mesh%sweep_path(rail, rail_points, smooth_rail, subdivisions, scale_start, scale_end, twist, closed, cap_ends, up, in_place, allow_folded, record_layers, max_cells, report, stat, errmsg)`; `mio_loft(sections, subdivisions_per_span, interpolation, closed, cap_ends, allow_folded, record_layers, max_cells, report, stat, errmsg)` |
| Julia | `sweep_path(mesh, rail; smooth_rail, subdivisions, scale_start, scale_end, twist, closed, cap_ends, up, in_place, allow_folded, record_layers, max_cells)`; `loft(sections; subdivisions_per_span, interpolation, closed, cap_ends, allow_folded, record_layers, max_cells)` |
| R | `mio_sweep_path(mesh, rail, smooth_rail, subdivisions, scale_start, scale_end, twist, closed, cap_ends, up, in_place, allow_folded, record_layers, max_cells)`; `mio_loft(sections, subdivisions_per_span, interpolation, closed, cap_ends, allow_folded, record_layers, max_cells)` |
| Octave / MATLAB | `mio.sweep_path(mesh, rail, 'option', value, ...)`; `mio.loft(sections, 'option', value, ...)` |
| Rust | `ops::sweep_path(&mesh, &ops::SweepPathOptions { .. })`; `ops::loft(&[&Mesh], &ops::LoftOptions { .. })` |
| WASM | `sweepPath(mesh, rail, {smoothRail, subdivisions, scaleStart, scaleEnd, twist, closed, capEnds, up, inPlace, allowFolded, recordLayers, maxCells})`; `loft(sections, {subdivisionsPerSpan, interpolation, closed, capEnds, allowFolded, recordLayers, maxCells})` |
| CLI | `sweep-path INFILE OUTFILE (--rail FILE \| --points "x,y,z;...") [--smooth-rail] [--subdivisions N] [--scale-start X] [--scale-end X] [--twist X] [--closed] [--no-cap-ends] [--up=x,y,z] [--in-place] [--allow-folded] [--record-layers] [--max-cells N] [--json]`; `loft IN1 IN2 ... OUTFILE [--subdivisions-per-span N] [--interpolation NAME] [--closed] [--no-cap-ends] [--allow-folded] [--record-layers] [--max-cells N] [--json]`, both CLIs |
| MCP | `sweep_path(input_path, output_path, rail_path, rail_points, smooth_rail, subdivisions, scale_start, scale_end, twist, closed, cap_ends, up, in_place, allow_folded, record_layers, max_cells)`; `loft(input_paths, output_path, subdivisions_per_span, interpolation, closed, cap_ends, allow_folded, record_layers, max_cells)` |
| Pipeline | `SweepPath` with `RailPoints`, `SmoothRail`, `Subdivisions`, `ScaleStart`, `ScaleEnd`, `Twist`, `Closed`, `CapEnds`, `Up`, `InPlace`, `AllowFolded`, `RecordLayers`, `MaxCells`; `loft` takes several meshes and has no step |

## Limitations

- Linear profiles only; [`convert_cells`](./convert_cells.md) linearizes a curved one.
- The folding check is per cell: two far parts of a rail that pass closer than the profile's width overlap without a report. [`find_intersections`](./find_intersections.md) on the skin finds that.
- `loft` needs sections of the same connectivity. It does not mesh between two that differ.
