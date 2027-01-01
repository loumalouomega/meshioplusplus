# Mending quad connectivity — `clean_quads`

`clean_quads` removes the faults of a quadrilateral surface that [smoothing](./smooth.md) cannot, because they lie in how the quads meet and not in where the points are. Quads recombined from triangles ([`mesh_cad_surface`](./mesh_cad.md) with `quads`) or taken from an isosurface have them.

```python
import meshioplusplus as mp

cleaned, report = mp.clean_quads(quads, return_report=True)
print(report["num_irregular_before"], "->", report["num_irregular_after"])
smooth = mp.smooth(cleaned)
```

## The moves

| move | when |
| --- | --- |
| doublet | Two quads share two edges, so their common point has a flat corner in one of them. They become one quad. |
| flat corner | A quad has a boundary corner opened past `flat_corner_angle`. It is folded away along the diagonal from that corner, when the quads around have better corners afterwards. |
| collapse | A quad is folded away along a diagonal, its two ends becoming one point. |
| open | The reverse: a point is drawn apart into two, with a new quad between. |
| swap | The edge between two quads turns to another diagonal of the hexagon they fill. |

The last three are made only when they strictly lower `sum (v - v*)^2` over the points they touch, where `v` is the number of quads at a point and `v*` the ideal one: four inside, and on a boundary or a crease one per right angle of each side. No move turns a quad over, leaves a corner worse than the worst before (or than `min_quality`, when they were better), or leaves two quads sharing two edges.

**What is held.** The boundary, creases sharper than `feature_angle`, edges between cells of different cell regions, edges named by a side region or by a `line` cell, edges next to cells that are not quads, and the points of point regions stay as they are.

![A quad grid with doublets before and after clean_quads](/images/curved_clean_quads_doublets.png)

## Options

| option | default | |
| --- | --- | --- |
| `doublets` | `True` | merge pairs of quads that share two edges |
| `flat_corners` | `True` | fold away quads with a flat boundary corner |
| `valence` | `True` | collapse, open and swap to lower the valence defect |
| `feature_angle` | `30` | the dihedral angle, in degrees, above which an edge is a crease |
| `flat_corner_angle` | `165` | a boundary corner of at least this many degrees is flat |
| `min_quality` | `0.2` | the least corner scaled Jacobian a move may leave, or the worst there before; in [0, 1) |
| `max_iterations` | `20` | passes at most |

## Report

| field | |
| --- | --- |
| `num_doublets` | doublets merged |
| `num_flat_corners` | quads folded away for a flat corner |
| `num_collapsed` | quads collapsed |
| `num_opened` | points drawn apart |
| `num_swapped` | edges swapped |
| `num_doublets_left` | doublets still there |
| `num_irregular_before` | points with another number of quads than the ideal, before |
| `num_irregular_after` | and after |
| `defect_before` | the sum of the squared differences, before |
| `defect_after` | and after |
| `iterations` | passes made |
| `min_quality_before` | the least corner scaled Jacobian of a quad, before |
| `min_quality_after` | and after |
| `warnings` | what the call has to say, as text |

Quads keep the block, the data and the regions of the quad they come from, and a new one takes those of a neighbour. A joined pair of points lies midway, or at the held one. Points no longer used are removed. The operation is serial and deterministic.

## Checks

On four CAD models meshed by `mesh_cad_surface` and recombined into quads (linkrods, screw, as1-oc-214 and 11752 of the [CAD corpus](./benchmarks.md#cad-corpus)), no doublet and no inner point with two quads is left, the least quality does not fall, and the sum the last three moves lower drops from 4,734 to 2,777 on linkrods and from 16,439 to 14,398 on 11752. The recombination makes no doublets itself; a grid with 14 quads split into doublets gets its regular connectivity back (`tests/cpp/test_clean_quads.cpp`).

The notebook [`107_curved_swept_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/107_curved_swept_meshes.ipynb) draws it.

## Bindings

| surface | entry |
| --- | --- |
| Python | `meshioplusplus.clean_quads(mesh, *, doublets=True, flat_corners=True, valence=True, feature_angle=30, flat_corner_angle=165, min_quality=0.2, max_iterations=20, return_report=False)`; no numpy twin |
| C++ | `clean_quads(const Mesh&, const CleanQuadsOptions&)` → `CleanQuadsResult` (`operations/clean_quads.hpp`) |
| C | `mio_clean_quads(mesh, opts, report)` with `mio_clean_quads_opts` (80 bytes) and `mio_clean_quads_report` (144 bytes); `mio_<op>_opts_init` sets the defaults and `mio_<op>_warnings` reads the warnings |
| Fortran | `mesh%clean_quads(doublets, flat_corners, valence, feature_angle, flat_corner_angle, min_quality, max_iterations, report, stat, errmsg)` |
| Julia | `clean_quads(mesh; doublets, flat_corners, valence, feature_angle, flat_corner_angle, min_quality, max_iterations)` |
| R | `mio_clean_quads(mesh, doublets, flat_corners, valence, feature_angle, flat_corner_angle, min_quality, max_iterations)` |
| Octave / MATLAB | `mio.clean_quads(mesh, 'option', value, ...)` |
| Rust | `ops::clean_quads(&mesh, &ops::CleanQuadsOptions { .. })` |
| WASM | `cleanQuads(mesh, {doublets, flatCorners, valence, featureAngle, flatCornerAngle, minQuality, maxIterations})` |
| CLI | `clean-quads INFILE OUTFILE [--no-doublets] [--no-flat-corners] [--no-valence] [--feature-angle X] [--flat-corner-angle X] [--min-quality X] [--max-iterations N] [--json]`, both CLIs |
| MCP | `clean_quads(input_path, output_path, doublets, flat_corners, valence, feature_angle, flat_corner_angle, min_quality, max_iterations)` |
| Pipeline | `CleanQuads` with `Doublets`, `FlatCorners`, `Valence`, `FeatureAngle`, `FlatCornerAngle`, `MinQuality`, `MaxIterations` |

## Limitations

- Local moves only. They clear clusters, but cannot carry a single irregular point across the surface to cancel another; [`remesh_quads`](./remesh_quads.md) makes a new, field-aligned mesh.
- Linear quads. Triangles in the mesh are kept, and hold what they touch.
- A joined point lies on the chord between two surface points; [`project_to_cad`](./project_to_cad.md) or [`shrinkwrap`](./shrinkwrap.md) brings it back.
