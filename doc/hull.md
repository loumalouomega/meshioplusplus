# Convex hull and Delaunay triangulations

`convex_hull(points)`, `delaunay_2d(points)` and `delaunay_3d(points)` turn scattered points into geometry: a closed hull around a scan, the footprint of a part, a terrain triangulated from survey points, or a body of tetrahedra. They read only the points (a mesh's cells are ignored, but for the `line` cells `delaunay_2d` is asked to keep; an `(n, 2)` or `(n, 3)` array works too), and every decision is an exact geometric predicate (Shewchuk's `orient2d`, `orient3d`, `incircle` and `insphere`), so coplanar, collinear and cocircular points are handled without a tolerance and the result is the same on every platform.

```python
import meshioplusplus as mp

scan = mp.read("part_scan.xyz")
hull, report = mp.convex_hull(scan, return_report=True)    # closed triangle surface
report["volume"], report["area"], report["num_vertices"]

footprint = mp.convex_hull(scan, dimension=2)              # x, y outline: a line loop

survey = mp.read("survey.pcd")
terrain = mp.delaunay_2d(survey)                           # triangulated in x, y; z kept
mp.write("terrain.vtu", terrain)

coast = mp.delaunay_2d(survey, alpha=25.0, max_size=10.0)  # bays left open, then refined

body, report = mp.delaunay_3d(scan, alpha=0.05, return_report=True)
report["volume"], report["num_open_edges"]
```

## `convex_hull`

- **3-D** (quickhull, Barber, Dobkin and Huhdanpaa, ACM TOMS 22(4), 1996): a closed `triangle` surface wound outward. A point is outside a face only when `orient3d` says so exactly, and faces that turn out coplanar are merged into one convex facet and re-triangulated from its corners, so a point that lies on a facet or an edge is never a vertex: the hull of a 6 × 6 × 6 lattice has 8 vertices and 12 triangles.
- **2-D** (Andrew's monotone chain over `x, y` with exact `orient2d`): a counter-clockwise closed `line` loop through the strict corners.
- **Dimension.** `dimension=0` (the default) takes 2 for points with two coordinates and for 3-D points whose `z` are all equal, else 3. `dimension=2` on a 3-D cloud takes the outline of its `x, y` projection; the vertices keep their own `z`.
- **Output.** The hull's vertices alone, in ascending input order, with their point data gathered and `hull:point_id` (Int64) naming the input point each one is. Field data rides along; cell data and regions do not (the cells were ignored).
- **Refused by name:** fewer than three points, a non-finite coordinate, collinear points in 2-D, coplanar points in 3-D (naming `dimension=2`).

The report holds `dimension`, `num_vertices`, `num_facets` (triangles, or edges in 2-D), `area` (the enclosed area in 2-D, the surface area in 3-D), `volume` (3-D) and `perimeter` (2-D).

## `delaunay_2d`

The Delaunay triangulation of the points' `x, y` coordinates: no point lies strictly inside any triangle's circumcircle. It is the constrained triangulation of `detail/cdt2d` (Lawson flips over Hilbert-ordered insertion) with the convex hull's edges as its only constraints, and those are Delaunay edges, so the result is the Delaunay triangulation; among cocircular points (a grid) the choice is deterministic.

- **Output.** Every input point, in input order, with its coordinates (a terrain keeps its `z`) and point data, and one counter-clockwise `triangle` block covering the convex hull. Point ids match the input, so the triangulation can be laid over the original data.
- **Duplicates.** A point that coincides in `x, y` with an earlier one is left out of the triangles (`num_duplicates`); it stays in the point list.
- **Range.** The predicates stay exact while no product inside them overflows, so each coordinate must be zero or have a magnitude in [2⁻¹²⁸, 2¹²⁸] (rescale with [`transform`](./transform.md) first otherwise).
- **Refused by name:** fewer than three distinct points, collinear points, a non-finite or out-of-range coordinate.

The report holds `num_triangles`, `num_duplicates` and `num_boundary` (the points on the hull's boundary, its corners and the points on its edges): `num_triangles = 2 n − num_boundary − 2` for `n` distinct points.

The triangulation covers the convex hull: a concave footprint or a hole in the survey is bridged by long, thin triangles. The options below deal with that.

![The same points triangulated plainly, with a line kept as edges, and with a size and an angle bound, coloured by least angle](/images/generators_delaunay_2d.png)

### Options

They act in this order. With none of them the output is byte for byte what it was before they existed.

1. **`constraints=True`** recovers the mesh's `line` cells as edges, in pieces where a point lies on one, and gives them back as a `line` block (`num_constraint_edges`). Two that cross are refused by name. The triangles on both sides stay: a constraint is an edge, not an outline. To mesh an outline alone use [`triangulate_polygon_2d`](./mesh_cad.md).
2. **`alpha`** keeps the triangles whose circumradius is at most this (the alpha complex's triangles, [Edelsbrunner and Mücke 1994](./references.md#edelsbrunner-and-mucke-1994)), so a cloud gives a footprint with bays and holes (`num_trimmed`; a point left in no triangle counts in `num_unused`). An `alpha` that keeps nothing is refused. A few times the point spacing is a good start.
3. **`min_angle`** (degrees) and **`max_size`** (edge length) refine what is left, by Ruppert's algorithm: points go in at the circumcentres of bad triangles and at the middles of edges they would encroach on. New points follow the input's, with `z` and point data interpolated. A triangle that misses the target because two input edges meet at a small angle there counts in `num_forced`; one that misses it because `max_points` ran out counts in `num_unresolved`, with a warning.

Refining 20 000 uniform points of the unit square, one core:

| `min_angle` | points added | triangles | least angle | time |
| --- | --- | --- | --- | --- |
| 20 | 17 098 | 73 121 | 20.0° | 0.5 s |
| 25 | 31 588 | 101 909 | 25.0° | 0.7 s |
| 30 | 68 055 | 174 559 | 30.0° | 1.5 s |
| 33 | 201 545 | 440 949 | 33.0° | 3.0 s |

Past about 30° the algorithm is not proven to end; `max_points` (1 000 000) stops it.

## `delaunay_3d`

The Delaunay tetrahedra of the points: no point lies strictly inside any tetrahedron's circumsphere. Points go in one at a time ([Bowyer 1981](./references.md#bowyer-1981), [Watson 1981](./references.md#watson-1981)) along a Hilbert curve in rounds of growing size ([Amenta, Choi and Rote 2003](./references.md#amenta-et-al-2003)), with exact `orient3d` and `insphere`.

- **Output.** Every input point, in input order, with its point data, and one positively oriented `tetra` block covering the convex hull.
- **Cospherical points** are cut by a rule on the coordinates alone (Devillers and Teillaud's symbolic perturbation), so the tetrahedra are the same whatever the order of the points, and none is flat. A 40 × 40 × 40 lattice, where every cell's eight corners are cospherical, gives 355 914 tetrahedra whose volumes add up to 59 319 exactly. Such points are slower than scattered ones, since a rounded determinant cannot decide a tie. `insphere` first asks whether the five points are corners of one box, then computes the determinant in twice the precision, and only then exactly. That takes a 100 × 100 × 100 lattice from 18.5 s to 10.5 s with a spacing of 1, and from 32 s to 14.7 s with one of 0.1, where the exact stage had been 55% and 70% of the time.
- **`alpha`** keeps the tetrahedra whose circumradius is at most this, so a cloud gives a body instead of its hull. On 27 373 points filling a hollow ball, the hull has volume 4.09 and `alpha=0.1` gives 3.43 with the cavity open (the ball's own is 3.67). The boundary of what is kept is not always a closed surface: `num_open_edges` and `num_non_manifold_edges` count where it is not.
- **Duplicates** and **range** as for `delaunay_2d`. Fewer than four points, or points all in one plane, are refused by name.

The report holds `num_tetrahedra`, `num_duplicates`, `num_trimmed`, `num_unused`, `num_hull_facets`, `num_boundary_facets`, `num_open_edges`, `num_non_manifold_edges`, `volume` and `warnings`.

These are the tetrahedra of the *points*. Delaunay tetrahedra say nothing about a surface, and a cloud's own have slivers: to fill a closed surface use [`tetrahedralize`](./tetrahedralize.md), and to raise the worst angles [`optimize_volume`](./optimize_volume.md).

![Delaunay tetrahedra of points in a torus: the hull on the left, the torus with alpha=0.12 on the right](/images/generators_delaunay_3d.png)

## Speed

All three are sequential. On one core: a million normally distributed points give their hull in about 0.2 s, 200 000 points all on a sphere (every one a vertex) in about 2 s, 200 000 uniform points their planar triangulation in about 0.5 s, 100 000 uniform points their 671 777 Delaunay tetrahedra in 1.2 s, and a million in 10.6 s.

There is no numpy twin (the [`geodesic_distance`](./geodesic.md) precedent): floating-point numpy cannot reproduce exact predicates on degenerate input, which is exactly where a twin would disagree. The Python functions raise `NotImplementedError` without the compiled core.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `convex_hull(points, *, dimension=0, return_report=False)`, `delaunay_2d(points, *, max_size=0, min_angle=0, alpha=0, constraints=False, max_points=1000000, return_report=False)`, `delaunay_3d(points, *, alpha=0, return_report=False)` |
| Pipeline | `{"Op": "ConvexHull", "Dimension": 0}` (counters `Dimension`, `NumVertices`, `NumFacets`, `Area`, `Volume`); `{"Op": "Delaunay2D", "MaxSize": 0.1}` (keys `MaxSize`, `MinAngle`, `Alpha`, `Constraints`, `MaxPoints`); `{"Op": "Delaunay3D", "Alpha": 0.05}` |
| Both CLIs | `meshioplusplus hull IN OUT [--dimension 0\|2\|3] [--json]`, `meshioplusplus delaunay IN OUT [--max-size H] [--min-angle A] [--alpha R] [--constraints] [--max-points N] [--json]`, `meshioplusplus delaunay-3d IN OUT [--alpha R] [--json]` |
| C | `mio_mesh* h = mio_convex_hull(mesh, 0, &report);` (`mio_hull_report`), `mio_mesh* t = mio_delaunay_2d(mesh, &num_triangles, &num_duplicates, &num_boundary);`, `mio_delaunay_2d_ex(mesh, &opts, &report)`, `mio_delaunay_3d(mesh, alpha, &report)` |
| Fortran | `h = m%convex_hull(dimension=0, num_vertices=nv, volume=v, stat=ierr)`, `t = m%delaunay_2d(num_triangles=nt, max_size=0.1d0, stat=ierr)`, `t = m%delaunay_3d(alpha=0.05d0, report=rep, stat=ierr)` |
| Julia | `convex_hull(mesh; dimension=0)`, `delaunay_2d(mesh; max_size=0, …)`, `delaunay_3d(mesh; alpha=0)`; named tuples with `mesh` and the counts |
| R | `mio_convex_hull(mesh, dimension = 0)`, `mio_delaunay_2d(mesh, max_size = 0, …)`, `mio_delaunay_3d(mesh, alpha = 0)`; lists with `mesh` and the counts |
| Octave / MATLAB | `mio.convex_hull(mesh)`, `mio.delaunay_2d(mesh, 'max_size', 0.1)`, `mio.delaunay_3d(mesh, 'alpha', 0.05)` |
| WASM | `m.convexHull(mesh, {dimension})`, `m.delaunay2d(mesh, {maxSize, minAngle, alpha, constraints, maxPoints})`, `m.delaunay3d(mesh, {alpha})` |
| MCP | tools `convex_hull(input_path, output_path, dimension)` `delaunay_2d(input_path, output_path, …)` and `delaunay_3d(input_path, output_path, alpha)` |
