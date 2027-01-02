# Intrinsic Delaunay triangulation

`intrinsic_delaunay` assembles the cotangent Laplacian and the lumped mass of a triangle surface over its **intrinsic Delaunay triangulation** (Bobenko and Springborn, "A discrete Laplace–Beltrami operator for simplicial surfaces", 2007; [Fisher, Springborn, Schröder and Bobenko, 2007](./references.md#fisher-et-al-2007)). It is meant for surfaces whose triangles are needles or caps: CAD skins, boolean results, isosurfaces. [`mesh_operator`](/mesh_operator), [`geodesic_distance`](/geodesic), [`laplacian_eigenmodes`](/eigenmodes) and `spectral_descriptors` take the same thing as an option, `intrinsic_delaunay=True`, off by default.

```python
import meshioplusplus as mp

skin = mp.read("bracket_skin.stl")
K, M, report = mp.intrinsic_delaunay(skin, return_report=True)   # scipy.sparse.csr_matrix
report["num_flips"], report["num_negative_before"], report["num_negative_after"]

out = mp.geodesic_distance(skin, 0, intrinsic_delaunay=True)
out = mp.laplacian_eigenmodes(skin, 16, intrinsic_delaunay=True)
```

## The problem and the method

The weight of an edge in the cotangent Laplacian is `(cot α + cot β) / 2`, with `α` and `β` the angles opposite it. When they add up to more than 180° the weight is negative and the discrete maximum principle is lost: a heat flow can go below its coldest point, and what is solved with the matrix goes wrong with it.

Such an edge is the wrong diagonal of its two triangles. Unfold them into a plane, and the other diagonal has a positive weight. The operation replaces one by the other, using **the edge lengths alone**, until no interior edge has a negative weight. The surface does not change: no point moves, appears or changes its number, and lengths and areas on it stay as they were. Only the triangles the matrices are assembled on do.

The triangles are therefore not a mesh to draw: a flipped edge runs across the input triangles, two edges may join the same two points, and an edge may join a point to itself. They are returned as `report["triangles"]` (point ids) and `report["edge_lengths"]` (the length opposite each corner).

The new diagonal, areas and cotangents are computed in the unfolded plane from the stored area and cotangents, not from the lengths by Heron's formula, which loses the area of caps flatter than about 10⁻⁸ to cancellation. The flips run serially from a queue seeded in edge order, so the result is the same on every backend and thread count.

## What is guaranteed

Every **interior** edge, one between two triangles, ends with a non-negative weight, up to rounding. Two kinds of edge cannot be flipped, and keep the weight they have:

- a **boundary** edge, with one opposite angle and nothing to flip across (`num_boundary_edges`);
- an edge of **three or more** triangles, and one across which a non-orientable piece (a Möbius strip) cannot be oriented (`num_fixed_edges`).

The flips end by themselves; if `max_flips` stops them first, `converged` is false and a warning says so.

A zero-area triangle has no angles to work with; it is left out and counted (`num_degenerate`), as everywhere. The windings of the input may disagree: the pieces are oriented internally.

## Accuracy

The table gives the mean relative error of `geodesic_distance` on a prism of flat facets round the unit circle, against the exact distance on the unrolled facets. The points are the same in each row's three runs; only the diagonals differ, walked so many rows ahead on one side of a facet that the triangles are needles.

| Points around × rows | Least angle | Negative interior weights | Error, plain | Error, `intrinsic_delaunay` | Error, well-shaped triangles |
| --- | --- | --- | --- | --- | --- |
| 16 × 200 | 0.84° | 2 896 of 9 584 → 0 | 24.95% | 1.74% | 1.74% |
| 64 × 200 | 0.0058° | 6 464 of 38 336 → 0 | 72.6% | 1.07% | 1.07% |
| 32 × 400 | 0.0014° | 6 432 of 38 368 → 0 | 89.0% | 0.34% | 0.34% |

The plain runs on needles also stop at the heat solve's iteration cap (`converged` is false); the others do not. The flips recover what the points can give, and no more: the error left is the heat method's own on that point spacing. Where the triangles are Delaunay already, nothing is flipped and the result agrees with the plain one to rounding.

## Options

- `mesh_operator`: the Laplacian and both masses. The `gradient` is refused, since an intrinsic triangle has no plane in space for the vector to lie in, and so are tetrahedra.
- `geodesic_distance`: both solves, and the direction field, which is taken in each triangle's own plane.
- `laplacian_eigenmodes`: the stiffness and the mass.
- `spectral_descriptors`: passed to the eigenmode solve. Modes already attached to the mesh are then not reused, since nothing says which triangulation they came from.

## Scope

The surface is the mesh's `triangle` blocks, as for `mesh_operator`; other surface and volume cells are refused naming the operation that makes triangles. Signpost angles and the common subdivision of the two triangulations ([Sharp, Soliman and Crane 2019](./references.md#sharp-et-al-2019)) are not computed, so a field can not be carried onto the intrinsic edges themselves; values at the points need no transfer. There is no numpy twin (the `mesh_operator` precedent): the Python function raises `NotImplementedError` without the compiled core.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `intrinsic_delaunay(mesh, *, max_flips=0, sparse=None, return_report=False)` returns `(laplacian, mass[, report])` |
| Python CLI | `meshioplusplus intrinsic-delaunay IN OUT.npz [--max-flips N] [--json]`; `--intrinsic-delaunay` on `geodesic`, `eigenmodes` (both CLIs) and `mesh-operator` |
| Pipeline | the `IntrinsicDelaunay` key of `GeodesicDistance` and `LaplacianEigenmodes` |
| C++ | `IntrinsicDelaunayResult r = intrinsic_delaunay(mesh);` and `mIntrinsicDelaunay` on the four option structs |
| C | `mio_intrinsic_delaunay(mesh, &opts, &laplacian, &mass, &report)`; `mio_mesh_operator_ex(mesh, &opts)`; `opts.intrinsic_delaunay` on the geodesic, eigenmode and spectral descriptor options |
| Fortran | `call mio_intrinsic_delaunay(mesh, indptr, indices, values, mass, report=rep, stat=ierr)`; `intrinsic_delaunay=.true.` on `mio_mesh_operator`, `geodesic_distance` and `laplacian_eigenmodes` |
| Julia | `r = intrinsic_delaunay(mesh)`; `r.laplacian`, `r.mass`, `r.num_flips`, ... |
| R | `r <- mio_intrinsic_delaunay(mesh)`; `r$laplacian`, `r$mass`, `r$num_flips`, ... |
| Octave / MATLAB | `r = mio.intrinsic_delaunay(mesh)`; `r.laplacian`, `r.mass`, `r.num_flips`, ... |
| Rust | `let (laplacian, mass, report) = ops::intrinsic_delaunay(&mesh, 0)?;` |
| WASM | `m.intrinsicDelaunay(mesh, {maxFlips})` returns `{laplacian, mass, numFlips, numNegativeBefore, ...}` |
| MCP | tool `intrinsic_delaunay(input_path, output_path, max_flips)` writes an `.npz` file |

The triangle and length arrays are offered in C++ and Python (and in the `.npz` file) only.
