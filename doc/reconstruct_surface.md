# Surface reconstruction

`reconstruct_surface(cloud)` turns an oriented point cloud into a triangle surface. A scan read from PLY, PCD or XYZ has positions, often normals, and no cells; meshing it, measuring it against its design, or handing it to a solver needs a surface through it. The normals come from the cloud's `normals` array (the PCD and XYZ normal columns), or the `nx`, `ny` and `nz` scalars a PLY scan reads as, or are estimated first with [`estimate_normals`](./point_normals.md).

```python
import meshioplusplus as mp

scan = mp.read("part_scan.ply")
surface = mp.reconstruct_surface(scan)                          # normals read or estimated, k = 8
surface = mp.reconstruct_surface(points, normals=normals)      # arrays: (n, 3) points and normals
surface, report = mp.reconstruct_surface(scan, k=1, resolution=128, return_report=True)
report["num_components"], report["num_undefined"]
mp.write("part_scan.stl", surface)

surface = mp.reconstruct_surface(scan, method="screened_poisson")  # closed, on an octree
surface = mp.reconstruct_surface(scan, method="ball_pivoting")     # triangles between the samples
```

Three methods make the surface:

| `method` | The surface | The points | Take it for |
| --- | --- | --- | --- |
| `tangent_plane` (default) | open where the scan is, on a uniform lattice | new | clean scans of even density |
| [`screened_poisson`](#screened-poisson) | always closed | new, dense where the scan is | noisy or uneven scans, and solids with holes in the scan |
| [`ball_pivoting`](#ball-pivoting) | open where the scan is | the samples themselves, bit for bit | metrology: clean scans whose points must not move |

![A noisy scan with nothing underneath, reconstructed by tangent planes, screened Poisson and ball pivoting](/images/recon_methods.png)

The next three sections are the default method's.

## The field

The surface is the zero level set of the signed distance to the samples' tangent planes (Hoppe, DeRose, Duchamp, McDonald and Stuetzle, "Surface reconstruction from unorganized points", SIGGRAPH 1992). At a lattice node `x` the field blends the distances `(x − pᵢ) · nᵢ` to the planes of its `k` nearest samples, weighted by `exp(−|x − pᵢ|² / s²)`, where `s` is the larger of the sample spacing and the cell size. With `k=1` this is Hoppe's field exactly: piecewise planar, so the surface shows facets the size of the sample spacing. The default `k=8` smooths them away and averages out noise along the normals. The nearest samples come from an exact search (ties to the lower index), so the field is the same on every backend and thread count.

The samples are the points with a finite, non-zero normal; the rest are skipped. Normals need not be unit length, but they must be oriented consistently: a sample whose normal points the wrong way pulls the surface through itself. `estimate_normals`'s default orientation is consistent and outward for a closed scan.

## Trimming: open scans stay open

A node is **undefined** when its projection onto the nearest sample's tangent plane, `x − ((x − p₀) · n₀) n₀`, lies farther than `max_distance` from that sample: the node is beside the data rather than over it (Hoppe's test). Cells with an undefined corner are not cut. A one-sided scan therefore ends near its rim instead of being closed over the side nobody scanned, and a hole in the sampling wider than about twice `max_distance` stays a hole. The default is twice the larger of the spacing and the cell size; raising it bridges sparser sampling and lets the surface run further past a rim.

## The lattice

The cell size is `cell_size`, or the cloud's longest extent over `resolution`, or by default the **sample spacing**, the median distance from a sample to its fourth-nearest other sample: about the nearest-neighbour distance on a regular sampling, and the size of the gaps on a random one, whose nearest neighbours clump. Only the cells within reach of a sample are evaluated (a band of about two spacings either side of the samples), and only those the surface crosses are cut, by the marching-tetrahedra cutter [`isosurface`](./isosurface.md) uses, after each cell is split into six tetrahedra along its main diagonal. The cost therefore follows the scan's area, not its bounding box's volume. Crossings shared by neighbouring cells are one point, quads are split along their first diagonal and crossings that coincide are welded, so the result is one `triangle` block, watertight wherever the field is defined and wound the way the normals point: outward for outward normals.

`max_cells` caps the band (20 million cells by default); a cell size small enough to exceed it raises, naming the size used.

## Results

On Fibonacci samples of a unit sphere with exact normals, at the default cell size (the spacing), the result is one closed piece, wound outward, whose [Hausdorff distance](./hausdorff.md) to a finely tessellated sphere is a few hundredths of the spacing:

| Samples | Spacing | `k` | Triangles | Hausdorff / spacing | Time (4 cores) |
| --- | --- | --- | --- | --- | --- |
| 4 000 | 0.058 | 1 | 33 520 | 0.019 | 0.05 s |
| 4 000 | 0.058 | 8 | 33 608 | 0.026 | 0.06 s |
| 100 000 | 0.0123 | 1 | 746 956 | 0.022 | 1.7 s |
| 100 000 | 0.0123 | 8 | 747 072 | 0.025 | 1.8 s |
| 1 000 000 | 0.0038 | 8 | 7 988 616 | | 24 s |

Random samples clump, which is why the spacing is measured to the fourth-nearest sample: 20 000 uniformly random points on the sphere give one closed piece within 0.04 of a spacing, as do random scans of lumpy bodies with estimated normals. With 100 000 Fibonacci samples displaced by Gaussian noise of 0.002 (a sixth of the spacing) and no normals, the normals are estimated and the surface lies within 0.0044 of the sphere, in 1.9 s. The default cell size gives about eight triangles per sample; a `resolution` or a larger `cell_size` gives fewer. The field and the band are evaluated in parallel and the cut runs serially; the output is the same at every thread count (50 000 noisy samples: 2.9 s on one thread, 1.1 s on four, identical bytes).

The output has no data arrays; it keeps the input's [length unit](/formats#length-units). There is no numpy twin (the `estimate_normals` precedent): the nearest-sample ties and the cutter's serial numbering would have to match bit for bit. The Python function raises `NotImplementedError` without the compiled core.

What it does not do: sharp features, which the blended planes round off at the scale of `s`, and cells of more than one size, which the next method has.

## Screened Poisson

`method="screened_poisson"` finds the indicator function of a solid, 1 inside and 0 outside, whose gradient follows the samples' normals and which is held to one value at the samples themselves (M. Kazhdan and H. Hoppe, "Screened Poisson surface reconstruction", ACM TOG 32(3), 2013). It is one global solve, so noise averages out and a hole in the scan is closed by the smoothest surface that fits its rim.

The function lives on an octree, balanced so neighbouring leaves differ by one level at most, in a box 1.25 times the cloud's extent. A leaf at a sample is about as large as the patch `samples_per_node` (1.5) samples stand for, so the mesh is fine where the scan is dense and coarse where it is not; `depth` (8, from 4 to 20) is the finest level allowed. A cloud too sparse for it stops earlier, and the report's `depth` says where. `point_weight` (4) weighs the positions of the samples against their normals: 0 is the unscreened method, more follows the samples, and their noise, more closely. The system is solved by conjugate gradients with a multigrid preconditioner, and the level set through the samples is cut by dual contouring over the leaves, without cracks between leaves of different sizes.

The surface is **closed** whatever the scan. The point data `reconstruct:density`, the samples per unit of area about each vertex, says where the scan backs it; low values are what the solve invented. `max_distance` above 0 takes those parts out: the triangles with a vertex farther than that from every sample.

```python
out = mp.reconstruct_surface(scan, method="screened_poisson", depth=10)
backed = out.point_data["reconstruct:density"] > 0.1 * np.median(out.point_data["reconstruct:density"])
```

![The sample density of the Poisson surface, and the surface trimmed where it is low](/images/recon_density.png)

`k`, `cell_size` and `resolution` are not used, apart from `k` for the patch a sample stands for; `max_cells` caps the leaves. The report adds `depth`, `num_leaves` and `iso_value`, and `cell_size` is the finest leaf's.

A few samples far apart, fewer than a dozen for a whole body, are each closed by themselves.

## Ball pivoting

`method="ball_pivoting"` joins the samples (F. Bernardini, J. Mittleman, H. Rushmeier, C. Silva and G. Taubin, "The ball-pivoting algorithm for surface reconstruction", IEEE TVCG 5(4), 1999). Three samples a ball rests on, with no sample inside it, make a triangle; from there the ball pivots over each open edge until it touches the next one. `radii` are the balls, tried from the smallest; by default 1.5, 3 and 6 spacings.

The points are the cloud's, with their data and in their order, and one that no triangle uses stays, counted in `num_unused`. The surface is a 2-manifold, with a boundary wherever the samples lie farther apart than the largest ball. It interpolates: noise stays in it, and a scan with more noise than spacing leaves samples out and holes behind. [`fill_holes`](./fill_holes.md) closes small ones.

## The three compared

Points spread evenly on a sphere, with exact normals; the Hausdorff distance is to the sphere, on four cores:

| `method` | Triangles, 4 000 samples | Hausdorff distance / spacing | Time, 100 000 samples |
| --- | ---: | ---: | ---: |
| `tangent_plane` | 33 608 | 0.026 | 1.5 s |
| `screened_poisson`, `depth=10` | 6 188 | 0.078 | 1.7 s |
| `ball_pivoting` | 7 996 | 0.015 | 1.1 s |

On 35 000 samples of a lumpy body with noise and nothing underneath, `screened_poisson` with `depth=9` takes 0.6 s and 77 MB and returns one closed surface of genus 0, where the 512³ lattice of that depth alone would hold 1 GB; the tree stops at level 8, which is as far as the samples go. `ball_pivoting` on 35 000 samples of an L-shaped bracket takes about half a second and is manifold with every sample's coordinates untouched.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `reconstruct_surface(points, *, normals="normals", k=8, cell_size=0.0, resolution=0, max_distance=0.0, estimate_normals=True, normals_k=16, max_cells=20_000_000, method="tangent_plane", depth=8, point_weight=4.0, samples_per_node=1.5, radii=None, return_report=False)`; `normals` may also be an `(n, 3)` array |
| Pipeline | `{"Op": "ReconstructSurface", "Normals": "normals", "K": 8, "CellSize": 0, "Resolution": 0, "MaxDistance": 0, "EstimateNormals": true, "NormalsK": 16, "MaxCells": 20000000, "Method": "tangent_plane", "Depth": 8, "PointWeight": 4, "SamplesPerNode": 1.5, "Radii": []}`; counters `NumSamples`, `Spacing`, `CellSize`, `MaxDistance`, `NumLatticePoints`, `NumUndefined`, `NumTriangles`, `NumComponents`, `EstimatedNormals`, `Depth`, `NumLeaves`, `IsoValue`, `NumUnused` |
| Both CLIs | `meshioplusplus reconstruct IN OUT [--normals NAME] [--k N] [--cell-size H] [--resolution N] [--max-distance D] [--no-estimate] [--normals-k N] [--max-cells N] [--method NAME] [--depth N] [--point-weight W] [--samples-per-node X] [--radii R,...] [--json]` |
| C | `mio_reconstruct_surface_opts_init(&o); o.method = 1; /* 0 tangent planes, 1 screened Poisson, 2 ball pivoting */ mio_mesh* out = mio_reconstruct_surface(mesh, &o, &report);` |
| Fortran | `out = m%reconstruct_surface(method="screened_poisson", depth=9, num_triangles=nt, num_components=nc, stat=ierr)` |
| Julia | `reconstruct_surface(mesh; normals="normals", k=8, cell_size=0.0, resolution=0, max_distance=0.0, estimate_normals=true, normals_k=16, max_cells=20_000_000, method=:tangent_plane, depth=8, point_weight=4.0, samples_per_node=1.5, radii=Float64[])` |
| R | `mio_reconstruct_surface(mesh, normals = "normals", k = 8, cell_size = 0, resolution = 0, max_distance = 0, estimate_normals = TRUE, normals_k = 16, max_cells = 2e7, method = "tangent_plane", depth = 8, point_weight = 4, samples_per_node = 1.5, radii = NULL)` |
| Octave / MATLAB | `mio.reconstruct_surface(mesh, 'method', 'ball_pivoting', 'radii', [0.1 0.2])` |
| WASM | `m.reconstructSurface(mesh, {normals, k, cellSize, resolution, maxDistance, estimateNormals, normalsK, maxCells, method, depth, pointWeight, samplesPerNode, radii})` returns `{mesh, numSamples, spacing, cellSize, maxDistance, numLatticePoints, numUndefined, numTriangles, numComponents, estimatedNormals, depth, numLeaves, isoValue, radii, numUnused}` |
| MCP | tool `reconstruct_surface(input_path, output_path, normals, k, cell_size, resolution, max_distance, estimate_normals, normals_k, max_cells, method, depth, point_weight, samples_per_node, radii)` |
