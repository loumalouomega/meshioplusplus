# Tetrahedra from a skin — `tetrahedralize`

`tetrahedralize` fills a closed triangle surface with tetrahedra: a [`mesh_cad_surface`](./mesh_cad.md) result, a [boundary layer](./boundary_layer.md)'s cap, any watertight skin. It has three built-in backends. **Netgen** keeps the surface's triangles exactly: every input triangle is a facet of the result and every input point a point of it at its index, so the volume conforms to the skin and to whatever else shares it. The **octree** backend is native and always built: [`octree_mesh`](./octree_mesh.md)'s isosurface stuffing, whose boundary is fitted to the skin within a measured distance rather than kept, with dihedral angles bounded where the stuffing's guarantee holds. The [**native**](#native-the-skin-kept-without-netgen) backend, always built too, keeps the skin as Netgen does, by constrained Delaunay tetrahedra; it is asked for by name. `backend="auto"`, the default, takes Netgen when the build has it (`-DMESHIOPLUSPLUS_WITH_NETGEN=ON`) and the octree backend otherwise, with a warning saying so; `backend="netgen"` in a build without it throws `Unsupported` naming the flag. So `tetrahedralize` works in every wheel, CLI and WebAssembly build, and Netgen is the upgrade that keeps the skin. The installed **TetGen** and **Gmsh** programs are two more backends that keep it (`backend="tetgen"`, `"gmsh"`): `tetrahedralize` writes each region's surface, runs the program as a separate process and reads the tetrahedra back ([external meshers](#external-meshers)). The installed **fTetWild** is reached the same way (`backend="ftetwild"`), but fits its boundary within an envelope around the skin, as the octree backend does, rather than keeping it.

```python
import meshioplusplus as mp

model = mp.read("part.cad.json")
skin = mp.mesh_cad_surface(model, 0.2, min_angle=25)
volume, report = mp.tetrahedralize(skin, max_size=0.2, return_report=True)
print(report["num_tetrahedra"], report["boundary_preserved"], report["min_dihedral_deg"])
```

## Input

The input is a closed, manifold, consistently oriented triangle surface. Line and vertex blocks are skipped (a `mesh_cad_surface` result's edges); a quad, polygon, higher-order or volume block is refused by name, so an all-quad or curved surface is meshed from its linear triangle result, and a quad cap is split first. An open, non-manifold, misoriented or degenerate surface is refused with the counts of the watertightness check, the same counts `mesh_cad_surface` reports. A self-intersecting surface passes that check and fails in the backend, reported as an error rather than meshed wrong; [`find_intersections`](/find_intersections) finds the crossing triangles beforehand.

## Regions

The surface's connected shells are oriented outward (a shell whose triangles face in is turned), and each shell bounds a region: the inside of the shell minus the shells directly inside it, found by the winding number of one of their points. A box inside a box gives two regions, the shell between them and the inner box. With Netgen each region is meshed on its own, from its shell and its inner shells turned inward: neighbouring regions share the inner shell's triangles exactly and the tetrahedra conform across it. The native backend meshes all the shells at once, with the same sharing. The octree backend meshes a nest of regions together, so they share the points and the facets of their interfaces, which the triangle block lists once, turned outward from the inner region (up to v22.0.0 each region was fitted on its own, and two regions shared no point); a nest deeper than 16 falls back to separate regions with a warning.

The result holds the points, a `tetra` block (positively oriented, region by region) and a `triangle` block. With Netgen and the native backend the input's points come first, unchanged and at their indices, then the new points, and the triangles are the surface's as given (the native backend may return some in pieces, below); with the octree backend every point is new and the triangles are the tetrahedra's boundary facets, outward. The cell data `tetrahedralize:region` names each tetrahedron's region (-1 on the triangles), and Cell regions `region:<k>` hold them. When the surface carries `face_array` (`cad:face`, one value per CAD face), that array is carried to the triangles (-1 on the tetrahedra; an octree boundary facet takes the value of the surface triangle nearest its centroid) and each value becomes a Side region `face:<v>` on the facets the triangles are.

## Netgen: the skin kept

Netgen (J. Schöberl, 1997) meshes the volume by an advancing front with Delaunay insertion and then optimises it: its volume mesher keeps the surface mesh it is given, which `tetrahedralize` checks (`boundary_preserved`, with `hausdorff_to_surface` zero when it holds), and `optimize_steps` passes of its volume optimisation follow. `max_size` bounds the tetrahedra's edges, `max_volume` adds the edge of a regular tetrahedron of that volume, `(6 √2 V)^(1/3)`, to the bound, and `grading` sets how fast the size grows away from the surface; with neither bound the surface's triangles size the inside. nglib keeps global state, so calls into it are serialised behind one lock and a region is meshed in one thread: the result is deterministic, the same bytes run after run.

Netgen is LGPL-2.1. Natively it is linked dynamically, never vendored, and not in the base wheel or the CLI binaries ([third-party notices](https://github.com/loumalouomega/meshioplusplus/blob/master/THIRD_PARTY_NOTICES.md)): the PyPI route is the `meshioplusplus-netgen` add-on wheel (`pip install "meshioplusplus[netgen]"`, `has_netgen()` reports it), and for the CLI and the C API each release has it as a [plugin](./cli.md#provider-plugins) (`meshioplusplus-cli-plugins`); `build/configure.sh --with-netgen` (or `--netgen-root <prefix>`) enables it against a distribution's `libnglib-dev` or an install of its own. In the browser the [full WebAssembly artifact](./wasm.md#lean-and-full-builds) links Netgen 6.2.2401 statically (`hasNetgen()` is true there), built from source by `build/build-wasm-deps.sh --full`; the lean artifact has none, so `tetrahedralize` there is the octree backend.

## External meshers

A tetrahedral mesher is a [provider](./cpp_api.md#providers-and-plugins), and besides the default one (Netgen) any number can be registered by name and chosen with `backend="<name>"` (C++ `TetrahedralizeBackend::Named` and `TetrahedralizeOptions::mProvider`; `tetrahedralize_backends()` lists them). Five come with every native build and register themselves when their programs are installed, found on `PATH` or named by `MESHIOPLUSPLUS_TETGEN`, `MESHIOPLUSPLUS_GMSH`, `MESHIOPLUSPLUS_FTETWILD`, `MESHIOPLUSPLUS_CDT` and `MESHIOPLUSPLUS_DELMESHER` (`MESHIOPLUSPLUS_NO_EXTERNAL_MESHERS=1` turns them all off):

- **`tetgen`** writes the region's surface as a TetGen [`.smesh`](./formats/tetgen.md) (its inner shells as holes, a point inside each) and runs `tetgen -pYQ`: a constrained tetrahedralisation that adds no point on the boundary (`-Y`), with quality (`-q`) when `optimize_steps` is positive and a volume bound (`-a`) from `max_size`, the volume of a regular tetrahedron of that edge. It reads back `.1.node` and `.1.ele`.
- **`gmsh`** writes the surface as a full-precision ASCII STL, one `solid` per shell, with a `.geo` that makes each shell a surface loop of one volume, and runs `gmsh -3` (`-clmax` from `max_size`; `optimize_steps` 0 turns its optimisation off). It reads back the MSH 4.1 output's tetrahedra.
- **`ftetwild`** writes the surface as a full-precision OBJ (its inner shells facing in, so fTetWild's winding-number filter makes them holes) and runs fTetWild's `FloatTetwild_bin -i in.obj -o out.msh --level 6 --no-color` (Y. Hu, T. Schneider, B. Wang, D. Zorin and D. Panozzo, *Fast Tetrahedral Meshing in the Wild*, ACM TOG 39(4), 2020), with `-a` (the ideal edge length) from `max_size` and `--max-its 0` when `optimize_steps` is 0; otherwise fTetWild's own defaults hold (an ideal edge of 0.05 of the bounding box diagonal, an envelope of 1e-3 of it, its own optimisation schedule). It reads back the MSH 2.2 output's tetrahedra. The program is found as `FloatTetwild_bin`, `fTetWild` or `ftetwild`; build it from [fTetWild](https://github.com/loumalouomega/fTetWild) with CMake (`cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --target FloatTetwild_bin`).
- **`cdt`** writes the surface as an OFF file and runs [CDT](https://github.com/MarcoAttene/CDT), the exact constrained Delaunay tetrahedralisation of Diazzi, Panozzo, Vaxman and Attene (2023). It adds points on the skin where the constraints ask for them and does not shape the inside, so it is a measure of robustness more than a mesher for analysis.
- **`delmesher`** runs [DelOptim](https://github.com/MarcoAttene/DelOptim) (Diazzi and Attene), which refines such a tetrahedralisation with its sliver removal (`-d`) when `optimize_steps` is positive. Neither program takes a size.

The core checks what TetGen or Gmsh returns, as it checks Netgen and any provider since: every input point back, matched to the program's copy of it within 1e-9 of the region's diagonal (a text round trip rounds the last digit) and then given the input's exact coordinates, and the faces of exactly one tetrahedron the input's triangles. A program that moves the boundary is refused naming it, so `boundary_preserved` is true and `hausdorff_to_surface` zero whenever the call returns. fTetWild, `cdt` and `delmesher` are the exceptions by design: they do not keep the skin's triangles, and their providers say so (`TetMesherProvider::mKeepsBoundary` false), so their result is taken like the octree backend's: every point is new, the triangle block is the tetrahedra's boundary facets (each given the `face_array` value of the nearest skin triangle), `boundary_preserved` is false and `hausdorff_to_surface` is the sampled two-sided distance between that boundary and the skin; a surface of several regions gives each region its own mesh, which do not share points across their interfaces (a warning says so). fTetWild survives dirty input that the others refuse, but `tetrahedralize` still asks for a closed, oriented skin first. `grading` is Netgen's alone. The programs run in a fresh temporary directory, removed afterwards (`MESHIOPLUSPLUS_KEEP_TEMP=1` keeps it), with no shell, their output in a log whose last lines a failure quotes. They never run in WebAssembly, where the names are not registered.

Running them as programs, never linking them, is what their licences leave open: TetGen is AGPL-3.0 and Gmsh GPL-2.0-or-later, and meshio++ neither ships nor links either (the [decision](./roadmap.md#non-goals-and-decisions-taken) on them stands for linking). fTetWild is MPL-2.0, which would allow linking, but it runs as a program too, so its Geogram, libigl and TBB stay out of meshio++'s build. CDT and DelOptim are under the LGPL or the GPL, depending on how they are built, and are treated the same. On Ubuntu `apt install tetgen gmsh` provides the first two; CI's `netgen` job runs the tests against them and against fTetWild built from source.

## Native: the skin kept without Netgen

`backend="native"` is built in everywhere and keeps the surface's triangles and points as Netgen does. It makes a constrained Delaunay tetrahedralisation of all the shells at once (Diazzi, Panozzo, Vaxman and Attene 2023), with every decision taken by exact predicates, puts graded points inside, and improves the result with [`optimize_volume`](./optimize_volume.md), the boundary held still. The result does not depend on the number of threads or the parallel backend. The method, its size and the measurement it was let in on are in the [plan](./tetrahedralize_native_plan.md).

```python
volume, report = mp.tetrahedralize(skin, backend="native", return_report=True)
report["boundary_preserved"]         # every triangle of the skin is a facet
report["boundary_subdivided"]        # some came back in pieces
report["num_boundary_points_added"]  # the points that cut them
```

- Some surfaces cannot be filled without extra points on their edges (the Schönhardt prism is the classic one). Such points are moved inside afterwards. When one has to stay, the boundary still covers the surface exactly, but the triangles around it are split: `boundary_preserved` is then false, `boundary_subdivided` true, and a warning says so. `strict_boundary=True` fails instead. Pieces keep their triangle's `face_array` value and side regions; of a triangle that two regions both list, each keeps its own.
- A surface whose triangles cross, or with a point lying on another triangle, is refused naming the triangles. `resolve_intersections=True` runs [`resolve_self_intersections`](./resolve_self_intersections.md) on it first and meshes what comes out: the report then has `surface_changed`, `num_intersections_resolved` (the pairs) and `surface_deviation`, how far the new surface is from the one given. New triangles carry no `face_array` value (-1). It mends folds and local crossings, not bodies that overlap in earnest: where pairs are left, the call is refused and says how many. It works with every backend, and a surface that does not cross itself is left alone. [`wrap`](./wrap.md) mends worse ones; `backend="octree"` and `"ftetwild"` need neither.
- `max_size`, `max_volume` and `grading` steer the points inside; `optimize_steps=0` leaves the tetrahedra as the lattice gives them.
- Angles are only as good as the skin lets them be. Tetrahedra still flat (a dihedral angle under 1 degree) after the optimisation are counted: `num_flat_tetrahedra`, and `num_forced_flat_tetrahedra` for those that every mesh of that surface has, because its own triangles meet at less than a degree at one of the tetrahedron's edges, because another part of it lies so close to a triangle that nothing but a flat tetrahedron fits, or because two triangles that meet at a narrow edge, or face each other, leave no room for good ones on both. Only what is proved is counted as forced; some flat tetrahedra among needle triangles and in thin gaps are neither proved forced nor removed ([known limits](./tetrahedralize_native_plan.md#known-limits)). The native backend clears flat tetrahedra that are not forced, by points inside, by caps on the triangles that leave them no room, and for the last few by moving all the points around them at once or meshing their surroundings anew. At the end it raises the angles that are not flat but still under 5 degrees, where that makes nothing worse: on a sample of 206 models nearly four in five of those tetrahedra go ([how](./tetrahedralize_native_plan.md#the-method), [numbers](./tetrahedralize_native_plan.md#since-then)). `optimize_steps=0` turns all that off with the rest of the optimisation.
- `split_surface=True` goes further where flat tetrahedra are left, the forced ones among them: it puts points on the surface's edges beside them, each only where it takes a flat one away. The shape stays to rounding, but the triangles there are divided, which the report says as for any point that stays on the surface (`boundary_subdivided`, `num_boundary_points_added`). Pieces keep their triangle's `face_array` value and side regions, and two regions that touch get the same points. It can help where triangles are large for the gap behind them; needles thousands of times longer than wide it cannot help either.

## Octree: the skin fitted

The octree backend meshes each region with [`octree_mesh`](./octree_mesh.md) under uniform skin grading at the surface's own size (its mean edge length, or `max_size` when that is smaller): a body-centred cubic lattice stuffed to the skin, its vertices warped onto it and the result fitted, untangled and optimised for `optimize_steps` rounds (F. Labelle and J. R. Shewchuk, *Isosurface stuffing*, 2007). Where the report of `octree_mesh` says its guarantee holds the dihedral angles lie between 10.7 and 164.8 degrees by construction; the boundary is within `hausdorff_to_surface` of the skin, the two-sided distance between them, and `boundary_preserved` is false. The inside grows to `max_size` or an eighth of the region's diagonal; `grading` is Netgen's alone. It is native, deterministic across parallel backends and thread counts, and in every build.

## Measured

On the unit sphere meshed by `mesh_cad_surface` at `h = 0.2` and 25 degrees, `tetrahedralize` makes 3,145 tetrahedra whose boundary is the skin itself, with dihedral angles of 8.5 to 164.7 degrees (3,680 and 8.9 to 164.4 with `max_size=0.2`); their volume, 4.1500, is the skin's enclosed volume to rounding, 0.9% under `4/3 π`, the skin's own chordal error. A box inside a box gives two regions that share the inner box's triangles. The octree backend fills the same sphere with 15,480 tetrahedra whose dihedral angles lie between 21.4 and 134.3 degrees, its boundary within 0.0097 (0.05 `h`) of the skin and its volume, 4.1252, 0.6% under the skin's; the unit cube's skin it fills exactly, with angles of 45 to 98 degrees. The two trade as their names say: Netgen keeps the skin with a fifth of the tetrahedra and wider angle extremes, the octree backend bounds the angles and moves the boundary. `tests/cpp/test_tetrahedralize.cpp` and `tests/python/test_tetrahedralize.py` pin these, and CI's `netgen` job runs the Netgen tests against Ubuntu's Netgen. [Backend comparison](#backend-comparison) measures all the backends on four skins, a scanned bunny among them.

[`optimize_volume`](./optimize_volume.md) takes the tetrahedra once the triangle block is dropped. Its ODT energy objective (ODT relocation with 2-3 and 3-2 flips, Alliez et al. 2005; `objective="energy"`, the only one up to v18.0.0) was measured on Netgen's output (October 2026): ODT relocation lowers an energy summed over the cells, not the worst one, so it trades extremes for the average.

| skin (`h`) | Netgen, `optimize_steps` | Netgen's dihedrals | slivers under 15° | after `optimize_volume` | slivers |
|---|---:|---|---:|---|---:|
| sphere (0.2) | 0 | 0.84 – 177.5 | 138 | 0.18 – 179.6 | 70 |
| sphere (0.2) | 3 | 8.5 – 164.7 | 5 | 1.65 – 176.0 | 39 |
| sphere (0.1) | 0 | 0.05 – 179.8 | 1,111 | 0.05 – 179.8 | 518 |
| sphere (0.1) | 3 | 5.2 – 167.7 | 48 | 2.0 – 174.1 | 336 |
| capped cylinder (0.2) | 0 | 1.7 – 176.3 | 133 | 6.6 – 169.3 | 23 |
| capped cylinder (0.2) | 3 | 13.0 – 160.3 | 2 | 2.0 – 176.8 | 6 |
| unit cube (0.2) | 3 | 23.5 – 137.3 | 0 | 16.2 – 149.3 | 0 |

On Netgen's raw output the energy objective halves the slivers; after Netgen's three passes it makes the extremes worse on every skin. The default objective since, `worst` (guarded relocation, edge removal, multi-face removal and worst-cell smoothing; Klingner and Shewchuk 2007, Freitag and Ollivier-Gooch 1997), never lowers the least dihedral angle and raises it past Netgen's own passes: 17.4 to 32.4 degrees on the sphere and 13.3 to 19.6 on the capped cylinder, with no tet left under 15 degrees ([measured](./optimize_volume.md#measured)).

![The unit sphere's skin at h = 0.2 filled by tetrahedralize's octree backend and by Netgen, each cut open at x = 0 and coloured by each tetrahedron's smallest dihedral angle, beside the histograms of those angles](/images/tetrahedralize_sphere.png)

## Backend comparison

[`104_meshing_strategies.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/104_meshing_strategies.ipynb) sets the backends beside `remesh_volume` and `octree_mesh` on six shapes, and says which to take when.

![Ten meshing strategies on a ball, a bracket, two nested regions and the bunny, each mesh cut open](/images/generators_strategies.png)

![Number of cells by strategy and shape](/images/generators_strategies_cells.png)

![Scaled Jacobian of the worst cell by strategy and shape](/images/generators_strategies_jacobian.png)

![Least dihedral angle by strategy and shape](/images/generators_strategies_dihedral.png)

![Seconds by strategy and shape](/images/generators_strategies_seconds.png)

Two more shapes there have detail finer than the cells asked for: a heat sink with fins a fifth of a cell thick, and a knot whose strands pass each other a twentieth of a cell apart. The backends that keep the skin mesh both as they are. Everything that starts from a grid, `octree` included, loses the fins with 37 to 48 percent of the volume, and joins the strands of the knot: three or four holes go through the solid instead of one. It is not an error, and most cells are well shaped, but `warnings` in the report of `tetrahedralize`, `octree_mesh` and `remesh_volume` says so: how much of the skin is further than a cell from the mesh, and that the number of holes through the solid changed.

![Ten meshing strategies on a heat sink and a knot, each mesh cut open: those that start from a grid lose the fins](/images/generators_hard_shapes.png)

![Distance to the skin by strategy, for the heat sink and the knot](/images/generators_hard_distance.png)

[`72_tetrahedralize_backends.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/72_tetrahedralize_backends.ipynb) meshes four skins, and [three harder ones](#harder-skins), with every backend, the octree backend plain and with `post_adapt=True` ([`adapt_volume`](./adapt_volume.md) on its tetrahedra with every `adapt_*` keyword at its default, v20.1.0; the same `octree_mesh` call as the plain backend, so the two differ only by the remeshing pass), the octree backend again at a count matched to the others (`octree (matched)`, below), native, Netgen, TetGen, Gmsh and fTetWild, and measures each result with [`compute_quality`](./mesh_quality.md) and the report (December 2026, a virtual machine with four cores, Ubuntu 24.04 with its packaged Netgen, TetGen 1.5.0 and Gmsh, and fTetWild built from [its fork](https://github.com/loumalouomega/fTetWild) with TBB; `h` is `max_size`, times are the best of three). The skins are the unit sphere (1,280 triangles, `h` 0.2), the unit cube (300, 0.2), a cylinder of radius 0.5 and height 1 (800, 0.2) and the Stanford bunny scan of `example/data`, remeshed to 2,996 triangles by `remesh` and oriented by `repair` (bounding box about 108 units, `h` 5.96; since `remesh`'s automatic subdivision splits needles, this skin has no triangle of aspect over 4, where it had 53 over 10 from the scan's capped holes), a complex skin with thin ears and concave folds. At equal `h` the plain octree's count is set by the skin's own edge length and comes out two to four times the others', so `octree (matched)` is the same `octree_mesh` call with its skin size and largest leaf both scaled by one factor, found by a few secant steps on the count, until the count is within 15% of the median of Netgen, TetGen and Gmsh on that skin: a factor of 1.44 gives 5,112 tetrahedra on the sphere against a target of 5,193, 1.24 gives 960 on the cube (941), 1.47 gives 1,880 on the cylinder (1,677) and 1.52 gives 9,577 on the bunny (9,182). fTetWild runs at its defaults with `max_size = h` as its ideal edge. "SJ" is the scaled Jacobian, "AR" the aspect ratio, "slivers" the tetrahedra whose smallest dihedral angle is under 15 degrees, and the distance is the report's `hausdorff_to_surface` (`hausdorff_to_skin` for the adapted and matched octree); "kept" says whether the skin's triangles are the result's boundary. No backend produced an inverted tetrahedron.

![Counts, time and slivers by backend and skin](/images/tetrahedralize_backends_counts.png)

| skin | backend | tets | time s | kept | distance | volume error % | dihedral min - max | slivers | SJ < 0.2 | SJ min / mean | AR max / mean |
|---|---|---:|---:|:-:|---:|---:|---|---:|---:|---|---|
| sphere | octree | 15,480 | 0.15 | no | 0.0072 | -1.50 | 31.9 - 121.5 | 0 | 0 | 0.327 / 0.848 | 2.22 / 1.11 |
| sphere | octree + opt | 15,480 | 0.21 | no | 0.0072 | -1.50 | 40.0 - 127.3 | 0 | 0 | 0.355 / 0.842 | 1.94 / 1.11 |
| sphere | octree (matched) | 5,112 | 0.09 | no | 0.0112 | -2.19 | 35.7 - 117.8 | 0 | 0 | 0.450 / 0.815 | 2.57 / 1.13 |
| sphere | octree + adapt | 12,830 | 0.86 | no | 0.0077 | -1.62 | 39.1 - 130.2 | 0 | 0 | 0.297 / 0.700 | 2.29 / 1.21 |
| sphere | native | 6,043 | 0.06 | yes | 0 | -0.86 | 31.2 - 147.2 | 0 | 4 | 0.143 / 0.657 | 5.60 / 1.24 |
| sphere | native + opt | 6,035 | 0.11 | yes | 0 | -0.86 | 37.3 - 138.6 | 0 | 2 | 0.160 / 0.655 | 3.66 / 1.24 |
| sphere | netgen | 4,070 | 0.13 | yes | 0 | -0.86 | 22.3 - 142.8 | 0 | 0 | 0.217 / 0.611 | 3.05 / 1.29 |
| sphere | netgen + opt | 4,007 | 0.19 | yes | 0 | -0.86 | 30.4 - 139.5 | 0 | 6 | 0.160 / 0.587 | 3.36 / 1.34 |
| sphere | tetgen | 8,307 | 0.09 | yes | 0 | -0.86 | 9.0 - 164.6 | 86 | 48 | 0.117 / 0.637 | 5.53 / 1.34 |
| sphere | tetgen + opt | 7,711 | 0.15 | yes | 0 | -0.86 | 39.1 - 132.5 | 0 | 0 | 0.285 / 0.677 | 2.39 / 1.21 |
| sphere | gmsh | 5,193 | 0.12 | yes | 0 | -0.86 | 13.6 - 155.5 | 10 | 0 | 0.205 / 0.598 | 3.33 / 1.34 |
| sphere | gmsh + opt | 4,914 | 0.19 | yes | 0 | -0.86 | 32.9 - 140.4 | 0 | 2 | 0.148 / 0.636 | 3.27 / 1.26 |
| sphere | ftetwild | 5,643 | 0.44 | no | 0.0020 | -0.93 | 25.6 - 138.3 | 0 | 0 | 0.279 / 0.713 | 2.11 / 1.20 |
| sphere | ftetwild + opt | 5,679 | 0.47 | no | 0.0020 | -0.93 | 38.4 - 132.1 | 0 | 1 | 0.199 / 0.701 | 2.13 / 1.21 |
| cube | octree | 1,800 | 0.04 | no | 0 | 0 | 45.0 - 90.0 | 0 | 0 | 0.577 / 0.821 | 1.43 / 1.18 |
| cube | octree + opt | 1,800 | 0.06 | no | 0 | 0 | 45.0 - 100.6 | 0 | 0 | 0.577 / 0.800 | 1.53 / 1.17 |
| cube | octree (matched) | 960 | 0.02 | no | 0 | 0 | 45.0 - 90.8 | 0 | 0 | 0.575 / 0.794 | 1.43 / 1.20 |
| cube | octree + adapt | 1,800 | 0.06 | no | 0 | 0 | 45.0 - 97.8 | 0 | 0 | 0.577 / 0.800 | 1.43 / 1.18 |
| cube | native | 912 | 0.03 | yes | 0 | 0 | 27.8 - 138.7 | 0 | 0 | 0.202 / 0.588 | 3.53 / 1.36 |
| cube | native + opt | 912 | 0.06 | yes | 0 | 0 | 34.6 - 140.0 | 0 | 0 | 0.253 / 0.592 | 2.82 / 1.34 |
| cube | netgen | 941 | 0.09 | yes | 0 | 0 | 27.0 - 139.2 | 0 | 0 | 0.394 / 0.657 | 1.97 / 1.22 |
| cube | netgen + opt | 935 | 0.10 | yes | 0 | 0 | 35.3 - 127.9 | 0 | 0 | 0.317 / 0.624 | 2.25 / 1.26 |
| cube | tetgen | 1,436 | 0.02 | yes | 0 | 0 | 9.2 - 164.5 | 26 | 16 | 0.118 / 0.578 | 5.80 / 1.45 |
| cube | tetgen + opt | 1,301 | 0.04 | yes | 0 | 0 | 35.3 - 140.0 | 0 | 1 | 0.197 / 0.613 | 2.93 / 1.29 |
| cube | gmsh | 641 | 0.07 | yes | 0 | 0 | 9.7 - 159.8 | 3 | 11 | 0.099 / 0.548 | 4.25 / 1.49 |
| cube | gmsh + opt | 614 | 0.08 | yes | 0 | 0 | 34.2 - 142.1 | 0 | 2 | 0.189 / 0.575 | 3.31 / 1.39 |
| cube | ftetwild | 2,528 | 1.35 | no | 0.0002 | 0 | 19.0 - 151.4 | 0 | 0 | 0.250 / 0.593 | 4.07 / 1.33 |
| cube | ftetwild + opt | 2,537 | 1.46 | no | 0.0005 | 0 | 24.1 - 140.1 | 0 | 2 | 0.128 / 0.580 | 4.21 / 1.34 |
| cylinder | octree | 3,744 | 0.04 | no | 0.0054 | -0.88 | 27.1 - 127.8 | 0 | 0 | 0.360 / 0.819 | 1.85 / 1.13 |
| cylinder | octree + opt | 3,744 | 0.06 | no | 0.0054 | -0.88 | 38.1 - 130.6 | 0 | 0 | 0.339 / 0.794 | 1.93 / 1.16 |
| cylinder | octree (matched) | 1,880 | 0.04 | no | 0.0133 | -1.32 | 25.1 - 132.6 | 0 | 0 | 0.250 / 0.662 | 2.25 / 1.28 |
| cylinder | octree + adapt | 3,513 | 0.14 | no | 0.0054 | -0.95 | 37.7 - 130.1 | 0 | 0 | 0.358 / 0.724 | 2.31 / 1.19 |
| cylinder | native | 2,504 | 0.04 | yes | 0 | -0.42 | 7.5 - 170.7 | 40 | 209 | 0.027 / 0.486 | 62.90 / 1.81 |
| cylinder | native + opt | 2,504 | 0.08 | yes | 0 | -0.42 | 8.7 - 172.1 | 31 | 205 | 0.029 / 0.472 | 70.63 / 1.78 |
| cylinder | netgen | 1,677 | 0.12 | yes | 0 | -0.42 | 5.9 - 170.2 | 36 | 126 | 0.065 / 0.449 | 45.99 / 1.89 |
| cylinder | netgen + opt | 1,660 | 0.15 | yes | 0 | -0.42 | 9.5 - 172.2 | 29 | 226 | 0.035 / 0.390 | 72.06 / 2.17 |
| cylinder | tetgen | 1,966 | 0.03 | yes | 0 | -0.42 | 2.0 - 174.2 | 128 | 196 | 0.019 / 0.432 | 95.48 / 2.22 |
| cylinder | tetgen + opt | 1,807 | 0.07 | yes | 0 | -0.42 | 4.4 - 172.1 | 51 | 227 | 0.013 / 0.397 | 89.12 / 2.45 |
| cylinder | gmsh | 1,503 | 0.07 | yes | 0 | -0.42 | 1.2 - 175.3 | 112 | 219 | 0.027 / 0.355 | 150.76 / 2.66 |
| cylinder | gmsh + opt | 1,420 | 0.10 | yes | 0 | -0.42 | 3.1 - 172.0 | 38 | 301 | 0.020 / 0.325 | 61.81 / 2.58 |
| cylinder | ftetwild | 1,857 | 1.88 | no | 0.0010 | -0.47 | 18.3 - 148.8 | 0 | 1 | 0.183 / 0.566 | 4.15 / 1.37 |
| cylinder | ftetwild + opt | 2,091 | 2.12 | no | 0.0010 | -0.47 | 18.8 - 146.7 | 0 | 17 | 0.046 / 0.529 | 4.55 / 1.48 |
| bunny | octree | 32,286 | 0.60 | no | 1.8610 | -0.53 | 8.9 - 157.1 | 6 | 23 | 0.074 / 0.822 | 9.24 / 1.14 |
| bunny | octree + opt | 32,244 | 0.79 | no | 1.8610 | -0.53 | 15.2 - 165.8 | 0 | 40 | 0.023 / 0.798 | 30.57 / 1.15 |
| bunny | octree (matched) | 9,577 | 0.29 | no | 4.1693 | -1.35 | 9.7 - 158.6 | 4 | 11 | 0.106 / 0.776 | 10.30 / 1.18 |
| bunny | octree + adapt | 29,081 | 2.21 | no | 1.9407 | -0.62 | 15.8 - 155.7 | 0 | 8 | 0.092 / 0.673 | 7.44 / 1.23 |
| bunny | native | 12,296 | 0.15 | yes | 0 | 0 | 19.0 - 149.9 | 0 | 6 | 0.149 / 0.688 | 4.33 / 1.23 |
| bunny | native + opt | 12,289 | 0.27 | yes | 0 | 0 | 19.0 - 149.9 | 0 | 12 | 0.146 / 0.681 | 4.33 / 1.23 |
| bunny | netgen | 9,173 | 0.77 | yes | 0 | 0 | 9.4 - 165.9 | 11 | 90 | 0.094 / 0.598 | 6.58 / 1.34 |
| bunny | netgen + opt | 9,006 | 0.92 | yes | 0 | 0 | 15.8 - 160.6 | 0 | 96 | 0.083 / 0.560 | 9.86 / 1.39 |
| bunny | tetgen | 20,357 | 0.14 | yes | 0 | 0 | 8.9 - 165.0 | 243 | 129 | 0.095 / 0.626 | 6.56 / 1.36 |
| bunny | tetgen + opt | 18,766 | 0.28 | yes | 0 | 0 | 25.2 - 143.7 | 0 | 0 | 0.214 / 0.662 | 3.71 / 1.23 |
| bunny | gmsh | 9,182 | 0.20 | yes | 0 | 0 | 11.7 - 161.6 | 38 | 9 | 0.172 / 0.556 | 5.25 / 1.39 |
| bunny | gmsh + opt | 8,657 | 0.31 | yes | 0 | 0 | 19.8 - 154.2 | 0 | 33 | 0.117 / 0.578 | 5.22 / 1.35 |
| bunny | ftetwild | 14,469 | 2.29 | no | 0.0985 | -0.07 | 11.2 - 162.6 | 1 | 1 | 0.182 / 0.719 | 8.52 / 1.18 |
| bunny | ftetwild + opt | 14,568 | 2.46 | no | 0.1181 | -0.09 | 25.8 - 145.6 | 0 | 0 | 0.221 / 0.706 | 3.23 / 1.19 |

![Scaled Jacobian and dihedral-angle distributions](/images/tetrahedralize_backends_quality.png)

What the numbers say:

- **Skin kept or fitted.** The four backends that keep the skin conform to it exactly (distance 0, the same volume error, the skin's own chordal error); the octree backends trade that for the best element shapes on the primitives: plain octree has no sliver and a scaled Jacobian of at least 0.33 on the sphere, cube and cylinder, and on the cube it reproduces the skin exactly with angles of 45 to 90 degrees. Of those that keep it, native has the largest least angle on all four (31.2, 27.8, 7.5 and 19.0 degrees on the sphere, the cube, the cylinder and the bunny); Netgen has the best scaled Jacobian floor on the three primitives (its optimisation passes). TetGen and native are the fastest, and TetGen leaves the most slivers.
- **At a comparable count** the octree still has the best shapes on the primitives: matched to Gmsh's count on the sphere (5,112 against 5,193) its scaled Jacobian floor rises to 0.45 and its dihedral angles stay within 35.7 and 117.8 degrees, against 0.21 and 13.6 to 155.5 for Gmsh, and on the cube it matches Netgen's count (960 against 941) with angles of 45 to 91 degrees against Netgen's 27 to 139. What the coarser lattice costs is the boundary: the distance to the skin grows by 1.6 to 2.5 times on the primitives (0.0072 to 0.0112 on the sphere) and 2.2 times on the bunny (1.86 to 4.17), and the volume error with it (-2.2 percent on the sphere, -1.4 on the bunny). The plain octree's extra elements buy a closer boundary, not better shapes.
- **fTetWild** fits the skin within its envelope (1e-3 of the bounding box diagonal by default): the distance is 0.002 on the sphere, 0.001 or less on the cube and cylinder and 0.10 on the bunny (0.1 percent of its size, against the octree's 1.86), and the volume within 0.1 percent of the skin's on the bunny. It leaves one sliver there and has the highest scaled Jacobian floor (0.18), since it is free to move the boundary off the scan's creases. On the sphere and the cylinder its scaled Jacobian floor sits between the octree's and Netgen's (0.28 and 0.18, against Netgen's 0.22 and 0.07), on the cube below Netgen's (0.25 against 0.39), with more tetrahedra than Netgen (5,643 against 4,070 on the sphere, 2,528 against 941 on the cube). It is the slowest of the backends before any remeshing or optimisation (0.4 to 2.3 s). Its counts move from run to run, by up to 14 percent on these skins, since its parallel passes are not deterministic.
- **Count against quality.** Fewer elements is not better by itself: Gmsh and Netgen use 30 to 60 percent fewer tetrahedra than TetGen on the sphere and cube, with fewer bad ones. The plain octree's interior is the finest at equal `h` (3.8 times Netgen's count on the sphere) and so the most expensive for a solver.
- **The adapted octree** (here with the AMIPS quality metric, `adapt_options={"quality_metric": "amips"}`) never has more elements than the plain one on the same lattice (0.83 of the plain count on the sphere, 1.00 on the cube, whose lattice is already minimal, 0.94 on the cylinder, 0.90 on the bunny) and leaves the boundary almost where it was (the distance to the skin grows by 4 percent on the bunny, by less than 0.001 elsewhere). What it buys is shape at the extremes: the smallest dihedral angle rises from 27.1 to 37.7 degrees on the cylinder, 31.9 to 39.1 on the sphere and 8.9 to 15.8 on the bunny, whose slivers fall from 6 to 0 and worst aspect ratio from 9.24 to 7.44. The mean scaled Jacobian falls (0.85 to 0.70 on the sphere), since the lattice's regular cells are the best a mesh can have and any remeshing moves away from them, and the call takes 1.4 to 6 times as long (0.86 s against 0.15 s on the sphere). AMIPS against the default least-dihedral metric (measured November 2026, same calls): a scaled Jacobian floor and mean of 0.30 and 0.70 against 0.23 and 0.66 on the sphere, with 4% fewer tetrahedra and dihedral angles of 39 to 130 degrees against 37 to 131; on the bunny (the skin before `remesh` split its needles) 17 slivers against 28. It coarsens only a little because the plain octree already sits at the target size; a coarser target is what reduces the count, and `adapt_boundary_sizing="geometry"` can coarsen a flat or gently curved boundary further (0.45 of the plain count on the sphere in a trial) but refined the cylinder's (1.47), so it is not a default.
- **The complex skin** separates the backends. The scan's thin ears and creases still leave slivers: with the skin kept TetGen makes 243, Gmsh 38 and Netgen 11, native none (19.0 degrees at least); the plain octree has 6 and a scaled Jacobian floor of 0.07, but moves the boundary by 1.86 units (1.7 percent of the size) and loses 0.5 percent of the volume. A skin like this is better prepared first ([`repair`](./repair.md), `remesh`, a coarser `h` near the ears) when the skin has to be kept.
- **The skin first** (measured November 2026). Before this release the same notebook's bunny skin carried 53 needle triangles of aspect over 10 (the worst 30,632), the fans that capped the scan's holes, which `remesh`'s automatic subdivision kept because it counted triangles per cluster, not their size (`Bunny.stl` already has 37 points per cluster at 1,500 clusters). Every mesher paid for them: Netgen made 775 slivers, TetGen 586, Gmsh 220, fTetWild 14 and the octree 91 (70 once the tetrahedral output left out the feature chains shorter than a cell, which on a scan are noise: 322 corners to 196, while the cube's and the cylinder's features, 5 and 23 cells long, are kept). One crease along a single skin edge nearly ten cells long, between two needles, held 23 of the octree's last 27 slivers. `remesh` now splits, in its automatic mode, every triangle longer than half the cluster spacing before clustering; the skin has no triangle of aspect over 4, and the counts fell to 15 slivers for Netgen, 44 for Gmsh, 283 for TetGen, none for fTetWild, 44 for the octree and 2 for the adapted octree (the skin has changed a little since, and the table's counts with it). What remained for the octree, 44 slivers, lay at the creases it snaps, every one touching a snapped node; the tetrahedral output now releases the feature corners of every tetrahedron still under 15 degrees after the optimisation (they slide on the skin instead) and optimises again, twice at most ([octree_mesh](./octree_mesh.md)), which took the bunny to 17 slivers and its boundary closer to the skin (1.90 to 1.83), while the cube's and the cylinder's meshes did not change; `post_optimize` or `post_adapt` takes it to none.
- **`post_optimize`** (each `<backend> + opt` row) runs `optimize_volume`, the worst-element objective, on each region after the backend with the boundary and its points pinned, so the meshers that keep the skin still do (every `+ opt` row with `kept` yes) and regions still conform. It never lowers the smallest dihedral angle: on the bunny TetGen goes from 243 slivers to none (8.9 to 25.2 degrees), Gmsh from 38 to none (11.7 to 19.8), Netgen from 11 to none (9.4 to 15.8) and the octree from 6 to none (8.9 to 15.2); on the sphere and cube TetGen's and Gmsh's slivers vanish too (TetGen 9.0 to 39.1 degrees on the sphere). Native's meshes have been through the same optimiser already and gain little. The cylinder shows its limit: its skin's long thin triangles bound the tetrahedra on them, which a pinned boundary cannot change, so the slivers of Netgen, TetGen and Gmsh only fall from 36, 128 and 112 to 29, 51 and 38, and native's from 40 to 31. It costs up to 0.2 s here, and since it optimises the least dihedral angle the count of tetrahedra under a scaled Jacobian of 0.2 can rise (the bunny's octree 23 to 40, the cylinder's Gmsh mesh 219 to 301); off by default.

![Cut-away views of the sphere's and the bunny's tetrahedra, coloured by scaled Jacobian](/images/tetrahedralize_backends_cutaway.png)

TetGen, Gmsh and fTetWild appear only when their programs are installed and Netgen when built in or added, so a run elsewhere has the columns it can. The timings are a single machine's wall clock and the sizes come from one run each, so read the ordering, not the third digit.

### Harder skins

The same notebook then takes three skins that are not kind to a mesher, each backend once with its defaults:

- **needles**: a round plate 0.05 thick whose two faces are fanned out from one corner of the rim, as exported CAD faces often are; the two fans start at different corners, so their needles cross above one another;
- **gap**: a ball inside a ball, two regions, a hundredth of the radius apart at the closest;
- **gyroid**: a wall along a gyroid, cut by a ball, with 16 handles and triangles up to 900 times as long as they are high.

![The three skins, and the native backend's tetrahedra cut open and coloured by their least dihedral angle](/images/tetrahedralize_backends_hard.png)

| skin | backend | tets | time s | kept | distance % | volume error % | least dihedral | flat | under 5 degrees |
|---|---|---:|---:|:-:|---:|---:|---:|---:|---:|
| needles | octree | no mesh | | | | | | | |
| needles | ftetwild | 848 | 1.89 | no | 0.06 | -0.14 | 14.35 | 0 | 0 |
| needles | native | 1,408 | 0.46 | yes | 0 | 0 | 1.11 | 0 | 69 |
| needles | netgen | 1,596 | 8.66 | yes | 0 | 0 | 0.04 | 307 | 709 |
| needles | tetgen | 679 | 0.34 | yes | 0 | 0 | 0.03 | 258 | 359 |
| needles | gmsh | 1,076 | 0.66 | yes | 0 | 0 | 0.00 | 557 | 699 |
| gap | octree | 27,236 | 27.55 | no | 0.28 | -0.43 | 8.59 | 0 | 0 |
| gap | ftetwild | 11,012 | 2.37 | no | 0.06 | -0.09 | 10.97 | 0 | 0 |
| gap | native | 15,966 | 0.15 | yes | 0 | 0 | 5.75 | 0 | 0 |
| gap | netgen | 8,736 | 0.35 | yes | 0 | 0 | 5.75 | 0 | 0 |
| gap | tetgen | 10,402 | 0.19 | yes | 0 | 0 | 5.75 | 0 | 0 |
| gap | gmsh | 11,714 | 0.29 | yes | 0 | 0 | 5.75 | 0 | 0 |
| gyroid | octree | 27,092 | 1.08 | no | 2.80 | -1.22 | 0.28 | 12 | 27 |
| gyroid | ftetwild | 41,622 | 23.14 | no | 0.27 | -0.01 | 10.27 | 0 | 0 |
| gyroid | native | 22,687 | 0.55 | yes | 0 | 0 | 1.73 | 0 | 75 |
| gyroid | netgen | 13,820 | 1.64 | yes | 0 | 0 | 0.08 | 33 | 156 |
| gyroid | tetgen | 13,964 | 0.18 | yes | 0 | 0 | 0.06 | 52 | 206 |
| gyroid | gmsh | 12,627 | 0.56 | yes | 0 | 0 | 0.06 | 42 | 194 |

"Flat" counts the tetrahedra with a dihedral angle under 1 degree. The distance is in percent of the skin's size.

![Least dihedral angle by backend and skin](/images/tetrahedralize_backends_hard_angles.png)

- **Needles and thin triangles** are where the backends that keep the skin part: native is the only one of them without a flat tetrahedron on the plate and the gyroid. Its least angles are small there all the same, 1.1 and 1.7 degrees, but few tetrahedra have such angles: 5 percent of the plate's are under 5 degrees, against 44 to 65 percent for the other three.
- **The gap** troubles none of them. The four that keep the skin end at the same least angle.
- **Moving the skin helps most.** fTetWild has no angle under 10 degrees on any of the three, for a distance of 0.06 to 0.27 percent of the size. The octree loses the plate, which is thinner than its cells, and leaves 12 flat tetrahedra on the gyroid.

## Options and report

| option | meaning |
|---|---|
| `backend` | `auto` (Netgen when built in, else the octree backend, with a warning), `netgen`, `octree`, `native`, or a registered mesher's name (`tetgen`, `gmsh`, `ftetwild`, `cdt`, `delmesher`; `tetrahedralize_backends()`) |
| `max_size` | the largest edge asked of the tetrahedra (0: none) |
| `max_volume` | the largest volume asked of a tetrahedron (0: none) |
| `grading` | how fast the size grows away from the surface, in `[0, 1]` (0.3; Netgen and native) |
| `optimize_steps` | passes of the backend's volume optimisation, 0 to 100 (3) |
| `max_cells` | refuse a result of more tetrahedra (50,000,000); native clears flat tetrahedra only as far as that allows |
| `post_optimize` | after the backend, `optimize_volume` (worst-element objective) on each region, the boundary and its points pinned (`false`) |
| `face_array` | the cell data naming each triangle's CAD face (`cad:face`) |
| `strict_boundary` | fail when points had to be added on the surface (native), rather than report it (`false`) |
| `resolve_intersections` | mend a surface that crosses itself first, rather than refuse it (`false`) |
| `split_surface` | put points on the surface's edges where that clears a flat tetrahedron (native; not with `strict_boundary`; `false`) |

The report has `num_tetrahedra`, `num_points` (every point), `num_new_points` (of those, not the input's: every point with the octree and fTetWild backends), `num_regions`, `num_boundary_triangles`, `boundary_preserved`, `hausdorff_to_surface`, `min_dihedral_deg` and `max_dihedral_deg`, `volume` (the tetrahedra's total), `backend` (the one that ran), `num_boundary_points_added` and `boundary_subdivided` (native), `surface_changed`, `num_intersections_resolved` and `surface_deviation` (`resolve_intersections`), `num_flat_tetrahedra` and `num_forced_flat_tetrahedra`, and `warnings`.

## Other backends

Geogram (BSD-3) was the first candidate and was rejected: its `mesh_tetrahedralize`, the constrained tetrahedralisation of a closed surface, creates its Delaunay kernel as `Delaunay::create(3, "tetgen")`, and TetGen is AGPL-3.0, which this repository excludes from what it links, with CGAL's `Mesh_3` and Gmsh (GPL); TetGen and Gmsh are reachable as [external meshers](#external-meshers) instead, and so is fTetWild (MPL-2.0; Hu et al. 2020), the candidate recorded here before, which meshes within an envelope around the surface and reports `boundary_preserved` false and a Hausdorff distance. The exact constrained Delaunay tetrahedralisation of Diazzi, Panozzo, Vaxman and Attene (2023), on Attene's indirect predicates (Attene 2020), was the last candidate recorded here; its program is the `cdt` backend now.

A native constrained tetrahedralisation was a non-goal until the [`native`](#native-the-skin-kept-without-netgen) backend, which was let in on [measured conditions](./tetrahedralize_native_plan.md#the-gate).

## Bindings

| surface | entry |
|---|---|
| Python | `meshioplusplus.tetrahedralize(mesh, *, backend="auto", max_size=0.0, max_volume=0.0, grading=0.3, optimize_steps=3, max_cells=50_000_000, face_array="cad:face", post_optimize=False, strict_boundary=False, resolve_intersections=False, split_surface=False, return_report=False)`; `has_netgen()`, `tetrahedralize_backends()`; no numpy twin |
| C++ | `tetrahedralize(const Mesh&, const TetrahedralizeOptions&)` → `TetrahedralizeResult`, `tetrahedralize_has_netgen()`, `tetrahedralize_backends()` (`operations/tetrahedralize.hpp`); `add_tet_mesher`, `tet_mesher(name)`, `tet_mesher_names()` (`providers.hpp`) |
| C | `mio_tetrahedralize(mesh, &opts, &report)` with `mio_tetrahedralize_opts` (through `mio_tetrahedralize_opts_init`; `MIO_TETRAHEDRALIZE_BACKEND_NAMED` with `provider`) and `mio_tetrahedralize_report` (`backend_name`); `mio_has_netgen()`, `mio_tet_mesher_count()`, `mio_tet_mesher_name(i)` |
| Fortran | `mio_tetrahedralize(...)`, `mio_tet_mesher_count()`, `mio_tet_mesher_name(i)`, `mio_tetrahedralize_backend_name(report)`, see [Fortran](./fortran.md) |
| Julia | `tetrahedralize(mesh; backend, max_size, max_volume, grading, optimize_steps, max_cells, face_array)`, `tetrahedralize_backends()` |
| R | `mio_tetrahedralize(mesh, ...)`, `mio_tetrahedralize_backends()` |
| WASM | `tetrahedralize(mesh, {backend, maxSize, maxVolume, grading, optimizeSteps, maxCells, faceArray})`: Netgen in the full artifact (`hasNetgen()` is `true`), the octree backend in the lean one, where `backend: "netgen"` throws naming the full artifact; no external mesher |
| CLI | `tetrahedralize INFILE OUTFILE [--max-size H] [--max-volume V] [--grading G] [--optimize-steps N] [--max-cells N] [--face-array NAME] [--backend NAME] [--post-optimize] [--strict-boundary] [--resolve-intersections] [--split-surface] [--json]`, both CLIs; `meshioplusplus --version` lists the backends |
| MCP | `tetrahedralize(input_path, output_path, ...)`, reporting `netgen_available` and `backends_available` |
| Pipeline | `Tetrahedralize` with `Backend`, `MaxSize`, `MaxVolume`, `Grading`, `OptimizeSteps`, `MaxCells`, `FaceArray`, `PostOptimize`, `StrictBoundary`, `ResolveIntersections`, `SplitSurface` |

## References

- J. Schöberl, "NETGEN: an advancing front 2D/3D-mesh generator based on abstract rules", *Computing and Visualization in Science* 1 (1997).
- F. Labelle and J. R. Shewchuk, "Isosurface stuffing: fast tetrahedral meshes with good dihedral angles", *ACM Transactions on Graphics* 26 (2007).
- B. M. Klingner and J. R. Shewchuk, "Aggressive tetrahedral mesh improvement", *Proceedings of the 16th International Meshing Roundtable* (2007).
- P. Alliez, D. Cohen-Steiner, M. Yvinec and M. Desbrun, "Variational tetrahedral meshing", *ACM Transactions on Graphics* 24 (2005).
- L. A. Freitag and C. Ollivier-Gooch, "Tetrahedral mesh improvement using swapping and smoothing", *International Journal for Numerical Methods in Engineering* 40 (1997).
- Y. Hu, T. Schneider, B. Wang, D. Zorin and D. Panozzo, "Fast tetrahedral meshing in the wild", *ACM Transactions on Graphics* 39 (2020).
- L. Diazzi, D. Panozzo, A. Vaxman and M. Attene, "Constrained Delaunay tetrahedrization: a robust and practical approach", *ACM Transactions on Graphics* 42 (2023).
- P. L. George, F. Hecht and E. Saltel, "Automatic mesh generator with specified boundary", *Computer Methods in Applied Mechanics and Engineering* (1991), [doi:10.1016/0045-7825(91)90017-Z](https://doi.org/10.1016/0045-7825(91)90017-Z).
- P. L. George, H. Borouchaki and E. Saltel, "'Ultimate' robustness in meshing an arbitrary polyhedron", *International Journal for Numerical Methods in Engineering* (2003), [doi:10.1002/nme.808](https://doi.org/10.1002/nme.808).
- M. Attene, "Indirect predicates for geometric constructions", *Computer-Aided Design* 126 (2020).
- Q. Zhou and A. Jacobson, "Thingi10K: a dataset of 10,000 3D-printing models", arXiv:1605.04797 (2016).
