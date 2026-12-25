<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 23. Mesh generation {#mesh-generation}

*Admission: the generators and remeshers of the core, worked on together in December 2026 from the published methods. Everything here is byte-identical across parallel backends, thread counts and mesh backends, decides with the exact predicates of `detail/predicates.hpp`, and breaks ties by a total order on the input. No source of TetGen, Triangle, Gmsh, CGAL, CDT, DelOptim or Indirect_Predicates is read; those run as separate programs, to compare.*

Closed: 23.1 (`remesh` needles and quadric vertices, `remesh_volume` by real stuffing, conforming nested regions), 23.2 (`delaunay_3d`, the options of `delaunay_2d`), 23.3 (native tetrahedra that keep the skin, [plan](../tetrahedralize_native_plan.md)), 23.4 (hexahedra on other grids, weak balance), 23.5 (dual contouring), 23.6 (`adapt_surface`), 23.7 (vertex insertion and small polyhedron reconnection), 23.9 (the angle bound of `octree_mesh` along the skin), 23.10 (shells inside the solid). What was measured and not taken is on each operation's page under *Measured and parked*.

### 23.8 Voronoi polyhedra (`tet_to_poly(dual="voronoi")`) {#voronoi-polyhedra}

The median dual of `tet_to_poly` has interior faces that are not planar in general. Finite volumes want planar faces orthogonal to the line between the two cell centres, which a Voronoi dual has by construction. The [design](../voronoi_plan.md) holds the comparison of Yan et al. (2013) and VoroCrust (2020), sharp features, short edges and what `check_conformity` says of the result. Two of its sources could be checked by abstract and record only; read them in full before starting 23.8.2.

- **Reuse.** `detail/dt3d.hpp` (Delaunay tetrahedra), `detail/predicates.hpp` and `detail/expansion.hpp` (exact signs; the clipping needs predicates on circumcentres, which do not exist yet), `operations/tet_poly.hpp` (the polyhedral output and the boundary cells), `check_conformity`.

### 23.11 `octree_mesh`: positive cells between cleaved, graded hexahedra {#hex-graded-cleaving}

The interface of each material is pillowed on both sides, and in a graded grid the cells next to it come from the dual schemes, whose shapes are less regular than a uniform grid's. The case is `box` of side 1 centred in `icosa_sphere(1, 4)`, `min_size=0.1`, `max_size=0.4`, `conformity="cleaving"`: 6 of 6,619 cells are inverted after four retries (worst scaled Jacobian -0.149), where `hex_grading="uniform"` gives 7,320 cells and 0.546.

- **Reuse.** `src/cpp/src/operations/octree_mesh_hex.cpp` (interfaces, pillows and the retry loop), `om_box_in_ball` in `tests/cpp/octree_mesh_fixtures.hpp`.

### 23.12 `octree_mesh`: hexahedra that stay poor on every grid {#hex-connectivity}

A pillow cell squeezed against the skin has no position in which all its corners are positive, so neither the fit nor the untangler can help. Refining around it repairs most cases by changing the grid; the ones that remain sit at a thin ear (the bunny) or keep meeting the same pattern (the cylinder).

- **Reuse.** `num_hex_retries` and the ranking of the retries; the pillowing and the dual schemes of `octree_mesh_hex.cpp`; [`untangle`](../untangle.md) for the last step.

### 23.13 The angle bound where the outside or an interface is kept {#stuffing-bound-both-sides}

`stuff_flat_on_surface` (`detail/isosurface_stuffing.*`) finds the tetrahedra. They lie along the skin, so either side can have them and the boundary moves by less than a cell's fraction; what cannot be had is a mesh that fills both sides without them. Refusing a warp gives up the bound for the cut tetrahedra around that vertex, so 23.13.1 is a measurement before it is a change.

### 23.14 `remesh_volume`: `stuffing` as the default, and shells inside others {#remesh-volume-default}

The default was kept in December 2026: a released default does not move outside a major release that announces it. The numbers for both methods are in [remesh_volume](../remesh_volume.md#the-two-methods-measured).

- **Reuse.** `octm_drop_buried_shells` in `src/cpp/src/operations/octree_mesh.cpp`; the determinism and instruction baselines have a row per method already.

### 23.15 Native tetrahedra: the surfaces still refused, and the flat cells {#native-tetrahedra-limits}

The [plan](../tetrahedralize_native_plan.md) holds the method and the numbers. The licence rule above applies here most of all: TetGen and `cdt` are run to compare, not read.

- **Reuse.** `detail/tet_plc.*` (recovery), `detail/tet_native.*` (lattice and attempts), `resolve_self_intersections` and `find_intersections`; the weekly `tet_corpus.yml` job runs the sample.

### 23.16 `adapt_surface`: speed, and sheets that touch {#adapt-surface-speed}

The numbers are in [adapt_surface](../adapt_surface.md#measured), from `tools/adapt_surface_bench.py`.

- **Reuse.** The envelope items of `adapt_volume` ([5.51](../roadmap.md#perf-adapt-envelope)); `find_intersections`' exact triangle test.

### 23.17 Dual contouring: creases, and faces that cross {#dual-contouring-creases}

The table in [isosurface](../isosurface.md#dual-contouring-method-dual) separates the two errors: with the exact gradient the mean distance falls to 2.7e-4 while the largest stays at 0.017, at the corners.

- **Reuse.** `detail/dual_contour.*` (the truncated eigenvalue solve), `find_intersections`.
