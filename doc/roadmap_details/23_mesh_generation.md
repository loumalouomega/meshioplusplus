<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 23. Mesh generation {#mesh-generation}

*Admission: the generators and remeshers of the core, worked on together in December 2026 from the published methods. Everything here is byte-identical across parallel backends, thread counts and mesh backends, decides with the exact predicates of `detail/predicates.hpp`, and breaks ties by a total order on the input. No source of TetGen, Triangle, Gmsh, CGAL, CDT, DelOptim or Indirect_Predicates is read; those run as separate programs, to compare.*

Closed: 23.1 (`remesh` needles and quadric vertices, `remesh_volume` by real stuffing, conforming nested regions), 23.2 (`delaunay_3d`, the options of `delaunay_2d`), 23.3 (native tetrahedra that keep the skin, [plan](../tetrahedralize_native_plan.md)), 23.4 (hexahedra on other grids, weak balance), 23.5 (dual contouring), 23.6 (`adapt_surface`), 23.7 (vertex insertion and small polyhedron reconnection), 23.8 (Voronoi polyhedra, [design](../voronoi_plan.md)), 23.9 (the angle bound of `octree_mesh` along the skin), 23.10 (shells inside the solid), 23.11 and 23.12 (hexahedra at interfaces, and the last repair), 23.13 (the angle bound with both sides kept), 23.14 (`stuffing` as the default), 23.16 (`adapt_surface`'s bounds and `avoid_intersections`), 23.17 (dual contouring at creases, and faces that cross). What was measured and not taken is on each operation's page under *Measured and parked*.

### 23.15 Native tetrahedra: the flat cells still left {#native-tetrahedra-limits}

The [plan](../tetrahedralize_native_plan.md) holds the method and the numbers. The licence rule above applies here most of all: TetGen and `cdt` are run to compare, not read.

- **Reuse.** `detail/tet_plc.*` (recovery), `detail/tet_native.*` (lattice, attempts, the proof that a flat tetrahedron is forced), `detail/tet_unflatten.*` (clearing flat and turned tetrahedra), `detail/tet_peel.*` (caps on triangles with no room behind them), `detail/tet_fan.*` (the proof for narrow edges), `detail/tet_lift.*` (all the points around a flat tetrahedron moved at once), `resolve_self_intersections` and `find_intersections`; the weekly `tet_corpus.yml` job runs the sample.
