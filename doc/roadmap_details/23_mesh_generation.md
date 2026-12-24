<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 23. Mesh generation {#mesh-generation}

*Admission: the generators and remeshers of the core, worked on together in December 2026 from the published methods. Everything here is byte-identical across parallel backends, thread counts and mesh backends, decides with the exact predicates of `detail/predicates.hpp`, and breaks ties by a total order on the input. No source of TetGen, Triangle, Gmsh, CGAL, CDT, DelOptim or Indirect_Predicates is read; those run as separate programs, to compare.*

Closed: 23.1 (`remesh` needles and quadric vertices, `remesh_volume` by real stuffing, conforming nested regions), 23.2 (`delaunay_3d`, the options of `delaunay_2d`), 23.3 (native tetrahedra that keep the skin, [plan](../tetrahedralize_native_plan.md)), 23.4 (hexahedra on other grids, weak balance), 23.5 (dual contouring), 23.6 (`adapt_surface`), 23.7 (vertex insertion and small polyhedron reconnection). What was measured and not taken is on each operation's page under *Measured and parked*.

### 23.8 Voronoi polyhedra (`tet_to_poly(dual="voronoi")`) {#voronoi-polyhedra}

The median dual of `tet_to_poly` has interior faces that are not planar in general. Finite volumes want planar faces orthogonal to the line between the two cell centres, which a Voronoi dual has by construction. The [design](../voronoi_plan.md) holds the comparison of Yan et al. (2013) and VoroCrust (2020), sharp features, short edges and what `check_conformity` says of the result. Two of its sources could be checked by abstract and record only; read them in full before starting 23.8.2.

- **Reuse.** `detail/dt3d.hpp` (Delaunay tetrahedra), `detail/predicates.hpp` and `detail/expansion.hpp` (exact signs; the clipping needs predicates on circumcentres, which do not exist yet), `operations/tet_poly.hpp` (the polyhedral output and the boundary cells), `check_conformity`.

### 23.9 The angle bound of `octree_mesh` where a tetrahedron has all its vertices on the skin {#octree-stuffing-bound}

Labelle and Shewchuk bound the angles of the tetrahedra their stencils cut. A lattice tetrahedron whose four vertices are all warped onto the surface is not cut: whether it is inside is a choice, and its shape is whatever four warps left. Random closed shapes found some outside the bound, all lying along the surface. `remesh_volume` leaves those out (`num_tets_rejected`), and 240 shapes then stay between 10.88 and 164.68 degrees. `octree_mesh` was left alone in that work, because its output is pinned.

- **Reuse.** The rejection in `src/cpp/src/operations/remesh_volume.cpp`; `detail/isosurface_stuffing.*`, which both operations share.
