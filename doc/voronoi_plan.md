# Voronoi polyhedra: design

How meshio++ turns a tetrahedral mesh into Voronoi polyhedra, and why this way: the design behind [`tet_to_poly(dual="voronoi")`](./tet_poly.md), written before the code; [what was built](#what-was-built) says where they differ. It compares clipping Voronoi cells at the skin (Yan, Wang, Lévy and Liu 2013) with placing seeds so that nothing has to be clipped (VoroCrust, Abdelkader et al. 2020), and ends with a recommendation.

## Why the median dual is not enough

[`tet_to_poly`](./tet_poly.md) builds the median dual: one polyhedron per vertex, its interior faces rings of tetrahedron and triangle centroids. It works on any tetrahedral mesh, but a ring of centroids is not planar in general, and the face between two cells is not orthogonal to the line between their centres. A two-point flux in a finite volume scheme is consistent only when it is. In a Voronoi diagram both hold by construction: the face between the seeds `a` and `b` lies in their bisector plane. The price is that a cell is no longer a rearrangement of the tetrahedra around its vertex, so the skin has to be dealt with.

The interior part is within reach. The tetrahedra of [`delaunay_3d`](./hull.md) are the dual of the Voronoi diagram: a face per edge, a vertex per tetrahedron, at its circumcentre. The kernel already breaks ties by a total order on the points, so cospherical points, whose circumcentres coincide, give the same combinatorics on every backend; coincident circumcentres are then one point with several tetrahedra, and the faces between them have no area.

## Two ways to meet the skin

| | Clip the cells | Seeds on both sides |
|---|---|---|
| Idea | Take the Voronoi diagram of the seeds and intersect each cell that reaches the skin with the inside of the surface | Cover the surface with balls and put seeds in pairs, mirrored on both sides, where the balls meet: the faces between the two of a pair are the surface |
| The skin afterwards | The input triangles, cut along the cells | A new surface through the samples, isotopic to the input when the samples are dense enough |
| Cells | Convex inside; at the skin whatever the cut leaves, possibly not convex, not star-shaped or in several pieces | All convex, all Voronoi cells of their seeds |
| Orthogonality | Kept: the cuts add faces on the skin and shorten the others, but move none | Kept |
| Input | Any closed surface the inside test accepts, and any seeds | Needs a size field that varies slowly and respects every sharp feature |
| Work here | Intersecting convex cells with triangles; the pieces exist (`detail/cdt2d`, `detail/polyhedron`, the exact predicates) | A covering with its own refinement loop, new to this code base |

**Clipping.** Yan et al. find the cells that reach the skin by walking from cell to neighbouring cell along the surface, so the cost follows the skin, not the volume. The hard part is robustness. A Voronoi vertex is a circumcentre, not an input point, so asking on which side of a triangle it lies is a predicate on a derived point. The constrained mesher of phase 3 meets the same problem with points on edges and answers it with expansions (`detail/expansion.hpp`); a circumcentre is a quotient of determinants of the seeds, so the same arithmetic serves, with higher degree. No tolerance is needed in the decisions.

**Seeds on both sides.** VoroCrust protects corners first, then creases, then covers the smooth patches, each with balls whose radii follow the size field. Its authors show that the reconstruction is isotopic to the surface and that the cells have bounded fatness under their sampling conditions. For meshio++ two properties count against it. The input's triangles are not kept: every other mesher here that touches a skin either keeps it or reports a distance to it. And the seeds near the skin are dictated by the covering, so an existing tetrahedral mesh cannot be converted; it is a mesher, not a dual.

## Sharp features

A clipped cell whose seed sits on a crease is cut by both faces of the crease and keeps it exactly, as the median dual does. A seed *near* a crease but not on it is the problem: at a concave crease its cell can reach around the corner, and the clipped piece is not convex or falls into two parts. The remedy is to seed the features: with the vertices of a conforming tetrahedral mesh as seeds, every corner and every point of a crease is one. A cell in several parts is then split into one cell per part, the rule `tet_to_poly` already follows for pinched vertices (`num_split_vertices`). At concave creases a cell is cut along the crease's bisector or left non-convex and counted; the report says which.

VoroCrust reproduces creases as edges of the new surface, by balls centred on them. The size of the balls shrinks towards a sharp corner, so small angles cost cells.

## Short edges

Both ways share the real weakness of Voronoi cells: two tetrahedra with nearly the same circumsphere give an edge of nearly no length. Measured here on the vertices of three meshers' results, as the share of Voronoi edges below 1% and 5% of the median edge `h` of the tetrahedra:

| Seeds | Below 1% | Below 5% | Below 5%, away from the skin | Circumcentres outside |
|---|---|---|---|---|
| Unit ball, `tetrahedralize` native | 1.4% | 6.2% | 5.3% | 0.03% |
| Unit ball, Netgen | 1.3% | 6.2% | 6.6% | 0.00% |
| Unit ball, octree (stuffing) | 0.1% | 1.5% | 0.0% | 0.85% |
| Box, `tetrahedralize` native | 9.7% | 19.1% | 12.0% | 0.98% |
| Box, Netgen | 15.4% | 18.9% | 6.0% | 2.56% |
| Box, octree (stuffing) | 15.2% | 17.2% | 0.0% | 0.00% |

Isosurface stuffing's interior is a body-centred cubic lattice, whose Voronoi cells are truncated octahedra, so away from the skin it has no short edge at all. That settles the choice of seeds: **the stuffing lattice inside, the skin's points on it.** On a flat, regular skin many points are cospherical and the edges have exactly no length; those merge into one vertex without moving anything.

What remains is collapsed: the two ends of an edge shorter than a given share of `h` become one point. That tilts the faces around it, so the orthogonality is lost there by a known angle; the report gives the number collapsed and the largest angle. Optimising the seeds against short edges (Sieger, Alliez and Botsch 2010, in the plane) is the alternative and is left out: it moves points the user gave.

## What `check_conformity` says

[`check_conformity`](./check_conformity.md) looks for hanging nodes, partial overlaps and unwelded pairs. A Voronoi cell passes if the vertices are shared by construction, indexed by tetrahedron and not found by their coordinates. Two rules keep it so:

- A clipped edge adds its crossing point to *every* face around the edge, on every cell, or the neighbour sees a hanging node. The crossing is therefore made once per pair of Voronoi edge and skin triangle.
- Coincident circumcentres are merged before the faces are written. Left apart they are unwelded pairs, and with a tolerance the check would call them so even when they differ by rounding.

Faces with four or more corners are planar up to the rounding of the circumcentres; [polyhedra](./polyhedra.md#non-planar-faces) describes what the readers and the measures do with the rest. A collapse breaks planarity by the reported amount, never conformity.

## Recommendation

Clip, with the seeds from a conforming tetrahedral mesh: `tet_to_poly(mesh, dual="voronoi")`, the median dual staying the default. In steps:

1. Interior cells from the Delaunay tetrahedra of the mesh's vertices, with exact ties merged. **S**
2. Clipping of the cells that reach the skin, by exact predicates on circumcentres. A mesh whose tetrahedra are not Delaunay is accepted: its vertices are the seeds, its boundary the skin. **L**
3. Splitting cells in several parts, the count of cells that are not convex, and the angle between each face and the line of its centres in the report. **M**
4. Collapsing short edges, off by default. **S**

Done when `check_conformity` is clean, the volume equals the tetrahedra's to rounding, and every face without a collapse is orthogonal to its centres' line to rounding, on the shapes of the [meshing comparison](./notebooks.md). VoroCrust stays out: it would add a surface sampler with its own guarantees and could not keep the skin.

## What was built

The four steps of the recommendation, in the core-private `detail/voronoi_clip.*`:

- **The vertices are symbols.** Each is an input vertex, a bisector on an edge of the skin, a Voronoi edge through a triangle of the skin, or a Voronoi vertex, and is made once from what defines it. That is what keeps the result conforming, rather than a search by coordinates.
- **The decisions are exact and have no ties.** The predicates are polynomials of the coordinates, evaluated in doubles with an error bound and then in expansions. Where one is zero, the seeds' heights are raised by the infinitesimals `delaunay_3d` breaks its ties with, so all the decisions belong to one diagram in general position. A circumcentre exactly on the skin, as every box has, is no case of its own.
- **Each region is clipped by its own boundary**, so the cells of two regions meet on the interface between them.
- **What the perturbation held apart is merged afterwards**, and faces left without an area are dropped.
- **Cells are left non-convex at concave creases** and counted, not cut along the bisector.

The seeds are the mesh's own vertices: a mesh from `octree_mesh` or `remesh_volume` with stuffing brings the lattice the table above favours, and no lattice is made here.

## Sources

- D.-M. Yan, W. Wang, B. Lévy and Y. Liu, *Efficient computation of clipped Voronoi diagram for mesh generation*, Computer-Aided Design 45(4), 843–852, 2013. doi:10.1016/j.cad.2011.09.004.
- A. Abdelkader et al., *VoroCrust: Voronoi Meshing Without Clipping*, ACM Transactions on Graphics 39(3), article 23, 2020. [arXiv:1902.08767](https://arxiv.org/abs/1902.08767).
- D. Sieger, P. Alliez and M. Botsch, *Optimizing Voronoi Diagrams for Polygonal Finite Element Computations*, 19th International Meshing Roundtable, 335–350, 2010.

VoroCrust was read in full before the clipping was finished, and what this page says of it holds: its balls cover corners, then creases, then smooth patches, it keeps every sharp feature but remeshes the surface between them, and it makes the same point about clipping, that a cell clipped at a sharp feature need not be convex. It names short edges as its own main limitation too. The other two are cited from their abstracts and bibliographic records. The walk from cell to cell along the skin was worked out from the description above, not from the text of Yan et al.
