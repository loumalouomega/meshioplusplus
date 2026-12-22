<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 22. Mesh repair {#mesh-repair}

*Admission: defects that [`diagnose`](../diagnose.md) reports and no operation mends, and defects mended by a pass that reports them differently. Added in December 2026. Everything is implemented from published papers and permissively licensed sources: no code of CGAL's GPL packages, MeshFix, VCGlib, MeshLab or ManifoldPlus is read or copied, and there is no new required dependency. Each item lands alone by [checklist O](./guide_and_checklists.md#landing-checklists), leaves the default output of `repair` and `clean` bit-identical, returns the input unchanged when it has nothing to do, and is tested on the shared fixtures of `tests/cpp/repair_fixtures.hpp` and `tests/python/repair_meshes.py`.*

### 22.1 Weld and degenerate options of `clean` **S** {#clean-options}

- **State today.** `clean` (`operations/clean.hpp`) welds to an absolute `atol` only, drops a cell below a fixed measure of 1e-14 and keeps the first point's data. [`diagnose`](../diagnose.md) counts zero-area cells to its own tolerance, so it can report cells that `clean` keeps. `mio_clean` has no option struct.
- **Steps.**
  - **22.1.1 Options.** `rtol` (a fraction of the bounding-box diagonal, off by default), `degenerate_area` (`None` is today's measure) and `point_data_merge` (`first` or `mean`), in `CleanOptions`, the numpy twin and a new `mio_clean_ex`. `CleanOptions` grows, so the ABI moves unless the layout change ships with another one.
- **Done when.** Points jittered by 1e-10 of the diagonal weld at `rtol=1e-9` and not at `1e-12`, `clean(degenerate_area=…)` leaves no zero-area cell for `diagnose`, and the digests of the default options do not move.

### 22.2 Cut non-manifold edges: `split_non_manifold` **S–M** {#split-non-manifold}

- **State today.** `repair` copies a point whose triangles form several fans; an edge of three or more triangles is counted and left. `detail/surface_topology.hpp` has the edges, fans and components of such a surface.
- **Steps.**
  - **22.2.1 Points.** Move the fan splitter of `repair.cpp` to a shared helper with identical output.
  - **22.2.2 Edges.** Sort the cells around the edge by exact orientation, pair neighbours that walk it in opposite directions, and give each further pair and each single cell its own copies of the two points, appended after the original ones (Attene 2010, the paper only).
- **Done when.** Three triangles on one edge and two tetrahedron skins sharing an edge have no non-manifold edge or point afterwards, with the same cells and geometry, and `repair`'s digests do not move.

### 22.3 Hole filling as its own operation: `fill_holes` **M** {#fill-holes}

- **State today.** `repair(fill_style="flat"|"curved")` fills with Liepa's minimum-area triangulation, refinement and fairing (`detail/hole_fill.hpp`); the hole's size is limited by its edges only, and a loop through a pinched point is skipped.
- **Steps.**
  - **22.3.1 The operation.** `fill_holes(mesh, *, max_hole_edges, max_hole_size, fill_style, refine, density, keep_boundaries)`, closing walks at pinched points into simple loops, never adding an edge of three cells, and marking the new cells.
  - **22.3.2 The dihedral weight.** Liepa's lexicographic (largest dihedral angle, area) weight as an option, since today's fills minimise the area alone (Liepa 2003).
- **Done when.** A cube without one side gets its volume back to 1e-12, a sphere without a cap is closed closer to the sphere by the curved fill than by the fan, an open sheet larger than `max_hole_size` stays open, and `repair`'s digests do not move.

### 22.4 Outward orientation of nested bodies, and mirrored volume cells: `fix_cell_orientation` **M** {#fix-orientation}

- **State today.** `repair` turns every closed component outward, the wall of a cavity included; `diagnose` finds which components are cavities (`detail/component_nesting.hpp`) and counts mirrored and tangled volume cells apart. `flip_normals` mirrors a whole region, with the node tables of `detail/cell_flip.hpp`.
- **Steps.**
  - **22.4.1 Surfaces.** An `orient` option of `repair` (`consistent`, `outward`, `none`) in which a component inside an odd number of others faces inward, beside the two flags it has.
  - **22.4.2 Volume cells.** `fix_cell_orientation(mesh)` mirrors the cells whose corners are all negative, higher-order ones included, and leaves the tangled ones to `untangle`, named in the report.
- **Done when.** Two nested spheres get the volume of the hollow body, a mirrored cell of every type gets a positive one with its cell data in place, and a tangled hexahedron is left and reported.

### 22.5 Stitch borders and T-junctions: `stitch` **M** {#stitch}

- **State today.** `clean(weld=True)` merges points and knows nothing of borders; `check_conformity` and `diagnose` find T-junctions and nothing removes them.
- **Steps.**
  - **22.5.1 Borders.** Pair border edges that face each other within the tolerance and merge their points, never two points of one cell and never into an edge of three cells.
  - **22.5.2 T-junctions.** Split a border edge at a border point that lies on it, and its cell with it, the parts keeping the cell's data and regions.
- **Done when.** Two strips with a T-junction have no border along the seam afterwards, with their area kept to 1e-12, and a second run changes nothing.

### 22.6 Remove needles and caps: `remove_degenerate_faces` **M** {#remove-degenerate-faces}

- **State today.** `diagnose` counts needles and caps; no operation removes them. `decimate` has the link condition and the guard against turned normals.
- **Steps.**
  - **22.6.1 The operation.** Collapse a needle's short edge where the link condition holds and no normal turns, flip a cap's long edge where that improves the least angle, and split it otherwise, with borders and feature edges kept (Botsch and Kobbelt 2001).
- **Done when.** The needles and caps put into a flat grid are gone, with its area and border unchanged, within `max_iterations`.

### 22.7 Remove self-intersections: `resolve_self_intersections` **M** {#resolve-self-intersections}

- **State today.** `find_intersections` finds them exactly; `mesh_boolean` joins closed bodies through the optional Manifold provider; a single surface that cuts itself has no remedy in the core.
- **Steps.**
  - **22.7.1 Remove and refill.** Delete the cells that meet and a ring around them, cut what is non-manifold (22.2), fill the holes (22.3), and repeat while the count falls (Attene 2010 and 2014, the papers only).
  - **22.7.2 Limits.** Say on the page that it is no boolean union, and name the alternatives for a heavily tangled soup.
- **Done when.** Two overlapping cubes in one mesh come out manifold, with no pair left or the remaining ones reported, and the loop always ends.

### 22.8 `repair` as a ladder with a diagnosis before and after **S–M** {#repair-ladder}

- **State today.** `repair` runs its three passes once and reports a few counts before and after.
- **Steps.**
  - **22.8.1 The ladder.** A `steps` option running clean, 22.2, 22.4, 22.5, 22.3, 22.6 and, when asked, 22.7 and `remove_islands`, repeated for at most `max_rounds` while `diagnose`'s counts fall; the report holds the diagnosis before and after, one entry per step, the rounds and `fully_repaired`. Today's call stays the default.
- **Done when.** A torus passes through untouched, each broken fixture of `tests/cpp/repair_fixtures.hpp` that is repairable ends with the verdict `clean`, and the default call's digests do not move.

### 22.9 A watertight wrap of a triangle soup: `wrap` **L, design pass first** {#wrap}

- **State today.** `shrinkwrap` projects one mesh onto another and `compute_sdf` with `isosurface` gives a closed surface on a uniform grid. Nothing turns a soup with gaps and overlaps into a closed manifold at a chosen resolution.
- **Steps.**
  - **22.9.1 Design.** Decide between the half level of the winding number on an octree and a wrap, from the papers only (Huang, Zhou and Guibas 2020; Portaneri et al. 2022), and what `octree_mesh` already covers.
  - **22.9.2 The operation.** The chosen surface, optionally projected back with a guard against turned cells; the data of the input is not kept, as in `remesh`.
- **Done when.** A soup with gaps and overlapping bodies gives a surface whose verdict is `clean`, within the chosen distance of the input.

### 22.10 `untangle` for wedges and pyramids **S–M** {#untangle-wedges}

- **State today.** `untangle` moves the points of tetrahedra and hexahedra; wedges and pyramids stay as they are.
- **Steps.**
  - **22.10.1 Corners.** The untangling functional over the corner simplices of wedges and pyramids.
  - **22.10.2 Second-order cells.** Report the sign of the Jacobian at the corners and nodes of quadratic cells, without moving them; moving them is 16.1.
- **Done when.** A wedge and a pyramid mesh with a pushed interior point have only positive corners afterwards.

### Order and references

22.1 to 22.7 are independent of each other except that 22.7 needs 22.2 and 22.3; 22.8 comes after the steps it runs; 22.9 and 22.10 are optional.

- M. Attene, *A lightweight approach to repairing digitized polygon meshes*, The Visual Computer 26, 1393–1406, 2010.
- M. Attene, *Direct repair of self-intersecting meshes*, Graphical Models 76, 2014, <https://doi.org/10.1016/j.gmod.2014.09.002>.
- P. Liepa, *Filling Holes in Meshes*, SGP 2003, <https://doi.org/10.2312/SGP/SGP03/200-206>.
- M. Botsch and L. Kobbelt, *A robust procedure to eliminate degenerate faces from triangle meshes*, VMV 2001, 283–290.
- A. Jacobson, L. Kavan and O. Sorkine-Hornung, *Robust inside-outside segmentation using generalized winding numbers*, 2013, <https://doi.org/10.1145/2461912.2461916>.
- G. Barill et al., *Fast winding numbers for soups and clouds*, 2018, <https://doi.org/10.1145/3197517.3201337>.
- J. Huang, Y. Zhou and L. Guibas, *ManifoldPlus: A Robust and Scalable Watertight Manifold Surface Generation Method for Triangle Soups*, 2020, arXiv:2005.11621.
- C. Portaneri et al., *Alpha Wrapping with an Offset*, ACM Transactions on Graphics 41, 2022.
