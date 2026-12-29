# Native tetrahedra that keep the skin: plan and gate

The design of `tetrahedralize`'s [`native` backend](./tetrahedralize.md#native-the-skin-kept-without-netgen), and the measurement that decided whether to expose it. Constrained tetrahedralisation was a [non-goal](./roadmap.md#non-goals-and-decisions-taken) until a native boundary recovery on the core's own predicates, within a stated size, was measured against Netgen on the Thingi10K sample. The numbers are [below](#the-gate).

## The method

The code is written from the papers. No source of TetGen, CGAL, Gmsh or the authors' own CDT and DelOptim was opened for it, since their licences (AGPL, GPL, LGPL) do not fit this one.

1. **Check.** Triangles that cross are found first, by [`find_intersections`](./find_intersections.md), and refused naming the pair. A point of the surface that lies on another triangle is refused by name later on, when that triangle is reached.
2. **Points.** The Delaunay tetrahedra of the surface's points, by the exact kernel behind [`delaunay_3d`](./hull.md#delaunay-3d) (`detail/dt3d.*`). Among cospherical points those cells are preferred that give the surface's own diagonals, so most of a flat side cut into triangles in any way comes out as it is.
3. **Edges.** An edge of the surface that the mesh lacks is flipped into place, the edges in its way taken out first (George, Hecht and Saltel 1991). Where that fails, the edge gets a point: the cells that its two halves cross are taken out and the hole is filled from the point. The point is held as `a + t (b - a)`, evaluated exactly with floating-point expansions (`detail/expansion.hpp`), so no decision depends on rounding. Where the pieces that are missing stop getting fewer (see [below](#since-then)), one that crosses more than 200 facets is halved instead.
4. **Triangles.** The edges through a missing triangle are flipped away. Failing that, the cells it passes through are taken out and the two halves of the hole filled, from one point that sees all of it or by gift wrapping, the fallback of Diazzi, Panozzo, Vaxman and Attene (2023) for the cavity expansion of Si and Gärtner, which can fail on valid input. A triangle that neither gives is met by points where edges of the mesh cross it, also exact. A point put inside earlier can lie exactly in the plane of a triangle still to come, which happens all the time on boxes; it steps aside first. If a triangle stays out of reach, or would need more than 1,000 points, it all starts again with a point on its longest edge, at most eight times, and in the end by splitting edges alone.
5. **Regions.** All shells are meshed as one complex. The triangles are walls, and the components between them are the regions, so neighbouring regions share their interface's points and triangles by construction.
6. **The inside.** A body-centred cubic lattice on a graded octree (the size at a point is the least, over the surface's vertices, of the mean edge length there plus `grading` times the distance), without the points too near the surface, inserted one by one with the walls held.
7. **Added points off the surface** (George, Borouchaki and Saltel 2003). A point put on an edge or a triangle moves inside, one copy to each side, and the triangle is whole again. The result is then rounded to doubles, and every tetrahedron checked with `orient3d`. When a point stays, the surface is tried again with points on the edges it was on, up to eight times, and a mesh with a few split triangles is only returned after that. When more than 100 points stay and rounding turns a tetrahedron over, the turned ones are cleared as the flat ones are in step 9; only when some are left is there no mesh, and the error says so.
8. **Quality.** `optimize_volume` with the boundary held still: `optimize_steps` steps of three sweeps, the first over the whole region and the later ones around the tetrahedra with a dihedral angle below 30 degrees.
9. **Flat tetrahedra.** Those with a dihedral angle under 1 degree are cleared one by one. A point is chosen, and a cavity is dug from the flat tetrahedron: while the tetrahedron on a facet of the cavity at that point would be turned over or flat, the one across that facet is taken in, as in the vertex insertion of Klingner and Shewchuk (2007). The best cavity met is filled from the point, judged by a sum over its tetrahedra and not by the worst of them, so that one the surface forces does not keep the others. The point is a new one, one that is there, or one inside that moves. What no single cavity clears is tried in chains: a cavity that loses by itself is filled all the same, then those that clear the flat tetrahedra it left, and the whole chain is kept only when the sum over the patch falls; otherwise it is taken back exactly. That serves flat neighbours that compete for the same room. The work is counted in tetrahedra judged, never in time, so where it ends does not depend on the machine. A mesh without a flat tetrahedron is left as it is, bit for bit.
10. **Splitting the surface**, with `split_surface` only. An edge of the surface beside a flat tetrahedron that is left gets a point, tried at a few places, and step 9's cavities follow around it. The points stay only if a flat tetrahedron goes; one flat tetrahedron may take 1, then 4, then 16 of them.

Whether the surface forces a flat tetrahedron is proved, not guessed. Either its triangles meet at under a degree at one of the tetrahedron's edges, or another part of the surface lies in the low pyramid over the tetrahedron's triangle: any tetrahedron there whose angles at the three sides are all a degree or more holds the pyramid whose sides rise at a degree. The test uses a slightly lower pyramid, so that rounding never counts one too many.

Ties are broken by the points' coordinates and no random number is used, so the result does not depend on the backend, the number of threads or the order of allocation.

## The contract

- `boundary_preserved` keeps its meaning: every triangle of the surface is a facet of the result. `boundary_layer`'s caps rely on it.
- `boundary_subdivided` is the weaker case, when some added point could not leave the surface: the boundary covers it exactly, but some triangles are split. `num_boundary_points_added` counts those points, and a warning says so.
- `strict_boundary` refuses such a result instead.
- Each piece of a split triangle takes the `face_array` value and the side regions of the triangle it came from.

## Size

Lines of code, without blank lines and comments:

| File | Lines | What |
| --- | ---: | --- |
| `detail/tet_plc.cpp`, `.hpp` | 3,408 | recovery of edges and triangles, regions, moving points inside |
| `detail/tet_native.cpp`, `.hpp` | 568 | the check, the lattice, the attempts, the calls to `optimize_volume`, the proof that a flat tetrahedron is forced |
| `detail/tet_unflatten.cpp`, `.hpp` | 977 | clearing flat tetrahedra, and those that rounding turned over; splitting the surface |
| `detail/dt3d.cpp`, `.hpp` | 527 | the Delaunay kernel, shared with `delaunay_3d` |

The mesher alone is 4,953 lines and 5,480 with the Delaunay kernel. The aim was 4,000 at most; at the gate it was 3,593 and 4,119, and clearing the flat tetrahedra took most of the rest. The exact predicates, `find_intersections` and `optimize_volume` were there before.

## The gate

The condition was to mesh more of the Thingi10K sample than Netgen without a crash or a hang. It is met: the native backend meshes 204 of the 300 models and Netgen 119, with no crash and no run over 300 seconds of its own. Netgen crashed on 48 and was stopped at 300 seconds on 13; had all of those finished, it would have 132.

The sample is the seeded one of `tools/tet_corpus/manifest.json`, 300 surfaces that their metadata calls closed, manifold and oriented (Zhou and Jacobson 2016). Each model ran in a process of its own with the default options, `tools/tet_corpus.py run --backend <name> --timeout 300 --known ""`, on a virtual machine with four cores (December 2026): the 240 smaller ones three at a time on one thread each, then the 60 largest one at a time on four threads with the native backend, and two at a time on the one thread it uses with Netgen. Netgen is the 6.2.2401 that `build/build-netgen.sh` builds, TetGen the 1.6.0 of conda-forge, and `cdt` was built from its sources. The runs over the smaller models overlapped in part, and TetGen and `cdt` ran beside other light work, so read those times as rough.

| | `native` | Netgen | TetGen | `cdt` |
| --- | ---: | ---: | ---: | ---: |
| Meshed | 204 (68.0%) | 119 (39.7%) | 164 (54.7%) | 225 (75.0%) |
| Skin identical | 204 (68.0%) | 119 (39.7%) | 164 (54.7%) | 0 (0.0%) |
| Refused, with a reason | 96 | 120 | 136 | 68 |
| Crashed | 0 | 48 | 0 | 0 |
| Over 300 s | 0 | 13 | 0 | 7 |
| Meshes with points added on the skin | 0 | 0 | 0 | 201 |
| Points added, median | 767 | 444 | 168 | 2,358 |
| Tetrahedra, all meshes | 25,965,697 | 5,570,532 | 9,904,166 | 23,732,471 |
| Below 5 degrees | 1.57% | 5.14% | 5.22% | 46.35% |
| Below 20 degrees | 7.31% | 22.56% | 18.53% | 72.97% |
| Least dihedral angle, median (least) | 0.0071° (0°) | 0.0089° (1e-05°) | 0.015° (0°) | 0° (0°) |
| Largest dihedral angle, median (largest) | 180.0° (180.0°) | 179.9° (180.0°) | 179.5° (180.0°) | 180.0° (180.0°) |
| Time, median / 90% / longest | 2.3 / 30.5 / 185 s | 6.6 / 63.1 / 262 s | 0.33 / 5.89 / 189 s | 0.84 / 12.6 / 196 s |

"Skin identical" means that every triangle of the surface is a facet of the mesh and no point was added on it. The sizes of the meshes differ, so the shares of poor angles are of all the tetrahedra a backend made.

On the 101 models that all four meshed:

| | `native` | Netgen | TetGen | `cdt` |
| --- | ---: | ---: | ---: | ---: |
| Skin identical | 101 (100.0%) | 101 (100.0%) | 101 (100.0%) | 0 (0.0%) |
| Points added, median | 138 | 343 | 31 | 570 |
| Tetrahedra, all meshes | 10,189,042 | 4,482,918 | 2,946,301 | 3,990,439 |
| Below 5 degrees | 0.47% | 4.61% | 4.98% | 48.47% |
| Below 20 degrees | 4.18% | 20.55% | 22.14% | 77.78% |
| Least dihedral angle, median (least) | 0.058° (0°) | 0.016° (2e-05°) | 0.055° (2e-05°) | 7.9e-06° (0°) |
| Largest dihedral angle, median (largest) | 179.6° (180.0°) | 179.8° (180.0°) | 178.8° (180.0°) | 180.0° (180.0°) |
| Time, median / 90% / longest | 0.4 / 20 / 92.1 s | 4.8 / 48.8 / 262 s | 0.12 / 3.77 / 17 s | 0.22 / 5.32 / 21.9 s |

What the numbers say:

- **What it refuses.** Of its 96 refusals, 63 name two triangles that cross and 29 a surface that is not closed, manifold and oriented once its coincident points are merged. Each of the 63 pairs was checked with rational arithmetic, and all of them do cross or touch. The other 4 are its own limits: 135077, 186559, 518035 and 1504272.
- **What the others mesh.** Netgen meshes 1 model that native does not and native 86 that Netgen does not; for TetGen the counts are 5 and 45. `cdt` meshes 21 more than native, some of them surfaces that cross themselves, and never returns the skin as it was.
- **Angles.** 106 of the 204 native meshes hold a tetrahedron flatter than 0.01 degrees. Many of these models have needle triangles, which no mesher that keeps the skin can take away. The share of poor tetrahedra is the smallest of the four.
- **Time.** TetGen is several times faster, and native makes about three times as many tetrahedra as TetGen on the same models.

### Since then

The table above is as measured then. Clearing the flat tetrahedra (step 9) and less work in the recovery and in `optimize_volume` changed the native column. Both builds were run on the same machine over the same 300 models, `max_cells` at 5,000,000:

| | Then | Now |
| --- | ---: | ---: |
| Meshed | 204 | 207 |
| Refused: the surface crosses itself, or is not closed and manifold | 92 | 92 |
| Refused for a limit of the mesher | 3 | 0 |
| Refused for `max_cells` | 1 | 1 |
| Meshes with points added on the skin | 0 | 3 |
| Flat tetrahedra (an angle under 1 degree) in the 204 meshes | 107,475 | 1,039 |
| Of those, proved forced | 9 (6 by the edge test alone) | 8 |
| Meshes of the 204 with one that is not proved forced | 178 | 44 |
| Meshes of the 204 with an angle under 0.01 degrees | 106 | 15 |

- **Unchanged meshes.** Every mesh that had no flat tetrahedron is the same, bit for bit, and all 204 have the volume they had.
- **The three new ones** are 186559, 1504272 and 135077, fans of several hundred needles. Points stay on their skin (6, 198 and 259), so `boundary_subdivided` is true, and 26, 7 and 689 flat tetrahedra are left in them. The first two take minutes.
- **135077** is the hardest: its surface edges cut one another as fast as points recover them. Once the number of missing pieces stops falling (200 or more of them, no fewer than four rounds before), the pieces that cross more than 200 facets are halved in the middle, until so few are in the way that a cavity can be dug. That recovers every edge, with 122,499 points, all but 259 of which then move inside. The mesh has 368,012 tetrahedra and takes about 17 minutes on one thread, against 55 seconds for TetGen, which leaves 14,844 flat ones among 349,431. It hangs by a thread: a rule that differed in one detail lost the mesh later on. The weekly run stops at 300 seconds and lists it as known.
- **What is refused still.** 518035 needs more than the 5,000,000 tetrahedra the run allows; with a higher `max_cells` it is meshed in two minutes on four threads: 6,258,753 tetrahedra, none flat.
- **What is flat still.** Of the 1,039, 8 are proved forced, and four models of thin needles hold 731 of the rest. In the models looked at closely nearly every one lies on a triangle of the surface, and that triangle by itself has room for a tetrahedron that is not flat; its neighbours compete for the same room. So they are not proved forced, and not counted so. More work does not buy much: 40% more of it cleared another 5%.
- **With `split_surface`** 45 models with flat tetrahedra left go from 1,069 flat ones to 508, for 779 points on their surfaces, and 11 of them have none left. One model alone goes from 347 to 1. Where the needles are thousands of times longer than wide, as in 131091 and 72191, it finds nothing.
- **Time.** On the 159 models that TetGen meshes too, four threads, the median is 0.62 s against 0.33 s for TetGen, 1.9 times as long, taking the best of five runs of each model, and 1.8 times with the median of the five; at the gate it was 2.5 and 2.3 times. All 206 models together take less time than before the chains of step 9, although 96 of them now have those. In a small mesh the chains get less work for each tetrahedron: without that they took up to eight times as long as the rest of it.

## What it does not do

- Surfaces that cross or touch themselves are refused unless `resolve_intersections` is given, which meshes another surface.
- A fan of several hundred needle triangles can take minutes, or a quarter of an hour, or more points than the limits allow. The last is refused by name.
- A tetrahedron that the surface's own triangles make flat stays unless `split_surface` is given, and so do some among needles that nothing proves forced.

## Tried and left out

- **Digging with `optimize_volume`'s own insertion and reconnection**, over two rings around each flat tetrahedron: from 2,783 to 642 flat ones on 35 models, for 13 times the run time. It works to its goal of 20 degrees everywhere around, where step 9 stops at 1 degree.
- **Judging a cavity by its worst tetrahedron.** One that nothing helps then keeps all the flat ones next to it.
- **Leaving the facets on the surface out of that judgement.** Slower, with no fewer flat tetrahedra.
- **A cone over a fan of needles**, to take the fan out of the recovery. Not needed: two of the three fans got their mesh from step 9's move.
- **A fixed limit on the recovery's work.** No limit parted the fan that never ends from the slow models that do. What does is whether the number of missing edge pieces still falls.
- **Fewer places tried for a point once the recovery has stalled.** Half the time for the edges of 135077, but half as many points again and a few edges lost.
- **Skipping vertices that a sweep refused before and whose neighbours have not moved.** Almost none is refused twice.
- **64 points for one flat tetrahedron with `split_surface`.** No more go than with 16.

## References

- B. M. Klingner and J. R. Shewchuk, *Aggressive Tetrahedral Mesh Improvement*, 16th International Meshing Roundtable, 2007, [doi:10.1007/978-3-540-75103-8_1](https://doi.org/10.1007/978-3-540-75103-8_1).
- L. Diazzi, D. Panozzo, A. Vaxman and M. Attene, *Constrained Delaunay Tetrahedrization: A Robust and Practical Approach*, ACM Transactions on Graphics 42, 2023, [arXiv:2309.09805](https://arxiv.org/abs/2309.09805).
- P. L. George, F. Hecht and E. Saltel, *Automatic mesh generator with specified boundary*, Computer Methods in Applied Mechanics and Engineering, 1991, [doi:10.1016/0045-7825(91)90017-Z](https://doi.org/10.1016/0045-7825(91)90017-Z).
- P. L. George, H. Borouchaki and E. Saltel, *'Ultimate' robustness in meshing an arbitrary polyhedron*, International Journal for Numerical Methods in Engineering, 2003, [doi:10.1002/nme.808](https://doi.org/10.1002/nme.808).
- Q. Zhou and A. Jacobson, *Thingi10K: A Dataset of 10,000 3D-Printing Models*, arXiv:1605.04797, 2016.
