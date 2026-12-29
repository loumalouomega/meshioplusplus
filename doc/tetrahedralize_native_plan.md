# Native tetrahedra that keep the skin: plan and gate

The design of `tetrahedralize`'s [`native` backend](./tetrahedralize.md#native-the-skin-kept-without-netgen), and the measurement that decided whether to expose it. Constrained tetrahedralisation was a [non-goal](./roadmap.md#non-goals-and-decisions-taken) until a native boundary recovery on the core's own predicates, within a stated size, was measured against Netgen on the Thingi10K sample. The numbers are [below](#the-gate).

## The method

The code is written from the papers. No source of TetGen, CGAL, Gmsh or the authors' own CDT and DelOptim was opened for it, since their licences (AGPL, GPL, LGPL) do not fit this one.

1. **Check.** Triangles that cross are found first, by [`find_intersections`](./find_intersections.md), and refused naming the pair. A point of the surface that lies on another triangle is refused by name later on, when that triangle is reached.
2. **Points.** The Delaunay tetrahedra of the surface's points, by the exact kernel behind [`delaunay_3d`](./hull.md#delaunay-3d) (`detail/dt3d.*`). Among cospherical points those cells are preferred that give the surface's own diagonals, so most of a flat side cut into triangles in any way comes out as it is.
3. **Edges.** An edge of the surface that the mesh lacks is flipped into place, the edges in its way taken out first (George, Hecht and Saltel 1991). Where that fails, the edge gets a point: the cells that its two halves cross are taken out and the hole is filled from the point. The point is held as `a + t (b - a)`, evaluated exactly with floating-point expansions (`detail/expansion.hpp`), so no decision depends on rounding. Long edges side by side, as in a strip or fan of needles, can go on cutting one another. When 200 pieces or more are missing and four rounds took away less than a tenth of them, it all starts again with points on those edges beforehand, at common levels: one measure runs along the whole strip, passed on from each edge to the next at the end they share, and the points lie where it is a multiple of a step, halved toward each end. If that does not help, or the pieces still stop getting fewer, one that crosses more than 200 facets is halved instead.
4. **Triangles.** The edges through a missing triangle are flipped away. Failing that, the cells it passes through are taken out and the two halves of the hole filled, from one point that sees all of it or by gift wrapping, the fallback of Diazzi, Panozzo, Vaxman and Attene (2023) for the cavity expansion of Si and Gärtner, which can fail on valid input. A triangle that neither gives is met by points where edges of the mesh cross it, also exact. A point put inside earlier can lie exactly in the plane of a triangle still to come, which happens all the time on boxes; it steps aside first. If a triangle stays out of reach, or would need more than 1,000 points, it all starts again with a point on its longest edge, at most eight times, and in the end by splitting edges alone.
5. **Regions.** All shells are meshed as one complex. The triangles are walls, and the components between them are the regions, so neighbouring regions share their interface's points and triangles by construction.
6. **The inside.** A body-centred cubic lattice on a graded octree (the size at a point is the least, over the surface's vertices, of the mean edge length there plus `grading` times the distance), without the points too near the surface, inserted one by one with the walls held.
7. **Added points off the surface** (George, Borouchaki and Saltel 2003). A point put on an edge or a triangle moves inside, one copy to each side, and the triangle is whole again. The result is then rounded to doubles, and every tetrahedron checked with `orient3d`. When a point stays, the surface is tried again with points on the edges it was on, up to eight times, and a mesh with a few split triangles is only returned after that. When more than 100 points stay and rounding turns a tetrahedron over, the turned ones are cleared as the flat ones are in step 9; only when some are left is there no mesh, and the error says so.
8. **Quality.** `optimize_volume` with the boundary held still: `optimize_steps` steps of three sweeps, the first over the whole region and the later ones around the tetrahedra with a dihedral angle below 30 degrees.
9. **Flat tetrahedra.** Those with a dihedral angle under 1 degree are cleared by turns. First `optimize_volume` puts points in where an angle is under 2 degrees, in a patch two rings wide around each flat tetrahedron, which gives a row of needles a point over every one of them; then what is still flat is cleared as below. A turn that leaves no fewer is followed by one with chains. It ends when none is left, after four such turns in a row (two in a mesh under 20,000 tetrahedra), 24 turns, or once the mesh is four times as large and 20,000 more, or over `max_cells`; the mesh with the fewest flat ones is kept. Where the turns leave more than one in three of what the first clearing left, the chains alone are tried too, and the better result is taken. The clearing itself goes one by one. A point is chosen, and a cavity is dug from the flat tetrahedron: while the tetrahedron on a facet of the cavity at that point would be turned over or flat, the one across that facet is taken in, as in the vertex insertion of Klingner and Shewchuk (2007). The best cavity met is filled from the point, judged by a sum over its tetrahedra and not by the worst of them, so that one the surface forces does not keep the others. The point is a new one, one that is there, or one inside that moves. What no single cavity clears is tried in chains: a cavity that loses by itself is filled all the same, then those that clear the flat tetrahedra it left, and the whole chain is kept only when the sum over the patch falls; otherwise it is taken back exactly. That serves flat neighbours that compete for the same room. The work is counted in tetrahedra judged, never in time, so where it ends does not depend on the machine. A mesh without a flat tetrahedron is left as it is, bit for bit.
10. **Splitting the surface**, with `split_surface` only. An edge of the surface beside a flat tetrahedron that is left gets a point, tried at a few places, and step 9's cavities follow around it. The points stay only if a flat tetrahedron goes, and none stays unless fewer are left in all; one flat tetrahedron may take 1, then 4, then 16 of them.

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
| `detail/tet_plc.cpp`, `.hpp` | 3,576 | recovery of edges and triangles, regions, moving points inside |
| `detail/tet_native.cpp`, `.hpp` | 646 | the check, the lattice, the attempts, the calls to `optimize_volume`, the proof that a flat tetrahedron is forced |
| `detail/tet_unflatten.cpp`, `.hpp` | 974 | clearing flat tetrahedra, and those that rounding turned over; splitting the surface |
| `detail/dt3d.cpp`, `.hpp` | 527 | the Delaunay kernel, shared with `delaunay_3d` |

The mesher alone is 5,196 lines and 5,723 with the Delaunay kernel. The aim was 4,000 at most; at the gate it was 3,593 and 4,119, and clearing the flat tetrahedra took most of the rest. The exact predicates, `find_intersections` and `optimize_volume` were there before.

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

The table above is as measured then. Clearing the flat tetrahedra (step 9), common levels for the points of long edges (step 3) and less work in the recovery and in `optimize_volume` changed the native column. Both builds were run on the same machine over the same 300 models, `max_cells` at 5,000,000:

| | Then | Now |
| --- | ---: | ---: |
| Meshed | 204 | 207 |
| Refused: the surface crosses itself, or is not closed and manifold | 92 | 92 |
| Refused for a limit of the mesher | 3 | 0 |
| Refused for `max_cells` | 1 | 1 |
| Meshes with points added on the skin | 0 | 3 |
| Flat tetrahedra (an angle under 1 degree) in the 204 meshes | 107,475 | 186 |
| Of those, proved forced | 9 (6 by the edge test alone) | 8 |
| Meshes of the 204 with one that is not proved forced | 178 | 21 |
| Meshes of the 204 with an angle under 0.01 degrees | 106 | 8 |

- **Unchanged meshes.** Every mesh that had no flat tetrahedron is the same, bit for bit, and all 204 have the volume they had.
- **The three new ones** are 186559, 1504272 and 135077, fans of several hundred needles. Points stay on their skin (6, 198 and 184), so `boundary_subdivided` is true, and 0, 7 and 42 flat tetrahedra are left in them. The first two take about two minutes.
- **135077** is the hardest: 439 needles about 70 long stand side by side around a hole, and their edges cut one another as fast as points recover them. Halving the pieces most in the way recovered every edge with 122,499 points, in 8 minutes, and the mesh took 17. With points at common levels (step 3) it takes 45,000 points and 80 seconds, and the mesh 8 minutes on four threads, against 55 seconds for TetGen, which leaves 14,844 flat tetrahedra among 349,431; here it is 42 among 382,723. Of those 8 minutes, 75 seconds go into moving points off the surface, two minutes into the tetrahedra that rounding made flat or turned over, and three into the flat ones left after the optimisation. The weekly run stops at 300 seconds and lists it as known.
- **What is refused still.** 518035 needs more than the 5,000,000 tetrahedra the run allows; with a higher `max_cells` it is meshed in two minutes on four threads: 6,258,753 tetrahedra, none flat.
- **What is flat still.** Of the 186, 8 are proved forced. Four models hold 136 of the rest, 65 of them 72191. There, in 131091 and in 116292 the surface has large, well-shaped triangles over thin gaps; one or two tetrahedra in such a gap are flat for want of room, and more pile up around them, away from the surface. The 29 of 145331 stand on needles up to 10¹¹ times as long as they are high, a height at the level of rounding. The others are one to seven to a model. None of these is proved forced, so none is counted so.
- **With `split_surface`** the 23 models with flat tetrahedra left, 135077 apart, go from 193 to 177, for 58 points on their surfaces, and 6 of them have none left. It finds nothing in 131091, 72191, 116292 and 145331, which hold 138 of them.
- **Time.** On the 159 models that TetGen meshes too, four threads, the median is 0.54 s against 0.31 s for TetGen, 1.8 times as long by the best of five runs of each model and 1.7 times by the median of the five; at the gate it was 2.5 and 2.3 times. The 299 models without 135077 take 2,532 s on one thread each, 0.95 times what they took before step 9 had chains and turns, although 95 of them now have those. In a small mesh the chains and turns get less work for each tetrahedron: without that they took up to eight times as long as the rest of it.

## What it does not do

- Surfaces that cross or touch themselves are refused unless `resolve_intersections` is given, which meshes another surface.
- A fan of several hundred needle triangles can take minutes, or more points than the limits allow. The last is refused by name.
- A tetrahedron that the surface's own triangles make flat stays unless `split_surface` is given, and so do some among needles and in thin gaps that nothing proves forced.

## Tried and left out

- **`optimize_volume`'s own insertion and reconnection to its goal of 20 degrees**, over two rings around each flat tetrahedron: from 2,783 to 642 flat ones on 35 models, for 13 times the run time. Step 9 now uses the insertion alone, to 2 degrees, by turns.
- **Judging a cavity by its worst tetrahedron.** One that nothing helps then keeps all the flat ones next to it.
- **Leaving the facets on the surface out of that judgement.** Slower, with no fewer flat tetrahedra.
- **A cone over a fan of needles**, to take the fan out of the recovery. Not needed: two of the three fans got their mesh from step 9's move.
- **A fixed limit on the recovery's work.** No limit parted the fan that never ends from the slow models that do. What does is whether the number of missing edge pieces still falls.
- **Fewer places tried for a point once the recovery has stalled.** Half the time for the edges of 135077, but half as many points again and a few edges lost.
- **Skipping vertices that a sweep refused before and whose neighbours have not moved.** Almost none is refused twice.
- **64 points for one flat tetrahedron with `split_surface`.** No more go than with 16.

- **Ladders of points over a needle**, each about 30 times further out than the one before, put in all at once: four variants left the 29 flat tetrahedra of 145331 as they were, and other models had more.
- **Clearing only the turned tetrahedra after the rounding, and not the flat ones too.** Less time, but not all of them went, and 135077 was refused. Only the chains are now for the turned ones alone.
- **Points at common levels a step of the shortest edge apart.** 54,000 on 135077 before any edge was recovered; the step comes from the longest edge now.

## References

- B. M. Klingner and J. R. Shewchuk, *Aggressive Tetrahedral Mesh Improvement*, 16th International Meshing Roundtable, 2007, [doi:10.1007/978-3-540-75103-8_1](https://doi.org/10.1007/978-3-540-75103-8_1).
- L. Diazzi, D. Panozzo, A. Vaxman and M. Attene, *Constrained Delaunay Tetrahedrization: A Robust and Practical Approach*, ACM Transactions on Graphics 42, 2023, [arXiv:2309.09805](https://arxiv.org/abs/2309.09805).
- P. L. George, F. Hecht and E. Saltel, *Automatic mesh generator with specified boundary*, Computer Methods in Applied Mechanics and Engineering, 1991, [doi:10.1016/0045-7825(91)90017-Z](https://doi.org/10.1016/0045-7825(91)90017-Z).
- P. L. George, H. Borouchaki and E. Saltel, *'Ultimate' robustness in meshing an arbitrary polyhedron*, International Journal for Numerical Methods in Engineering, 2003, [doi:10.1002/nme.808](https://doi.org/10.1002/nme.808).
- Q. Zhou and A. Jacobson, *Thingi10K: A Dataset of 10,000 3D-Printing Models*, arXiv:1605.04797, 2016.
