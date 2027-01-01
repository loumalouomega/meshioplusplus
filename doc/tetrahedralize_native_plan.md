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
9. **Flat tetrahedra.** Those with a dihedral angle under 1 degree are cleared by turns. First `optimize_volume` puts points in where an angle is under 2 degrees, in a patch two rings wide around each flat tetrahedron, which gives a row of needles a point over every one of them; then what is still flat is cleared as below. A turn that leaves no fewer is followed by one with chains. It ends when none is left, after two such turns in a row, 24 turns, or once the mesh is four times as large and 20,000 more, or over `max_cells`; the mesh with the fewest flat ones is kept. With at most 8 left a turn costs little and a late one often clears another, so then it goes on for 10 such turns in a row and 48 in all. In a mesh of fewer than 20,000 tetrahedra 7 in a row are enough: a turn there takes as long as all that was before it, and later ones hardly ever clear one. Where the turns leave more than one in three of what the first clearing left, the chains alone are tried too, and the better result is taken. The clearing itself goes one by one. A point is chosen, and a cavity is dug from the flat tetrahedron: while the tetrahedron on a facet of the cavity at that point would be turned over or flat, the one across that facet is taken in, as in the vertex insertion of Klingner and Shewchuk (2007). Before that the signs alone tell whether the point can see all of any cavity; nine in ten end there. The best cavity met is filled from the point, judged by a sum over its tetrahedra and not by the worst of them, so that one the surface forces does not keep the others. The point is a new one, one that is there, or one inside that moves. What no single cavity clears is tried in chains: a cavity that loses by itself is filled all the same, then those that clear the flat tetrahedra it left, and the whole chain is kept only when the sum over the patch falls; otherwise it is taken back exactly. That serves flat neighbours that compete for the same room. The chains of several flat tetrahedra are tried at the same time, each thread on a copy of the patch, and count in the order of one thread. The work is counted in tetrahedra judged, never in time, so where it ends does not depend on the machine. A mesh without a flat tetrahedron is left as it is, bit for bit.
10. **Caps.** Where flat tetrahedra are left that the surface does not force, their triangles come off the surface before the rest is meshed. A cap, a tetrahedron on such a triangle, takes it away and leaves its three other facets instead; what is left of the surface goes through steps 1 to 9 as any other does, and the caps are put back. A large triangle over a thin gap gets *dents*: a cap over its incentre, 1.15 times as high as one that is not flat has to be, and caps on that one's facets, up to five deep, until the gap over each is 8 or 10 times that height. Where the gap is under 2.2 or 3 times the height, a very low cap is given up as flat, so that one tetrahedron is flat instead of many. A needle whose three corners are almost in line gets a *ladder*: two fans of points in the plane across it at its middle corner, one around each of its two sides there, that turn from the needle towards the surface beside it in up to 60 steps, each further out than the last by one ratio. A ratio of 10¹⁰ takes about 20 steps, with angles of 1 to 2 degrees. Caps that make the surface cross itself are made smaller or left out. Four sets of these numbers are tried in turn, the first alone in a mesh of more than 200,000 tetrahedra, until one leaves none flat but those given up or one does not help; a try ends early when what is left of the surface takes over 1.25 times the tetrahedra (and 1,000 more) that the whole did. The mesh with caps is taken only when it has fewer flat tetrahedra.
11. **The last few.** What is flat then and not proved forced stands alone, mostly. Three things are tried, one after another while some are left, and each result is kept only with fewer flat ones than before. The last two do not begin with more than 100 flat tetrahedra and 8 groups of them, since each takes a second or two.
    - **Once more.** A mesh of no more than 20,000 tetrahedra is made again twice, with a grading 2% larger and 3% smaller. That puts other points inside, about as far apart. When the first leaves no fewer the second is not made, and one that comes out as the first mesh did, as happens in thin shapes, is not improved again.
    - **Lifting** (`detail/tet_lift.*`). The points around a flat tetrahedron, up to three rings of tetrahedra wide, move all at once so that the least angle there grows. Each step looks at every angle near the least one together and takes the move that raises the lowest of them most, by a small quadratic programme; moving one point at a time gets stuck where several angles are equally small. No tetrahedron is connected anew.
    - **Pieces.** The ring of tetrahedra around it is cut out, and what bounds the piece goes through steps 1 to 9 as a surface of its own, up to 40 times, until these meshes have some 3,000 tetrahedra in all: around one to three points put inside at random, always the same ones, and every other time with a cap on the flat tetrahedron's triangle at one of up to ten places, those that leave the cap's other facets the most room. That is quick while step 9 does without its chains, and the two pieces with the fewest flat tetrahedra then are cleared thoroughly. Where there are threads several are made at once, and those after the one that ends the search are thrown away. There are up to three rounds.
12. **Splitting the surface**, with `split_surface` only. An edge of the surface beside a flat tetrahedron that is left gets a point, tried at a few places, and step 9's cavities follow around it. The points stay only if a flat tetrahedron goes, and none stays unless fewer are left in all; one flat tetrahedron may take 1, then 4, then 16 of them. What the new surface forces no longer goes through the lifting and the pieces of step 11 once more.
13. **Small angles.** Steps 9 to 12 stop at a degree, which leaves many tetrahedra just over it. So at the end step 9's cavities are dug once more, around every tetrahedron with a dihedral angle under 5 degrees, and judged by another sum: a tetrahedron counts nothing from 10 degrees on, and below that by how many times smaller the sine of its angle is, to the power of 1.5, and a little more under 5 degrees. The smallest angles go first, but not at the price of many others. A flat tetrahedron counts more than a whole cavity of those that are not, and one with a smaller angle than any the mesh had is never made, so neither the number of flat ones nor the least angle gets worse. There are four rounds, since later ones hardly gain, then up to four for those still under 2 degrees with a wider search, and no chains. If the mesh would end with more than `max_cells` tetrahedra it stays as it was, and so does one without an angle under 5 degrees, bit for bit.

Whether the surface forces a flat tetrahedron is proved, not guessed. Either its triangles meet at under a degree at one of the tetrahedron's edges, or another part of the surface lies in the low pyramid over the tetrahedron's triangle: any tetrahedron there whose angles at the three sides are all a degree or more holds the pyramid whose sides rise at a degree. The test uses a slightly lower pyramid, so that rounding never counts one too many.

Ties are broken by the points' coordinates, and the places drawn at random in step 11 are the same in every run, so the result does not depend on the backend, the number of threads or the order of allocation.

Two more proofs are asked for what is left at the end, and by step 11, whose lifting and pieces leave those tetrahedra alone:

- **Narrow edges** (`detail/tet_fan.*`). The tetrahedra on an edge of the surface make a fan from the one triangle there to the other, and when none is flat each takes a degree or more of the angle between the two. Seen from an end of the edge, two neighbours in the fan cannot differ by more than their tetrahedron's angle allows, or it is flat elsewhere. That makes a fan a path through a plane, the cotangents of the angle at either end, in which a step costs the least angle that allows it. Where the shortest path from the one triangle to the other costs more than the angle there is, one tetrahedron on the edge is flat in every mesh. The plane is cut into boxes with every bound rounded outward, so this is a proof and not an estimate. The boxes are halved up to six times, and only those that a path within the angle can still go through are kept, which is what lets them get that small. In an angle under 2 degrees there is room for the one tetrahedron on both triangles alone.
- **Facing triangles.** Where the low pyramids of two triangles without a common edge share room, the tetrahedra on both cannot be good, since each would hold its triangle's pyramid. One flat tetrahedron counts as forced for the two. For plates that face each other this doubles the gap that can be proved too low.

Three parts of the work go to several threads, without a change to that. The flips of step 7 mostly find no way to improve a tetrahedron, which the threads find out ahead. In step 9 they look at many flat tetrahedra at once, and what one saw is used when its turn comes, unless something changed in what it looked at. Chains are tried side by side, each thread on a copy of the patch: most gain nothing and are taken back, which leaves the copy as it was, and they count in their order up to the first that gains; those after it are given up. The pieces of step 11 are meshed side by side too.

## The contract

- `boundary_preserved` keeps its meaning: every triangle of the surface is a facet of the result. `boundary_layer`'s caps rely on it.
- `boundary_subdivided` is the weaker case, when some added point could not leave the surface: the boundary covers it exactly, but some triangles are split. `num_boundary_points_added` counts those points, and a warning says so.
- `strict_boundary` refuses such a result instead.
- Each piece of a split triangle takes the `face_array` value and the side regions of the triangle it came from.

## Size

Lines of code, without blank lines and comments:

| File | Lines | What |
| --- | ---: | --- |
| `detail/tet_plc.cpp`, `.hpp` | 3,692 | recovery of edges and triangles, regions, moving points inside |
| `detail/tet_native.cpp`, `.hpp` | 1,504 | the check, the lattice, the attempts, the calls to `optimize_volume`, the last few flat tetrahedra, the proofs that a flat tetrahedron is forced |
| `detail/tet_unflatten.cpp`, `.hpp` | 1,209 | clearing flat tetrahedra, and those that rounding turned over; splitting the surface |
| `detail/tet_peel.cpp`, `.hpp` | 557 | the caps: dents over large triangles, ladders over needles, and single ones where there is room |
| `detail/tet_fan.cpp`, `.hpp` | 211 | the proof for narrow edges |
| `detail/tet_lift.cpp`, `.hpp` | 231 | moving all the points around a flat tetrahedron at once |
| `detail/dt3d.cpp`, `.hpp` | 527 | the Delaunay kernel, shared with `delaunay_3d` |

The mesher alone is 7,404 lines and 7,931 with the Delaunay kernel. The aim was 4,000 at most; at the gate it was 3,593 and 4,119, and clearing the flat tetrahedra took most of the rest. The exact predicates, `find_intersections` and `optimize_volume` were there before.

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

The table above is as measured then. Clearing the flat tetrahedra (step 9), the caps (step 10), the last few (step 11), common levels for the points of long edges (step 3) and less work in the recovery and in `optimize_volume` changed the native column. Both builds were run on the same machine over the same 300 models, `max_cells` at 5,000,000:

| | Then | Now |
| --- | ---: | ---: |
| Meshed | 204 | 207 |
| Refused: the surface crosses itself, or is not closed and manifold | 92 | 92 |
| Refused for a limit of the mesher | 3 | 0 |
| Refused for `max_cells` | 1 | 1 |
| Meshes with points added on the skin | 0 | 3 |
| Flat tetrahedra (an angle under 1 degree) in the 204 meshes | 107,475 | 35 |
| Of those, proved forced | 9 (6 by the edge test alone) | 14 |
| Meshes of the 204 with one that is not proved forced | 178 | 7 |

- **Unchanged meshes.** Up to step 12 every mesh that had no flat tetrahedron is the same, bit for bit; step 13 changes those with an angle under 5 degrees, which is all but 10. All 204 have the volume they had.
- **Small angles.** Step 13 takes most of what lay between 1 and 5 degrees. On the 206 models without 135077, 26.7 million tetrahedra in all:

    | Tetrahedra with an angle | Before step 13 | After |
    | --- | ---: | ---: |
    | under 1 degree | 42 | 42 |
    | under 2 degrees | 69,353 | 11,466 |
    | under 3 degrees | 211,576 | 42,616 |
    | under 5 degrees | 442,539 | 94,526 |
    | under 10 degrees | 968,158 | 646,963 |

    The least angle rises on 167 models and falls on two, 76581 (from 1.004 to 1.001 degrees) and 36086 (0.006 to 0.004), where step 11 now stops sooner. The step takes 6% of the time of the whole sample, and 7% at the median of the 95 models that take between 0.05 and 2.5 seconds on one thread. Of what is left under 5 degrees the surface provably forces hardly any: with the limit of the two tests above at 5 degrees instead of 1, 71 tetrahedra of the 94,526.
- **The three new ones** are 186559, 1504272 and 135077, fans of several hundred needles. Points stay on their skin (6, 198 and 184), so `boundary_subdivided` is true, and 0, 7 and 29 flat tetrahedra are left in them. The first two take one to two minutes on one thread.
- **135077** is the hardest: 439 needles about 70 long stand side by side around a hole, and their edges cut one another as fast as points recover them. Halving the pieces most in the way recovered every edge with 122,499 points, in 8 minutes, and the mesh took 17. With points at common levels (step 3) it takes 45,000 points, and the mesh 8 minutes on four threads. Sharing the flips after the recovery, the look at each flat tetrahedron and the chains between the threads, giving up sooner on a walk through the mesh that circles, and telling the tetrahedra apart that a missing edge cannot touch before the exact tests, made that about 4 minutes (212 to 257 seconds over seven runs, on a virtual machine whose speed varies that much), against 55 seconds for TetGen, which leaves 14,844 flat tetrahedra among 349,431. The recovery took about 55 seconds of it, moving points off the surface 30, the tetrahedra that rounding made flat or turned over 45, and the flat ones left after the optimisation 75. The quicker cavities of step 9 bring it to about 3 (157 to 182 seconds against 205 on the same evening), with 29 flat tetrahedra among 354,219 instead of 34. It is within the 300 seconds of the weekly run, and off its list of known failures.
- **What is refused still.** 518035 needs more than the 5,000,000 tetrahedra the run allows; with a higher `max_cells` it is meshed in two minutes on four threads: 6,258,753 tetrahedra, none flat.
- **What is flat still.** Of the 299 models without 135077, 14 have 42 flat tetrahedra left. 21 are proved forced, on 9 models: 9 by a triangle just behind another or the sharp angle at an edge, the other 12 by the narrow edges and facing triangles, all 7 of 1504272 among them. The other 21, on 7 models, are not proved forced, so none is counted so:
    - **Gaps hardly high enough** (72191, 6, and 131091, 2). The gap has 1.4 times the height that one good tetrahedron on the triangle needs, and what is left above that one is too thin for the rest ([tried](#tried-and-left-out)). The one of 116292 lies under a gap of 8 times that height, and is only missed.
    - **Narrow edges** (442385, 4), in and beside edges with room for a fan, but a tight one.
    - **Needles** (36086, 4; 96662 and 226772, 2 each). Every one of 48 whole meshes of 96662 with gradings up to 12% apart had two flat tetrahedra, every one of 25 of 226772 two, and none of 34 of 36086 fewer than four. So it is hardly the points that are missing there, but a proof; one with caps had a single one in 226772, though.

  The caps and the longer turns had taken 140 away. Step 11 took 12 more: 61192 and 96074 have none left that is not forced, 76581 and 84623 none at all, and 116292 and 36086 have fewer. Every volume is the same to rounding, and no model has more than before.
- **With `split_surface`** those 14 models go from 42 to 34, the forced ones counted, for 19 points on their surfaces, and 4 of them have none left. It finds nothing in 72191, 116292 and 131091, which hold 11 of them.
- **Time.** On the 159 models that TetGen meshes too, four threads, the median was 0.54 s against 0.31 s for TetGen before the caps, 1.8 times as long by the best of five runs of each model and 1.7 times by the median of the five; at the gate it was 2.5 and 2.3 times. The caps and the threads leave the models that had nothing flat left before where they were: on one thread their median time is 0.99 times what it was, and all of them together take 0.90 times. The 299 models without 135077 take about as long as before the caps, some 2,050 s on one thread each; 116292, where four ways of peeling are tried, went from 20 s to 120 s. Step 11 took 3 to 4% of that in all, but it went to small models: 14 s for the 3,000 tetrahedra of 36086, and 17 s for the 4,000 of 76581. With step 13 the median is still 1.8 times TetGen's, on the 143 of those models that take less than 6 seconds, four threads and the best of three runs each.
- **The slow small ones.** Steps 9 and 11 went on long after they last gained anything. Now they stop sooner in a small mesh, ask first whether a point sees a cavity at all, and mesh several pieces and try several chains at once. The 299 models without 135077 take 2,493 s instead of 3,289 s on one thread each. The count of flat tetrahedra, and of those proved forced, is the same on every one, and all but five of the meshes are the same bit for bit. Those that took longest for their size, on four threads, the best of two runs:

    | Model | Tetrahedra | Before | After |
    | --- | ---: | ---: | ---: |
    | 76581 | 3,386 | 14.2 s | 10.6 s |
    | 145331 | 11,633 | 10.1 s | 8.7 s |
    | 226772 | 4,244 | 8.8 s | 3.5 s |
    | 442385 | 37,189 | 8.4 s | 8.3 s |
    | 36086 | 2,047 | 8.0 s | 5.8 s |
    | 61192 | 3,771 | 6.8 s | 4.1 s |
    | 96662 | 2,795 | 6.0 s | 3.1 s |
    | 96074 | 14,908 | 5.3 s | 2.3 s |
    | 65281 | 44,946 | 4.5 s | 8.3 s |
    | 188499 | 3,028 | 1.9 s | 1.2 s |

    65281 is slower: step 9 used to clear all of its flat tetrahedra, and now leaves three for step 11 to take away. The saving has a price that this sample does not show. Twelve turned copies of 76581 end with 22 to 24 flat tetrahedra in all, against 19 before, for 300 s instead of 543, and six of 65281 with one instead of none. In thin shapes like these any small change moves the count by a few, even that of a setting that should not matter.
- **On a busy machine** threads that share short loops wait for each other. With two other programs on the four processors 36086 took 78 s and 96074 62 s; loops too short to be worth a thread now run on one, and they take 22 and 20 s.

## Known limits

The mesher left the roadmap with these open (December 2026, [decision](./roadmap_details/non_goals.md)).

**Flat tetrahedra that nothing proves forced.** The surface may force them; it is only not shown.

| Model | Flat left | Why | What might settle it |
| --- | ---: | --- | --- |
| 135077 | 29 | 439 needles side by side around a hole | not known |
| 72191 | 6 | a gap 1.4 times as high as one good tetrahedron needs | a proof over several triangles |
| 442385 | 4 | narrow edges with room for a fan, but a tight one | a mesh around the fan that is no worse than what it saves |
| 36086 | 4 | needles; none of 34 whole meshes had fewer | a proof |
| 131091 | 2 | a gap, as in 72191 | a proof |
| 96662 | 2 | needles; all of 48 whole meshes had two | a proof |
| 226772 | 2 | needles; all of 25 whole meshes had two, one with caps one | a proof, or a better search |
| 116292 | 1 | under a gap 8 times that height; only missed | a better search |

**Points left on the surface.** 186559, 1504272 and 135077 keep 6, 198 and 184 (`boundary_subdivided`). On 135077 none of the 184 can move inside before the tetrahedra around it change.

**Small angles.** 94,526 of 26.7 million tetrahedra of the sample have an angle under 5 degrees, and the surface provably forces 71 of them. The rest are not shown to be either forced or avoidable.

**Speed.**

- It is about 1.8 times as slow as TetGen at the median, measured before the last speed-up, and makes about three times as many tetrahedra.
- Fans of several hundred needles take minutes. 135077 takes about 3 minutes on four threads, against the 300 seconds of the weekly run, so a much slower machine may not finish it.
- 65281 became slower with the last speed-up (4.5 to 8.3 s), and turned copies of 76581 and 65281 end with a few more or a few fewer flat tetrahedra than before.
- On a machine busy with other programs, OpenMP threads that wait by spinning slow each other down. With two other programs on the four processors 36086 and 96074 took 23 and 18 s on four threads, 9 and 4 s on two, and 7 and 3 s with the environment variable `OMP_WAIT_POLICY=passive` (7.8 and 2.6 s on an idle machine; one run of each).

**Refusals of the sample.** 63 surfaces cross or touch themselves and 29 are not closed, manifold and oriented. 518035 needs more than the 5,000,000 tetrahedra the run allows. 57854 is among those refused for a reason that is not the mesher's: [`clean`](./clean.md) with `weld=True` also drops a triangle of area 2e-14, which leaves three open edges. As read, it meshes into 175 tetrahedra, one of them flat.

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
- **Ladders of points over a needle**, each about 30 times further out than the one before, put in all at once: four variants left the 29 flat tetrahedra of 145331 as they were, and other models had more. Step 10's ladders have steps of about 2.7, are tetrahedra and not points, and come off before the rest is meshed.
- **Clearing only the turned tetrahedra after the rounding, and not the flat ones too.** Less time, but not all of them went, and 135077 was refused. Only the chains are now for the turned ones alone.
- **Points at common levels a step of the shortest edge apart.** 54,000 on 135077 before any edge was recovered; the step comes from the longest edge now.
- **Sharing the digs around a single flat tetrahedron between threads** everywhere: up to 26 times slower in small patches on a busy machine. It is done only in patches of 15,000 tetrahedra or more.
- **A proof for narrow edges from one end at a time.** Each end alone nearly always allows a fan: a point behind the end lets it start afresh. Only the two together rule it out, as the proof above does.
- **Asking whether every line from a triangle's incentre to an apex hits the surface**, in place of the low pyramid. It proves nothing more: in 200,000 random tetrahedra with angles of a degree or more at the base, the top of the pyramid was always inside.
- **Stretching a thin gap to its full height** and optimising it there, to have the smaller angles count: no fewer flat tetrahedra, at factors from 1 to 20. A lattice stretched the other way cleared 501154 and left more in 72191, 131091 and 116292.
- **Clearing the caps' mesh by turns again**, instead of once: 26 flat tetrahedra in 72191 instead of 6, and 12 in 131091 instead of 2, since the turns count the caps given up as any other.

- **Every filling of a cavity.** A search over all tetrahedra on the points of a cavity, with exact signs and a memory of what failed, so that "none" means none. For each of the 40 groups of flat tetrahedra that were left it ended with "none", in cavities of up to 64 points: the flat ones were not a matter of how the points are connected. Offered new points where it got stuck, it still found nothing in the groups that were tried. Meshing the surroundings anew (step 11) places as many as it wants.
- **A proof from where a good tetrahedron's top could be**, all such places over a triangle being hidden behind the surface. For all 43 triangles under the flat tetrahedra that were left there was a good top in sight, over needles a million times longer than wide too, and for 42 of them one that leaves the three facets below it free as well.
- **Caps with the most room for what follows everywhere**, instead of over the incentre: 714 flat tetrahedra in 131091 outside the caps, and 86 with such caps only where one would be given up as flat, against 2 in all with those over the incentre. What suits one triangle makes needles for the others. For a single piece (step 11) they are right.
- **Another place for the 184 points that stay on the edges of 135077.** There is none: by a linear programme for each, the room that sees all of its surroundings is the point itself for 153 of them, and empty for 31.
- **Pieces of two and three rings**, as step 11 first had them, one try for each place of a cap. One ring meshed many times around random points, with coarse grading, does better in the same time: the tries that work come anywhere from the first to the 35th. A piece of 900 to 1,650 tetrahedra takes 1 to 38 seconds a try and ends with more flat ones than it had. **More than 8 groups**: in 135077 2 of 39 went, for five minutes on two threads.
- **Fans built around a narrow edge** with one to five points placed together, the rest meshed around them. Good fans exist at two edges of 442385, but the rest then always has more flat tetrahedra than the fan saves.
- **A full stack of caps in a gap that is hardly high enough.** Over the large triangles of 131091, and over the sides of the caps that the surface forces to be flat in 72191, the gap has 1.4 times the height that one good tetrahedron needs. Caps that are not flat do fit there, 116 of them in 131091 without a crossing, but they leave a fifth of the gap over a wide area, and the rest of the surface then takes 114 to 148 flat tetrahedra where giving up one per triangle leaves none. Caps on those in turn did not bring it down. In 72191 31 were left at the end instead of 6.
- **More work before step 11's pieces stop**, or less. Clearing the three best pieces instead of two leaves 21 flat tetrahedra instead of 22 on 12 turned copies of 76581, for 17% more time; with fewer turns for each piece it takes as long, and from three turns down it leaves up to four more.
- **Raising small angles for longer** (step 13). With every place around a needle tried for all tetrahedra under 5 degrees, and not only for those under 2, a fifth fewer are left, for more than twice the time of the step; with the wider search and more rounds for all of them two fifths fewer, for several times. New points around them first, as in step 9, gain a few more, but the turns make flat ones too, 14 instead of 8 on five models.
- **A cavity that may make no angle smaller than those it takes** (step 13), in place of one limit for the whole mesh: a fifth more are left under 5 degrees, in more time.
- **A cap on every triangle that has a flat tetrahedron, however high the gap.** In 116292 it left 10 instead of 1. By turns, each with caps on what the last one left, the count wanders: 10, 3, 2, 6 and 0 there after 200 seconds, but 2, 18, 30, 54 and 66 in 96662.

## References

- B. M. Klingner and J. R. Shewchuk, *Aggressive Tetrahedral Mesh Improvement*, 16th International Meshing Roundtable, 2007, [doi:10.1007/978-3-540-75103-8_1](https://doi.org/10.1007/978-3-540-75103-8_1).
- L. Diazzi, D. Panozzo, A. Vaxman and M. Attene, *Constrained Delaunay Tetrahedrization: A Robust and Practical Approach*, ACM Transactions on Graphics 42, 2023, [arXiv:2309.09805](https://arxiv.org/abs/2309.09805).
- P. L. George, F. Hecht and E. Saltel, *Automatic mesh generator with specified boundary*, Computer Methods in Applied Mechanics and Engineering, 1991, [doi:10.1016/0045-7825(91)90017-Z](https://doi.org/10.1016/0045-7825(91)90017-Z).
- P. L. George, H. Borouchaki and E. Saltel, *'Ultimate' robustness in meshing an arbitrary polyhedron*, International Journal for Numerical Methods in Engineering, 2003, [doi:10.1002/nme.808](https://doi.org/10.1002/nme.808).
- Q. Zhou and A. Jacobson, *Thingi10K: A Dataset of 10,000 3D-Printing Models*, arXiv:1605.04797, 2016.
