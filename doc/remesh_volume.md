# Volume retetrahedralization (isosurface stuffing)

`meshioplusplus.remesh_volume(mesh, cell_size=..., ...)` retetrahedralizes a **volume** mesh (or a closed surface) at a caller-chosen resolution by isosurface stuffing, discarding the input's own tetrahedra entirely and generating a fresh mesh from a body-centered cubic (BCC) lattice. It is the volumetric sibling of [`remesh`](/remesh) — the same relationship [`decimate_volume`](/decimate_volume) has to [`decimate`](/decimate). Nothing else in this repo can *raise* the quality of a tetrahedral mesh at a chosen target resolution: [`refine`](/refine) subdivides the input's own (possibly bad) cells, `decimate_volume` can only remove elements, [`smooth`](/smooth) (see "ODT smoothing" below) only moves points. `remesh_volume` instead generates a fresh lattice-based mesh, so output element quality is a property of the lattice construction, not of the input.

```python
import meshioplusplus

mesh = meshioplusplus.read("part.vtu")  # a volume mesh, or a closed surface

out = meshioplusplus.remesh_volume(mesh, cell_size=0.5)
out = meshioplusplus.remesh_volume(mesh, resolution=(64, 64, 64))

out, report = meshioplusplus.remesh_volume(mesh, cell_size=0.5, return_report=True)
print(report["num_tets"], report["num_vertices_warped"], report["num_non_manifold_edges"])
```

Both CLIs expose it as a verb:

```bash
meshioplusplus remesh-volume part.vtu out.vtu --cell-size 0.5
meshioplusplus remesh-volume part.vtu out.vtu --resolution 64,64,64 --method cut
```

## Why a lattice, not Delaunay / CVD / ODT remeshing

The roadmap's former "Volumetric CVD/ODT" bullet named the literal 3D counterpart of `remesh`'s own surface clustering — optimal Delaunay triangulation / centroidal Voronoi tessellation in 3D. That method needs robust orientation and in-sphere predicates and, beyond them, a robust 3-D Delaunay mesher. The predicates are in the core since v17.13.0 (Shewchuk's, public domain, used by [`mesh_cad_surface`](/mesh_cad)), but the mesher is where this project's dependency-free, MIT posture stops paying: the permissive one (Geogram, BSD-3) is a large new dependency, and the smaller, purpose-built alternatives are copyleft (TetGen is AGPL-3.0, CGAL's `Mesh_3` is GPL). Tetrahedralisation that keeps a surface is [`tetrahedralize`](/tetrahedralize), through the optional Netgen backend.

Isosurface stuffing needs no predicate at all — only a signed-distance field, which this repo already has ([`sample_distance`](/sdf)) — and every uncut lattice tetrahedron has a dihedral angle from a small, mesh-size-independent fixed set, rather than an unbounded one. It closes the bullet's *capability* (retetrahedralize at a chosen resolution with bounded element quality), though it is honestly not the named method. [`SmoothMethod::Odt`](/smooth#odt-smoothing) (below) closes the "ODT" half of the bullet's name separately and honestly: ODT *smoothing* on an existing tet mesh's fixed connectivity, not ODT *remeshing*.

### Attribution and licence

Implemented from the **published description only** of Labelle & Shewchuk, "Isosurface Stuffing: Fast Tetrahedral Meshes with Good Dihedral Angles" (SIGGRAPH 2007). Neither the paper's own reference implementation (Stellar, non-commercial licence) nor TetGen (AGPL-3.0, also by Shewchuk) is read or vendored here — the same clean-room posture [`doc/remesh.md`](/remesh) documents for its ACVD attribution, applied to a second reference. See `CITATION.cff`.

## The two methods

`method="stuffing"` (the default since v24.0.0) is Labelle and Shewchuk's construction, stencils included. `method="cut"` is what this operation did up to then, bit for bit: it can leave non-manifold edges on the boundary and moves it off the surface. Ask for it by name to keep an existing mesh, or to use `warp_fraction`.

| | `stuffing` (default) | `cut` |
| --- | --- | --- |
| lattice tetrahedra | the BCC ones, 60° and 90° | 12 per cell, 45°, 60°, 90° and 120° |
| boundary | closed and manifold; every vertex on the input surface | hole-free, but some edges non-manifold when `warp_fraction > 0` |
| dihedral angles | in [10.7°, 164.8°] while no warp is refused | unbounded (3.5° to 174.5° in the table below) |
| `warp_fraction` | refused by name: the paper's own two fractions are used | how far a vertex may move, as a fraction of the cell (0.35) |

## The algorithm

The steps of `stuffing`; `cut` differs in the lattice and in steps 3 and 4, as the table above says.

1. **Lattice.** A body-centered cubic lattice — two interleaved simple cubic lattices, the second offset by half a cell on every axis — over the (padded) bounding box, sized with the vocabulary [`compute_sdf`](/sdf) uses (`resolution` / `cell_size` / `bounds` / `padding` / `padding_relative`). A per-axis `resolution` that would resolve to non-cubic cells is refused by name.
2. **Sign.** Every lattice vertex is inside, outside or on the surface, by its signed distance. The default sign comes from the nearest triangle, so a shell inside another one must face inwards, which makes it a cavity. One that faces outwards has the solid on both sides and bounds nothing: it is left out, with a warning, and the volume is that of the outer shell. [`tetrahedralize`](/tetrahedralize) meshes such regions apart and together.
3. **Warp.** A cut point nearer a vertex than a fixed fraction of its edge (0.24799 on a long edge, 0.40173 on a short one) draws the vertex onto the surface. The vertex is then *on* the surface, so its edges are no longer cut. This is the step `cut` gets wrong: it moves the vertex but keeps its inside or outside label, then cuts the edge again at the moved position, and two different faces can land on the same edge.
4. **Fill.** Each tetrahedron is filled by the stencil of its counts of inside, on-surface and outside vertices, the diagonals of quadrilateral faces chosen by the parity rule so that neighbours agree. The stencils are the ones [`octree_mesh`](/octree_mesh) uses. A tetrahedron with all four vertices on the surface keeps no lattice shape; one whose angles miss the bound is left out.

A vertex whose warp would turn a neighbouring tetrahedron over keeps its place (`num_warp_refused`). That happens where two parts of the surface come closer than a cell, and there the angle bound no longer holds; the report says so in `warnings`, and `min_dihedral` and `max_dihedral` always hold what was reached. Choose a smaller `cell_size` for such parts.

**Lost detail.** A part thinner than a cell has no lattice vertex inside it and is left out, and a gap narrower than one may be filled. The rest of the mesh is as good as ever, so `warnings` says it: when more than 0.1% of the surface lies further than a cell from the mesh's boundary, when the mesh has more or fewer holes through it than the surface (both closed and manifold), and when nothing is left at all. A fin of thickness 0.02 on a block, meshed with cells of 0.1, gives the first; two strands that pass each other within a cell give the second.

Determinism follows the repo's standard phase split: signed distances and cut points are computed in parallel into disjoint slots, and cut points are keyed by their edge, so two tetrahedra sharing a face agree bit for bit and the output does not depend on the thread count.

![A body-centred cubic lattice cell with its tetrahedra, then the classify, warp and cut steps of isosurface stuffing on a 2-D cut](/diagrams/remesh_volume_bcc.svg)

## The two methods, measured

A 24 × 12 UV sphere of radius 1 and the unit cube, one core of the development machine. *Off surface* is the largest distance from the output's boundary to the input, *missed* the largest distance from the input to the output's boundary.

| input, `cell_size` | method | tetrahedra | non-manifold edges | dihedral angles | off surface | missed |
| --- | --- | --- | --- | --- | --- | --- |
| sphere, 0.25 | cut | 3 338 | 78 | 15.6° – 152.7° | 0.287 | 0.034 |
| sphere, 0.25 | stuffing | 3 414 | 0 | 21.9° – 132.4° | 2e-16 | 0.024 |
| sphere, 0.1 | cut | 50 770 | 459 | 5.4° – 171.9° | 0.118 | 0.014 |
| sphere, 0.1 | stuffing | 51 462 | 0 | 19.2° – 143.1° | 2e-16 | 0.0086 |
| sphere, 0.05 | cut | 400 454 | 2 386 | 3.5° – 174.5° | 0.060 | 0.0049 |
| sphere, 0.05 | stuffing | 399 848 | 0 | 18.7° – 145.2° | 2e-16 | 0.0046 |
| cube, 0.1 | cut | 11 178 | 459 | 33.1° – 126.3° | 0.073 | 0.070 |
| cube, 0.1 | stuffing | 13 254 | 0 | 22.7° – 141.3° | 1e-16 | 0.033 |

The cost is close: 0.5 s against 0.6 s at 51 000 tetrahedra, 2.1 s against 0.9 s at 400 000. Over 240 random closed shapes the worst angles of `stuffing` were 10.877° and 164.676°, inside the paper's bound.

Sharp edges and corners of the input are not kept by either method: the *missed* column on the cube is that rounding. [`octree_mesh`](/octree_mesh) recovers features, and [`tetrahedralize`](/tetrahedralize) keeps the surface itself.

![The least dihedral angle of the tetrahedra by cut and by stuffing](/images/generators_remesh_volume.png)

## What does NOT survive

Identical to `remesh`: the output has entirely new points and new connectivity, so there is no point or cell map, and `point_data`/`cell_data`/regions are dropped (a warning is logged, never silent); `field_data` carries through. Compose with [`interpolate`](/interpolate)/[`conservative_interpolate`](/conservative_interpolate) to transfer a field onto the result.

## Scope

Accepts a **volume** mesh (its boundary is extracted internally via [`extract_surface`](/extract_surface), which is closed by construction) **or** a **closed surface** directly (triangle, quad, rectangular polygon) — unlike plain `remesh`, which only ever works on a surface and throws on a volume input. The boundary of the result is only ever as good as the lattice resolution and the warp step can make it: sharp input edges and corners round off (output boundary vertices are warped lattice vertices), and features thinner than a cell merge or vanish. A closed surface input is taken on trust, self-intersections included: check it with [`find_intersections`](/find_intersections) first. A caller wanting a genuinely high-quality boundary composes with `extract_surface` + `remesh` on the result rather than expecting this operation to build one in — this is a deliberate composition, not a built-in.

C++-core only, with **no numpy fallback at all** — the `subdivide`/`agglomerate`/`decimate_volume`/`remesh` precedent: warp and cut are discrete branches on a sign near a threshold, so a second, independently-written implementation could land on the other side of a near-tie and diverge into a different mesh, not a last-ulp difference. `meshioplusplus.remesh_volume` raises `NotImplementedError` naming the reason when `_core` is unavailable, for any input.
