# Recognising holes and hole patterns

`recognize_holes(skin)` reads the drilled holes off a [`fit_primitives`](./fit_primitives.md) skin, with their dimensions and the evidence for them, and finds the rectangular grids, rows and bolt circles they make. [`fit_cad`](./fit_cad.md) returns a solid with cylinders; this says which of them are bores, which are bosses, and that six bores of diameter 6 are one 3 by 2 grid. It changes nothing in `fit_cad`'s own result.

<!--pytest-codeblocks:skip-->

```python
import meshioplusplus as mio

skin = mio.fit_primitives(mio.segment(scan))
solid = mio.fit_cad(skin)                          # optional: which patches became faces
marked, report = mio.recognize_holes(skin, solid, units="mm", return_report=True)
for hole in report["holes"]:
    print(hole["kind"], hole["reason"], hole["diameter"], hole["depth"])
for pattern in report["patterns"]:
    print(pattern["model"], pattern["grid"] or pattern["circle"], pattern["missing"])
```

| Option | Default | Meaning |
|---|---|---|
| `solid` | none | the `fit_cad` result of the same skin. Its `fit_cad:patch`, `fit_cad:face` and `fit_cad:type` say which patches became analytic faces; `fit_cad:face_support`, when [`face_support`](./fit_cad_loop.md) added it, which of those a scan supports. The native backend's result carries the fit table itself, so it can be given alone as `skin`; the OpenCASCADE one is a new mesh and cannot |
| `tolerance` | three times the largest `fit:patch_tolerance` | in the mesh's units: the largest distance between two positions, radii, depths or planes that count as one |
| `angle_tolerance` | 1 | in degrees: the largest angle between directions that count as parallel |
| `units` | empty | the name of the mesh's length unit, copied to the report |

## Holes

A wall is every cylinder patch that touches, shares an axis and has one radius, so a wall a seam splits is one hole with all of its triangles. The facets' normals say where the material is: outside the cylinder it is a hole, inside it a boss, which is only counted (`num_bosses`). Each end of the wall is then read from the face across its rim:

- a plane across the axis that faces out of the bore is an **opening**;
- a plane that faces back into it and touches nothing else is a **floor**;
- a ring between two coaxial walls is a **shoulder**, and joins them into one hole.

Two openings make a `through` hole, one opening and a floor a `blind` one, and several walls a `counterbore`, blind or through (`through`), with its `steps` listed from the opening inwards. Any other cylinder with its material outside is `unclassified`, and `reason` says why:

| Reason | Meaning |
|---|---|
| `open_boundary` | the wall borders the edge of an open scan |
| `ambiguous_wall` | the wall's normals or edges do not say which side is material |
| `partial_wall` | the wall does not go all the way round: a D-shaped hole, a fillet, the end of a slot segmented apart from its sides |
| `interrupted_wall` | another face cuts through the wall |
| `demoted_wall`, `demoted_neighbour` | `fit_cad` left the wall, or the face across a rim, as facets |
| `non_planar_rim` | the face across a rim is not a plane: a drill point, a chamfer |
| `oblique_rim` | the face across a rim is not square to the axis |
| `floor_features` | the floor carries something other than one narrower step |
| `inferred_face` | `face_support` found no scan behind one of the faces |
| `undercut` | a step is wider than one nearer the opening |
| `enclosed` | a cavity with a floor at both ends |

Each hole reports its `axis` (from the opening into the material), `centre` (where the axis meets the opening), `diameter` (of the narrowest step), `depth`, `steps`, `residual` (the largest distance of a wall point from its cylinder), `support` (`unknown` without `face_support`), `pattern`, and the `patches` and `faces` it came from. A through hole of one diameter has two openings; its axis takes the one whose first component of any size is positive. The report's `tolerance` is the distance used.

## Patterns

Classified holes with the same direction, opening plane, kind and steps are projected onto that plane and searched for two models:

- a **grid**, rectangular, of at least 2 by 2 holes, or a row of at least 3: `count`, `pitch`, `origin` (the first site) and `direction` (of the first pitch, a unit vector);
- a **circle** of at least 3 equally spaced holes: `count`, `radius`, `centre` and `start` (the first site).

Both are fitted by least squares. Every member has a site of its own and lies within `tolerance` of where the other members put it, so one displaced hole cannot hide by bending the fit towards itself. The pattern with the most members is taken out and the rest are searched again. A pattern may have empty sites when it has at least four members and at most a quarter of its sites are empty: they are listed in `missing`, and a hole beside one in `outliers` with its distance. No hole is ever invented.

When a grid and a circle explain the same holes, as for a square of four, the model is `ambiguous` and both are given; choose one. A pattern that needs several bolt circles, a staggered lattice or an oblique one is reported as the grids, circles and rows it splits into. More than 256 alike holes on one plane are not searched, with a warning.

Holes, and the members of a pattern, are ordered by position, never by cell or patch number: shuffling the triangles changes nothing, and neither does the unit once the tolerance is scaled with it.

## The mesh

The returned mesh is the skin with three `Int64` cell arrays: `hole:id` (0-based, -1 for none; the walls, shoulders and floor of each hole), `hole:kind` (0 unclassified, 1 through, 2 blind, 3 counterbore) and `hole:pattern`.

## Editing a pattern

The desktop application rebuilds a plate with another diameter, pitch or circle radius from a recognised pattern: see [editing a hole pattern](./gui.md#editing-a-hole-pattern).

## Surfaces

C++ `recognize_holes`, `hole_kind_name`, `hole_reason_name`, `hole_support_name` and `hole_pattern_model_name` (`operations/recognize_holes.hpp`); Python `meshioplusplus.recognize_holes` (C++ core only); both CLIs (`recognize-holes IN [OUT] [--solid SOLID] [--tolerance T] [--angle-tolerance DEG] [--units NAME] [--json]`); the `RecognizeHoles` [pipeline](./pipeline.md) step; the `recognize_holes` MCP tool; C `mio_recognize_holes` with `mio_recognize_holes_hole`, `mio_recognize_holes_hole_lists`, `mio_recognize_holes_pattern` and `mio_recognize_holes_pattern_lists`; Fortran and R `mio_recognize_holes`; Julia, Octave/MATLAB (`mio.recognize_holes`) and Rust (`ops::recognize_holes`); WASM `recognizeHoles`. The C, Rust and WASM reports number holes and patterns from 0, with -1 for none; Fortran, Julia, R and Octave from 1, with 0 for none.
