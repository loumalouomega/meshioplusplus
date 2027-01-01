# Abaqus (`.inp`)

The [Abaqus](https://help.3ds.com/2024/english/dssimulia_established/SIMACAEMODRefMap/simamod-c-inputsyntax.htm) input-deck format: keyword-driven ASCII (`*NODE`, `*ELEMENT`, `*NSET`, `*ELSET`, `*INCLUDE`, …). Results come in the separate `.fil` file, the [`abaqus_fil`](./abaqus_fil.md) format.

| | |
|---|---|
| **Format name** | `abaqus` |
| **Extensions** | `.inp` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

Native comma fields and data-section rows are source views, with nested include buffers kept alive through parsing and returned names/sets copied into owned storage. Lenient native numeric prefixes and trailing-empty comma semantics are unchanged; see the [deck-token evidence](../benchmarks.md#remaining-deck-token-views).

The native reader views mapped/buffered source lines, keeping each include source alive through its recursive parse. Data-section rows, names and returned arrays remain owned. Writer bytes and parsing behavior are unchanged; see the [deck-line comparison](../benchmarks.md#abaqus-ansys-coded-databases-marc-nastran-and-netgen-deck-line-batch).

```python
import meshioplusplus

mesh = meshioplusplus.read("model.inp")
meshioplusplus.abaqus.write("out.inp", mesh,
    float_fmt=None,
    translate_cell_names=True,
)
```

- **`float_fmt`** — the format of the coordinates, such as `".16e"`; by default each takes the shortest text that reads back as the number, in at most 20 characters, the most that Abaqus and CalculiX read of a number. A number that needs more (`-3.141592653589793e-09`) loses its last digit or two.
- **`translate_cell_names`** — if `True` (default), meshio++ cell types are mapped to an Abaqus element type by the table below; if `False`, the meshio++ type string is written verbatim as `TYPE=`.

## File structure

Comment lines start `**` and may stand anywhere, also between the data lines of a keyword; keyword lines start `*`. Recognized: `NODE`, `ELEMENT`, `NSET`, `ELSET`, `SURFACE`, `INCLUDE`, and `PART`/`ASSEMBLY`/`INSTANCE` (below); any other keyword is skipped with its data lines. Keywords, parameters, element types and set names are read in any case, and both engines follow the same rules.

- `*NODE[, NSET=<name>][, SYSTEM=C]`: comma-separated `id, x, y, [z]` rows; `SYSTEM=C` gives them as `R, θ, Z` with θ in degrees, and `NSET=` names a point set of them. Nodes in spherical coordinates (`SYSTEM=S`) or in the local axes of a `*SYSTEM` are refused.
- `*ELEMENT, TYPE=<abaqus_type>[, ELSET=<name>]`: comma-separated integer rows flattened into one token stream, then split into fixed-width records of `(node count for TYPE) + 1` (element id + node ids). An inline `ELSET=` adds the card's elements to that set.
- `*NSET, NSET=<name>[, GENERATE]` / `*ELSET, ELSET=<name>[, GENERATE]`: member ids, or (with `GENERATE`) 3 ids `start, end, step`. Either may also name **other sets**, among ids or alone, defined before or after it. A name used again adds to the set, as in Abaqus. `*NSET, NSET=<name>, ELSET=<set>` holds the nodes of that set's elements. Ids the deck does not define are left out.
- `*INCLUDE, INPUT=<path>`: recursively reads and merges another `.inp` file (path resolved relative to the current file's directory if not found as-is).

## Parts, assembly and instances

A deck with `*PART`, `*ASSEMBLY` or `*INSTANCE` (what Abaqus/CAE writes) is read part by part by both engines (roadmap 8.5); a deck without them is read as above, unchanged. Each `*PART ... *END PART` is a template with its own node, element and set names. Each `*INSTANCE, NAME=<i>, PART=<p> ... *END INSTANCE` of the `*ASSEMBLY, NAME=<a>` copies its part's nodes and elements into the mesh, moved by its optional data lines: a translation `dx, dy[, dz]`, then a rotation `ax, ay, az, bx, by, bz, angle` (degrees, about the axis from a to b) applied after the translation, as Abaqus does. An instance whose body has its own `*NODE`s uses them instead of its part. Instances are placed in file order, then the assembly's own nodes and elements (reference points); a deck with parts and no instance places every part, untransformed, under its own name.

Regions follow the [`/` path convention](../regions.md#nested-groups): `<a>/<i>` is a cell region over the instance's cells, a part's sets and surfaces become `<a>/<i>/<set>` once per instance, and the assembly's own `<a>/<set>`. An assembly set reaches an instance through `INSTANCE=<i>` (its ids are the part's) or through `<i>.<id>` and `<i>.<set>` members. Part, instance and set names are case-insensitive, as in Abaqus, and keep the spelling of their definition; several sets of one name in one scope merge. `field_data["abaqus:transform:<a>/<i>"]` is the instance's placement as a 4x4 `float64` matrix (`x' = R x + c`, the identity without a transform) and `field_data["abaqus:part:<a>/<i>"]` its part's name as `uint8` characters. A planar deck stays planar unless a rotation moves it out of its plane. Errors name the instance, part or set: an unknown part or instance, a rotation of fewer than seven values or of a zero-length axis, a `*PART` without `*END PART`. The writer writes the flat mesh (one `*NODE` and `*ELEMENT` list, the path names as set names); it does not write parts back. The fixture `assembly_instances.inp` (two parts, three instances, assembly sets and surfaces) is written by hand in the layout Abaqus/CAE exports.

## Cell types

An element's shape comes from its type's name: the family (`C3D`, `DC3D`, `AC3D`, `SC` and other solids; `CPE`, `CPS`, `CAX`, `S`, `STRI`, `M3D`, `R3D` and other surfaces; `T3D`, `B3`, `PIPE3`, `SAX`, `FRAME` and other lines) and the digits after it, which are the node count, or for beams, pipes and axisymmetric shells the order. The writer gives each cell type one general-purpose element, with displacements only; a mesh of 2D points gets beams in the plane and plane stress.

| meshio++ | written, 3D points | written, 2D points | also read, for example |
|---|---|---|---|
| `line` | `B31` | `B21` | `T3D2`, `R3D2`, `B33`, `PIPE31`, `SAX1`, `FRAME3D` |
| `line3` | `B32` | `B22` | `T3D3`, `PIPE32`, `SAX2` |
| `triangle` | `S3` | `CPS3` | `STRI3`, `CPE3`, `CAX3`, `M3D3`, `R3D3` |
| `triangle6` | `STRI65` (not in CalculiX, whose own is `S6`) | `CPS6` | `CPE6`, `CAX6`, `S6`, `M3D6` |
| `quad` | `S4` | `CPS4` | `S4R`, `CPE4R`, `CAX4`, `M3D4`, `R3D4` |
| `quad8` | `S8R` | `CPS8` | `S8R5`, `CPE8R`, `CAX8`, `M3D8` |
| `quad9` | `S9R5` (not in CalculiX) | `S9R5` | `M3D9` |
| `tetra`, `tetra10` | `C3D4`, `C3D10` | | `C3D4H`, `C3D10M`, `DC3D4`, `AC3D10` |
| `pyramid` | `C3D5` (not in CalculiX) | | |
| `wedge`, `wedge15` | `C3D6`, `C3D15` | | `SC6R`, `DC3D6`, `COH3D6` |
| `hexahedron`, `hexahedron20` | `C3D8`, `C3D20` | | `C3D8R`, `SC8R`, `COH3D8`, `C3D20RH` |

The element type of a deck that was read is not kept, so reading and writing it changes `C3D8R` to `C3D8`; put the type you want in the written deck. Elements with a variable number of nodes (`C3D15V`, `C3D27`) and those without a meshio++ shape (springs, connectors) are refused.

## Data mapping

- `point_sets` / `cell_sets` — from `*NSET`/`*ELSET` (including inline `ELSET=` on `*ELEMENT`), keyed by set name (a `/` path in a part-based deck).
- No point_data/cell_data is produced; `field_data` holds only the instances' `abaqus:transform:` and `abaqus:part:` entries of a part-based deck.

## Quirks & limitations

- `translate_cell_names=False` bypasses the lookup table entirely and writes the meshio++ type string as-is; useful for pass-through of unsupported types, but has no C++ equivalent (the C++ writer always looks up the table and throws if the type isn't found).
- An `*ELEMENT` row takes at most 16 entries, as both programs want it; a longer one (`C3D20`) goes on in the next line.
- A set or surface name with a blank, a comma or `=`, or that starts with a digit, is written in double quotes, and quoted names are read without them.
- Side regions on the edges of a shell use `E1`, `E2`, ... as Abaqus does; CalculiX 2.21 refuses these and has no name for a shell's edge in a `*SURFACE`. The edges of plane elements are `S1`, `S2`, ... in both.
- `tests/python/test_abaqus.py` runs CalculiX (in the `crosscheck` job of `ci.yml`) on decks of every solid type it has, and compares its volumes and the force a pressure puts on each face.
- `GENERATE` sets need the 3 numbers `start,end,step` or raise `ReadError`, as does a set that reaches itself through another.
- `*INCLUDE`s nest at most 8 deep.
- The C++ writer is only attempted when `float_fmt is None` and `translate_cell_names == True`.

## Notes

- `tests/python/meshes/abaqus/UUea.inp` — point-sum 4950.0, 50 cells, 11 cell_sets (the instance `Assembly/Part-1-1` and its sets).
- `nle1xf3c.inp` (MIT Abaqus course material) — point-sum ≈32.215275528, 12 cells, 3 cell_sets.
- `element_elset.inp` — exercises inline `ELSET=` on `*ELEMENT`.
- `wInclude_main.inp` + `wInclude_bulk.inp` — exercises `*INCLUDE`.
