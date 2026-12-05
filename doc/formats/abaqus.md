# Abaqus (`.inp`)

The [Abaqus](https://help.3ds.com/2024/english/dssimulia_established/SIMACAEMODRefMap/simamod-c-inputsyntax.htm) input-deck format: keyword-driven ASCII (`*NODE`, `*ELEMENT`, `*NSET`, `*ELSET`, `*INCLUDE`, …). Results come in the separate `.fil` file, the [`abaqus_fil`](./abaqus_fil.md) format.

| | |
|---|---|
| **Format name** | `abaqus` |
| **Extensions** | `.inp` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

Native comma fields and data-section rows are source views, with nested include buffers kept alive through parsing and returned names/sets copied into owned storage. Lenient native numeric prefixes and trailing-empty comma semantics are unchanged; see the [deck-token evidence](../benchmarks.md#remaining-deck-token-views). This does not extend the Python reference's cross-include id-map behavior.

The native reader views mapped/buffered source lines, keeping each include source alive through its recursive parse. Data-section rows, names and returned arrays remain owned. Writer bytes and parsing behavior are unchanged; see the [deck-line comparison](../benchmarks.md#abaqus-ansys-coded-databases-marc-nastran-and-netgen-deck-line-batch).

```python
import meshioplusplus

mesh = meshioplusplus.read("model.inp")
meshioplusplus.abaqus.write("out.inp", mesh,
    float_fmt=".16e",
    translate_cell_names=True,
)
```

- **`float_fmt`** — coordinate format.
- **`translate_cell_names`** — if `True` (default), meshio++ cell types are mapped to an Abaqus element name via the lookup table below; if `False`, the meshio++ type string is written verbatim as `TYPE=`.

## File structure

Comment lines start `**`; keyword lines start `*`. A keyword is extracted as `line.partition(",")[0].strip().replace("*","").upper()`. Recognized: `NODE`, `ELEMENT`, `NSET`, `ELSET`, `SURFACE`, `INCLUDE`, and `PART`/`ASSEMBLY`/`INSTANCE` (below); anything else is simply skipped line-by-line (not block-skipped) until the next `*` line.

- `*NODE`: comma-separated `id, x, y, [z]` rows.
- `*ELEMENT, TYPE=<abaqus_type>[, ELSET=<name>]`: comma-separated integer rows flattened into one token stream, then split into fixed-width records of `(node count for TYPE) + 1` (element id + node ids). An inline `ELSET=` also registers a `cell_sets` entry spanning that whole block.
- `*NSET, NSET=<name>[, GENERATE]` / `*ELSET, ELSET=<name>[, GENERATE]`: member ids, or (with `GENERATE`) exactly 3 ids `start, end, step` expanded via `np.arange`. `*ELSET` may also reference **other set names** (non-numeric first token), resolved recursively.
- `*INCLUDE, INPUT=<path>`: recursively reads and merges another `.inp` file (path resolved relative to the current file's directory if not found as-is).

## Parts, assembly and instances

A deck with `*PART`, `*ASSEMBLY` or `*INSTANCE` (what Abaqus/CAE writes) is read part by part by both engines (roadmap 8.5); a deck without them is read as above, unchanged. Each `*PART ... *END PART` is a template with its own node, element and set names. Each `*INSTANCE, NAME=<i>, PART=<p> ... *END INSTANCE` of the `*ASSEMBLY, NAME=<a>` copies its part's nodes and elements into the mesh, moved by its optional data lines: a translation `dx, dy[, dz]`, then a rotation `ax, ay, az, bx, by, bz, angle` (degrees, about the axis from a to b) applied after the translation, as Abaqus does. An instance whose body has its own `*NODE`s uses them instead of its part. Instances are placed in file order, then the assembly's own nodes and elements (reference points); a deck with parts and no instance places every part, untransformed, under its own name.

Regions follow the [`/` path convention](../regions.md#nested-groups): `<a>/<i>` is a cell region over the instance's cells, a part's sets and surfaces become `<a>/<i>/<set>` once per instance, and the assembly's own `<a>/<set>`. An assembly set reaches an instance through `INSTANCE=<i>` (its ids are the part's) or through `<i>.<id>` and `<i>.<set>` members. Part, instance and set names are case-insensitive, as in Abaqus, and keep the spelling of their definition; several sets of one name in one scope merge. `field_data["abaqus:transform:<a>/<i>"]` is the instance's placement as a 4x4 `float64` matrix (`x' = R x + c`, the identity without a transform) and `field_data["abaqus:part:<a>/<i>"]` its part's name as `uint8` characters. A planar deck stays planar unless a rotation moves it out of its plane. Errors name the instance, part or set: an unknown part or instance, a rotation of fewer than seven values or of a zero-length axis, a `*PART` without `*END PART`. The writer writes the flat mesh (one `*NODE` and `*ELEMENT` list, the path names as set names); it does not write parts back. The fixture `assembly_instances.inp` (two parts, three instances, assembly sets and surfaces) is written by hand in the layout Abaqus/CAE exports.

## Cell types

The Abaqus element-type table is large (trusses, beams, shells, solids); a representative excerpt:

| Abaqus | meshio++ | Abaqus | meshio++ |
|---|---|---|---|
| `T2D2`, `T3D2`, `B21`, `B31` | `line` | `C3D8`, `C3D8R`, `S4`, `CPS4` | `hexahedron`* / `quad` |
| `T2D3`, `T3D3`, `B22`, `B32` | `line3` | `C3D20`, `C3D20R` | `hexahedron20` |
| `CPS3`, `STRI3`, `S3` | `triangle` | `C3D4` | `tetra` |
| `STRI65`, `CPE6` | `triangle6` | `C3D4H` | `tetra`** |
| `S8R`, `S8R5` | `quad8` | `C3D10`, `C3D10M` | `tetra10` |
| `S9R5` | `quad9` | `C3D6` | `wedge` |
| | | `C3D15` | `wedge15` |

(*`C3D8*` → `hexahedron`, `S4`/`CPS4`/etc. → `quad`; both map to distinct meshio++ types depending on whether the card is a solid or shell element. **`C3D4H` mapped to the invalid type string `"tetra4"` before v16.7.0; it is `tetra` now, and the writer still names a `tetra` `C3D4`.)

The reverse map (meshio++ → Abaqus) is lossy: several Abaqus names collapse to one meshio++ type, so the writer always emits whichever Abaqus name happens to be *last* in the internal table for that meshio++ type — the originating keyword is not preserved through a read→write round trip.

## Data mapping

- `point_sets` / `cell_sets` — from `*NSET`/`*ELSET` (including inline `ELSET=` on `*ELEMENT`), keyed by set name (a `/` path in a part-based deck).
- No point_data/cell_data is produced; `field_data` holds only the instances' `abaqus:transform:` and `abaqus:part:` entries of a part-based deck.

## Quirks & limitations

- `translate_cell_names=False` bypasses the lookup table entirely and writes the meshio++ type string as-is; useful for pass-through of unsupported types, but has no C++ equivalent (the C++ writer always looks up the table and throws if the type isn't found).
- `GENERATE` sets require exactly 3 numbers (`start,end,step`) or raise `ReadError`.
- `*ELSET` can reference other set names transitively, including elsets implicitly created by an inline `ELEMENT ... ELSET=`.
- The C++ reader handles `*NSET`/`*ELSET` (including `GENERATE`, references to other set names, and the implicit set of `*ELEMENT, ELSET=`) and `*INCLUDE` (resolved relative to the including file, nested at most 8 deep), so these files no longer fall back to the Python reader.
- The C++ writer is only attempted when `float_fmt == ".16e"`, `translate_cell_names == True`, and the mesh has **no** `point_sets`/ `cell_sets`.
- The C++ reader's Abaqus-type lookup tries the upper-cased type string first, then falls back to the as-written (case-sensitive) string — a leniency the Python reader (a plain case-sensitive dict lookup) doesn't have.

## Notes

- `tests/python/meshes/abaqus/UUea.inp` — point-sum 4950.0, 50 cells, 11 cell_sets (the instance `Assembly/Part-1-1` and its sets).
- `nle1xf3c.inp` (MIT Abaqus course material) — point-sum ≈32.215275528, 12 cells, 3 cell_sets.
- `element_elset.inp` — exercises inline `ELSET=` on `*ELEMENT`.
- `wInclude_main.inp` + `wInclude_bulk.inp` — exercises `*INCLUDE`.
