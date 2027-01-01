# TetGen (`.node` / `.ele`, `.smesh`)

The [TetGen](https://wias-berlin.de/software/tetgen/fformats.html) mesh format: a pair of sibling files sharing a stem — `<name>.node` (points, attributes, boundary markers) and `<name>.ele` (tetrahedra, region attributes) — and the single-file `.smesh` surface TetGen meshes (its points and polygonal facets).

| | |
|---|---|
| **Format name** | `tetgen` |
| **Extensions** | `.node`, `.ele`, `.smesh` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("mesh.node")   # reads the .node/.ele pair
meshioplusplus.tetgen.write("out.node", mesh, float_fmt=".16e")
```

- **`float_fmt`** — coordinate format (default `".16e"`; the C++ fast path is only used at this default).

Either path (`.node` or `.ele`) selects the sibling pair. A `.smesh` path reads or writes the surface file instead (below).

## The `.smesh` surface

A `.smesh` (TetGen's [surface mesh](https://wias-berlin.de/software/tetgen/fformats.smesh.html) file, a `.poly` whose facets are plain polygons) holds a surface for TetGen to mesh: part 1 the nodes (a `.node` section, header and rows in one file), part 2 the facets, one line each, `n v1 .. vn [marker]` under a header `nfacets markers`, then the holes and the regions. It is what [`tetrahedralize(backend="tetgen")`](../tetrahedralize.md#external-meshers) hands TetGen (since roadmap 7.7.2), and it reads and writes in both engines:

- **Writing** takes `triangle`, `quad` and rectangular `polygon` blocks, in block order, and the cell data `tetgen:ref` as each facet's boundary marker (0 for a block without it); any other cell type is refused by name. Points are written at `%.16e`, so they read back bit-equal. The hole and region lists are written empty.
- **Reading** gives one cell block per run of facets with the same corner count (`triangle`, `quad`, or `polygon`), in file order, and the markers as `cell_data["tetgen:ref"]`; node attributes and point markers in part 1 are skipped, and the holes and regions (which describe a volume to mesh, not the surface) are not kept.

## File structure

**`.node`**: header `npoints dim nattrs nbmarkers` (`dim` must be 3), then rows `idx x y z attr1..attrN marker1..markerM`. The **node index base** (0 or 1) is auto-detected from the first row's `idx` value, and all indices are then required to be **exactly consecutive** from that base (`ReadError` otherwise).

**`.ele`**: header `ntets 4 nattrs`, then rows `idx n0 n1 n2 n3 attr1..attrK`. Connectivity is shifted by the `.node` file's detected index base (not hardcoded), so files using either 0- or 1-based numbering read correctly.

Write: for `.node`, the point data are split into at most one "ref" (marker) column, the first scalar array whose name contains `":ref"` or else the first scalar one, and attribute columns for the rest, in name order; an array with several components takes one column per component. Header comments record the names (`v[0], v[1], v[2]` for a vector). Marker columns print whole numbers as integers and any other value as `%.16e`. For `.ele`, the cell data take one column per component in the same way, with the first scalar `:ref` array in front, and every `tetra` block goes into the one table the format has, its elements numbered on from block to block; a block without an array's data has 0 there.

## Cell types

`tetra` only in a `.node`/`.ele` pair — TetGen only ever represents tetrahedra by construction; `triangle`, `quad` and `polygon` facets in a `.smesh`.

## Data mapping

- `point_data["tetgen:attr{k}"]` — the k-th node attribute column (`tetgen:attr1`, `tetgen:attr2`, ...).
- `point_data["tetgen:ref"]` / `"tetgen:ref2"` / ... — boundary marker columns.
- `cell_data["tetgen:ref"]` / `"tetgen:ref2"` / ... — region attribute columns (a single-element list, since TetGen only has one cell block): `int64`, or `float64` for a column with a fractional value.

## Quirks & limitations

- The format spans two files and **cannot** be read from or written to a buffer.
- Node index base auto-detection plus the consecutive-numbering check means a `.node` file with gaps in its index sequence is rejected outright, not silently accepted with holes.
- Several `tetra` blocks come back as one, and a vector as its components' columns (`tetgen:attr1`, `tetgen:attr2`, ...): the format has neither.

## Notes

- `tests/python/meshes/tetgen/mesh.node` (89 points, 1 attribute column named `"moje_data"` + 1 boundary-marker column named `"medit:ref"`) and `mesh.ele` (304 tetrahedra, 1 region attribute `"medit:ref"`) — checked via `mesh.point_data["tetgen:ref"].sum() == 12` and `mesh.cell_data["tetgen:ref"][0].sum() == 373`.
- Fully handled by the C++ core (Python fallback only for buffers or a non-default `float_fmt`).
