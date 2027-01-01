# OFF (`.off`)

The [Object File Format](https://segeval.cs.princeton.edu/public/off_format.html): a small ASCII surface format — a vertex/face/edge count header, the vertex coordinates, then one line per face (leading vertex count + indices), with normals and colors where a file has them.

| | |
|---|---|
| **Format name** | `off` |
| **Extensions** | `.off` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("surface.off")
meshioplusplus.off.write("out.off", mesh)
```

`write` takes no keyword arguments.

The native reader works on line views of a mapped or buffered [`FileSource`](../mmap.md) and returns owned arrays.

## File structure

```
[ST][C][N]OFF
<nverts> <nfaces> <nedges>
x y z [nx ny nz] [color] [s t]   # nverts lines
n i0 i1 ... i(n-1) [color]       # nfaces lines: leading vertex count + indices
```

`#` starts a comment anywhere. The header says what each vertex carries: `N` a normal, `C` a color, `ST` texture coordinates, always in the order of the second line. As the [format](http://www.geomview.org/docs/html/OFF.html) allows, the keyword may be missing and the counts may share its line; `OFF5 1 0`, which the ModelNet files have, is read too. The edge count may be missing and is not used.

A color is one value (an index into a color map), or three or four (RGB or RGBA, integers from 0 to 255 or reals from 0 to 1), to the end of the line; a vertex color is read without the `C` as well, since many programs leave it out. Values may also break across lines in any way, as the format allows; then only what the header announces is read, and no face colors.

Faces are grouped by vertex count into `vertex` (1), `line` (2), `triangle` (3), `quad` (4), or `polygon` (any larger count) cell blocks — a run of same-count faces stays in one block until the count changes, mirroring the OBJ reader. A vertex index outside the file's vertices raises `ReadError`, as do binary files and the `4OFF`/`nOFF` files of other dimensions.

## Cell types

`vertex`, `line`, `triangle`, `quad`, `polygon` (a `polygon` block written back out must be rectangular — every face in the block the same vertex count; the writer's Python reference also accepts a ragged `polygon` block, since it can iterate row-by-row). Any other cell type is skipped on write with a warning.

## Data mapping

| Mesh data | In the file |
|---|---|
| `point_data["off:normal"]` (n × 3) | the normals of a `NOFF` file |
| `point_data["off:color"]` (n, n × 3 or n × 4) | the vertex colors, as written |
| `point_data["off:texture"]` (n × 2) | the texture coordinates of a `STOFF` file |
| `cell_data["off:color"]` (n, n × 3 or n × 4) | the face colors, as written; NaN where a face has none or has fewer values |

All are `float64`, and all are written back. Real colors keep a decimal point (`1.0`), since `1` would mean 1 of 255. Other data is not written.

## Quirks & limitations

- Text-mode strictness: the Python reader requires a text-mode stream (raises if given bytes); the writer always opens the file itself in binary mode regardless of the caller's context.
- No boundary/edge data is ever produced — the edge count is read-and- discarded on read, and always written as `0`.
- Faces are grouped into blocks purely by **run** (consecutive same-count faces), not by regrouping every triangle/quad/polygon in the file into one block each — a file that interleaves counts (e.g. tri, quad, tri) produces three separate blocks in file order, same as the OBJ reader.

## Notes

- Fully handled by the C++ core.
- `tests/python/meshes/off/cube_example.off` (6 quad faces) / `cube_example_as_triangs.off` (the same cube pre-triangulated into 12 triangles) — a unit cube, once per representation (from [issue #35](https://github.com/loumalouomega/meshioplusplus/issues/35), which reported that non-triangular faces were rejected outright); other tests round-trip synthetic `tri_mesh`/`quad_mesh`/`polygon_mesh_one_cell` fixtures and check `.off`/`.0.off` extension dispatch.
