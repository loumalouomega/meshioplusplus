# PVTS — VTK XML parallel structured-grid index (`.pvts`)

The parallel index over `.vts` pieces: it declares the whole grid's `WholeExtent` and names one structured piece per part, each with the `Extent` it covers inside it. Reading places every piece by its `Extent`, so the points of a plane two pieces share become one layer of points (nothing is welded: the placement is the weld) and the cells are the whole lattice's, with one `piece_<i>` cell region per piece, or one piece with `piece=`. The pieces must cover `WholeExtent`; a missing piece file, a piece whose point count disagrees with its `Extent`, or a gap is a `ReadError`. Writing writes one `.vts` piece per part when `cell_data["partition:part"]` partitions the lattice into axis-aligned boxes, or one whole-lattice piece otherwise. See the [VTK XML file formats documentation](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) and the [`.pvtu` page](./pvtu.md) for the unstructured counterpart.

| | |
|---|---|
| **Format name** | `pvts` |
| **Extensions** | `.pvts` |
| **Read / Write** | ✓ / ✓ (see [conformance](../conformance.md#pvts)) |
| **Extra dependencies** | — (zlib for compressed pieces, as `.vts`) |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("grid.pvts")
one = meshioplusplus.pvts.read("grid.pvts", piece=2)
```

Both engines read and write it: the C++ core (`read_pvts` / `write_pvts` in `formats/pvtk_structured.hpp`, and so the native CLI, the C API and every binding built on the registry) and its Python twin, which agree on every point, cell, array and region; a VTK-written index reads as VTK's own parallel reader reads it (`tests/python/test_pvt_structured.py`).

## Writing

```python
meshioplusplus.write("grid.pvts", mesh)
```

When `mesh` is a dense structured lattice and `cell_data["partition:part"]` divides its cells into two or more axis-aligned boxes, the writer emits one `.vts` piece per box under `<stem>/<stem>_0000.vts` … and records each box's `Extent` in the `.pvts` index. Otherwise it writes the whole lattice as a single piece. The same applies to `.pvti` (`write_pvti`) and `.pvtr` (`write_pvtr`).
