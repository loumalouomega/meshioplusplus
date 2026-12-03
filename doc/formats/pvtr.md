# PVTR — VTK XML parallel rectilinear-grid index (`.pvtr`)

The parallel index over `.vtr` pieces: it declares the whole grid's `WholeExtent` and names one structured piece per part, each with the `Extent` it covers inside it (read only). Reading places every piece by its `Extent`, so the points of a plane two pieces share become one layer of points (nothing is welded: the placement is the weld) and the cells are the whole lattice's, with one `piece_<i>` cell region per piece, or one piece with `piece=`. The pieces must cover `WholeExtent`; a missing piece file, a piece whose point count disagrees with its `Extent`, or a gap is a `ReadError`. See the [VTK XML file formats documentation](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) and the [`.pvtu` page](./pvtu.md) for the unstructured counterpart.

| | |
|---|---|
| **Format name** | `pvtr` |
| **Extensions** | `.pvtr` |
| **Read / Write** | ✓ / — (see [conformance](../conformance.md#pvtr)) |
| **Extra dependencies** | — (zlib for compressed pieces, as `.vtr`) |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("grid.pvtr")
one = meshioplusplus.pvtr.read("grid.pvtr", piece=2)
```

Both engines read it: the C++ core (`read_pvtr` in `formats/pvtk_structured.hpp`, and so the native CLI, the C API and every binding built on the registry) and its Python twin, which agree on every point, cell, array and region; a VTK-written index reads as VTK's own parallel reader reads it (`tests/python/test_pvt_structured.py`).
To write one, write the whole lattice as a `.vtr`; there is no writer (a general mesh is not a lattice, so the write side cannot meet the round-trip conformance contract).
