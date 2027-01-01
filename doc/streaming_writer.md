# Streaming writer: one mesh, a slice at a time

`write(path, mesh)` takes a finished `Mesh`. A mesh of 100 million tetrahedra is several gigabytes, and a generator, an out-of-core builder or a rank that gathers a distributed mesh may never hold it whole. `BlockWriter` takes the counts, cell types and dtypes first and the values afterwards, in slices of any size, and writes `vtkhdf`, `vtu`, `xdmf` or `exodus`.

```python
import meshioplusplus as mp

with mp.BlockWriter(
    "big.vtkhdf",
    n_points,
    [("tetra", n_tets), ("triangle", n_tris, "int32")],
    point_data={"T": "float64", "velocity": ("float32", (3,))},
    cell_data={"p": "float64"},
) as w:
    for xyz in point_slices():
        w.write_points(xyz)
    for conn in tet_slices():
        w.write_cells(0, conn)
    for conn in tri_slices():
        w.write_cells(1, conn)
    for values in temperature_slices():
        w.write_point_data("T", values)
    for values in velocity_slices():
        w.write_point_data("velocity", values)
    for block, values in pressure_slices():
        w.write_cell_data("p", block, values)
```

A body that completes finishes the file. One that raises removes it, and so does one that ends while rows are missing, with an error that names them: no short file is left behind.

## The declaration

| Argument | Meaning |
| --- | --- |
| `path`, `file_format` | The file; the format is the extension's unless named. |
| `num_points`, `point_dim`, `point_dtype` | The points: 1 to 3 coordinates of `float32` or `float64` (default 3 of `float64`). |
| `cells` | One `(type, count)` or `(type, count, dtype)` per block. The type has a fixed node count; polygons and polyhedra are refused. |
| `point_data`, `cell_data` | Name to dtype, or to `(dtype, row_shape)`. A cell array covers every block. |
| `regions`, `field_data` | [`Region`](./regions.md) objects and whole arrays, as a `Mesh` holds them. They are kept in memory. |
| `codec` | `vtu` only: `none` (the default), `zlib`, `lz4`, `zstd` or `lzma`. |
| `gzip_level` | `vtkhdf` and `xdmf`: 0 to 9, or -1 for none; the format's own default when absent (4 and none). |
| `data_format` | `xdmf` only: `HDF` (the default) or `Binary`. |

An option the format has no use for is an error, and so is a region that names a point or cell past the declared counts.

## The order of the slices

The slices come in the order of the file: the points, the cells block by block, the point data by name in sorted order, then the cell data by name in sorted order and, within a name, block by block. The order of the names in the declaration does not matter. Any other call raises a `WriteError` that says what comes next and from which row, and changes nothing. A slice is a C-ordered array of the declared dtype; the size may vary from call to call.

## What the file holds

A `vtkhdf`, `vtu` or `xdmf` file is byte for byte the one the native whole-mesh writer makes of the same mesh (`write_vtkhdf`, `write_vtu_appended`, `write_xdmf`), however it was sliced: the one-shot writers run over the declaration too, so there is one source of the bytes. The one exception is the modification time HDF5 stamps on each dataset, in whole seconds: two `vtkhdf` or `.h5` files written in different seconds differ there, as two runs of `write_vtkhdf` do. An `exodus` file has the same dimensions, attributes and variables as `write_exodus`'s and reads back as the same mesh; netCDF places its variables in another order, because all of them are defined before the first value. Exodus stores `global:node_id`, `global:cell_id` and `exodus:attr:*` outside its variables, so those names are refused there.

| Format | How the slices land |
| --- | --- |
| `vtkhdf`, `xdmf` (HDF) | Datasets of a known shape and the one-shot layout, one hyperslab per slice. With gzip, rows wait until a chunk is full (about 1 MiB); full chunks are compressed in parallel outside the library lock. |
| `vtu`, no codec | Every offset is known from the declaration, so the XML goes first and the values stream behind it. |
| `vtu`, compressed | The offsets depend on the compressed sizes. The payload is spooled to `<path>.appended`, then the XML is written and the spool copied behind it. This is the only temporary file. |
| `xdmf` (`Binary`) | One `.bin` file per array. |
| `exodus` | Every variable is defined first, then filled slab by slab. |

## Memory

The notebook [`105_block_writer.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/105_block_writer.ipynb) streams a mesh and plots the memory against `write`.

A writer holds the slice it is given, conversion windows of 8 MiB, the compressed blocks of the slice, and the regions and field data. One hundred million tetrahedra (17 million points, a point and a cell array, slices of a million rows) peak at 71 to 86 MB of resident memory, of which about 32 MB is the slice of connectivity itself, whatever the format; see [benchmarks](./benchmarks.md#one-mesh-written-in-slices).

## Other languages

- **C++**: `BlockWriter` in `meshioplusplus/formats/block_writer.hpp`, with `BlockWriterHeader` and `BlockWriterOptions`. It is move-only, and destroying an unfinished writer removes the file.
- **C**: `mio_block_writer_create`, the `mio_block_writer_add_*` declarations, `mio_block_writer_set_options`, `mio_block_writer_open`, then `mio_block_writer_write_*`, `mio_block_writer_finish` and `mio_block_writer_free` ([C API](./c_api.md)).
- **Rust**: `BlockWriterBuilder` and `BlockWriter` ([Rust](./rust.md)).
- Fortran, Julia, R, Octave and WASM have no wrapper. In the browser the file itself lives in the memory a streaming writer would save.
