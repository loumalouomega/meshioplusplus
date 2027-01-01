# Zarr

A reader and writer for [Zarr](https://zarr.dev/) stores in NVIDIA [PhysicsNeMo](https://developer.nvidia.com/physicsnemo)'s own mesh layout — the one `physicsnemo.mesh.io.from_zarr` reads and its `MeshReader` accepts wherever it accepts a [`.pmsh`](./pmsh.md). Like `.pmsh` a store is a **directory**, but a chunked and compressed one, so a large mesh can be read in pieces.

| | |
|---|---|
| **Format name** | `zarr` |
| **Extensions** | `.zarr` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — (`zarr`, for stores the core does not read) |

## Reading & writing

```python
import meshioplusplus

meshioplusplus.write("case.zarr", mesh)                  # a directory named case.zarr
mesh = meshioplusplus.read("case.zarr")
```

```python
meshioplusplus.zarr.write(
    "case.zarr", mesh, manifold_dim="auto", float32=True, chunk_rows=200_000, zstd_level=3
)
```

`manifold_dim`/`float32` are [`pmsh`](./pmsh.md)'s. `chunk_rows` and `zstd_level` are upstream's own chunk and compression policy — matching them keeps a store written here indistinguishable from one written by `to_zarr` — and `zstd_level=0` writes uncompressed. A core built without Zstandard (`MESHIOPLUSPLUS_WITH_ZSTD`; the wheels and the full WebAssembly build have it) writes uncompressed chunks too, unless Python finds zarr-python.

## What is read {#what-is-read}

The core reads and writes Zarr **version 3** itself, so neither Python nor any other language needs zarr-python for the stores PhysicsNeMo and meshio++ write:

| Part of a store | The core reads | The core writes |
|---|---|---|
| Codecs | `bytes` (either endianness), `zstd`, `gzip`, `crc32c` | `bytes`, `zstd` |
| Sharding (`sharding_indexed`) | index at either end, any of the codecs above inside | no |
| Chunk keys | `default` and `v2`, either separator | `default` |
| Missing chunks | the fill value, `NaN` and the infinities included | every chunk is written |
| Data types | integers, `float32`, `float64`, `float16`, `bool` | what the mesh has |

Anything else — Blosc, `transpose`, another data type, a Zarr version 2 store — is refused by name. In Python such a store is then read through zarr-python when it is installed (`pip install meshioplusplus[zarr]`). Outside Python a `bool` array is unsigned bytes with a [marker](../mesh_data_model.md) in the field data, and a `float16` one is read as 32-bit reals.

An array is compared with the bytes its chunks have before memory is taken for it, so a small file that declares a huge array is refused.

## File structure

```
case.zarr/
├── zarr.json          group metadata; root attributes carry the type tag
├── points/            (n_points, dim) float32/float64
├── cells/             (n_cells, k) int64
├── point_data/<name>
├── cell_data/<name>
└── global_data/<name> scalars keep shape ()
```

Root attributes: `physicsnemo_mesh_type: "Mesh"` (what upstream dispatches on), `__tensordict__` (`{"batch_size": [...], "version": 1}`, also on each data group, so the store opens with `tensordict.from_zarr` too) and `meshioplusplus:provenance`. Metadata is consolidated, as upstream does.

## Cell types

Identical to [`pmsh`](./pmsh.md): one simplex kind per store, with the same tessellate-and-warn reduction.

## Data mapping

`point_data`/`cell_data` map onto the groups of the same name and `field_data` onto `global_data`, with scalars kept genuinely 0-d rather than promoted to length-1 arrays. Regions and non-numeric arrays are dropped with a warning. An array's name is a directory name: one that cannot be is changed as [`pmsh`](./pmsh.md#data-mapping) changes it.

## Quirks & limitations

* **Not `write_dataset(format="zarr")`.** That writes a *training dataset* — one subgroup per mesh, tabular columns, a manifest in the root attributes — which is a different thing entirely (see [ML data handling](../ml.md)). Such a store is refused here by name rather than half-read, by the core and by the Python twin alike.
* A `DomainMesh` store is refused by name.
* A store with no type attribute but a `points` array is accepted, matching `from_zarr`'s own rule.
* Nested groups inside a data group are dropped with a note: meshio++ data dictionaries are flat.
* Provenance rides `meshioplusplus:provenance` in the root attributes, which is plain JSON — so `read_metadata` recovers it without importing zarr at all.
