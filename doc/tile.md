# 3D Tiles: a surface to stream

`tile(mesh, directory)` writes a surface as an [OGC 3D Tiles 1.1](https://docs.ogc.org/cs/22-025r4/22-025r4.html) tileset: a pyramid of `.glb` files, coarse at the top and the source itself at the bottom, and the `tileset.json` that describes it. A viewer loads the tiles its view needs and nothing else, so a surface of tens of millions of triangles opens at once and stays within a fixed amount of memory. The [browser viewer](./viewer.md#large-surfaces-3d-tiles) streams such a directory, and so do CesiumJS and other 3D Tiles viewers.

```python
import meshioplusplus as mp

scan = mp.read("terrain.ply")
report = mp.tile(scan, "terrain_tiles")
report["num_tiles"], report["num_levels"], report["root_error"]
```

```sh
meshioplusplus tile terrain.ply terrain_tiles/
```

![Three levels of a terrain's pyramid: one simplified tile with its triangles drawn, then about eight and about thirty tiles in different colours](/images/tile_levels.png)

## What it writes

```
terrain_tiles/
  tileset.json
  tiles/0/0_0_0.glb          the overview
  tiles/1/0_0_0.glb ...      each covers one part of it, more finely
  tiles/3/5_2_0.glb          a leaf: triangles of the source
```

The leaves are the cells of an octree with at most `max_triangles` triangles each, and hold every source triangle once. A parent is its children merged and [decimated](./decimate.md) to a quarter. Its `geometricError` bounds the distance to the source surface, up to the sampling of the [Hausdorff distance](./hausdorff.md).

**Tiles of different levels meet without a crack.** A vertex used outside a tile does not move in it, and all tiles store positions relative to one centre, so both sides of a border have the same coordinates to the last bit. The [design page](./viewer_3d_tiles_plan.md) explains the choices.

The same input gives the same bytes with any number of threads. `tileset.json` is written last, so a directory without one is an unfinished run.

## Input

A surface, or a volume mesh, of which the skin is tiled with its owning cells' data. Cells of higher order are taken by their corners and polygons are triangulated, as the [`gltf`](./formats/gltf.md) writer does. `line` and `vertex` cells are left out with a warning.

Weld the input first. A surface whose triangles do not share their vertices, such as an STL file, cannot be decimated; `tile` then warns and writes large tiles. [`clean`](./clean.md) with `merge_points` welds it.

The mesh is in memory while it is tiled. 20 million triangles take about 2.8 GB.

## Data and regions

Every tile carries the fields as numbers, so a viewer recolours without loading anything:

- point data of 1 to 4 components, as vertex attributes;
- cell data of any width and the name of the region, as features: each distinct combination of values is a row in a table that the vertices point into.

Both are declared with their full names in `EXT_structural_metadata`, and `tileset.json` states the range of each over the whole mesh. Point data with more than 4 components or with values that are not finite is left out with a warning, because glTF attributes cannot hold it. Cell data has neither limit. A point array called `normals` gives way to the vertex normals. Where a triangle is in several regions, the smallest is named.

A cell field that differs in every triangle, such as a quality, splits nearly every vertex and makes the files about three times as large. `arrays=["pressure"]` exports only what is named; `fields=False` exports none.

## Options

| Option | Default | |
|---|---|---|
| `max_triangles` | 65536 | No tile holds more, where the decimation can reach it; 4 to 2²⁴ |
| `max_depth` | 20 | The octree is not split beyond this level; 1 to 21 |
| `feature_angle` | 30 | Edges sharper than this are creases: kept by the decimation while the target allows it, and split in the normals |
| `scale` | 1 | Source unit to metres. 3D Tiles are in metres, so a model in millimetres takes `0.001` |
| `up_axis` | `"z"` | The source axis that points up: `"z"`, `"y"` or `"x"` |
| `fields`, `arrays` | all | The data to export |
| `compression` | none | `"meshopt"` compresses the tiles without loss ([how](./formats/gltf.md#compression)); the viewer and CesiumJS decode it. The tiles of a surface of two million triangles went from 103 MB to 52 MB |
| `normals` | on | Write vertex normals; without them viewers shade flat |
| `overwrite` | off | Replace an earlier tileset. Only `tileset.json` and the tiles go; other files in the directory stay |

`scale` and `up_axis` go into the root transform. The tiles and their boxes stay in source units and axes, relative to the centre.

## Report

`num_tiles`, `num_leaves`, `num_levels`; `num_triangles` of the source, `num_tile_triangles` of all tiles together and `num_root_triangles` of the overview; `num_oversized`, the tiles above `max_triangles`; `num_bytes`; `root_error`, in source units; and `warnings`.

## Looking at it

- **The meshio++ viewer.** *File → Open 3D Tiles folder…* on the [hosted page](https://loumalouomega.github.io/meshioplusplus/viewer/) opens a directory on your machine; nothing is uploaded. A tileset on a web server opens with `…/viewer/?tileset=https://example.org/terrain_tiles/tileset.json`, if that server allows other origins (`Access-Control-Allow-Origin`).
- **CesiumJS.** `Cesium.Cesium3DTileset.fromUrl("terrain_tiles/tileset.json")` from any static web server. The tileset has no place on the globe: set its `modelMatrix`, or look at it with the globe off.
- **`3d-tiles-validator`.** CI runs it on a surface of 10⁶ triangles and accepts neither errors nor warnings.

## Limits

- The mesh to be tiled has to fit in memory; only viewing streams.
- No textures, colours or implicit tiling.
- Positions are 32-bit relative to one centre: one part in 1.7·10⁷ of the half extent, or 0.3 mm on 10 km.
- There is no pipeline step, because the result is a directory and not a mesh.

## In the other languages

C `mio_tile`, C++ `meshioplusplus::tile` and `tile_files`, Fortran `mio_tile`, Julia `tile`, R `mio_tile`, Octave `mio.tile`, Rust `ops::tile`, the native CLI's `tile` verb and the [MCP](./mcp.md) tool `tile` write the same directory. WebAssembly's `tile(mesh, options)` has no directory to write to and returns the files with the report, `{ files: [{ path, bytes }], numTiles, … }`, instead.
