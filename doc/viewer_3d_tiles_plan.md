# Streaming large surfaces: design

How meshio++ writes a surface as [OGC 3D Tiles](https://docs.ogc.org/cs/22-025r4/22-025r4.html) and how the browser viewer streams it, and why this way: the design behind [`tile`](./tile.md) and the viewer's [3D Tiles mode](./viewer.md#large-surfaces-3d-tiles). [What was measured](#what-was-measured) gives the numbers.

## The problem

The [browser viewer](./viewer.md) reads a file whole, extracts its surface and hands every triangle to the GPU. That is right up to a few million triangles. A terrain scan or the skin of an aircraft has ten to a hundred times more, and then the page takes long to show anything, or runs out of memory first. Most of those triangles are smaller than a pixel in an overview and out of sight in a close-up, so what a view needs is bounded by the screen, not by the mesh.

3D Tiles 1.1 is the standard for that: a tree of tiles in a `tileset.json`, each with a bounding volume, a binary glTF file and a *geometric error*, the distance by which the tile is wrong. A viewer walks the tree, and goes below a tile only while its error would be visible. The same directory opens in CesiumJS and other viewers.

## Partition

| Decision | Choice | Why |
|---|---|---|
| Tree | An octree over the triangles' centroids, split while a node holds more than 65,536 triangles. Empty octants are left out, and a chain of nodes with one child each becomes one node | The order of the leaves is a sort by a 63-bit Morton code, the same on every backend. Halving in all three axes keeps boxes compact, which the distance test needs |
| A triangle on a border | It goes whole to the octant of its centroid. Boxes of neighbours overlap a little | Cutting triangles would add vertices the source does not have, and would interpolate its data |
| `tileset.json` | Explicit: every tile is listed | 5·10⁷ triangles make a few thousand tiles. Implicit tiling saves the listing at the cost of subtree files, which fewer viewers read |
| Index width | 65,536 triangles of a closed surface have about 33,000 vertices, so indices take 16 bits | Half the index memory in the file and on the GPU |

## Parents

A parent is its children merged, welded and [decimated](./decimate.md) to a quarter of their triangles, at most the cap. A quarter is what a surface loses when the distance between samples doubles, so the levels are about as many as the octree has and the whole pyramid holds a third more triangles than the source.

Working from the children, never from the source, is what keeps the cost linear and the memory local. The levels are done from the bottom up, and the tiles of one level in parallel.

The decimation keeps creases sharper than `feature_angle`. A dense mechanical part can have so many that the target is out of reach; the tile is then decimated again without them. If it still misses the target, the tile is kept as it is and counted (`num_oversized`). The usual cause is a surface whose triangles share no vertices, as an STL file's do: every edge is a border and nothing can collapse. The warning says so and names [`clean`](./clean.md).

## No cracks

Two neighbouring tiles on screen are often from different levels. If the border between them is simplified differently on the two sides, the background shows through. The usual remedies are skirts, walls hung from the borders, which look wrong from the side and are wrong in a section; or borders that never move.

Borders that never move are what `tile` does, with one refinement. A vertex is locked in a tile **if a triangle outside that tile uses it**, not if it lies on the border of some smaller tile. So a border between two leaves is free to be simplified in their common parent, where it is interior, and locked in every tile below. The rule needs one number per vertex: the lowest common ancestor of the leaves that use it.

Unmoved is not enough: the two sides must also *store* the same position. A tile's positions are 32-bit floats relative to a centre. With one centre for each tile, the usual choice, the same vertex rounds differently in two tiles, and the border opens by a hair that shows as sparkling pixels. All tiles here share **one** centre, that of the whole surface, so a shared vertex has the same bits everywhere, and any mixture of levels meets exactly. The cost is precision: the position is good to one part in 1.7·10⁷ of the model's half extent, 0.3 mm on a 10 km terrain. That is below the noise of a scan and below a pixel of any view that shows more than a few metres.

The same holds for shading: the normal of a border vertex comes from all source triangles around it, so both sides shade it alike.

## Geometric error

`geometricError` must not be smaller than the true distance, or the viewer stops too early. It is built up the tree: 0 for a leaf, which is the source itself; for a parent, the largest error of its children plus the [Hausdorff distance](./hausdorff.md) between the parent and its merged children. By the triangle inequality the sum bounds the distance to the source, and the source itself is never compared again. "Bounds" is up to the sampling of the distance, which takes the vertices and points on the faces, as `hausdorff_distance` does. The sum overestimates, by up to a factor of the number of levels, and a viewer then refines somewhat early.

A flat plate has an error of 0 with two triangles, and yet the field on it needs the full mesh. So a tile that carries data has an error of at least half its mean edge length.

## Data

A viewer that recolours must not fetch the tiles again, so every tile carries all fields, as numbers and not as colours.

- **Point data** becomes one vertex attribute per array, declared by a property attribute of `EXT_structural_metadata` with its full name, which an attribute name cannot hold (`velocity (m/s)`).
- **Cell data and regions** become rows of a property table, one per distinct combination of values, which `EXT_mesh_features` points into with an identifier per vertex. A vertex between two combinations is split. A material number splits few vertices. A float that differs in every triangle splits nearly all of them and triples the vertices; the page of the operation says so, and `arrays` leaves such a field out.
- **Ranges** over the whole mesh go into the statistics of `tileset.json`. A colour scale that followed the loaded tiles would change while they arrive.

After a collapse, point data is interpolated along the edge, and a triangle keeps its own cell data, both as `decimate` does.

## The viewer

The mode is four small modules under `src/viewer/src/tiles/`. Three of them (reading a tile, reading the tileset, choosing tiles) are pure functions with unit tests; the fourth owns the vtk.js actors. None needs WebAssembly, so an overview does not wait for it.

**Choosing tiles.** A tile's error on screen is its geometric error, times the height of the view in pixels, over the height of what the view shows at that distance. A tile above the allowed error is replaced by its children, but only when *all* those in view are loaded: until then the parent stays. Two rules keep this simple: children are only fetched once their parent is loaded, and the ancestors of what is on screen are never evicted. So there is always something to draw, and zooming out never waits. The price is that a jump into the depth loads the levels in between, which are few.

![Tiles chosen for a camera above a terrain at 16, 4 and 1 pixels of allowed error: the finer level spreads from the camera outwards](/images/tile_chosen.png)

**Memory.** Loaded tiles count with their JavaScript arrays and their GPU buffers. Above the budget, 256 MB, those least recently used go first. If the tiles a single view needs do not fit, the allowed error grows until they do.

**Pinholes.** Bits that agree in the files must also agree on the GPU. vtk.js moves the points of a small, large or distant buffer to around zero before the upload, each by its own offset, and a shared vertex then rounds differently in two tiles: a close view of the 2·10⁷-triangle surface showed 37 pixels of background. Tiles that are placed alike are therefore uploaded with the same offset, and a browser test checks that one frame draws them with one transform.

**Fields.** A tile's cell data becomes one value per vertex when it is coloured by. The vertices are split between combinations already, so each triangle is flat in it, and the vertices stay shared, which per-cell colouring in vtk.js would undo.

**Tools that need the whole surface** (operations, selection, groups, statistics, table, fitting, conversion) are off while a tileset is open. Colours, clipping, views, inspecting and measuring work on what is loaded.

## Left out

- **Building out of core.** The mesh to be tiled is in memory; only viewing streams. The peak is a few times the input.
- **Compression.** `EXT_meshopt_compression` would shrink the tiles by a half or more, and the viewer would need the decoder. It belongs with [compression in the release builds](./roadmap.md#format-reach).
- **A place on the globe.** The root transform scales and turns the surface; it does not put it at a longitude and latitude.
- **A pipeline step.** A pipeline hands a mesh from step to step, and the result here is a directory.

## What was measured

On a shared four-core container without a GPU: the browser is headless Chromium, which draws in software. The files are served from the same machine, so the times hold no network.

| | 10⁶ triangles | 2·10⁷ triangles (19,998,784) |
| --- | --- | --- |
| `meshioplusplus tile`, reading the PLY included | 3.3 to 4.0 s, 0.5 GB peak | 72 s, 2.75 GB peak |
| Output | 64 tiles in 3 levels, 31 MB | 1,333 tiles in 8 levels, 616 MB |
| `3d-tiles-validator` 0.6.1 | no errors or warnings | no errors or warnings |
| From opening the tileset to the overview, median of 7 | 129 ms | 151 ms |

- **Overview.** The target was 400 ms. The time counts from the moment the viewer opens the tileset. The page itself takes about 0.9 s before that in this container, whatever it then opens.
- **Memory.** The target was 512 MB while zooming to a leaf. JavaScript, as `measureUserAgentSpecificMemory` reports it, and the WebGL buffers together peaked at 304 MB with the standard detail. At one pixel of allowed error, which fills the budget, and zooming into the smallest leaves, they peaked at 429 MB.
- **Not measured.** A real GPU, a real network, and other viewers. The tilesets pass the validator, but nobody has looked at them in CesiumJS yet.
