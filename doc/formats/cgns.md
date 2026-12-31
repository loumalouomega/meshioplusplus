# CGNS (`.cgns`)

The [CGNS](https://cgns.github.io/) (CFD General Notation System) format: since v9.8.0, a genuine **CGNS/SIDS-compliant unstructured-mesh subset** stored in HDF5 (the real ADF-over-HDF5 mapping every CGNS tool uses), readable by cgnslib/ParaView/VTK. Before v9.8.0 this was a private, tetrahedra-only encoding whose writer emitted **only the first `tetra` block it found** — a mesh with any other cell type (including every surface/2-D mesh) wrote a file with empty `ElementRange`/`ElementConnectivity` groups, unreadable even by this library's own reader.

| | |
|---|---|
| **Format name** | `cgns` |
| **Extensions** | `.cgns` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | `h5py` (or a C++ build with HDF5) |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("mesh.cgns")
meshioplusplus.cgns.write("out.cgns", mesh, compression="gzip", compression_opts=4)
```

- **`compression`** / **`compression_opts`** — HDF5 gzip filter and level.

## File structure

**The `" data"` leading-space dataset name is not an ad hoc convention** — it is cgnslib's own ADF-over-HDF5 mapping (`#define D_DATA " data"` in `ADFH.c`); every node with a payload stores it in a child dataset by that exact name. This library's pre-v9.8.0 docs claimed otherwise; that was wrong.

```
/                                    # name="HDF5 MotherNode" label="Root Node of HDF5 File" type=MT
  " format"                          # int8[15] "IEEE_LITTLE_32\0"
  " hdf5version"                     # int8[33] "HDF5 Version x.y.z" zero-padded
  CGNSLibraryVersion/                # CGNSLibraryVersion_t, R4, " data"=float32[1]={3.1}
  Base/                              # CGNSBase_t, I4, " data"=int32[2]={CellDim, PhysDim}
    Zone1/                           # Zone_t, I4/I8, " data" shape (3,1)={NVertex, NCell, 0}
      ZoneType/                      # ZoneType_t, C1, " data"=int8[12] "Unstructured" (no NUL)
      GridCoordinates/               # GridCoordinates_t, MT
        CoordinateX/" data"          # DataArray_t, R4/R8, float[NVertex]
        CoordinateY/" data"
        CoordinateZ/" data"          # only when PhysDim == 3
      <CGNS type>_<n>/               # Elements_t, one section PER MESHIO++ CELL BLOCK
        " data"                      # int32[2] = {ElementType_t code, 0}
        ElementRange/" data"         # IndexRange_t, {first, last} 1-based inclusive
        ElementConnectivity/" data"  # DataArray_t, flat 1-based, ROW-major (element-major)
      FlowSolution/                  # FlowSolution_t, point_data (see "Data mapping")
      FlowSolutionCells/             # FlowSolution_t, cell_data
```

Every node carries CGNS's four standard attributes — `name`/`label`/`type` (fixed-length 33/33/3-byte NULTERM strings) and `flags` (a 1-element int32 array, not a scalar) — and the file and every group are created with HDF5 **link and attribute creation-order tracking**. This is load-bearing, not cosmetic: cgnslib's `has_child`/`has_data` (`ADFH.c`) iterate creation order with **no name-order fallback**, so a file written with the library's un-tracked defaults is structurally invisible to a real CGNS reader even though every node is individually well-formed. The Python writer sets this via h5py's `track_order=True` on `File(...)`/`create_group(...)`; the C++ writer sets `H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED` on the FCPL/GCPL directly.

Unlike MED, **sections of the same type are not consolidated** — every meshio++ cell block becomes its own `Elements_t` section, in mesh order, named `"<CGNS type>_<n>"` with `n` a 1-based per-type counter (so `tri_quad_mesh`'s three blocks become `TRI_3_1`, `QUAD_4_1`, `TRI_3_2`, keeping block count and order exact on read).

`CellDim` is the max topological dimension over the mesh's cell blocks (or `PhysDim` for a point cloud); `PhysDim` is `clamp(max(PointDim(), CellDim), 1, 3)`. `NCell` in the Zone's `" data"` counts only cells at `CellDim` — boundary/lower-dimensional sections are not zone cells, per SIDS. A 2-D-points mesh (`PhysDim == 2`) writes only `CoordinateX`/`CoordinateY`; reading back honours however many of `CoordinateX/Y/Z` a file actually has (minimum 2), so point shape round-trips exactly rather than always coming back `(n, 3)`.

## Cell types

| meshio++ | CGNS | code | permutation |
|---|---|---|---|
| `vertex` | `NODE` | 2 | identity |
| `line` / `line3` | `BAR_2` / `BAR_3` | 3 / 4 | identity |
| `triangle` / `triangle6` | `TRI_3` / `TRI_6` | 5 / 6 | identity |
| `quad` / `quad8` / `quad9` | `QUAD_4` / `QUAD_8` / `QUAD_9` | 7 / 8 / 9 | identity |
| `tetra` / `tetra10` | `TETRA_4` / `TETRA_10` | 10 / 11 | identity |
| `pyramid` / `pyramid13` / `pyramid14` | `PYRA_5` / `PYRA_13` / `PYRA_14` | 12 / **21** / 13 | identity |
| `wedge` | `PENTA_6` | 14 | identity |
| `wedge15` | `PENTA_15` | 15 | `{0..8,12,13,14,9,10,11}` |
| `wedge18` | `PENTA_18` | 16 | `{0..8,12,13,14,9,10,11,15,16,17}` |
| `hexahedron` | `HEXA_8` | 17 | identity |
| `hexahedron20` | `HEXA_20` | 18 | `{0..11,16,17,18,19,12,13,14,15}` |
| `hexahedron27` | `HEXA_27` | 19 | `{0..11,16,17,18,19,12,13,14,15,24,22,21,23,20,25,26}` |

`PYRA_13`'s code (21) is non-monotonic — appended after `MIXED` (20) in the real CGNS `ElementType_t` enum, not a typo here.

Permutations are derived from the SIDS element-numbering-conventions edge/face tables, cross-checked against VTK's own CGNS translator tables (`vtkCGNSReaderInternal.cxx`) and, for the hexahedron/wedge families, against the real `vtkWedge`/`vtkTriQuadraticHexahedron` node-ordering source directly — not against meshio++'s own `detail/cell_faces.cpp`, which at the time carried a `hexahedron27` face-centre defect this work found (its 20/22/23 were a permuted 3-cycle of the real VTK table). That defect was **fixed in v9.9.0**, in lockstep with `cell_refine_quad_faces` and the `refine` templates plus their Python twins, so `cell_faces.cpp` is now on the same convention as this table. Two findings worth recording:

- **`wedge` is identity** — meshio++'s wedge node order (0,1,2 bottom triangle; 3,4,5 top triangle) already matches SIDS's `PENTA_6` face-for-face. Do **not** apply the `{0,2,1,3,5,4}` flip `vtk_common.hpp`'s `meshio_to_vtk_order("wedge")` uses for VTK/VTU interop — that permutation exists for a *different* target convention (`vtkWedge`) and is wrong for CGNS.
- **`hexahedron27`**'s mid-face order follows the real `vtkTriQuadraticHexahedron::Faces` table (`20=(0,4,7,3)`, `21=(1,2,6,5)`, `22=(0,1,5,4)`, `23=(3,7,6,2)`, `24`=bottom, `25`=top, `26`=body centre) mapped onto the SIDS face order `F1..F6 = (0,3,2,1)(0,1,5,4)(1,2,6,5)(2,3,7,6)(0,4,7,3)(4,5,6,7)`.

**Deliberately unsupported, by name, with a distinct error rather than a guessed ordering:** the cubic/quartic Lagrange families — `line4`/`BAR_4`, `triangle10`, `quad16`, `tetra20`, `hexahedron64`, and similar — have a CGNS `ElementType_t` code but their SIDS interior-node order is shown only in the (image-only) SIDS convention figures, with no text source to verify against; VTK's own translator tables for these target `VTK_LAGRANGE_*`, which is not the ordering meshio++'s same-named types use. Writing one raises `WriteError` naming the type ("its CGNS node ordering is not yet verified in meshio++; refusing to write a guessed ordering"); reading a section with one of these `ElementType_t` codes raises the equivalent `ReadError`. Also unsupported: any type with no CGNS `ElementType_t` at all. A `MIXED` section is read as one block per cell type it holds, in the order the types appear; its element numbers keep addressing the right cells for solutions and boundary conditions. (`polygon*`/`polyhedron*` **are** supported since v9.21.0 — see [Polyhedral cells](#polyhedral-cells-ngon_n-nface_n) below.)

## Data mapping

Since v9.9.0, `point_data` and `cell_data` round-trip through `FlowSolution_t` nodes; before that a CGNS export silently dropped every field.

| meshio++ | CGNS |
|---|---|
| `point_data` | `FlowSolution` (`FlowSolution_t`), `GridLocation` = `Vertex` |
| `cell_data` of the zone's cells | `FlowSolutionCells` (`FlowSolution_t`), `GridLocation` = `CellCenter` |
| `cell_data` of faces and of edges | `FaceData` and `EdgeData` (`ZoneSubRegion_t`), see [Data on faces and edges](#data-on-faces-and-edges) |
| `field_data` | `FieldData` (`UserDefinedData_t`), one `DataArray_t` per array in its own shape (`I4`/`I8`/`R4`/`R8`) |
| point and cell regions | `ZoneSubRegion_t`, see [Regions](#regions) |
| `field_data["meshio:length_unit"]` | the base's `DimensionalUnits` (`DimensionalUnits_t`, `C1` data of 5 × 32 characters: `Null`, the length unit, `Null`, `Null`, `Null`), see [length units](../formats.md#length-units) |

A length unit of 1, 0.01, 0.001, 0.3048 or 0.0254 metres is written as `Meter`, `Centimeter`, `Millimeter`, `Foot` or `Inch` and not again in `FieldData`; any other stays in `FieldData` with a warning. On read the base's `LengthUnits` is taken, a zone's own `DimensionalUnits` overrides it, and `Null` or `UserDefined` sets nothing.

Each array becomes one `DataArray_t` child, `R8`, with one value per vertex or per zone cell. On read, `GridLocation` is honoured (absent ⇒ `Vertex`, the SIDS default) and an array whose length disagrees with `NVertex`/`NCell` is a `ReadError` naming it.

### Data on faces and edges

A `FlowSolution_t` at `GridLocation` `FaceCenter` or `EdgeCenter` of an unstructured zone (both engines) holds one value per face or edge element: the elements its `PointList` or one-dimensional `PointRange` names, or else every element one dimension below the zone's (`EdgeCenter`: every line) in section order. Its arrays become `float64` `cell_data` on those boundary elements, `NaN` on every other row (a structured zone's `IFaceCenter`-style solutions, and values on the faces of polyhedra, are not cells of the mesh and are skipped with a warning). The `DataArray_t` children of a `BC_t`'s `BCDataSet_t/BCData_t` (`DirichletData`, `NeumannData`) are read the same way, on the dataset's own `PointList` and `GridLocation` when it has them and the BC's otherwise; a `Vertex` dataset becomes `point_data`. A BC array named like a solution array is read as `<name>@bc`. The face and edge blocks holding such data carry `cell_data["meshio:side_of"]`, each facet's owning `(global_cell, local_facet)` ([facet data](../mesh_data_model.md#facet-data)), so `cells_to_sides` turns the data into side regions and side variables. The fixture `tests/python/meshes/cgns/facet_data_cgnslib.cgns` was written by cgnslib 3.4. The arrays of any `ZoneSubRegion_t` are read the same way, over the elements or points it lists; an array whose name a solution already has is read as `<name>@<subregion>`.

On write, the `cell_data` rows of blocks one dimension below the zone's go to a `ZoneSubRegion_t` named `FaceData` (`GridLocation` `FaceCenter`), and those of lines in a volume to `EdgeData` (`EdgeCenter`), each with the `PointList` of its elements, and both engines read them back into the same arrays. A `FlowSolution_t` at `FaceCenter` is what one would expect there, but cgnslib refuses to open a file that has one ("Location not yet supported"), in every version up to 4.5.2, while a subregion of the faces is plain SIDS that `cgnscheck` accepts. For the same reason `BCDataSet_t` is read and not written: the values come back in `FaceData`. Values on `vertex` cells are not written.

### Regions

A point or cell [region](../regions.md) is a `ZoneSubRegion_t` node named after it (a name over 32 characters or with a `/`, or a repeat, is `Region<k>`). Its `GridLocation` is `Vertex` or `CellCenter`, its `PointList` the 1-based vertex numbers or element ids, and its value a `RegionCellDimension` SIDS accepts (1 to the zone's cell dimension): a cell region's own dimension when it is one, else that of its first cell; a point region's is the zone's. What CGNS has no place for sits in a `UserDefinedData_t` child named `meshio`: `RegionTag` (the tag), `RegionDim` (the region's own dimension, `-1` when unset) and, for a `Region<k>` node, `RegionName` (the real name). Files written by v20.2.0 and earlier held `RegionTag` and `RegionName` directly under the node, as region data arrays `cgnscheck` rejects for not holding one value per entry, and the dimension as its value; both readers still read them. Cell regions list the element ids of their cells, those of `NGON_n`/`NFACE_n` sections included. A side region is written as a boundary condition when it has a type, see below, and is otherwise left out with a warning. Field data and regions are read for a single-zone file, like the solutions.

**Boundary conditions** (`ZoneBC_t/BC_t`, any zone, both engines) are read as regions. The region is named after the BC's `FamilyName` when it has one (BCs sharing a family and kind merge), else after the BC, and the BC's type (`BCWall`, …) is kept as `field_data["cgns:bc_type:<region>"]`, the type's characters as `uint8`. BCs of several zones merge by name and are offset into the joined point and cell numbering. What the region holds depends on what the BC names, by a `PointList`, a `PointRange` or the older `ElementList`/`ElementRange`:

| The BC names | Region |
|---|---|
| vertices of an unstructured zone (`Vertex`, the default) | `point` |
| elements (`FaceCenter`, `EdgeCenter`, `CellCenter`) that are cells of the mesh, as a boundary's triangles are | `cell` |
| elements that are faces of polyhedra (an `NGON_n` section; compiled core only) | `side`: `(cell, local facet)` |
| a `PointRange` of a structured zone in one lattice plane, at `Vertex` or `IFaceCenter`, `JFaceCenter`, `KFaceCenter`, `FaceCenter` | `side`: the hexahedra's facets (a quad's edges in a plane zone) in that plane |
| any other range or list of a structured zone's vertices | `point` |
| a structured zone's cells (`CellCenter`) | `cell` |

A structured `PointRange` holds its two corners, `(i, j, k)` each, from which either may be the larger; indices the zone does not have are refused. Until v24.0.0 the two corners were read the wrong way round, so most structured boundary conditions and interfaces were lost or the file was refused, and those that were read were point regions.

On write (both engines), a region with a `field_data["cgns:bc_type:<region>"]` entry goes back as a `BC_t` under the zone's `ZoneBC`, with the type as its value, and the type entry is not repeated in the `FieldData` node:

- a point region is a `PointList` at `Vertex`;
- a cell region is a `PointList` of elements at `FaceCenter` (`EdgeCenter` in a 2-D zone) when its cells are one dimension below the zone's, `EdgeCenter` for lines in a 3-D zone and `CellCenter` otherwise;
- a side region of polyhedra lists the faces' own elements at `FaceCenter`, exactly; the facets of hexahedra and other fixed-size cells are elements of no section, so there the BC lists the facets' points at `Vertex`, with a warning, and reads back as a point region. `sides_to_cells` turns the facets into boundary cells first, which keeps them.

A second BC of the same name gets the name with a suffix and the original as its `FamilyName`. `cgnscheck` (CGNS 4.5.2) checks such files without an error. A BC read through a base-level family is written under the family's name, without a `FamilyName`, except a `FamilySpecified` BC, which SIDS requires to name its family: it gets the bare `FamilyName` of its region and a `Family_t` of that name under the base.

**Families** (roadmap 8.5, both engines). The base's `Family_t` nodes are read as a tree: a `Family_t` child of a `Family_t` (the family trees of CPEX 0043) is the family `<parent>/<child>`. A BC's `FamilyName` names its region by that `/` path ([nested groups](../regions.md#nested-groups)): a path (`/Base/Boundaries/Walls` or `Boundaries/Walls`) as written, a bare name that is a base-level family as it is (so files without family trees read as before), and a bare name that is the leaf of exactly one nested family as that family's path (an ambiguous leaf keeps its name). A zone with a `FamilyName` is a cell region over the zone's cells, under the family's path. A family no region is in, nor below, is an empty node of the region tree, `field_data["meshio:tree"]`. On write, a BC region named by a path gets the path's last segment as its node name and a `FamilyName` `/Base/<path>` (a base-level family is named bare, the form every reader resolves), and each family path, and each `meshio:tree` entry, becomes `Family_t` nodes under the base, nested along the path; `meshio:tree` is not written to `FieldData`. `cgnscheck` (3.4 and 4.5.2 alike) looks a `FamilyName` up by bare name, so it warns that such a path is not found, and that a BC naming a family is not `FamilySpecified`; neither is an error. The fixture `tests/python/meshes/cgns/families_cgnslib.cgns` was written by cgnslib 3.4.

**Multi-component arrays are split, because CGNS has no component concept.** There is no `NumberOfComponents` anywhere in the SIDS — one `DataArray_t` is one scalar. A k-component meshio++ array is therefore written as k sibling nodes named `<name>_0 .. <name>_{k-1}` and re-joined on read from a *contiguous* `0..k-1` run. This is a documented meshio++ convention, not something SIDS specifies (the same class of deliberate extension as `zstd` for VTU). Anything that is not a contiguous run — a lone `foo_7`, a gap — stays a scalar under its own literal name, since guessing would invent components.

```
Zone1/
  FlowSolution/            FlowSolution_t, MT
    GridLocation/" data"   int8[6]  "Vertex"        (no trailing NUL)
    temperature/" data"    R8, float64[NVertex]     (scalar: its own name)
    velocity_0/" data"     R8, float64[NVertex]     (k=3: split into three)
    velocity_1/" data"
    velocity_2/" data"
  FlowSolutionCells/       FlowSolution_t, MT
    GridLocation/" data"   int8[10] "CellCenter"
    material/" data"       R8, float64[NCell]
```

**`cell_data` belongs to the zone's own cells.** SIDS counts only the elements at `CellDim` as a zone's cells, so a `CellCenter` array has one row for each tetrahedron of a volume zone and none for its boundary triangles, in element-number order. On read the rows go to the blocks of that dimension and the others get `NaN`; an `NGON_n`/`NFACE_n` section split into one block per node count keeps each cell's own value. On write the lower-dimensional blocks' values go to [`FaceData` and `EdgeData`](#data-on-faces-and-edges). Until v24.0.0 a mesh of several dimensions, or one with polyhedra, lost all its `cell_data` on write, a conforming file of tetrahedra, boundary triangles and `CellCenter` data was refused, and the values of an `NFACE_n` section with several cell shapes in mixed order went to the wrong cells.

**`FlowSolution_t` of several zones** is concatenated in zone order (points, and cells per block), a zone without an array filling its share with `NaN` — the `merge` operation's `Fill` policy — by both engines. A solution padded with **rind planes** (`Rind_t`, a `(lo, hi)` pair per index direction) has them stripped before it is matched against the zone's size.

## Transient files: selecting a time step

A CGNS file records time series through two optional SIDS nodes: `BaseIterativeData_t` (found by `label`, not by its own name — cgnslib itself writes it as `TimeIterValues` by convention) gives `NumberOfSteps` and a `TimeValues` array; `ZoneIterativeData_t` under the zone gives `FlowSolutionPointers`, one `FlowSolution_t` name per step. Since v11.3.0 (roadmap §1 tier B1) `ReadOptions::mTimeStep` (0-based, negative counts from the end — the `ResolveTimeStep` contract, see [selective reads](../selective_read.md#reading-one-time-step)) resolves against `NumberOfSteps` and reads **only** the one `FlowSolution_t` the resolved step's `FlowSolutionPointers` entry names, instead of every `FlowSolution_t` in the zone.

**Without iterative data**, behaviour is unchanged from before: every `FlowSolution_t` is read. The one change is that an array name written by more than one `FlowSolution_t` now `log::warn`s naming both instead of silently letting whichever one HDF5 happens to iterate last win — a pre-existing footgun this closes without changing the (still "last one wins") outcome.

`read_cgns_metadata` is the native (no full read) counterpart: `Zone_t`'s own `" data"` payload (`[NVertex, NCell, NBoundVertex]`) gives point/cell counts with no `GridCoordinates`/`Elements_t` decode, `Elements_t`'s `ElementRange` alone gives each block's type and count (never `ElementConnectivity`; a face-based `NGON_n`/`NFACE_n` section reports a single ragged `polygon`/`polyhedron` entry rather than the full reader's precise per-node-count grouping, which needs the face data this path does not read), and `BaseIterativeData_t/TimeValues` fills `mTimeValues`.

## Structured zones, interfaces and bases

A `Structured` zone (`ZoneType` `Structured`, its `Zone_t` value the vertex, cell and boundary-vertex sizes, `GridCoordinates` of shape `(nk, nj, ni)`) is expanded, by both engines, to its lattice: the points with `i` fastest and the hexahedra (quads or lines when a direction has one point) of the shared lattice cells, with `Vertex` and `CellCenter` solutions mapped on them. The lattice's size stays in `field_data["meshio:structured:<block>"]`; a mesh is written back as one unstructured zone.

`ZoneGridConnectivity_t/GridConnectivity1to1_t` nodes become point regions `cgns:interface:<name>` (a structured `PointRange` expanded to its lattice points), with the donor zone's name in `field_data["cgns:interface_donor:<name>"]` (`uint8`), so the two sides of an interface can be paired. Zones that match point to point there hold the shared points twice: `clean(mesh, weld=True)` merges them. Interfaces are not written back, because the written file has one zone, in which the two sides are two sets of its own points; the point regions are written as ordinary regions. Abutting and overset interfaces are not read.

The coordinates are those of the node named `GridCoordinates`, of the one `GridCoordinatesPointers` names for the time step, or else of the first `GridCoordinates_t`; [rind planes](#data-mapping) around them are left out.

A multi-base file reads its first base with a warning. `piece` selects another by its position, as it does [a partition of other formats](../selective_read.md): `read(path, piece=1)`, `--piece=1` in both CLIs, and the same option of every binding; `-1` is the last. In Python, `cgns.read` (and in C++ `read_cgns_base`) also takes `base=`, a name or a position. Reading every base into one mesh is not offered: bases may differ in dimension.

## Writing a series

`meshioplusplus.cgns.SeriesWriter` (C++: `CgnsSeriesWriter`, and `write_sequence` / `sequence_to_timeseries`) writes the mesh with the first step and one further `FlowSolution_t` per later step (`FlowSolution_1`, …, copied from a file the step is written to), and, when it closes, a `BaseIterativeData_t` (`TimeIterValues`, holding the step count and `TimeValues`) and a `ZoneIterativeData_t` (`FlowSolutionPointers`, one 32-character name per step) — the layout `read(..., time_step=k)` resolves a step through. A step is one `FlowSolution_t`, so it carries point data or cell data, not both; every step must have the first step's points and cell blocks, and a file with no point or cell data in a step is refused. Both engines write the same layout.

## Polyhedral cells (`NGON_n` / `NFACE_n`)

Since v9.21.0 meshio++ reads and writes CGNS's face-based sections itself, in the native HDF5 build (the default wherever HDF5 is found, and the WASM artifact), so polyhedral CGNS works there. The Linux and macOS wheels on PyPI carry the native HDF5 build since v18.0.0. The Windows wheels do not: they use the Python reference reader and writer, which cannot handle these sections, so polyhedral CGNS is unavailable there. A `polyhedron<N>` block becomes an `NGON_n` face list plus an `NFACE_n` cell list of **signed** face element ids (the sign meaning "traverse this face reversed"); a jagged `polygon<N>` block is itself a face list, so it becomes an `NGON_n` on its own.

Five rules are worth knowing:

- **`NGON_n` is written before the `NFACE_n` sections that reference it**, and its faces are deduplicated across the *polyhedral* blocks only. A mesh mixing hexahedra with polyhedra keeps ordinary `HEXA_8` sections for the former — putting their faces in the pool would leave `NGON_n` elements that no cell references.
- **On read, an `NGON_n` becomes `polygon<N>` cells only when no `NFACE_n` references it.** Otherwise it is the shared face pool, not a set of cells, and emitting it as cells would duplicate every polyhedron's geometry.
- **Values on the faces of polyhedra are not read.** Those faces are not cells of the mesh, so a `FaceCenter` solution over them is skipped with a warning.
- **Both layouts are read, the CGNS ≥ 4.0 one is written.** Since 4.0 `ElementStartOffset` sits beside `ElementConnectivity`; a CGNS 3.x file prefixes each row with its own length instead. A file meshio++ writes with a face-based section declares `CGNSLibraryVersion` 4.0, because below that cgnslib itself reads `NGON_n` the 3.x way.
- **Cells given by their faces' parents are read.** A zone with `NGON_n` sections and no `NFACE_n` describes its cells by `ParentElements` (or the older `ParentData`): the two cells of each face. The polyhedra are put together from those, the second parent traversing the face reversed.

::: warning No pure-Python path
The h5py twin deliberately does not implement this; it raises naming the compiled core. The writer deduplicates faces and repairs each cell's winding, and that repair is a discrete branch on the sign of an enclosed volume — two implementations of such a branch can land on opposite sides for a near-degenerate cell and then diverge macroscopically, the same reasoning that keeps `smooth`'s inversion guard out of its numpy fallback. `_core` ships in every wheel, so this is not a practical restriction.
:::

## ADF files: the optional cgnslib backend {#the-optional-cgnslib-backend}

`.cgns` has two on-disk containers with one tree of nodes, HDF5 and the older ADF, and much of the real-world corpus is ADF. meshio++ reads and writes HDF5 itself. For an ADF file it needs the **official CGNS library**, behind `-DMESHIOPLUSPLUS_WITH_CGNSLIB=ON`: cgnslib's low-level layer copies the file, node by node, into a temporary HDF5 file, as its `cgnsconvert -h` does, and the reader described on this page reads the copy. An ADF file therefore gives exactly what its HDF5 conversion gives: boundary conditions, families, structured zones, `MIXED` and face-based sections. The copy needs about the file's size of free space in the temporary directory while it is read.

The Linux and macOS wheels include cgnslib, and so does the WebAssembly artifact; the Windows wheels do not. In a source build it is **OFF by default and bring-your-own** (`CGNS_ROOT`), never vendored and never downloaded, the policy [KaHIP](/partition) follows. Without it an ADF file is refused by an error that says so and names the flag. `_core.__has_cgnslib__` (Python) and `cgns_has_cgnslib()` (C++) report whether a build has it. The Python reference reader is h5py-based and cannot read ADF either, so `meshioplusplus.cgns.read` reports the core's error for such a file rather than h5py's.

Until v24.0.0 the library's mid-level interface was a second reader (`read_cgns_mll`), which took whatever the HDF5 reader refused. It mapped no boundary condition, family, region or structured zone, so ADF files lost them.

### Getting cgnslib

It is plain C with a CMake build and works on every platform meshio++ targets, Windows/MSVC included — there is nothing Unix-specific about it.

| | |
| --- | --- |
| vcpkg | the `cgnslib` feature of this port, which depends on upstream's `cgns` port — the usual route on Windows |
| Conan | the `with_cgnslib` option. cgnslib is **not** on ConanCenter, so this only flips the CMake flag; supply an install and set `CGNS_ROOT` (the same status KaHIP has) |
| Debian / Ubuntu | `libcgns-dev` is CGNS 3.4 on Ubuntu 24.04, older than the 4.x this backend is built and tested against; build 4.x from source there |
| conda-forge | `cgns` — note the package omits the `libz.so` dev symlink its own exported CMake target names, and its cgnslib is linked against conda's HDF5, so take **both** from the same prefix |
| From source | `cmake -DCGNS_ENABLE_HDF5=ON`; point meshio++ at it with `CGNS_ROOT` or `CGNS_DIR`. Built against a system HDF5 that has no CMake config (Ubuntu's), cgnslib's exported targets name it `hdf5-shared` or `hdf5-static` without declaring it; meshio++'s configure stands those names in for the HDF5 it found |

CI's `cgnslib` job builds CGNS 4.5.2 from its pinned tag (`build/deps-pins.sh`) against Ubuntu's HDF5 and runs every C++ CGNS test with the library live: files written through cgnslib's own interface, `CgnsMll.LengthUnitsAgreeWithCgnslib` (both [length unit](/formats#length-units) directions against `cg_units_write` and `cg_units_read`) and an ADF file against its HDF5 twin.

meshio++'s own Windows CI leg builds every native path off and exercises the Python fallbacks, so no optional C++ dependency is tested there — that is a CI policy of this repository, not a limitation of cgnslib.

## Quirks & limitations

- **Backward compatible with the pre-v9.8.0 layout.** The reader's spec/legacy discriminator is *structural*: a root child group whose `label` attribute is `"CGNSBase_t"` selects the new path; its absence falls back to a near-verbatim copy of the old reader (same messages, same `tetra`-only, `Base`/`Zone1`/`GridElements` layout) — the old writer emitted no node attributes at all, so the absence is unambiguous. This also covers files written by upstream `meshio`, whose CGNS writer uses the same historical layout. Nothing writes the legacy layout anymore.
- Indices are 1-based in the file; `-1`/`+1` conversions are applied on read/write. Integer width is `I4` when the source connectivity is 32-bit and the point count fits `int32`, else `I8`.
- Multiple zones under one base are concatenated in zone-name order (points offset, blocks stay per-zone-per-section; a zone with fewer coordinates than another is padded with zeros); a zone whose `ZoneType` is neither `Unstructured` nor `Structured` raises `ReadError` rather than being silently dropped; more than one `CGNSBase_t` node reads the first and `log::warn`s about the rest.
- `CGNSLibraryVersion` is written as `3.1` — a judgement call, not a spec requirement: cgnslib rejects a file whose declared version exceeds the reading library's, so writing a low, self-consistent number (3.1 is when HDF5 became CGNS's default storage and `" hdf5version"` replaced the older `" version"` root dataset) is the compatible direction.
- `" hdf5version"` records the **linked** HDF5 library's own version string (`H5get_libversion`) — this is why a byte-for-byte comparison between the C++ and h5py writers' output must exclude that one dataset (they routinely link different HDF5 builds); every other node is asserted byte-identical.
- This remains a subset of full CGNS/SIDS: of the units only the base length unit and the per-array SIDS units of the solution arrays are kept, structured zones and 1-to-1 interfaces are read but written back as one unstructured zone, and there is no abutting/overset connectivity. What SIDS-compliance buys is that what this format *does* write is genuinely readable by other tools, not that the format is feature-complete.

## Units of the solution arrays {#field-units}

A point or cell array with a declared `meshio:unit:<array>` ([units](/units)) is written with the SIDS children of its `DataArray_t` (each component's): `DataClass` `Dimensional`, its own SI `DimensionalUnits` (Kilogram, Meter, Second, Kelvin, Radian), `DimensionalExponents` (mass, length, time, temperature, angle), `AdditionalExponents` (current, substance, luminous intensity) when any is nonzero, and `DataConversion` (`ConversionScale`, offset 0) when the scale is not 1; the unit then stays out of `FieldData`. A read turns those nodes back into `meshio:unit:<array>`, whatever named units the array's `DimensionalUnits` use (Gram, Slug, PoundMass, Centimeter, Millimeter, Foot, Inch, Rankine, Degree), unless `FieldData` already has the entry; a nonzero `ConversionOffset` (Celsius, Fahrenheit) has no `meshio:unit` and is skipped. The core and the Python twin both do this.

## Notes

- Read/written through the C++ core when built with `MESHIO_WITH_HDF5`, otherwise through `h5py` — the Python module is a **structural twin** of the C++ writer (same node tree, same attribute encoding, same type/permutation table), not merely another implementation of the same idea; the two are compared byte-for-byte (except `" hdf5version"`) in `tests/python/test_cgns.py::test_structural_parity_with_cpp`.
- **External validation.** Five layers, four of them added in v9.9.0 (the v9.8.0 rewrite had only the first two, which prove self-consistency and nothing more):
  1. **Internal round-trip**: write→read reproduces the input across every supported type, multi-block, 2-D points and field data.
  2. **Cross-writer parity**: the C++ and Python writers are compared byte-for-byte (excluding `" hdf5version"`, which records the *linked* HDF5 version and legitimately differs).
  3. **Geometric ordering oracle** (`tests/cpp/test_cgns.cpp`'s `CgnsOrdering` suite): builds a reference element with nodes at their true SIDS-defined positions — computed independently of the permutation tables — and asserts the raw written bytes place each node where SIDS says it belongs, plus a pure-computation check that every table entry is a genuine involution. This is what catches a wrong permutation; a round trip through only our own reader and writer cannot, since a self-inverse permutation makes `read(write(m)) == m` even when the table is wrong.
  4. **Real cgnslib**: a reference `.cgns` written end to end by **cgnslib 4.5.2** is committed under [`tests/python/meshes/cgns/`](../../tests/python/meshes/cgns/README.md) (Git LFS) and read unconditionally by both readers; and `test_cgnscheck_accepts_our_output` runs cgnslib's own conformance checker over what we write for every supported type. `cgnscheck` reports **zero errors**. It does report style *warnings* — no `Family_t` on the zone, no `DataClass_t` on the arrays, and "not a CGNS data-name identifier" for any field whose name is not one of SIDS's standard names (`Density`, `VelocityX`, …) — which are recommendations, not conformance failures; meshio++ preserves the caller's own field names rather than renaming them to fit SIDS's vocabulary.
  5. **Files of other programs**: [`tests/python/meshes/cgns_vtk/`](../../tests/python/meshes/cgns_vtk/README.md) holds five files of VTK's test data (structured zones with boundary conditions, `MIXED` sections in an ADF container, `NGON_n` with `ParentElements`), whose facet counts `tests/python/test_cgns_corpus.py` compares with VTK's own CGNS reader. The example files of <https://cgns.org> (`yf17`, `bump`, `delta`, `dlr-f6`, `multi` and sixteen others, most of them ADF) were read by both engines with the same result in December 2026; they state no licence, so they are not in the repository.

`cgnscheck` is on conda-forge only, so those tests skip where the binary is absent; CI's `mdal-cgnscheck` job installs it and runs them. The committed fixtures need nothing external and always run. For polyhedra, `tests/python/test_cgns.py` also reads a file ParaView 6.2.1 wrote, and computes each written cell's volume from its signed `NFACE_n` faces: positive for every cell, with a shared face used once with each sign. What still cannot be verified anywhere: that ParaView actually *renders* the output, and a semantically-plausible-but-wrong ordering for a type no geometric test covers.
