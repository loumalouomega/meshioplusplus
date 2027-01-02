# Ansys Fluent mesh (`.msh`)

The ANSYS Fluent `.msh` mesh format, also written by TGrid, GAMBIT and ANSYS Meshing: parenthesis-nested "Scheme-like" sections, in ASCII, binary, or a mix of both within one file.

| | |
|---|---|
| **Format name** | `ansys` |
| **Extensions** | `.msh`, `.cas` (a legacy Fluent case; [`fluent_h5`](./fluent_h5.md) reads the HDF5 `.cas.h5`) |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("mesh.msh", file_format="ansys")
meshioplusplus.ansys.write("out.msh", mesh, binary=True)
```

- **`binary`** — write binary (`True`) or ASCII section bodies.

## Cases and data files

A legacy Fluent case (`.cas`) is the `.msh` grammar with the solver's sections added; it is read as a `.msh` is, every section that is not mesh skipped (roadmap 2.4.1). Each zone's type from sections 39 and 45 (`fluid`, `wall`, `interior`, `velocity-inlet`, ...) is `field_data["fluent:zone_type:<name>"]` (bytes), beside the zone's cell region.

```python
import meshioplusplus

case = meshioplusplus.read("run.cas")                              # run.dat beside it too
case = meshioplusplus.read("run.cas.gz")                           # and run.dat.gz
case = meshioplusplus.ansys.read("run.cas", data="run-0200.dat")
mesh = meshioplusplus.ansys.read("run.cas", sibling_data=False)    # the mesh alone
```

The data file's sections `300` (ASCII), `2300` (float32) and `3300` (float64), `(sub-section zone size n-time n-phase first last)` with decimal integers, become cell data: a cell zone's values on its cells, by cell id, and a face zone's values on its boundary faces, by face id; every other cell is NaN, and interior faces, which the reader does not keep, drop their values. A section of several values per entry gives components. The variable is named after its sub-section id, with Fluent's own names (`xfile.h`) in lower case: `1` `pressure`, `2` `momentum`, `3` `temperature`, `4` `enthalpy`, `5` `tke` and `6` `ted` (turbulent kinetic energy and its dissipation rate), `18` `mass_flux`, `19` `wall_shear`, `101` `density`, `102`/`103` `mu_lam`/`mu_turb`, `111`/`112`/`113` `x_velocity`/`y_velocity`/`z_velocity`, `150` `vof`, `200` to `249` `y_00` to `y_49` (species mass fractions), `700` to `749` `uds_00` to `uds_49` (user scalars), and some 1500 more; an id not in the table is `fluent:<id>`. Before v24.0.0 `2` to `5` were named `x_velocity`, `y_velocity`, `z_velocity` and `temperature`, which they are not, and no `.dat` file Fluent wrote in binary could be read. The C++ option is `AnsysReadOptions::mData` / `mSiblingData`. HDF5 cases (`.cas.h5`, CFF) are not read.

## File structure

Every section is `(<index> ...)`; the file is read as bytes, since ASCII and binary sections may be mixed in one file. The index may be a bare decimal (ASCII payload) or prefixed `20`/`30` (binary payload: `20xx` = float32/int32, `30xx` = float64/int64). Every integer in a header or an ASCII body is **hexadecimal**.

- `(0 ...)` comment, `(1 "...")` header: skipped (brackets inside quotes are ignored). `(2 <dim>)` gives the dimension (2 or 3).
- **Nodes** — `(<pfx>10 (zone-id first last type ND) (...))`. The zones may come in any order (TGrid lists them out of order); each is placed by its id range, and ids are rebased so the smallest `first` becomes point 0.
- **Faces** — `(<pfx>13 (zone-id first last bc-type face-type) (...))`. A row is `n0 .. nk c0 c1`: the face's nodes and the two cells it separates, `0` meaning none. Face types 2, 3 and 4 have that many nodes; in a mixed (`0`) or polygonal (`5`) zone each row leads with its node count, in ASCII and binary alike.
- **Cells** — `(<pfx>12 (zone-id first last zone-type element-type))`. A Fluent cell zone normally only declares a range of cell ids (a mixed zone may add the list of each cell's type); `zone-type 0` is a dead zone.
- `(39 (id type name) ...)` and `(45 (id type name) ...)` name the zones; their id is **decimal**, unlike every other header.
- A section is a declaration when no body follows its header, including a binary one closed by `End of Binary Section NNNN)`. Unknown sections are skipped; an unknown binary one up to its `End of Binary Section` marker.

### Cells from faces

The cells are rebuilt from their faces. The right-hand normal of `n0 .. nk` points into `c0` (in 2-D, walking `n0 → n1` leaves `c0` on the left), so each face is outward for `c1` and reversed for `c0`. Each cell's outward faces, taken in file order, go through the kernel the OpenFOAM reader also uses (`formats/face_cells_common.hpp`, `_face_cells.py`): four triangles make a `tetra`, a quad and four triangles a `pyramid`, two triangles and three quads a `wedge`, six quads a `hexahedron`, all in meshio++'s node order with a positive volume (the orientation is checked geometrically). Anything else is a `polyhedron<N>` of its outward faces. In 2-D a cell's edges are chained into one counter-clockwise ring: a `triangle`, a `quad` or a `polygon<N>`. A declared cell that no face names is skipped with a warning.

Boundary faces are kept as surface cells (`triangle`, `quad`, `polygon<N>`, or `line` in 2-D), wound outward from the domain. Faces of an `interior` zone (bc-type 2) with a cell on both sides are dropped; an interior-zone face with one side empty is kept (FEconv writes every face into one interior zone).

### Legacy layout

A cell section whose element type has a fixed node count **and** a body is meshio's own layout: the body is the connectivity, `npc` hexadecimal ids per cell. Such a file reads as it always did, cells only, with no zone data or regions. Fluent itself never writes it and cannot read it; meshio++ wrote it before v16.10.0.

## Writing

Since v16.10.0 the writer emits Fluent's own face-based layout, which Fluent, `vtkFLUENTReader` and this reader read (**breaking**: it wrote the legacy layout above before):

```
(1 "meshio++ VERSION")  (2 DIM)
(10 (0 1 N_NODES 0 DIM))  (13 (0 1 N_FACES 0))  (12 (0 1 N_CELLS 0))
(10|3010 (NODE_ZONE 1 N_NODES 1 DIM)( coordinates ))
(12 (ZONE FIRST LAST 1 ELEMENT_TYPE))                      -- one per cell zone
(13|2013 (ZONE FIRST LAST BC_TYPE FACE_TYPE)( faces ))     -- interior, then walls
(45 (ZONE fluid|interior|wall NAME)())
```

- **Cells** are the blocks of the mesh's highest dimension, 3 or 2. A 2-D mesh is written with 2-D points, so it must lie in the z = 0 plane (a `WriteError` otherwise: Fluent has no 3-D surface meshes). Each lower-dimensional block may name boundary zones (below); blocks of other dimensions are dropped with a warning. Quadratic cells are written by their corners, with a warning.
- **Cell zones** come from `cell_data["ansys:zone"]` (the reader's), else one zone per block. Cells are numbered zone by zone. A zone of one cell type gets its element-type code; a zone of mixed types gets code 0 and the list of each cell's type; polyhedra (3-D) and polygons (2-D) are code 7.
- **Faces.** Every face is written once, with its nodes and the cells `c0 c1` on either side (0 for none). The 3-D faces come from the shared face builder (`detail/face_mesh.hpp`) that the OpenFOAM and CGNS writers use, ordered so their right-hand normal points into `c0`; 2-D faces are the cell edges with `c0` on the left of `n0 → n1`. These are the conventions of files written by ANSYS Meshing and GAMBIT. Face types are 2, 3 and 4 by node count, 0 (mixed) with a leading count, or 5 (polygonal) for a polyhedron's faces.
- **Face zones.** The faces between two cells are one `interior` zone (bc-type 2). A boundary face is in the `wall` zone (bc-type 3) of the lower-dimensional block, or `ansys:zone` value, of the facet cell that matches it by its nodes. The boundary faces no facet cell matches are one default wall. A facet cell on no boundary face is dropped with a warning.
- **Ids and names.** `ansys:zone` values are kept as zone ids; every other zone (the interior, the default wall, the node zone, blocks without `ansys:zone`) gets the next free id. A zone's `(45 ...)` name is the region the reader would have made for it (same tag and dimension), else a `cell` region with exactly its cells, else `<type>_<id>`; blanks and parentheses become `_`. So a Fluent mesh read and written back keeps its zones, ids and names.
- **Binary** (`binary=True`) writes the node section as `3010` (float64) and the face sections as `2013` (int32) with the `End of Binary Section` framing Fluent writes; an id beyond 32 bits is a `WriteError`.
- **Zone types.** A boundary zone has the type `field_data["fluent:zone_type:<name>"]` gives it (as the reader sets it), when the type needs nothing but the faces: `wall`, `pressure-inlet`, `inlet-vent`, `intake-fan`, `pressure-outlet`, `exhaust-fan`, `outlet-vent`, `symmetry`, `pressure-far-field`, `velocity-inlet`, `mass-flow-inlet`, `interface`, `outflow` or `axis`. Any other is a `wall`. A cell zone is `solid` when its type says so, else `fluid`.
- **Data.** A `.msh` holds no data arrays, and they are dropped with a provenance note. A `.cas` gets its cell data in the `.dat` beside it: one section (`300` in ASCII, `2300` for float32 and `3300` for float64 in binary) per variable and zone that has values. A data file numbers its variables, so only the names [above](#reading) and `fluent:<id>` are written; a warning lists the others, which [`fluent_h5`](./fluent_h5.md) can hold. Without cell data there is no data file, and an older one beside the case stays, with a warning.

## Cell types

Element-type codes of a `12` section:

| code | meshio++ type | nodes |
|---|---|---|
| 0 | mixed | — |
| 1 | `triangle` | 3 |
| 2 | `tetra` | 4 |
| 3 | `quad` | 4 |
| 4 | `hexahedron` | 8 |
| 5 | `pyramid` | 5 |
| 6 | `wedge` | 6 |
| 7 | polyhedron | — |

On read the type comes from the faces, not from this code. On write: `triangle:1, tetra:2, quad:3, hexahedron:4, pyramid:5, wedge:6`, polygons and polyhedra `7`, and `0` for a zone of mixed types.

## Data mapping

- `cell_data["ansys:zone"]` — the zone id of every cell, volume and boundary alike (face-based files only).
- Regions — one cell region per zone, named from its `(39 ...)`/`(45 ...)` declaration (`zone_<id>` when there is none), with the zone id as `tag` and the cells' dimension as `dim`. See [named regions](../regions.md).
- `field_data["fluent:zone_type:<name>"]` — the type of each zone (`fluid`, `wall`, `velocity-inlet`, ...) as bytes.
- No point data.

## Quirks & limitations

- Before v16.6.0 the reader returned the faces only, never a volume cell, and the C++ reader handed every file with face sections to Python. It now rebuilds the cells in both engines, which give identical meshes, zones and regions. **Interior faces are no longer returned** as `triangle`/`quad` blocks.
- **Refined meshes.** A face zone of type 31 holds faces that hanging-node adaption split and a cell zone of type 32 cells it split. Both are left out: the cells beside a split face take the smaller faces, so a hexahedron with one becomes a polyhedron.
- Out-of-order node zones, a missing blank in `(13(`, GAMBIT's boundary rows with `c0 = 0`, bodyless binary declarations and binary mixed face zones are all accepted; before v16.6.0 each of them failed.
- A leading node count is assumed for polygonal rows in a mixed face zone (the samples only have fixed-size rows there).
- Hanging-node trees (`(58 ...)`/`(59 ...)`), periodic shadows and cell-tree data are skipped.

## Notes

The native zone-name record parser uses `TextStream` over a bounded view, retaining classic-locale extraction. Writer bytes and zone naming are unchanged; see the [stream-batch evidence](../benchmarks.md#ensight-vtk-ansys-patran-and-tecplot-stream-batch), a small allocation cleanup rather than a bulk-read speedup.

- `tests/python/meshes/fluent_vtk/` holds `room.cas` and `room.dat`, a binary Fluent 6.1 case from VTK's test data (BSD-3-Clause). Both engines give the same sum of every variable on every zone as `vtkFLUENTReader`, which leaves out the two-component `body_forces`.
- `tests/python/meshes/ansys/cells3d.msh`, `tgrid2d.msh`, `gambit2d.msh` and `binary3d.msh`, generated by `tools/gen_feconv_quirk_fixtures.py`, hold cells known only through their faces: two tetrahedra sharing a face, a hexahedron, a wedge, a pyramid and a polyhedron; 2-D TGrid and GAMBIT variants; binary sections. Tests check positive volumes, outward boundary and polyhedron faces, zones, regions and C++/Python parity. The 29 Fluent meshes of FEconv's `examples/` (GPL, not committed) read identically in both engines, all cells positively oriented; `ansys_mesh.msh` gives the same 224 tetrahedra as its I-DEAS UNV twin (`tests/python/test_feconv_examples.py`, with `MESHIOPLUSPLUS_FECONV_DIR` set).
- The writer is tested by write-read round trips (cells, volumes, zones and names, ASCII and binary, 2-D and 3-D, mixed zones, polyhedra) and by C++/Python byte parity. Outside the repository, `vtkFLUENTReader` read every output with the original cell counts and volumes, including FEconv's real meshes (up to 97k tetrahedra) re-written through meshio++. Fluent itself was not available. `vtkFLUENTReader` also read the cases written from VTK's `room` and `mesh_3ddp` with every variable a `.dat` can hold.
- `.msh` is shared with [`gmsh`](./gmsh.md) and [`freefem`](./freefem.md); on auto-detection `ansys` is tried first. Pass `file_format` to disambiguate.
