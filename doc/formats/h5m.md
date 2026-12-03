# MOAB H5M (`.h5m`)

The [MOAB](https://www.mcs.anl.gov/~fathom/moab-docs/h5mmain.html) mesh format, stored in HDF5 under a `tstt` root group.

| | |
|---|---|
| **Format name** | `h5m` |
| **Extensions** | `.h5m` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | `h5py` (or a C++ build with HDF5) |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("mesh.h5m")
meshioplusplus.h5m.write("out.h5m", mesh,
    add_global_ids=True,
    compression="gzip",
    compression_opts=4,
)
```

- **`add_global_ids`** — write a `GLOBAL_ID` node tag (`1..n`) if the mesh doesn't already have one.
- **`compression`** / **`compression_opts`** — HDF5 gzip filter and level.

## File structure

```
tstt/
  nodes/
    coordinates              # attr start_id=1
    tags/<name>               # per point-data key; 2D data via an HDF5 ARRAY dtype
  tags/<name>/                # global tag registry: committed datatype "type", attr class=2
  elements/<H5M_TYPE>/         # e.g. "Tet4", "Hex20": MOAB's entity type and node count
    connectivity               # 1-based, MOAB's node order, attr start_id
    element_type                # attr, enum dtype, scalar
    tags/<name>                 # per cell-data key, this block's values (a dense element tag)
  elemtypes                   # committed enum datatype at the tstt level
  history                     # dataset of 3 fixed-length byte strings (module, version, timestamp)
  sets/tags/                  # empty group — "MOAB wants this"
  (attr) max_id                # running global-id counter, u8
```

2D point- and cell-data arrays are stored not as `(n,k)` datasets but as `(n,)` datasets of `k`-tuples via an HDF5 ARRAY datatype; both engines write them so.

## Cell types

Read and written in both engines (`H5M group` ↔ meshio++ type):

| H5M | meshio++ | H5M | meshio++ | H5M | meshio++ |
|---|---|---|---|---|---|
| `Edge2` | `line` | `Edge3` | `line3` | | |
| `Tri3` | `triangle` | `Tri6` | `triangle6` | `Tri7` | `triangle7` |
| `Quad4` | `quad` | `Quad8` | `quad8` | `Quad9` | `quad9` |
| `Tet4` | `tetra` | `Tet10` | `tetra10` | | |
| `Pyramid5` | `pyramid` | `Pyramid13` | `pyramid13` | | |
| `Prism6` | `wedge` | `Prism15` | `wedge15` | | |
| `Hex8` | `hexahedron` | `Hex20` | `hexahedron20` | `Hex27` | `hexahedron27` |

A group is named after MOAB's entity type and its node count, as MOAB's own writer names it; another name is a `ReadError`. Higher-order nodes follow MOAB's canonical numbering (a node per edge in MOAB's edge order, then per face, then the body), which puts the vertical mid-edges of `Prism15`, `Hex20` and `Hex27` before the top ring and orders `Hex27`'s face centres differently from VTK; both engines permute through the [node-ordering registry](../node_ordering.md) (`h5m`). Any other cell type (`vertex`, polygons, polyhedra, ...) is skipped on write with a warning naming it. A file holds one element group per type, so a mesh with two blocks of one type is refused (`WriteError`): merge them first.

Blocks are read in the order of their connectivity's `start_id` (MOAB's handle order, which is the order they were written in), not in the alphabetical order HDF5 lists the groups.

MOAB element-type enum values (stored as the `element_type` attribute): `Edge=1, Tri=2, Quad=3, Polygon=4, Tet=5, Pyramid=6, Prism=7, Knife=8, Hex=9, Polyhedron=10`.

## Data mapping

- Arbitrary `point_data` keys → datasets under `nodes/tags/<name>`, plus a registry entry under `tstt/tags/<name>`.
- `cell_data` keys → dense element tags, one dataset per element group under `elements/<group>/tags/<name>`, plus one registry entry under `tstt/tags/<name>` shared with a point tag of the same name. On read, a tag one group lacks is zero for that block (MOAB's default value is not read); a tag whose type differs between groups, or that does not hold one value per element, is a `ReadError`.
- `GLOBAL_ID` — conventional auto-added point tag (`add_global_ids=True`).

## Quirks & limitations

- MOAB entity sets (`tstt/sets`) are read as regions, in both engines: a DAGMC geometry set by its `CATEGORY` as `dagmc:<vertex|curve|surface|volume>:<GLOBAL_ID>` (a point region for a vertex, a cell region of its elements otherwise, `dim` 0 to 3, `tag` the set's `GLOBAL_ID`; a volume holds its child surfaces' triangles), a group by its `NAME` (`mat:fuel`, `temp:300`, ..., the cells of its member sets, kept when empty), and a set tagged `MATERIAL_SET`, `NEUMANN_SET` or `DIRICHLET_SET` as `material_set:<v>`, `neumann_set:<v>` (cells) or `dirichlet_set:<v>` (points). Range-compressed and listed contents are both read. Checked against the DAGMC models of OpenMC's regression tests (every triangle in exactly one surface, both engines alike). The writer still leaves the sets group empty, and other sparse tags are not read (roadmap 2.3.10.2).
- Indices are 1-based in the file; `+1`/`-1` applied on write/read.
- All-1-based `start_id` attributes track a running global-id counter shared across nodes and every element block.

## Notes

- Read/written through the C++ core when built with `MESHIOPLUSPLUS_WITH_HDF5`, otherwise through `h5py`; both engines read the same mesh from a file either wrote.
- No reference fixture exists under `tests/python/meshes/h5m/`; `tests/python/test_moab.py` round-trips synthetic meshes, and the node order is pinned against MOAB's `MBCNArrays.hpp` in `tests/python/test_node_order.py`. No file written here has been opened with MOAB's `mbsize`.
