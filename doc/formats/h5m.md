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
  sets/                       # one mesh set per region
    list                       # (N, 4): last content, child and parent index, flags; attr start_id
    contents children parents  # handles; (start, count) pairs where flag 8 is set
    tags/GLOBAL_ID             # per set: the region's id
  tags/<CATEGORY, NAME, ...>/  # sparse set tags: id_list, values, attr class=1
  (attr) max_id                # last handle used, u8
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

## Entity sets and DAGMC models

Regions are MOAB entity sets (`tstt/sets`), read and written by both engines:

| Region | Kind | MOAB set |
|---|---|---|
| `dagmc:vertex:<id>`, `dagmc:curve:<id>`, `dagmc:surface:<id>`, `dagmc:volume:<id>` | point; cell for the rest | geometry set: `CATEGORY`, `GEOM_DIMENSION`, `GLOBAL_ID` |
| `mat:fuel`, `boundary:Vacuum`, `temp:300`, ... made of volumes or surfaces | cell | group: `CATEGORY` `Group`, `NAME`, the member sets as contents |
| `material_set:<v>`, `neumann_set:<v>` | cell | a set tagged `MATERIAL_SET` or `NEUMANN_SET` |
| `dirichlet_set:<v>` | point | a set tagged `DIRICHLET_SET` |
| any other name | point or cell | a set with a `NAME` |

- **Volumes and surfaces.** A volume region holds the triangles of its surfaces, so a surface mesh with one region per surface and per volume is a DAGMC model. The parent and child links are worked out on write: a volume's surfaces are those the sense field names and those made of its cells, a surface's curves those that run along edges of its cells, and a curve's vertices those on it. A volume's own cells (its tetrahedra, say) are its contents.
- **Senses** are in `field_data["dagmc:surface_sense"]`, a row `(surface id, forward volume id, reverse volume id)` per surface, -1 for no volume (`GEOM_SENSE_2`): the volume a surface's triangles point out of comes first. DAGMC does not load a model without them, so writing volumes without this field warns.
- **Groups.** `field_data["dagmc:group_members"]` has a row `(group id, dimension, id)` per member. Without it, a group is given the volumes (else the surfaces) that make up its cells. A volume enclosed by another shares its surfaces, so its membership cannot be told from the cells: it is left out with a warning, and the field settles it.
- **Names** longer than MOAB's 32 bytes are cut in `NAME` and kept whole in a tag of our own, `MESHIO_NAME`. A `/` in a name also links the set to its closest parent region.
- Set tags are read from sparse rows and from the dense columns Cubit's exporter writes, and `GEOM_DIMENSION` stands in for a missing `CATEGORY`. Contents are read compressed or listed.
- A side region is dropped with a warning: a MOAB set holds whole elements.

```python
import numpy as np
import meshioplusplus as mio

ball = mio.icosa_sphere(subdivisions=3)
cells = np.arange(len(ball.cells[0].data))
ball.regions = [
    mio.Region("dagmc:surface:1", "cell", cells, dim=2, tag=1),
    mio.Region("dagmc:volume:1", "cell", cells, dim=3, tag=1),
    mio.Region("mat:fuel", "cell", cells, tag=1),
]
ball.field_data["dagmc:surface_sense"] = np.array([[1, 1, -1]])
mio.write("ball.h5m", ball)
```

Checked with DAGMC 3.2 and MOAB 5.6 on 21 of DAGMC's own test models: each was read and written by both engines, and DAGMC found the same volumes, areas, points inside, materials and watertightness in the copy.

## Quirks & limitations

- Only the tags named below are read from or written to entity sets; the curve senses (`GEOM_SENSE_N_ENTS`), `FACETING_TOL` and OBB trees of a DAGMC file are dropped (DAGMC rebuilds the trees).
- Indices are 1-based in the file; `+1`/`-1` applied on write/read.
- All-1-based `start_id` attributes track a running global-id counter shared across nodes and every element block.

## Notes

- Read/written through the C++ core when built with `MESHIOPLUSPLUS_WITH_HDF5`, otherwise through `h5py`; both engines read the same mesh from a file either wrote.
- No binary fixture is committed under `tests/python/meshes/h5m/`; `tests/python/test_moab.py` round-trips synthetic meshes, and the node order is pinned against MOAB's `MBCNArrays.hpp` in `tests/python/test_node_order.py`. Since v24.0.0 the `history` record is written as variable-length strings by the C++ core too; DAGMC refuses the fixed-length ones it wrote before.
