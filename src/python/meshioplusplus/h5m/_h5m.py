"""
I/O for h5m, cf.
<https://www.mcs.anl.gov/~fathom/moab-docs/html/h5mmain.html>.
"""

from datetime import datetime

import numpy as np

from .. import __about__, _node_order
from .._common import num_nodes_per_cell, warn
from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh
from .._regions import Region

# Element group (MOAB names it after its entity type and node count, WriteHDF5's
# "%s%d") -> (meshio++ type, MOAB entity-type enum). Twin of kH5mTypes in h5m.cpp.
_TYPES = {
    "Edge2": ("line", 1),
    "Edge3": ("line3", 1),
    "Tri3": ("triangle", 2),
    "Tri6": ("triangle6", 2),
    "Tri7": ("triangle7", 2),
    "Quad4": ("quad", 3),
    "Quad8": ("quad8", 3),
    "Quad9": ("quad9", 3),
    "Tet4": ("tetra", 5),
    "Tet10": ("tetra10", 5),
    "Pyramid5": ("pyramid", 6),
    "Pyramid13": ("pyramid13", 6),
    "Prism6": ("wedge", 7),
    "Prism15": ("wedge15", 7),
    "Hex8": ("hexahedron", 9),
    "Hex20": ("hexahedron20", 9),
    "Hex27": ("hexahedron27", 9),
}
_NO_START = np.iinfo(np.int64).max
_GROUP_OF = {meshio_type: group for group, (meshio_type, _) in _TYPES.items()}


def _write_tag(tags, tstt_tags, key, data, compression, compression_opts):
    """A dense tag dataset under ``tags`` and, once per name, its registry entry
    ``tstt/tags/<key>``: the committed datatype and ``class = 2``
    (mhdf_DENSE_TYPE)."""
    if data.ndim == 1:
        dtype = data.dtype
        tags.create_dataset(
            key, data=data, compression=compression, compression_opts=compression_opts
        )
    else:
        # H5M doesn't accept n-x-k arrays as data; it wants an n-x-1 array with
        # k-tuples as entries.
        n, k = data.shape
        dtype = np.dtype((data.dtype, (k,)))
        dset = tags.create_dataset(
            key,
            (n,),
            dtype=dtype,
            compression=compression,
            compression_opts=compression_opts,
        )
        if n:
            dset[:] = data
    if key in tstt_tags:
        return
    g = tstt_tags.create_group(key)
    g["type"] = dtype
    # Dense tag data (mhdf_DENSE_TYPE = 2; sparse 1, bit 0, mesh 3).
    g.attrs["class"] = 2


# def _int_to_bool_list(num):
#     # From <https://stackoverflow.com/a/33608387/353337>.
#     bin_string = format(num, '04b')
#     return [x == '1' for x in bin_string[::-1]]


def read(filename):
    import h5py

    f = h5py.File(filename, "r")
    dset = f["tstt"]

    points = dset["nodes"]["coordinates"][()]
    # read point data
    point_data = {}
    if "tags" in dset["nodes"]:
        for name, dataset in dset["nodes"]["tags"].items():
            point_data[name] = dataset[()]

    # # Assert that the GLOBAL_IDs are contiguous.
    # point_gids = dset['nodes']['tags']['GLOBAL_ID'][()]
    # point_start_gid = dset['nodes']['coordinates'].attrs['start_id']
    # point_end_gid = point_start_gid + len(point_gids) - 1
    # assert all(point_gids == range(point_start_gid, point_end_gid + 1))

    cells = []
    block_tags = []

    # Blocks in MOAB's handle order (each connectivity's start_id), which is the
    # order a writer gave them; a group without one comes last, by name.
    def _start(item):
        conn = item[1].get("connectivity")
        return (
            int(conn.attrs.get("start_id", _NO_START))
            if conn is not None
            else _NO_START
        )

    block_ranges = []  # (first handle, count, first global cell)
    for group, data in sorted(dset["elements"].items(), key=_start):
        if group not in _TYPES:
            raise ReadError(f"H5M: unknown element type {group}")
        meshio_type = _TYPES[group][0]
        conn = data["connectivity"][()]
        if conn.ndim != 2 or conn.shape[1] != num_nodes_per_cell[meshio_type]:
            raise ReadError(f"H5M: {group}/connectivity has the wrong shape")
        # Note that the indices are off by 1 in h5m.
        conn = _node_order.to_meshio("h5m", meshio_type, conn - 1)
        start = data["connectivity"].attrs.get("start_id")
        if start is not None:
            block_ranges.append(
                (int(start), len(conn), sum(len(c.data) for c in cells))
            )
        cells.append(CellBlock(meshio_type, conn))
        tags = {}
        if "tags" in data:
            for name, dataset in data["tags"].items():
                values = dataset[()]
                if values.ndim == 0 or len(values) != len(conn):
                    raise ReadError(
                        f"H5M: element tag {name} of {group} does not have a value "
                        "per element"
                    )
                tags[name] = values
        block_tags.append(tags)

    # Dense element tags as cell data; a tag one block lacks is zero there
    # (MOAB's default value is not read).
    cell_data = {}
    for name in sorted({n for tags in block_tags for n in tags}):
        like = next(tags[name] for tags in block_tags if name in tags)
        arrays = []
        for cb, tags in zip(cells, block_tags):
            if name not in tags:
                arrays.append(np.zeros((len(cb.data),) + like.shape[1:], like.dtype))
            elif tags[name].dtype != like.dtype:
                raise ReadError(
                    f"H5M: element tag {name} has different types in different "
                    "element groups"
                )
            else:
                arrays.append(tags[name])
        cell_data[name] = arrays

    field_data = {}
    node_start = int(dset["nodes"]["coordinates"].attrs.get("start_id", 1))
    regions = _set_regions(dset, node_start, len(points), block_ranges)
    return Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
        regions=regions,
    )


# Sets as regions: a DAGMC geometry set by its CATEGORY, a group by its NAME, a
# Cubit-style set by its MATERIAL_SET, NEUMANN_SET or DIRICHLET_SET value.
_GEOM_DIM = {"Vertex": 0, "Curve": 1, "Surface": 2, "Volume": 3}
_RANGE_BIT = 0x8  # mhdf_SET_RANGE_BIT: contents are (start, count) handle pairs
_CUBIT_SETS = (
    ("MATERIAL_SET", "material_set"),
    ("NEUMANN_SET", "neumann_set"),
    ("DIRICHLET_SET", "dirichlet_set"),
)


def _sparse_tag(tags, name):
    """``{set handle: value}`` of a sparse tag (``id_list`` and ``values``)."""
    if name not in tags or "id_list" not in tags[name] or "values" not in tags[name]:
        return {}
    ids = np.asarray(tags[name]["id_list"][()]).astype(np.int64)
    values = tags[name]["values"][()]
    out = {}
    for handle, value in zip(ids.tolist(), values):
        if (
            isinstance(value, np.void)
            or getattr(value, "dtype", None) is not None
            and (value.dtype.kind == "V")
        ):
            value = bytes(value).split(b"\0", 1)[0].decode("utf-8", "replace")
        elif isinstance(value, bytes):
            value = value.split(b"\0", 1)[0].decode("utf-8", "replace")
        else:
            value = np.asarray(value).ravel()[0].item()
        out[handle] = value
    return out


def _set_regions(dset, node_start, num_points, block_ranges):
    """The ``tstt/sets`` of a MOAB file as regions. Twin of ``h5m_set_regions``."""
    if "sets" not in dset or "list" not in dset["sets"]:
        return []
    sets = dset["sets"]
    table = np.asarray(sets["list"][()], dtype=np.int64).reshape(-1, 4)
    if not len(table):
        return []
    set_start = int(sets["list"].attrs.get("start_id", 0))
    contents = np.asarray(sets["contents"][()] if "contents" in sets else [], np.int64)
    children = np.asarray(sets["children"][()] if "children" in sets else [], np.int64)

    def span(column, k):
        lo = int(table[k - 1, column]) + 1 if k else 0
        return lo, int(table[k, column]) + 1

    def handles(k):
        lo, hi = span(0, k)
        if lo > hi or hi > len(contents):
            raise ReadError(f"H5M: set {set_start + k} names contents outside the file")
        raw = contents[lo:hi]
        if int(table[k, 3]) & _RANGE_BIT:
            pairs = raw.reshape(-1, 2)
            return np.concatenate(
                [np.arange(a, a + n, dtype=np.int64) for a, n in pairs] or [[]]
            ).astype(np.int64)
        return raw

    def classify(hs):
        """(points, cells, sets) a set's handles name; others are ignored."""
        pts = hs[(hs >= node_start) & (hs < node_start + num_points)] - node_start
        cells = []
        for first, count, offset in block_ranges:
            hit = hs[(hs >= first) & (hs < first + count)]
            cells.append(hit - first + offset)
        cells = np.concatenate(cells) if cells else np.zeros(0, np.int64)
        subs = hs[(hs >= set_start) & (hs < set_start + len(table))] - set_start
        return pts, cells, subs

    tags = dset["tags"] if "tags" in dset else {}
    category = _sparse_tag(tags, "CATEGORY")
    name = _sparse_tag(tags, "NAME")
    gid = {}
    if "tags" in sets and "GLOBAL_ID" in sets["tags"]:
        ids = np.asarray(sets["tags"]["GLOBAL_ID"][()]).ravel()
        gid = {set_start + k: int(v) for k, v in enumerate(ids[: len(table)])}
    cubit = [(label, _sparse_tag(tags, tag)) for tag, label in _CUBIT_SETS]
    direct = [classify(handles(k)) for k in range(len(table))]

    def child_sets(k):
        lo, hi = span(1, k)
        hs = children[lo:hi] - set_start
        return hs[(hs >= 0) & (hs < len(table))]

    def cells_of(k, seen):
        """A set's cells, with those of its member and (for a volume) child sets."""
        if k in seen:
            return np.zeros(0, np.int64)
        seen.add(k)
        parts = [direct[k][1]]
        subs = list(direct[k][2])
        if category.get(set_start + k) == "Volume":
            subs += list(child_sets(k))
        parts += [cells_of(int(c), seen) for c in subs]
        return np.unique(np.concatenate(parts)) if parts else np.zeros(0, np.int64)

    def points_of(k):
        pts = [direct[k][0]] + [direct[int(c)][0] for c in direct[k][2]]
        return np.unique(np.concatenate(pts))

    regions = []
    for k in range(len(table)):
        handle = set_start + k
        tag = gid.get(handle, -1)
        cat = category.get(handle)
        if cat in _GEOM_DIM:
            dim = _GEOM_DIM[cat]
            label = f"dagmc:{cat.lower()}:{tag}"
            if dim == 0:
                regions.append(Region(label, "point", points_of(k), dim=0, tag=tag))
            else:
                regions.append(
                    Region(label, "cell", cells_of(k, set()), dim=dim, tag=tag)
                )
        elif cat == "Group" or (cat is None and handle in name):
            label = name.get(handle, f"group:{tag}")
            regions.append(Region(label, "cell", cells_of(k, set()), tag=tag))
        for prefix, values in cubit:
            if handle in values:
                label = f"{prefix}:{values[handle]}"
                if prefix == "dirichlet_set":
                    regions.append(
                        Region(label, "point", points_of(k), tag=values[handle])
                    )
                else:
                    regions.append(
                        Region(label, "cell", cells_of(k, set()), tag=values[handle])
                    )
    return regions


def write(filename, mesh, add_global_ids=True, compression="gzip", compression_opts=4):
    import h5py

    f = h5py.File(filename, "w")

    tstt = f.create_group("tstt")

    # The base index for h5m is 1.
    global_id = 1

    # add nodes
    nodes = tstt.create_group("nodes")
    coords = nodes.create_dataset(
        "coordinates",
        data=mesh.points,
        compression=compression,
        compression_opts=compression_opts,
    )
    coords.attrs.create("start_id", global_id)
    global_id += len(mesh.points)

    # Global tags
    tstt_tags = tstt.create_group("tags")

    # The GLOBAL_ID associated with a point is used to identify points if
    # distributed across several processes. mbpart automatically adds them,
    # too.
    # Copy to pd to avoid changing point_data. The items are not deep-copied.
    pd = mesh.point_data.copy()
    if "GLOBAL_ID" not in pd and add_global_ids:
        pd["GLOBAL_ID"] = np.arange(1, len(mesh.points) + 1)

    # add point data
    if pd:
        tags = nodes.create_group("tags")
    for key in sorted(pd):
        _write_tag(
            tags, tstt_tags, key, np.asarray(pd[key]), compression, compression_opts
        )

    # add elements
    elements = tstt.create_group("elements")

    elem_dt = h5py.special_dtype(
        enum=(
            "i",
            {
                "Edge": 1,
                "Tri": 2,
                "Quad": 3,
                "Polygon": 4,
                "Tet": 5,
                "Pyramid": 6,
                "Prism": 7,
                "Knife": 8,
                "Hex": 9,
                "Polyhedron": 10,
            },
        )
    )

    tstt["elemtypes"] = elem_dt

    tstt.create_dataset(
        "history",
        data=[
            __name__.encode(),
            __about__.__version__.encode(),
            str(datetime.now()).encode(),
        ],
        compression=compression,
        compression_opts=compression_opts,
    )

    for block_index, cell_block in enumerate(mesh.cells):
        key = cell_block.type
        data = cell_block.data
        if key not in _GROUP_OF:
            warn(f"Unsupported H5M element type '{key}'. Skipping.")
            continue
        group = _GROUP_OF[key]
        if group in elements:
            raise WriteError(
                f"H5M: two cell blocks of type {key}; merge them first, a file has "
                "one element group per type"
            )
        elem_group = elements.create_group(group)
        elem_group.attrs.create("element_type", _TYPES[group][1], dtype=elem_dt)
        # h5m node indices are 1-based, in MOAB's node order
        conn = elem_group.create_dataset(
            "connectivity",
            data=_node_order.from_meshio("h5m", key, np.asarray(data)) + 1,
            compression=compression,
            compression_opts=compression_opts,
        )
        conn.attrs.create("start_id", global_id)
        global_id += len(data)

        # cell data: `cell_data` is {name: one array per block}, so this
        # block's slice goes under its own element group as a dense tag
        names = [
            n for n in sorted(mesh.cell_data) if block_index < len(mesh.cell_data[n])
        ]
        if names:
            tags = elem_group.create_group("tags")
            for name in names:
                _write_tag(
                    tags,
                    tstt_tags,
                    name,
                    np.asarray(mesh.cell_data[name][block_index]),
                    compression,
                    compression_opts,
                )

    # add empty set -- MOAB wants this
    sets = tstt.create_group("sets")
    sets.create_group("tags")

    # set max_id
    tstt.attrs.create("max_id", global_id, dtype="u8")
