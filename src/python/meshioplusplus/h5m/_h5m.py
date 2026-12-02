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

    for group, data in sorted(dset["elements"].items(), key=_start):
        if group not in _TYPES:
            raise ReadError(f"H5M: unknown element type {group}")
        meshio_type = _TYPES[group][0]
        conn = data["connectivity"][()]
        if conn.ndim != 2 or conn.shape[1] != num_nodes_per_cell[meshio_type]:
            raise ReadError(f"H5M: {group}/connectivity has the wrong shape")
        # Note that the indices are off by 1 in h5m.
        conn = _node_order.to_meshio("h5m", meshio_type, conn - 1)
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

    # The `sets` in H5M are special in that they represent a segration of data
    # in the current file, particularly by a load balancer (Metis, Zoltan,
    # etc.). This segregation has no equivalent in other data types, but is
    # certainly worthwhile visualizing.
    # Hence, we will translate the sets into cell data with the prefix "set::"
    # here.
    field_data = {}
    # TODO deal with sets
    # if 'sets' in dset and 'contents' in dset['sets']:
    #     # read sets
    #     sets_contents = dset['sets']['contents'][()]
    #     sets_list = dset['sets']['list'][()]
    #     sets_tags = dset['sets']['tags']

    #     cell_start_gid = conn.attrs['start_id']
    #     cell_gids = cell_start_gid + elems['tags']['GLOBAL_ID'][()]
    #     cell_end_gid = cell_start_gid + len(cell_gids) - 1
    #     assert all(cell_gids == range(cell_start_gid, cell_end_gid + 1))

    #     # create the sets
    #     for key, value in sets_tags.items():
    #         mod_key = 'set::' + key
    #         cell_data[mod_key] = np.empty(len(cells), dtype=int)
    #         end = 0
    #         for k, row in enumerate(sets_list):
    #             bits = _int_to_bool_list(row[3])
    #             # is_owner = bits[0]
    #             # is_unique = bits[1]
    #             # is_ordered = bits[2]
    #             is_range_compressed = bits[3]
    #             if is_range_compressed:
    #                 start_gids = sets_contents[end:row[0]+1:2]
    #                 lengths = sets_contents[end+1:row[0]+1:2]
    #                 for start_gid, length in zip(start_gids, lengths):
    #                     end_gid = start_gid + length - 1
    #                     if start_gid >= cell_start_gid and \
    #                             end_gid <= cell_end_gid:
    #                         i0 = start_gid - cell_start_gid
    #                         i1 = end_gid - cell_start_gid + 1
    #                         cell_data[mod_key][i0:i1] = value[k]
    #                     else:
    #                         # TODO deal with point data
    #                         raise RuntimeError('')
    #             else:
    #                 gids = sets_contents[end:row[0]+1]
    #                 cell_data[mod_key][gids - cell_start_gid] = value[k]

    #             end = row[0] + 1

    return Mesh(
        points, cells, point_data=point_data, cell_data=cell_data, field_data=field_data
    )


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
