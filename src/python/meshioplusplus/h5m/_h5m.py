"""
I/O for h5m, cf.
<https://www.mcs.anl.gov/~fathom/moab-docs/html/h5mmain.html>.
"""

import re
from collections import Counter
from datetime import datetime

import numpy as np

from .. import __about__, _node_order
from .._common import flat_rows, num_nodes_per_cell, warn
from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh
from .._read_limits import open_hdf5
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
    data = flat_rows(data)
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
    f = open_hdf5(filename)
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
    regions = _set_regions(dset, node_start, len(points), block_ranges, field_data)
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
# Field data of a DAGMC model: a row (surface id, forward volume id, reverse volume
# id) per surface (GEOM_SENSE_2; -1 for no volume), and a row (group id, dimension,
# id) per geometry set a group names.
_SENSE_KEY = "dagmc:surface_sense"
_MEMBERS_KEY = "dagmc:group_members"
# The whole name of a set whose name does not fit MOAB's 32-byte NAME.
_FULL_NAME = "MESHIO_NAME"
_CUBIT_SETS = (
    ("MATERIAL_SET", "material_set"),
    ("NEUMANN_SET", "neumann_set"),
    ("DIRICHLET_SET", "dirichlet_set"),
)


def _plain(value):
    """One tag value: text for an opaque or string type, else its first number."""
    if isinstance(value, np.void) or getattr(value, "dtype", np.dtype(int)).kind == "V":
        value = bytes(value)
    if isinstance(value, bytes):
        return value.split(b"\0", 1)[0].decode("utf-8", "replace")
    return np.asarray(value).ravel()[0].item()


def _set_tag(tstt, name, set_start, num_sets):
    """``{set handle: value}`` of a tag of the sets: the sparse rows (``id_list``
    and ``values``), and the dense column (``sets/tags/<name>``, a row per set, as
    Cubit's exporter writes them), whose blanks and -1 are sets without the tag."""
    out = {}
    if f"sets/tags/{name}" in tstt:
        column = tstt[f"sets/tags/{name}"][()]
        if len(column) == num_sets:
            for k, value in enumerate(map(_plain, column)):
                if value not in ("", -1):
                    out[set_start + k] = value
    if f"tags/{name}/id_list" in tstt and f"tags/{name}/values" in tstt:
        ids = np.asarray(tstt[f"tags/{name}/id_list"][()]).astype(np.int64)
        values = tstt[f"tags/{name}/values"][()]
        out.update(zip(ids.tolist(), map(_plain, values)))
    return out


def _set_regions(dset, node_start, num_points, block_ranges, field_data):
    """The ``tstt/sets`` of a MOAB file as regions, with what a region cannot hold
    in ``field_data``. Twin of ``h5m_set_regions``."""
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

    def tag_of(name):
        return _set_tag(dset, name, set_start, len(table))

    category = tag_of("CATEGORY")
    name = {**tag_of("NAME"), **tag_of(_FULL_NAME)}
    # A mesher that writes no CATEGORY still gives the dimension; 4 is a group.
    of_dimension = [*_GEOM_DIM, "Group"]
    for handle, dim in tag_of("GEOM_DIMENSION").items():
        if 0 <= dim < 5:
            category.setdefault(handle, of_dimension[dim])
    gid = tag_of("GLOBAL_ID")
    cubit = [(label, tag_of(tag)) for tag, label in _CUBIT_SETS]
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
    members = []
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
            cells = cells_of(k, set())
            # A plain named set of vertices alone is a point set.
            if cat is None and not len(cells) and len(direct[k][0]):
                regions.append(Region(label, "point", points_of(k), tag=tag))
            else:
                regions.append(Region(label, "cell", cells, tag=tag))
            if cat == "Group":
                for c in direct[k][2]:
                    member = set_start + int(c)
                    if category.get(member) in _GEOM_DIM:
                        dim = _GEOM_DIM[category[member]]
                        members.append((tag, dim, gid.get(member, -1)))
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
    senses = []
    sense = dset["tags/GEOM_SENSE_2"] if "tags/GEOM_SENSE_2" in dset else {}
    if "id_list" in sense and "values" in sense:
        volumes = np.asarray(sense["values"][()]).reshape(-1, 2).astype(np.int64)
        for handle, pair in zip(sense["id_list"][()].tolist(), volumes.tolist()):
            senses.append([gid.get(int(h), -1) for h in (handle, *pair)])
    for key, rows in ((_SENSE_KEY, senses), (_MEMBERS_KEY, members)):
        if rows:
            field_data[key] = np.asarray(sorted(map(tuple, rows)), dtype=np.int64)
    return regions


# --- regions as sets ----------------------------------------------------------


class _Set:
    """A mesh set to write: its contents (handles), its links and its tags."""

    def __init__(self, tag):
        self.contents = []
        self.children = []
        self.parents = []
        self.category = ""
        self.name = ""
        self.dim = -1
        self.id = tag
        self.cubit = None
        self.region = None


def _rows3(mesh, key):
    """An (N, 3) integer field, or no rows; another shape is warned about."""
    if key not in mesh.field_data:
        return []
    a = np.asarray(mesh.field_data[key])
    if a.ndim != 2 or a.shape[1] != 3:
        warn(f"H5M: the field data '{key}' is not an (N, 3) array; ignored")
        return []
    return a.astype(np.int64).tolist()


def _edges(mesh, entries, dim, block_start):
    """The edges of the cells ``entries`` whose type has dimension ``dim``: a line
    is its own edge, a triangle or quadrilateral has those between its corners."""
    out = []
    first = 0
    for block, start in zip(mesh.cells, block_start):
        count = len(block.data)
        inside = entries[(entries >= first) & (entries < first + count)] - first
        first += count
        if not len(inside) or not start or block.dim != dim:
            continue
        conn = np.asarray(block.data)[inside]
        corners = 2 if dim == 1 else 3 if block.type.startswith("triangle") else 4
        for i in range(1 if dim == 1 else corners):
            pair = np.sort(conn[:, [i, (i + 1) % corners]], axis=1)
            out += map(tuple, pair.tolist())
    return out


def _region_sets(mesh, node_start, set_start, block_start):
    """The regions of ``mesh`` as MOAB mesh sets. Twin of ``h5m_region_sets``."""
    handles = [
        np.arange(len(b.data), dtype=np.int64) + start if start else [0] * len(b.data)
        for b, start in zip(mesh.cells, block_start)
    ]
    cell_handle = np.concatenate([np.zeros(0, np.int64), *handles]).astype(np.int64)
    sets, named = [], {}
    by_id = [{} for _ in range(4)]
    of_dim = [[] for _ in range(4)]
    # The core's region order.
    kinds = ("point", "cell", "side")
    order = sorted(
        mesh.regions, key=lambda r: (kinds.index(r.kind), r.name, r.dim, r.tag)
    )
    for region in order:
        if region.kind == "side":
            warn(
                f"H5M: side region '{region.name}' dropped: a MOAB set holds whole "
                "elements"
            )
            continue
        s = _Set(int(region.tag))
        geometry = re.fullmatch(
            r"dagmc:(vertex|curve|surface|volume):(-?\d+)", region.name
        )
        cubit = re.fullmatch(
            r"(material_set|neumann_set|dirichlet_set):(-?\d+)", region.name
        )
        is_point = region.kind == "point"
        if geometry and is_point == (geometry[1] == "vertex"):
            s.category = geometry[1].capitalize()
            s.dim, s.id = _GEOM_DIM[s.category], int(geometry[2])
        elif cubit and is_point == (cubit[1] == "dirichlet_set"):
            s.cubit, s.id = cubit[1].upper(), int(cubit[2])
        else:
            s.name = region.name
        s.region = region
        sets.append(s)
    # Geometry first, by dimension, then the rest, both by id: DAGMC numbers the
    # surfaces and volumes, and looks through the groups, in this order.
    sets.sort(key=lambda s: (s.dim < 0, s.dim, s.id))
    regions = [s.region for s in sets]
    for k, s in enumerate(sets):
        if s.dim >= 0:
            of_dim[s.dim].append(k)
            by_id[s.dim].setdefault(s.id, k)
        elif s.name:
            named.setdefault(s.name, k)
    items = [np.asarray(r.entries, dtype=np.int64).ravel() for r in regions]
    members_of = [set(e.tolist()) for e in items]

    def link(parent, child):
        if set_start + child not in sets[parent].children:
            sets[parent].children.append(set_start + child)
            sets[child].parents.append(set_start + parent)

    def holders(candidates, content):
        out = {}
        for k in candidates:
            for item in content(k):
                out.setdefault(item, []).append(k)
        return out

    def within(some, owners, size):
        """The candidates whose every item is among ``some``."""
        hits = Counter(k for item in some for k in owners.get(item, ()))
        return sorted(k for k, n in hits.items() if n == size(k))

    held = [holders(of_dim[d], lambda k: members_of[k]) for d in range(4)]

    def size(k):
        return len(members_of[k])

    # A volume's surfaces: those the sense names, and those made of its cells.
    senses = _rows3(mesh, _SENSE_KEY)
    for surface, *volumes in senses:
        for volume in volumes:
            if surface in by_id[2] and volume in by_id[3]:
                link(by_id[3][volume], by_id[2][surface])
    for v in of_dim[3]:
        for s in within(members_of[v], held[2], size):
            link(v, s)
    # A surface's curves: those whose every segment is an edge of its cells; a
    # curve's vertices: those on it.
    along = {c: _edges(mesh, items[c], 1, block_start) for c in of_dim[1]}
    for c in of_dim[1]:
        nodes = {p for edge in along[c] for p in edge}
        for v in within(nodes, held[0], size):
            link(c, v)
    curves_at = holders(of_dim[1], along.get)
    if curves_at:
        for s in of_dim[2]:
            around = set(_edges(mesh, items[s], 2, block_start))
            for c in within(around, curves_at, lambda k: len(along[k])):
                link(s, c)
    # Groups.
    given = {}
    for group, dim, member in _rows3(mesh, _MEMBERS_KEY):
        if 0 <= dim <= 3 and member in by_id[dim]:
            given.setdefault(group, []).append(by_id[dim][member])
    for k, s in enumerate(sets):
        if not s.name or regions[k].kind != "cell":
            continue
        cells = members_of[k]

        def made_of(chosen):
            return cells == set().union(
                *(members_of[m] for m in chosen if sets[m].dim > 0)
            )

        chosen = given.get(s.id, [])
        if s.id not in given or not made_of(chosen):
            chosen = []
            for d in (3, 2):
                if chosen or not cells:
                    break
                chosen = within(cells, held[d], size)
                if not made_of(chosen):
                    chosen = []
                    continue
                # What a volume encloses shares its surfaces, so a volume inside
                # another's boundary is not evidence of membership.
                kept = [
                    m
                    for m in chosen
                    if not any(members_of[m] < members_of[o] for o in chosen)
                ]
                if len(kept) != len(chosen):
                    warn(
                        f"H5M: group '{s.name}' is written without the volumes its "
                        "other volumes enclose; name its members in the field data "
                        f"'{_MEMBERS_KEY}'"
                    )
                chosen = kept
        if chosen:
            s.category = "Group"
            s.contents = [set_start + m for m in sorted(chosen)]
    # The `/` of a name nests it under the closest region above.
    for name, k in named.items():
        parts = [p for p in name.split("/") if p]
        for n in range(len(parts) - 1, 0, -1):
            up = named.get("/".join(parts[:n]), k)
            if up != k:
                link(up, k)
                break
    # Contents: a geometry set holds what its children do not.
    for k, s in enumerate(sets):
        if s.category == "Group":
            continue
        if regions[k].kind == "point":
            s.contents = (items[k] + node_start).tolist()
            continue
        own = items[k]
        if s.dim == 3 and s.children:
            own = np.setdiff1d(
                own, np.concatenate([items[c - set_start] for c in s.children])
            )
        own = cell_handle[own]
        s.contents = own[own != 0].tolist()
    if of_dim[3] and not senses:
        warn(
            "H5M: the volumes are written without surface senses, which DAGMC needs; "
            f"give them as the field data '{_SENSE_KEY}'"
        )
    return sets


def _ranges(handles):
    """Handles as (start, count) pairs, flattened."""
    out = []
    for h in handles:
        if out and out[-2] + out[-1] == h:
            out[-1] += 1
        else:
            out += [h, 1]
    return out


def _write_sets(tstt, tstt_tags, mesh, sets, set_start, compression, compression_opts):
    """``tstt/sets`` and the tags of the sets. Twin of ``h5m_write_sets``."""
    group = tstt.create_group("sets")
    set_tags = group.create_group("tags")
    if not sets:
        return
    zipped = dict(compression=compression, compression_opts=compression_opts)
    table = []
    columns = {"contents": [], "children": [], "parents": []}
    for s in sets:
        ranges = _ranges(s.contents)
        compact = 0 < len(ranges) < len(s.contents)
        columns["contents"] += ranges if compact else s.contents
        columns["children"] += s.children
        columns["parents"] += s.parents
        # 2: MESHSET_SET
        flags = 0x2 | (_RANGE_BIT if compact else 0)
        table.append([len(c) - 1 for c in columns.values()] + [flags])
    lst = group.create_dataset("list", data=np.asarray(table, dtype=np.int64), **zipped)
    lst.attrs.create("start_id", set_start)
    for name, values in columns.items():
        if values:
            group.create_dataset(name, data=np.asarray(values, np.int64), **zipped)
    gids = np.asarray([s.id for s in sets], dtype=np.int32)
    _write_tag(set_tags, tstt_tags, "GLOBAL_ID", gids, compression, compression_opts)

    def sparse(name, picked, dtype, is_handle=False):
        """``picked``: (set index, value) pairs."""
        if not picked:
            return
        if name in tstt_tags:
            warn(
                f"H5M: the set tag '{name}' is not written: point or cell data has "
                "its name"
            )
            return
        g = tstt_tags.create_group(name)
        g["type"] = dtype
        g.attrs["class"] = 1  # mhdf_SPARSE_TYPE
        if is_handle:
            g.attrs["is_handle"] = 1
        g.create_dataset(
            "id_list", data=np.asarray([set_start + k for k, _ in picked], np.int64)
        )
        values = g.create_dataset("values", (len(picked),), dtype=dtype)
        values[...] = np.asarray([v for _, v in picked], dtype=dtype.base)

    def text(name, picked, width):
        def fit(value):
            raw = value.encode()
            if len(raw) >= width:  # never half a UTF-8 character
                raw = raw[: width - 1].decode(errors="ignore").encode()
            return raw.ljust(width, b"\0")

        opaque = np.dtype(f"V{width}")
        sparse(name, [(k, fit(v)) for k, v in picked], opaque)

    called = [(k, s.name) for k, s in enumerate(sets) if s.name]
    full = [(k, n) for k, n in called if len(n.encode()) > 31]
    text("CATEGORY", [(k, s.category) for k, s in enumerate(sets) if s.category], 32)
    text("NAME", called, 32)
    text(_FULL_NAME, full, max((len(n.encode()) + 1 for _, n in full), default=1))
    int32 = np.dtype(np.int32)
    dims = [(k, s.dim) for k, s in enumerate(sets) if s.dim >= 0]
    sparse("GEOM_DIMENSION", dims, int32)
    for tag, _ in _CUBIT_SETS:
        sparse(tag, [(k, s.id) for k, s in enumerate(sets) if s.cubit == tag], int32)
    index = [{}, {}]  # surfaces, volumes
    for k, s in enumerate(sets):
        if s.dim >= 2:
            index[s.dim - 2].setdefault(s.id, k)
    senses = []
    for surface, *volumes in _rows3(mesh, _SENSE_KEY):
        if surface in index[0]:
            pair = [index[1][v] + set_start if v in index[1] else 0 for v in volumes]
            senses.append((index[0][surface], pair))
    sparse("GEOM_SENSE_2", senses, np.dtype((np.uint64, (2,))), is_handle=True)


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

    block_start = []  # first handle of each block, 0 for one left out
    for block_index, cell_block in enumerate(mesh.cells):
        key = cell_block.type
        block_start.append(0)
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
        block_start[-1] = global_id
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

    # the regions as sets (MOAB wants the group even when it is empty)
    sets = _region_sets(mesh, 1, global_id, block_start)
    _write_sets(tstt, tstt_tags, mesh, sets, global_id, compression, compression_opts)
    global_id += len(sets)

    # set max_id
    tstt.attrs.create("max_id", global_id - 1, dtype="u8")
