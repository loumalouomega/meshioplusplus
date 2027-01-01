"""What an XDMF ``<Grid>`` holds, as a mesh: its ``<DataItem>``s, ``<Topology>``,
``<Geometry>`` and ``<Attribute>``s, and the collections that grids make.

The pure-Python twin of ``formats/xdmf_grid.cpp`` and of ``formats/xdmf.cpp``'s
grid walk.
"""

import pathlib
import re
from xml.etree import ElementTree as ET

import numpy as np

from .._common import num_nodes_per_cell, warn
from .._exceptions import ReadError
from .._files import is_buffer
from .._grid import lattice_cells
from .._mesh import CellBlock, Mesh
from .._read_limits import check_expansion, open_hdf5
from .._regions import Region
from .common import (
    translate_mixed_cells,
    xdmf_to_meshio_type,
    xdmf_to_numpy_type,
)

#: How deep grids may nest before the reader refuses them.
MAX_DEPTH = 64

_ITEM_TAGS = ("DataItem", "DataStructure")
_SMALL_TYPES = {"CHAR": "int8", "UCHAR": "uint8", "SHORT": "int16", "USHORT": "uint16"}
_TYPES = {k.upper(): v for k, v in xdmf_to_meshio_type.items()}
_TYPES["HEX_1000"] = "hexahedron1000"


def items_of(node):
    """The ``<DataItem>`` children, or ``<DataStructure>`` as older files say."""
    return [] if node is None else [c for c in node if c.tag in _ITEM_TAGS]


def type_of(node, long_name):
    """The ``Type`` of an element, by either of its names, in upper case."""
    if node is None:
        return ""
    if "Type" in node.attrib and long_name in node.attrib:
        raise ReadError(f"XDMF: both Type and {long_name} are given")
    return node.get("Type", node.get(long_name, "")).upper()


def parse_dims(text):
    try:
        dims = [int(d) for d in (text or "").split()]
    except ValueError as exc:
        raise ReadError(f"XDMF: invalid Dimensions '{text}'") from exc
    if any(d < 0 for d in dims):
        # reshape would read a negative extent as "infer this one".
        raise ReadError("XDMF: negative Dimensions")
    return dims


def _product(dims):
    out = 1
    for d in dims:
        out *= d
    return out


def _reshape(data, dims):
    # A count the payload cannot fill is a ReadError, as the C++ reader reports
    # it, not the numpy ValueError the reshape raises.
    try:
        return data.reshape(dims)
    except ValueError as exc:
        raise ReadError(
            f"XDMF: DataItem holds {data.size} values, not the {dims} its Dimensions declare"
        ) from exc


def _check_unfiltered_chunks(dset, name):
    """The C++ reader's check, for the same datasets: libhdf5 reads an unfiltered
    chunk from its stored bytes, so a chunk the file stores in fewer bytes than its
    elements take is refused before the read."""
    from h5py import h5d

    if not hasattr(dset.id, "get_num_chunks"):
        return  # libhdf5 before 1.10.5 cannot list the chunks
    dcpl = dset.id.get_create_plist()
    if dcpl.get_layout() != h5d.CHUNKED or dcpl.get_nfilters() != 0:
        return
    chunk = dcpl.get_chunk()
    expected = dset.id.get_type().get_size() * int(np.prod(chunk, dtype=object))
    for i in range(dset.id.get_num_chunks(dset.id.get_space())):
        size = dset.id.get_chunk_info(i).size
        if size != expected:
            raise ReadError(
                f"HDF5: chunk {i} of dataset '{name}' is stored in {size} bytes, "
                f"not {expected}"
            )


class Document:
    """A parsed document, and what its items need: its folder and its HDF5 files,
    which stay open until :meth:`close`."""

    def __init__(self, filename):
        buffer = is_buffer(filename, "r")
        # What a document in memory names lies in the current folder.
        self.filename = pathlib.Path("buffer" if buffer else filename)
        try:
            self.root = ET.parse(filename).getroot()
        except ET.ParseError as exc:
            raise ReadError(f"XDMF: could not parse {filename}: {exc}") from exc
        if self.root.tag != "Xdmf":
            raise ReadError("XDMF: missing <Xdmf> root")
        version = self.root.get("Version", "")
        if version and version[0] not in "23":
            raise ReadError(f"Unknown XDMF version {version}.")
        self.size = 0 if buffer else self.filename.stat().st_size
        self._hdf5 = {}

    def close(self):
        for f in self._hdf5.values():
            f.close()
        self._hdf5 = {}

    @property
    def grids(self):
        domain = self.root.find("Domain")
        grids = [] if domain is None else domain.findall("Grid")
        if not grids:
            raise ReadError("XDMF: missing <Grid>")
        return grids

    def follow(self, node):
        """The node a ``Reference`` leads to: ``Reference="XML"`` with the XPath as
        text, or the XPath itself."""
        visited = set()
        while node is not None and "Reference" in node.attrib:
            if id(node) in visited:
                raise ReadError(f"XDMF: cyclic {node.tag} reference")
            visited.add(id(node))
            reference = node.attrib["Reference"]
            xpath = ((node.text or "") if reference == "XML" else reference).strip()
            if not xpath.startswith("/"):
                raise ReadError(f"XDMF: {node.tag} reference must be an absolute XPath")
            try:
                targets = self.root.findall("/".join(xpath.split("/")[2:]))
            except (SyntaxError, KeyError) as exc:
                raise ReadError(f"XDMF: invalid reference XPath {xpath!r}") from exc
            if len(targets) != 1 or targets[0].tag != node.tag:
                raise ReadError(
                    f"XDMF: reference must select exactly one {node.tag}: {xpath}"
                )
            node = targets[0]
        return node

    def dims(self, item):
        return parse_dims(self.follow(item).get("Dimensions"))

    def read(self, item, depth=0):
        """One ``<DataItem>``, ``HyperSlab`` ones included."""
        if depth > 16:
            raise ReadError("XDMF: DataItems are nested too deep")
        item = self.follow(item)
        if item is None or item.tag not in _ITEM_TAGS:
            raise ReadError("XDMF: missing DataItem")
        # Actually, `NumberType` is XDMF2 and `DataType` XDMF3, but many files
        # out there use both keys interchangeably.
        if "DataType" in item.attrib and "NumberType" in item.attrib:
            raise ReadError("XDMF: DataItem has both DataType and NumberType")
        kind = (item.get("ItemType") or item.get("Type") or "Uniform").upper()
        if kind == "HYPERSLAB":
            return self._read_hyperslab(item, depth)
        if kind != "UNIFORM":
            raise ReadError(f"XDMF: a DataItem of ItemType {kind} is not supported")

        dims = self.dims(item)
        fmt = item.get("Format", "XML").upper()
        text = (item.text or "").strip()
        if fmt == "XML":
            return self._read_text(text, dims, _dtype_of(item))
        if fmt == "BINARY":
            return self._read_binary(item, text, dims)
        if fmt in ("HDF", "HDF5", "H5"):
            return self._read_hdf(text, dims)
        raise ReadError(f"Unknown XDMF Format '{fmt}'.")

    @staticmethod
    def _read_text(text, dims, dtype):
        total = _product(dims) if dims else 0
        if total > len(text):
            raise ReadError("XDMF: DataItem declares more values than its text holds")
        words = text.split(None, total)[:total]
        try:
            data = np.array(words, dtype=np.float64 if dtype[0] == "f" else dtype)
        except (ValueError, OverflowError):
            try:
                data = np.array([float(w) for w in words])
            except ValueError as exc:
                raise ReadError(f"XDMF: DataItem holds no numbers: {exc}") from exc
        return _reshape(data.astype(dtype), dims)

    def _read_binary(self, item, text, dims):
        compression = item.get("Compression", "Raw").upper()
        if compression != "RAW":
            raise ReadError(
                f"XDMF: a Binary DataItem compressed with {compression} is not supported"
            )
        dtype = np.dtype(_dtype_of(item))
        path = pathlib.Path(text)
        if not path.is_file():
            path = self.filename.resolve().parent / text
        if not path.is_file():
            raise ReadError(f"XDMF: could not open binary file {text}")
        start = int(item.get("Seek") or 0)
        total = _product(dims) if dims else 0
        if start < 0 or total > (path.stat().st_size - start) // dtype.itemsize:
            raise ReadError(
                f"XDMF: binary file {text} holds fewer values than its DataItem declares"
            )
        order = {"BIG": ">", "LITTLE": "<"}.get(item.get("Endian", "").upper(), "=")
        data = np.fromfile(
            path, dtype=dtype.newbyteorder(order), count=total, offset=start
        )
        return _reshape(data.astype(dtype, copy=False), dims)

    def _read_hdf(self, text, dims):
        if ":" not in text:
            raise ReadError(f"XDMF: malformed HDF reference '{text}'")
        filename, h5path = text.split(":", 1)
        # The HDF5 file path is given with respect to the XDMF (XML) file.
        full = self.filename.resolve().parent / filename
        if full not in self._hdf5:
            try:
                self._hdf5[full] = open_hdf5(full)
            except OSError as exc:
                raise ReadError(f"XDMF: could not open '{filename}': {exc}") from exc
        f = self._hdf5[full]
        # Some files don't contain the leading slash /.
        try:
            for key in h5path.strip("/").split("/"):
                f = f[key]
            shape = f.shape
        except (KeyError, AttributeError) as exc:
            raise ReadError(f"XDMF: no HDF dataset '{h5path}' in {filename}") from exc
        # The file's own extent is not bounded by the XML: refuse a dataset
        # larger than its DataItem declares before reading it (the C++ core
        # does the same), rather than allocate whatever a corrupt file claims.
        if dims and _product(shape) > _product(dims):
            raise ReadError(
                f"XDMF: HDF dataset '{h5path}' is larger than the Dimensions "
                "its DataItem declares"
            )
        _check_unfiltered_chunks(f, h5path)
        # `[()]` gives a np.ndarray; its shape is the one the XML says.
        return _reshape(np.asarray(f[()]), dims)

    def _read_hyperslab(self, item, depth):
        items = items_of(item)
        if len(items) != 2:
            raise ReadError("XDMF: a HyperSlab needs a selection and a source DataItem")
        select = np.asarray(self.read(items[0], depth + 1), dtype=np.int64).ravel()
        source = self.read(items[1], depth + 1)
        if source.ndim == 0 or select.size != 3 * source.ndim:
            raise ReadError(
                f"XDMF: a HyperSlab of a source with {source.ndim} dimensions needs as "
                "many starts, strides and counts"
            )
        index = []
        for start, stride, count, extent in zip(
            *select.reshape(3, -1).tolist(), source.shape
        ):
            last = start + (count - 1) * stride
            if start < 0 or stride < 1 or count < 0 or (count and last >= extent):
                raise ReadError("XDMF: a HyperSlab selects outside its source")
            index.append(slice(start, start + count * stride, stride))
        out = source[tuple(index)]
        dims = self.dims(item)
        return out.reshape(dims) if dims and _product(dims) == out.size else out


def _dtype_of(item):
    # Default, see
    # <https://xdmf.org/index.php/XDMF_Model_and_Format#XML_Element_.28Xdmf_ClassName.29_and_Default_XML_Attributes>
    name = item.get("DataType") or item.get("NumberType") or "Float"
    precision = item.get("Precision", "4").strip()
    if name.upper() in _SMALL_TYPES:
        return _SMALL_TYPES[name.upper()]
    key = {"INT": "Int", "UINT": "UInt", "FLOAT": "Float"}.get(name.upper())
    if (key, precision) not in xdmf_to_numpy_type:
        raise ReadError(f"XDMF: unknown number type '{name}' of precision {precision}")
    return xdmf_to_numpy_type[(key, precision)]


# ---- topology ----


class Elements:
    """How many elements a ``<Topology>`` has, which one each cell came from (``None``
    when the cells are the elements), and a structured grid's points per axis."""

    def __init__(self):
        self.count = 0
        self.parents = None
        self.dims = None


def _int_attribute(node, name, default):
    text = node.get(name, "").split()
    try:
        return int(text[0]) if text else default
    except ValueError as exc:
        raise ReadError(f"XDMF: invalid {name} '{text[0]}'") from exc


def _structured_dims(topology, kind):
    """The points per axis of a ``3DSMESH``, ``2DRECTMESH``, ..., which the file gives
    slowest first, or ``None`` for any other type."""
    if not re.fullmatch(r"[23]D.*MESH", kind):
        return None
    rank = int(kind[0])
    dims = parse_dims(topology.get("Dimensions") or topology.get("NumberOfElements"))
    if len(dims) != rank or _product(dims) == 0:
        raise ReadError(f"XDMF: a {kind} topology needs {rank} Dimensions")
    return (dims[::-1] + [1])[:3]


def _normalize_conn(topology, data):
    """Connectivity with ``BaseOffset`` taken off and ``Order`` applied: node ``i`` of
    a cell is the one in column ``Order[i]``."""
    base = _int_attribute(topology, "BaseOffset", 0)
    order = parse_dims(topology.get("Order"))
    if order and sorted(order) != list(range(data.shape[1])):
        raise ReadError("XDMF: the Order of a topology does not permute its nodes")
    if order:
        data = data[:, order]
    return np.asarray(data, dtype=np.int64) - base if base or order else data


def _first_points(topology, per_element, num_points):
    """A ``Polyvertex`` topology without a list of points: the first ones."""
    n = _int_attribute(topology, "NumberOfElements", -1)
    if n < 0:
        n = _int_attribute(topology, "Dimensions", -1)
    if n > num_points // per_element:
        raise ReadError("XDMF: a Polyvertex topology has more elements than points")
    if n < 0:
        n = num_points // per_element
    return np.arange(n * per_element, dtype=np.int64).reshape(n, per_element)


def _uniform_cells(doc, topology, kind, num_points, elements):
    """A topology whose elements all have the same type and node count."""
    poly = kind in ("POLYVERTEX", "POLYLINE", "POLYGON")
    cell_type = "polygon" if kind == "POLYGON" else _TYPES.get(kind)
    if cell_type is None:
        raise ReadError(f"XDMF: unknown topology type '{kind}'")
    nodes = (
        _int_attribute(topology, "NodesPerElement", 0)
        if poly
        else num_nodes_per_cell[cell_type]
    )
    if nodes < 0:
        raise ReadError("XDMF: a topology has a negative NodesPerElement")
    items = items_of(topology)
    if not items and kind == "POLYVERTEX":
        data = _first_points(topology, max(1, nodes), num_points)
    elif len(items) != 1:
        raise ReadError(f"XDMF: a {kind} topology needs one DataItem, not {len(items)}")
    else:
        data = doc.read(items[0])
    if poly and nodes == 0:
        if data.ndim == 2:
            nodes = data.shape[1]
        else:
            nodes = {"POLYLINE": 2, "POLYVERTEX": 1}.get(kind, 0)
    if nodes == 0 or data.size % nodes or (data.ndim == 2 and data.shape[1] != nodes):
        raise ReadError(f"XDMF: {data.size} values do not make cells of {nodes} nodes")
    data = _normalize_conn(topology, data.reshape(-1, nodes))
    elements.count = len(data)
    own = 2 if kind == "POLYLINE" else 1
    if not poly or kind == "POLYGON" or nodes == own or not len(data):
        if poly and not len(data) and kind != "POLYGON":
            data = np.empty((0, own), dtype=np.int64)
        return [CellBlock(cell_type, data)]
    if nodes < own:
        raise ReadError("XDMF: a polyline of one node")
    # A polyline or polyvertex of more nodes has no type of its own.
    pieces = nodes - own + 1
    data = data.astype(np.int64)
    parts = np.stack([data[:, i : i + own] for i in range(pieces)], axis=1)
    elements.parents = np.repeat(np.arange(len(data)), pieces)
    return [CellBlock(cell_type, parts.reshape(-1, own))]


# ---- geometry ----


def _interleave(parts, dim):
    """The points of a geometry given one component per array, or one after the
    other."""
    if len(parts) == 1 and parts[0].size % dim == 0:
        return np.asarray(parts[0], dtype=np.float64).reshape(dim, -1).T.copy()
    if len(parts) != dim or len({p.size for p in parts}) != 1:
        raise ReadError("XDMF: the components of a geometry differ in length")
    return np.stack([np.asarray(p, dtype=np.float64).ravel() for p in parts], axis=-1)


def _axis_points(doc, geometry, kind, dims):
    """The points of a structured grid given by its axes, ``i`` fastest."""
    dim = 2 if kind in ("VXVY", "ORIGIN_DXDY") else 3
    if dims is None:
        raise ReadError(f"XDMF: a {kind} geometry needs a structured topology")
    parts = [
        np.asarray(doc.read(i), dtype=np.float64).ravel() for i in items_of(geometry)
    ]
    sizes = [p.size for p in parts]
    uniform = kind.startswith("ORIGIN")
    if sizes != ([dim, dim] if uniform else dims[:dim]) or (dim == 2 and dims[2] != 1):
        raise ReadError(f"XDMF: a {kind} geometry does not fit its topology")
    if uniform:
        # The origin and the spacing are given slowest axis first, as the
        # dimensions are.
        origin, step = parts[0][::-1], parts[1][::-1]
        parts = [origin[c] + step[c] * np.arange(dims[c]) for c in range(dim)]
    mesh = np.meshgrid(*parts[::-1], indexing="ij")
    return np.stack([m.ravel() for m in mesh[::-1]], axis=-1)


def _read_points(doc, geometry, dims):
    kind = type_of(geometry, "GeometryType")
    if geometry is None or kind == "NONE":
        return np.empty((0, 3))
    if kind in ("VXVYVZ", "VXVY", "ORIGIN_DXDYDZ", "ORIGIN_DXDY"):
        return _axis_points(doc, geometry, kind, dims)
    items = items_of(geometry)
    if kind in ("X_Y_Z", "X_Y"):
        return _interleave([doc.read(i) for i in items], 2 if kind == "X_Y" else 3)
    if kind not in ("", "XYZ", "XY", "X"):
        raise ReadError(f"XDMF: unknown geometry type '{kind}'")
    if len(items) != 1:
        raise ReadError(f"XDMF: a geometry needs one DataItem, not {len(items)}")
    points = doc.read(items[0])
    if points.ndim == 2 and 1 <= points.shape[1] <= 3:
        return points
    dim = {"XY": 2, "X": 1}.get(kind, 3)
    if points.size % dim:
        raise ReadError(f"XDMF: {points.size} coordinates do not make points of {dim}")
    return points.reshape(-1, dim)


# ---- attributes ----


def entity_rows(data, count, structured, name):
    """An attribute's values as one row per point or cell. Files often declare them
    flat, or with a structured grid's own dimensions."""
    if not structured and data.ndim and data.shape[0] == count:
        return data
    if data.size != 0 if count == 0 else data.size == 0 or data.size % count:
        raise ReadError(
            f"XDMF: attribute '{name}' holds {data.size} values for {count} points or "
            "cells"
        )
    width = data.size // count if count else 1
    return data.reshape(count) if width == 1 else data.reshape(count, width)


def read_attributes(doc, grids):
    """The attributes of the grids as ``(name, centre, data)``; the first of a name
    wins."""
    out, seen = [], set()
    for node in (doc.follow(c) for g in grids for c in g.findall("Attribute")):
        name = node.get("Name", "")
        center = node.get("Center", "Node").upper()
        if center in ("FACE", "EDGE"):
            warn(
                f"xdmf: skipping attribute '{name}', which belongs to {center.lower()}s"
            )
            continue
        if center not in ("NODE", "CELL", "GRID"):
            raise ReadError(f"XDMF: unknown attribute center {center}")
        items = items_of(node)
        if len(items) != 1:
            raise ReadError(f"XDMF: attribute '{name}' needs one DataItem")
        if (center, name) not in seen:
            seen.add((center, name))
            out.append((name, center, doc.read(items[0])))
    return out


# ---- sets ----

_SET_KIND = {"Node": "point", "Cell": "cell", "Face": "side", "Edge": "side"}


def read_set(doc, c, regions):
    """One ``<Set>`` into ``regions`` (name -> Region), the twin of the core's
    ``xdmf_read_set``: Node/Cell/Face/Edge -> point/cell/side, the cell ids
    first and the cell-local face/edge ids second."""
    name = c.attrib.get("Name", "")
    set_type = c.attrib.get("SetType", "")
    kind = _SET_KIND.get(set_type)
    if kind is None:
        warn(f"xdmf: skipping set '{name}' of SetType '{set_type}'")
        return
    dim, tag = -1, -1
    for info in c.findall("Information"):
        if info.attrib.get("Name") == "meshio++:dim":
            dim = int(info.attrib["Value"])
        elif info.attrib.get("Name") == "meshio++:tag":
            tag = int(info.attrib["Value"])
    if c.find("Attribute") is not None:
        warn(f"xdmf: set '{name}' carries attributes, which are not read")
    items = items_of(c)
    need = 2 if kind == "side" else 1
    if len(items) < need:
        raise ReadError(
            f"XDMF: set '{name}' of SetType '{set_type}' needs {need} DataItem(s)"
        )

    def ids(item):
        if item.attrib.get("Dimensions") == "0":
            return np.empty(0, dtype=np.int64)
        return np.asarray(doc.read(item), dtype=np.int64).reshape(-1)

    first = ids(items[0])
    if kind == "side":
        local = ids(items[1]) if len(first) else np.empty(0, dtype=np.int64)
        if len(local) != len(first):
            raise ReadError(
                f"XDMF: set '{name}' has {len(first)} cells but {len(local)} "
                "local face/edge indices"
            )
        entries = np.stack([first, local], axis=1)
    else:
        entries = first
    key = (name, kind)
    if key in regions:
        prev = regions[key]
        entries = np.concatenate([np.asarray(prev.entries), entries])
        dim, tag = prev.dim, prev.tag
    regions[key] = Region(name, kind, entries, dim, tag)


def _read_information(node):
    """``<Information>`` with the ``<map key dim>`` entries of this library's writers;
    what other producers put there is theirs, and left alone."""
    text = (node.text or "").strip()
    if not text.startswith("<"):
        return {}
    try:
        entries = list(ET.fromstring(text))
        return {
            e.attrib["key"]: np.array([int(e.text), int(e.attrib["dim"])])
            for e in entries
        }
    except (ET.ParseError, KeyError, TypeError, ValueError) as exc:
        raise ReadError(f"XDMF: malformed Information payload: {exc}") from exc


# ---- grids ----


class Leaf:
    """One grid to read: the grid its data comes from, more grids that only add
    attributes, and the grid that has the mesh when a time step has none."""

    def __init__(self, grid, fallback, name):
        self.grids = [grid]
        self.fallback = fallback
        self.name = name

    def has(self, tag):
        grids = (self.grids[0], self.fallback)
        return any(g is not None and g.find(tag) is not None for g in grids)

    def child(self, doc, tag):
        node = self.grids[0].find(tag)
        if node is None and self.fallback is not None:
            node = self.fallback.find(tag)
        return doc.follow(node)

    def sets(self):
        sets = self.grids[0].findall("Set")
        if not sets and self.fallback is not None:
            sets = self.fallback.findall("Set")
        return sets


def read_topology(doc, leaf):
    """``(points, cells, elements)`` of a leaf."""
    topology = leaf.child(doc, "Topology")
    kind = "NOTOPOLOGY" if topology is None else type_of(topology, "TopologyType")
    elements = Elements()
    elements.dims = dims = _structured_dims(topology, kind)
    points = _read_points(doc, leaf.child(doc, "Geometry"), dims)
    if dims is not None:
        if len(points) != _product(dims):
            raise ReadError(
                f"XDMF: a {kind} topology does not fit its {len(points)} points"
            )
        cells = [CellBlock(*lattice_cells(*dims))]
        elements.count = len(cells[0].data)
    elif kind == "MIXED":
        items = items_of(topology)
        if len(items) != 1:
            raise ReadError("XDMF: a Mixed topology needs one DataItem")
        cells, elements.count, elements.parents = translate_mixed_cells(
            doc.read(items[0]).ravel()
        )
    elif kind == "NOTOPOLOGY":
        cells = []
    else:
        cells = _uniform_cells(doc, topology, kind, len(points), elements)
    return points, cells, elements


def split_cell_data(data, cells, elements, name):
    """An attribute of the elements as one array per cell block."""
    data = entity_rows(data, elements.count, elements.dims is not None, name)
    if elements.parents is not None:
        data = data[elements.parents]
    return np.split(data, np.cumsum([len(c) for c in cells])[:-1]) if cells else []


def read_leaf(doc, leaf, in_series):
    attributes = read_attributes(doc, leaf.grids)
    topology = leaf.child(doc, "Topology")
    if topology is not None:
        dims = _structured_dims(topology, type_of(topology, "TopologyType"))
        if dims is not None:
            stored = doc.size + sum(a[2].nbytes for a in attributes)
            check_expansion(64 * _product(dims), stored, "an XDMF structured grid")
    points, cells, elements = read_topology(doc, leaf)

    point_data, cell_data, field_data = {}, {}, {}
    if elements.dims is not None:
        field_data["meshio:structured:0"] = np.array(elements.dims, dtype=np.int64)
    for name, center, data in attributes:
        if center == "GRID":
            field_data[name] = data
        elif center == "NODE":
            point_data[name] = entity_rows(
                data, len(points), elements.dims is not None, name
            )
        else:
            cell_data[name] = split_cell_data(data, cells, elements, name)
    if not in_series:
        for info in leaf.grids[0].findall("Information"):
            field_data.update(_read_information(info))
    mesh = Mesh(
        points, cells, point_data=point_data, cell_data=cell_data, field_data=field_data
    )
    regions = {}
    for c in leaf.sets():
        read_set(doc, c, regions)
    if regions:
        mesh.regions = list(regions.values())
    return mesh


def is_temporal(grid):
    return (
        grid.get("GridType") == "Collection"
        and grid.get("CollectionType") == "Temporal"
    )


def _is_uniform(grid):
    kind = grid.get("GridType")
    return kind == "Uniform" or (not kind and grid.find("Grid") is None)


def find_collection(grid, depth=0):
    """The first temporal collection at or below ``grid``, in document order."""
    if depth > MAX_DEPTH:
        raise ReadError("XDMF: grids are nested too deep")
    if is_temporal(grid):
        return grid
    for child in grid.findall("Grid"):
        found = find_collection(child, depth + 1)
        if found is not None:
            return found
    return None


def series_mesh_grid(grids):
    """The grid beside (or inside) the domain's temporal collection that has the mesh
    of the steps without one."""
    collection = next(filter(is_temporal, grids), None)
    if collection is None:
        return None
    return next(
        (g for g in [*grids, *collection.findall("Grid")] if _is_uniform(g)), None
    )


def _collect(grid, fallback, prefix, step, depth, out):
    """Add the grids without grids of their own at or below ``grid``, named by their
    path; a temporal collection stands for its step ``step``, or its last one."""
    if depth > MAX_DEPTH:
        raise ReadError("XDMF: grids are nested too deep")
    kind = grid.get("GridType", "")
    children = grid.findall("Grid")
    if is_temporal(grid):
        if children:
            child = children[min(step, len(children) - 1)]
            _collect(child, fallback, prefix, step, depth + 1, out)
        return
    name = grid.get("Name", "")
    if not children:
        if kind in ("Collection", "Tree"):
            return
        if kind not in ("", "Uniform"):
            raise ReadError(f"XDMF: a grid of GridType {kind} is not supported")
        out.append(Leaf(grid, fallback, prefix + name))
        return
    if name and depth:
        prefix += name + "/"
    for child in children:
        _collect(child, fallback, prefix, step, depth + 1, out)


def leaves(grids, step):
    """Every grid to read at a step, each with a name of its own."""
    out = []
    mesh_grid = series_mesh_grid(grids)
    temporal = [g for g in grids if is_temporal(g)]
    if not temporal:
        for g in grids:
            _collect(g, None, "", step, 0 if len(grids) == 1 else 1, out)
    for g in temporal:
        more = []
        _collect(g, mesh_grid, "", step, 0, more)
        if (
            len(more) == len(out) == 1
            and more[0].grids[0].find("Topology") is None
            and more[0].grids[0].find("Geometry") is None
        ):
            # Another field of the same mesh: some writers give each its own series.
            out[0].grids.append(more[0].grids[0])
        else:
            out += more
    if not out:
        raise ReadError("XDMF: the document has no grid with a mesh")
    seen = {}
    for i, leaf in enumerate(out):
        if not leaf.has("Topology") and not leaf.has("Geometry"):
            raise ReadError(
                f"XDMF: grid '{leaf.name}' has neither a Topology nor a Geometry"
            )
        if not leaf.name or leaf.name.endswith("/"):
            leaf.name += f"grid_{i}"
        seen[leaf.name] = n = seen.get(leaf.name, -1) + 1
        if n:
            leaf.name += f"_{n}"
    return out


_SECTIONS = ("Topology", "Geometry", "Attribute", "Set", "Information", "Time")


def read_mesh(filename, time_step=0):
    """The mesh of a document, at one step of its time series."""
    from .._pvtk_index import merge_pieces

    doc = Document(filename)
    try:
        grids = doc.grids
        collection = next(
            (c for c in map(find_collection, grids) if c is not None), None
        )
        step = 0
        if collection is not None:
            steps = len(collection.findall("Grid"))
            step = time_step + steps if time_step < 0 else time_step
            if not 0 <= step < steps:
                raise ReadError(
                    f"XDMF: time step {time_step} is out of range; the file has {steps}"
                )
        found = leaves(grids, step)
        in_series = any(map(is_temporal, grids))
        if len(found) == 1:
            if not in_series:
                for c in found[0].grids[0]:
                    if c.tag not in _SECTIONS and "}" not in c.tag:
                        raise ReadError(f"Unknown section '{c.tag}'.")
            return read_leaf(doc, found[0], in_series)

        # Several grids: one mesh of them all, with a cell region per grid, as the
        # blocks of a `.vtm` are read.
        pieces = [read_leaf(doc, leaf, in_series) for leaf in found]
    finally:
        doc.close()
    dim = max(p.points.shape[1] for p in pieces)
    for piece in pieces:
        piece.field_data.pop("meshio:structured:0", None)
        pad = dim - piece.points.shape[1]
        if pad:
            piece.points = np.pad(
                np.asarray(piece.points, dtype=np.float64), ((0, 0), (0, pad))
            )
    return merge_pieces(pieces, [leaf.name for leaf in found])
