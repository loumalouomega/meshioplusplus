"""glTF 2.0 reader -- the Python twin of ``formats/gltf_read.cpp``.

A general reader, not one limited to meshio++'s own output: ``.glb`` and
``.gltf`` (external or ``data:`` buffers), every accessor layout (component
type, ``normalized``, ``byteStride``, sparse), node transforms applied down the
hierarchy, and the writer's root node (up axis, scale, recentring) undone.
``POINTS`` become ``vertex`` cells, ``LINES``/``LINE_STRIP``/``LINE_LOOP``
``line`` cells and ``TRIANGLES``/``TRIANGLE_STRIP``/``TRIANGLE_FAN``
``triangle`` cells, in that block order reversed (triangle, line, vertex).
A node name becomes a cell region, ``_NAME`` attributes become ``point_data``,
``COLOR_0`` becomes ``gltf:color``, ``TEXCOORD_0`` becomes ``uv`` (``v``
flipped back) and a ``POINTS`` primitive's ``NORMAL`` becomes ``normals``.
Draco and meshopt data is decoded with the ``DracoPy`` and ``meshoptimizer``
packages, and refused by name without them.
"""

from __future__ import annotations

import base64
import json
import math
import os
import struct
from urllib.parse import unquote

import numpy as np

from .._common import warn
from .._exceptions import ReadError
from .._mesh import CellBlock, Mesh
from .._regions import Region

_MAX_COUNT = 1 << 27
_MAX_ZEROS = 1 << 26
_MAX_INT = 1 << 40
_HALF_SQRT2 = 0.70710678118654757

_DTYPES = {
    5120: np.dtype("<i1"),
    5121: np.dtype("<u1"),
    5122: np.dtype("<i2"),
    5123: np.dtype("<u2"),
    5125: np.dtype("<u4"),
    5126: np.dtype("<f4"),
}
_TYPES = {
    "SCALAR": 1,
    "VEC2": 2,
    "VEC3": 3,
    "VEC4": 4,
    "MAT2": 4,
    "MAT3": 9,
    "MAT4": 16,
}


def _fail(message):
    raise ReadError("gltf: " + message)


# ---- the JSON accessors ---------------------------------------------------- #


def _object(value, what):
    if not isinstance(value, dict):
        _fail(f"{what} is not an object")
    return value


def _uint(value, what):
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or float(value) != int(value)
        or value < 0
        or value > _MAX_INT
    ):
        _fail(f"{what} is not a non-negative integer")
    return int(value)


def _uint_or(obj, key, default, what):
    if key not in obj:
        return default
    return _uint(obj[key], f"{what}.{key}")


def _list(obj, key):
    value = obj.get(key) if isinstance(obj, dict) else None
    if value is None:
        return []
    if not isinstance(value, list):
        _fail(f"'{key}' is not an array")
    return value


def _numbers(value, count, what):
    if not isinstance(value, list) or len(value) != count:
        _fail(f"{what} is not an array of {count} numbers")
    out = []
    for v in value:
        if (
            isinstance(v, bool)
            or not isinstance(v, (int, float))
            or not math.isfinite(v)
        ):
            _fail(f"{what} holds a value that is not a finite number")
        out.append(float(v))
    return out


# ---- the container --------------------------------------------------------- #


def _load(filename):
    directory = (
        os.path.dirname(os.fspath(filename)) if not hasattr(filename, "read") else ""
    )
    if hasattr(filename, "read"):
        data = filename.read()
    else:
        try:
            with open(filename, "rb") as f:
                data = f.read()
        except OSError as exc:
            raise ReadError(f"gltf: cannot open '{filename}'") from exc
    if isinstance(data, str):
        data = data.encode("utf-8")
    binary = None
    if data[:4] == b"glTF":
        if len(data) < 20:
            _fail("the GLB is truncated")
        version, total = struct.unpack_from("<II", data, 4)
        if version != 2:
            _fail("only GLB version 2 is supported")
        if total > len(data):
            _fail("the GLB header declares more bytes than the file holds")
        pos = 12
        json_bytes = None
        while pos + 8 <= total:
            length, kind = struct.unpack_from("<II", data, pos)
            pos += 8
            if length > total - pos:
                _fail("a GLB chunk runs past the end of the file")
            if json_bytes is None:
                if kind != 0x4E4F534A:
                    _fail("the first GLB chunk is not JSON")
                json_bytes = data[pos : pos + length]
            elif kind == 0x004E4942 and binary is None:
                binary = data[pos : pos + length]
            pos += length + (-length) % 4
        if json_bytes is None:
            _fail("the GLB has no JSON chunk")
        text = json_bytes.rstrip(b" \x00")
    else:
        name = os.fspath(filename) if not hasattr(filename, "read") else ""
        if name.lower().endswith(".glb"):
            _fail(f"'{name}' has the .glb suffix but not the GLB magic")
        text = data
    try:
        root = json.loads(text.decode("utf-8-sig"))
    except ValueError as exc:
        raise ReadError(f"gltf: invalid JSON ({exc})") from exc
    if not isinstance(root, dict):
        _fail("the document is not a JSON object")
    asset = root.get("asset")
    version = asset.get("version") if isinstance(asset, dict) else None
    if not isinstance(version, str) or not version.startswith("2."):
        _fail("not a glTF 2.x document (asset.version)")
    return root, binary, directory


def _uri_bytes(uri, directory):
    if uri.startswith("data:"):
        comma = uri.find(",")
        header = "" if comma < 0 else uri[5:comma]
        if not header.endswith(";base64"):
            _fail("a data: URI that is not base64")
        try:
            return base64.b64decode(uri[comma + 1 :] + "===", validate=False)
        except ValueError as exc:
            raise ReadError("gltf: a data: URI is not valid base64") from exc
    path = unquote(uri)
    if not path or path[0] in "/\\" or "://" in path or "\\" in path or ":" in path:
        _fail(f"the buffer URI '{uri}' is not a relative file path")
    if any(part == ".." for part in path.split("/")):
        _fail(f"the buffer URI '{uri}' leaves the file's directory")
    try:
        with open(os.path.join(directory, path), "rb") as f:
            return f.read()
    except OSError as exc:
        raise ReadError(f"gltf: cannot open '{path}'") from exc


def _buffers(root, binary, directory):
    out = []
    for i, b in enumerate(_list(root, "buffers")):
        b = _object(b, f"buffers[{i}]")
        length = _uint_or(b, "byteLength", 0, "buffer")
        uri = b.get("uri")
        ext = b.get("extensions")
        mx = _meshopt_extension(ext)
        if uri is None and isinstance(mx, dict) and mx.get("fallback") is True:
            out.append(None)  # a meshopt fallback buffer: no bytes
            continue
        if uri is None:
            if i != 0 or binary is None:
                _fail(f"buffer {i} has no uri and no GLB BIN chunk")
            data = binary
        else:
            if not isinstance(uri, str):
                _fail("a buffer uri is not a string")
            data = _uri_bytes(uri, directory)
        if len(data) < length:
            _fail(f"buffer {i} is shorter than its byteLength")
        out.append(data)
    return out


# ---- accessors ------------------------------------------------------------- #


def _span(ctx, view, byte_offset, elem_size, count, use_view_stride):
    views = _list(ctx.root, "bufferViews")
    if view >= len(views):
        _fail("a bufferView index is out of range")
    v = _object(views[view], f"bufferViews[{view}]")
    ext = v.get("extensions")
    mx = _meshopt_extension(ext)
    if mx is not None:
        data = _meshopt_view(ctx, view, _object(mx, "meshopt view"))
        offset, length = 0, len(data)
    else:
        buffer = _uint_or(v, "buffer", -1, "bufferView")
        if buffer < 0 or buffer >= len(ctx.buffers):
            _fail("a bufferView names a buffer that does not exist")
        data = ctx.buffers[buffer]
        if data is None:
            _fail("a bufferView reads a meshopt fallback buffer, which holds no data")
        offset = _uint_or(v, "byteOffset", 0, "bufferView")
        length = _uint_or(v, "byteLength", 0, "bufferView")
        if offset + length > len(data):
            _fail("a bufferView runs past the end of its buffer")
    stride = elem_size
    if use_view_stride:
        s = _uint_or(v, "byteStride", 0, "bufferView")
        if s:
            if s < elem_size or s > (1 << 20):
                _fail("a bufferView byteStride is out of range")
            stride = s
    if count > 0 and byte_offset + (count - 1) * stride + elem_size > length:
        _fail("an accessor runs past the end of its bufferView")
    return data, offset + byte_offset, stride


def _meshopt_extension(extensions):
    """The meshopt member of an ``extensions`` object: the ratified KHR extension,
    whose members are the EXT one's, or the EXT one itself."""
    if not isinstance(extensions, dict):
        return None
    for name in ("KHR_meshopt_compression", "EXT_meshopt_compression"):
        if name in extensions:
            return extensions[name]
    return None


def _decode_color(data, stride):
    """The COLOR filter of KHR_meshopt_compression, which the package lacks:
    YCoCg with the scale in the top bit of alpha, to normalized RGBA."""
    kind, signed = (np.uint8, np.int8) if stride == 4 else (np.uint16, np.int16)
    rows = np.frombuffer(data.tobytes(), kind).reshape(-1, 4)
    scale = rows[:, 3].astype(np.int32)
    for shift in (1, 2, 4, 8):
        scale |= scale >> shift
    y = rows[:, 0].astype(np.int32)
    co = rows[:, 1].astype(signed).astype(np.int32)
    cg = rows[:, 2].astype(signed).astype(np.int32)
    alpha = rows[:, 3].astype(np.int32)
    alpha = ((alpha << 1) & scale) | (alpha & 1)
    out = np.stack([y + co - cg, y + cg, y - co - cg, alpha], axis=1)
    factor = np.float32(np.iinfo(kind).max) / np.maximum(scale, 1).astype(np.float32)
    out = out.astype(np.float32) * factor[:, None] + np.float32(0.5)
    return out.astype(np.int32).astype(kind).view(np.uint8).reshape(-1)


def _meshopt_view(ctx, view, ext):
    """A buffer view compressed with meshopt, decoded once.

    Uses the ``meshoptimizer`` package (twin of ``gltfr_meshopt_view``); only
    its float32 vertex path and its uint32 index buffers, whose allocations
    hold the decoded bytes, are called.
    """
    if view in ctx.decoded:
        return ctx.decoded[view]
    try:
        import meshoptimizer
    except ImportError:
        _fail(
            "meshopt compression needs the meshoptimizer package (or a core "
            "built with MESHIOPLUSPLUS_WITH_MESHOPT)"
        )
    buffer = _uint_or(ext, "buffer", -1, "meshopt view")
    if buffer < 0 or buffer >= len(ctx.buffers) or ctx.buffers[buffer] is None:
        _fail("a meshopt buffer view names no buffer with data")
    offset = _uint_or(ext, "byteOffset", 0, "meshopt view")
    length = _uint_or(ext, "byteLength", 0, "meshopt view")
    stride = _uint_or(ext, "byteStride", 0, "meshopt view")
    count = _uint_or(ext, "count", 0, "meshopt view")
    src = ctx.buffers[buffer]
    if offset > len(src) or length > len(src) - offset:
        _fail("a meshopt buffer view runs past the end of its buffer")
    # the densest stream is a run of equal vertices, two bits for 256 bytes
    if (
        count > _MAX_COUNT
        or stride == 0
        or stride > 256
        or count * stride > (length + 1) * 1024
    ):
        _fail("a meshopt buffer view has a count or byteStride out of range")
    mode = ext.get("mode")
    mode = mode if isinstance(mode, str) else ""
    filt = ext.get("filter")
    filt = filt if isinstance(filt, str) else "NONE"
    data = bytes(src[offset : offset + length])
    try:
        if mode == "ATTRIBUTES":
            if stride % 4:
                _fail("a meshopt ATTRIBUTES byteStride is not a multiple of 4")
            out = np.zeros(count * stride, dtype=np.uint8)
            if count:
                out = meshoptimizer.decode_vertex_buffer(count, stride, data)
                out = np.ascontiguousarray(out).view(np.uint8).reshape(-1)
        elif mode in ("TRIANGLES", "INDICES"):
            if stride not in (2, 4):
                _fail("a meshopt index byteStride is not 2 or 4")
            if mode == "TRIANGLES" and count % 3:
                _fail("a meshopt TRIANGLES count is not a multiple of 3")
            out = np.zeros(count * stride, dtype=np.uint8)
            if count:
                fn = (
                    meshoptimizer.decode_index_buffer
                    if mode == "TRIANGLES"
                    else meshoptimizer.decode_index_sequence
                )
                idx = np.ascontiguousarray(fn(count, stride, data), dtype=np.uint32)
                # the decoder packs 2-byte indices at the start of its buffer
                out = idx.view(np.uint8)[: count * stride].copy()
        else:
            _fail(f"unknown meshopt mode '{mode}'")
        if filt != "NONE":
            if mode != "ATTRIBUTES":
                _fail("a meshopt filter on index data")
            if filt == "OCTAHEDRAL" and stride in (4, 8):
                out = meshoptimizer.decode_filter_oct(out, count, stride)
            elif filt == "QUATERNION" and stride == 8:
                out = meshoptimizer.decode_filter_quat(out, count, stride)
            elif filt == "EXPONENTIAL":
                out = meshoptimizer.decode_filter_exp(out, count, stride)
            elif filt == "COLOR" and stride in (4, 8):
                out = _decode_color(out, stride)
            else:
                _fail(f"meshopt filter '{filt}' does not fit a byteStride of {stride}")
    except (RuntimeError, ValueError) as exc:
        if isinstance(exc, ReadError):
            raise
        _fail("a meshopt buffer view does not decode")
    ctx.decoded[view] = out.tobytes()
    return ctx.decoded[view]


def _draco(ctx, ext, attrs):
    """A KHR_draco_mesh_compression primitive, decoded with DracoPy.

    Returns (number of points, triangle list or None, {semantic: _Accessor});
    twin of ``gltfr_draco``.
    """
    try:
        import DracoPy
    except ImportError:
        _fail(
            "KHR_draco_mesh_compression needs the DracoPy package (or a core built "
            "with MESHIOPLUSPLUS_WITH_DRACO)"
        )
    if "bufferView" not in ext:
        _fail("KHR_draco_mesh_compression has no bufferView")
    vi = _uint(ext["bufferView"], "KHR_draco_mesh_compression.bufferView")
    views = _list(ctx.root, "bufferViews")
    if vi >= len(views):
        _fail("a bufferView index is out of range")
    length = _uint_or(_object(views[vi], "bufferView"), "byteLength", 0, "bufferView")
    buf, offset, _ = _span(ctx, vi, 0, 1, length, False)
    try:
        cloud = DracoPy.decode(bytes(buf[offset : offset + length]))
    except Exception as exc:  # DracoPy raises its own failure types
        _fail(f"a Draco buffer does not decode: {exc}")
    npoints = len(np.asarray(cloud.points).reshape(-1, 3))
    if npoints > _MAX_COUNT:
        _fail("a Draco buffer holds too many points")
    faces = getattr(cloud, "faces", None)
    index = np.asarray(faces, dtype=np.int64).reshape(-1) if faces is not None else None
    out = {}
    accessors = _list(ctx.root, "accessors")
    ids = _object(ext.get("attributes"), "KHR_draco_mesh_compression.attributes")
    for key, uid in ids.items():
        if key not in attrs:
            continue
        attr = cloud.get_attribute_by_unique_id(_uint(uid, "Draco attribute id"))
        if attr is None:
            _fail(f"the Draco buffer has no attribute for {key}")
        ai = _uint(attrs[key], key)
        if ai >= len(accessors):
            _fail("an accessor index is out of range")
        a = _object(accessors[ai], "accessor")
        kind = a.get("type")
        if not isinstance(kind, str):
            _fail("an accessor has no type")
        if kind not in _TYPES:
            _fail(f"unknown accessor type '{kind}'")
        acc = _Accessor()
        acc.ncomp = _TYPES[kind]
        acc.component_type = _uint_or(a, "componentType", 0, "accessor")
        if acc.component_type not in _DTYPES:
            _fail(f"unknown componentType {acc.component_type}")
        name = a.get("name")
        acc.name = name if isinstance(name, str) else ""
        if attr["num_components"] != acc.ncomp:
            _fail(
                f"the Draco attribute for {key} has {attr['num_components']} "
                f"components, its accessor {acc.ncomp}"
            )
        raw = np.asarray(attr["data"])
        acc.count = npoints
        values = raw.astype(np.float64).reshape(npoints, acc.ncomp)
        if a.get("normalized") is True and raw.dtype.kind != "f":
            values = _normalize(values, acc.component_type)
        acc.values = values
        out[key] = acc
    return npoints, index, out


def _normalize(values, component_type):
    if component_type == 5120:
        return np.maximum(values / 127.0, -1.0)
    if component_type == 5121:
        return values / 255.0
    if component_type == 5122:
        return np.maximum(values / 32767.0, -1.0)
    if component_type == 5123:
        return values / 65535.0
    return values


def _strided(buf, offset, stride, count, ncomp, dtype):
    if count == 0:
        return np.zeros((0, ncomp), dtype=np.float64)
    arr = np.ndarray(
        shape=(count, ncomp),
        dtype=dtype,
        buffer=buf,
        offset=offset,
        strides=(stride, dtype.itemsize),
    )
    return arr.astype(np.float64)


class _Accessor:
    __slots__ = ("count", "ncomp", "component_type", "name", "values")


def _read_accessor(ctx, index):
    accessors = _list(ctx.root, "accessors")
    if index >= len(accessors):
        _fail("an accessor index is out of range")
    a = _object(accessors[index], f"accessors[{index}]")
    out = _Accessor()
    count = _uint_or(a, "count", 0, "accessor")
    if count > _MAX_COUNT:
        _fail("an accessor count is too large")
    out.count = count
    kind = a.get("type")
    if not isinstance(kind, str):
        _fail("an accessor has no type")
    if kind not in _TYPES:
        _fail(f"unknown accessor type '{kind}'")
    out.ncomp = _TYPES[kind]
    out.component_type = _uint_or(a, "componentType", 0, "accessor")
    if out.component_type not in _DTYPES:
        _fail(f"unknown componentType {out.component_type}")
    dtype = _DTYPES[out.component_type]
    normalized = a.get("normalized") is True
    name = a.get("name")
    out.name = name if isinstance(name, str) else ""
    if kind.startswith("MAT"):
        _fail("matrix accessors are not supported as vertex data")

    n = count * out.ncomp
    if "bufferView" not in a and n > _MAX_ZEROS:
        _fail("an accessor without a bufferView is too large")
    values = np.zeros((count, out.ncomp), dtype=np.float64)
    if "bufferView" in a:
        elem = dtype.itemsize * out.ncomp
        buf, offset, stride = _span(
            ctx,
            _uint(a["bufferView"], "accessor.bufferView"),
            _uint_or(a, "byteOffset", 0, "accessor"),
            elem,
            count,
            True,
        )
        values = _strided(buf, offset, stride, count, out.ncomp, dtype)
        if normalized:
            values = _normalize(values, out.component_type)
    sparse = a.get("sparse")
    if sparse is not None:
        sparse = _object(sparse, "sparse")
        scount = _uint_or(sparse, "count", 0, "sparse")
        if scount > count:
            _fail("a sparse accessor has more entries than elements")
        idx = _object(sparse.get("indices"), "sparse.indices")
        val = _object(sparse.get("values"), "sparse.values")
        itype = _uint_or(idx, "componentType", 0, "sparse.indices")
        if itype not in (5121, 5123, 5125):
            _fail("sparse indices must be unsigned")
        idtype = _DTYPES[itype]
        ib, ioff, _ = _span(
            ctx,
            _uint_or(idx, "bufferView", -1, "sparse.indices"),
            _uint_or(idx, "byteOffset", 0, "sparse.indices"),
            idtype.itemsize,
            scount,
            False,
        )
        elem = dtype.itemsize * out.ncomp
        vb, voff, _ = _span(
            ctx,
            _uint_or(val, "bufferView", -1, "sparse.values"),
            _uint_or(val, "byteOffset", 0, "sparse.values"),
            elem,
            scount,
            False,
        )
        at = _strided(ib, ioff, idtype.itemsize, scount, 1, idtype)[:, 0]
        if at.size and at.max() >= count:
            _fail("a sparse index is out of range")
        sv = _strided(vb, voff, elem, scount, out.ncomp, dtype)
        if normalized:
            sv = _normalize(sv, out.component_type)
        values = values.copy()
        values[at.astype(np.int64)] = sv
    out.values = values
    return out


# ---- transforms ------------------------------------------------------------ #


def _node_matrix(node):
    """Row-major 4x4 matrix of a node (the transpose of glTF's column-major)."""
    if "matrix" in node:
        v = _numbers(node["matrix"], 16, "node.matrix")
        return np.array(v, dtype=np.float64).reshape(4, 4).T
    t = [0.0, 0.0, 0.0]
    s = [1.0, 1.0, 1.0]
    q = [0.0, 0.0, 0.0, 1.0]
    if "translation" in node:
        t = _numbers(node["translation"], 3, "node.translation")
    if "scale" in node:
        s = _numbers(node["scale"], 3, "node.scale")
    if "rotation" in node:
        q = _numbers(node["rotation"], 4, "node.rotation")
    norm = math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
    if not norm > 0.0:
        _fail("a node rotation is the zero quaternion")
    x, y, z, w = (c / norm for c in q)
    m = np.eye(4)
    m[0, 0] = (1 - 2 * (y * y + z * z)) * s[0]
    m[1, 0] = (2 * (x * y + z * w)) * s[0]
    m[2, 0] = (2 * (x * z - y * w)) * s[0]
    m[0, 1] = (2 * (x * y - z * w)) * s[1]
    m[1, 1] = (1 - 2 * (x * x + z * z)) * s[1]
    m[2, 1] = (2 * (y * z + x * w)) * s[1]
    m[0, 2] = (2 * (x * z + y * w)) * s[2]
    m[1, 2] = (2 * (y * z - x * w)) * s[2]
    m[2, 2] = (1 - 2 * (x * x + y * y)) * s[2]
    m[0, 3], m[1, 3], m[2, 3] = t
    return m


def _writer_root(node):
    """The source-space offset of the writer's root node ``meshio++``, or None."""
    if node.get("name") != "meshio++" or "mesh" in node or "matrix" in node:
        return None
    t = [0.0, 0.0, 0.0]
    s = 1.0
    up = 2  # 0 = Z up, 1 = X up, 2 = Y up (no rotation)
    if "rotation" in node:
        q = _numbers(node["rotation"], 4, "node.rotation")

        def close(a, b, c, d):
            tol = 1e-9
            same = all(abs(x - y) < tol for x, y in zip(q, (a, b, c, d)))
            flip = all(abs(x + y) < tol for x, y in zip(q, (a, b, c, d)))
            return same or flip

        if close(-_HALF_SQRT2, 0, 0, _HALF_SQRT2):
            up = 0
        elif close(0, 0, _HALF_SQRT2, _HALF_SQRT2):
            up = 1
        elif not close(0, 0, 0, 1):
            return None
    if "scale" in node:
        n = _numbers(node["scale"], 3, "node.scale")
        if not n[0] > 0.0 or n[1] != n[0] or n[2] != n[0]:
            return None
        s = n[0]
    if "translation" in node:
        t = _numbers(node["translation"], 3, "node.translation")
    if up == 0:
        offset = [t[0] / s, -t[2] / s, t[1] / s]
    elif up == 1:
        offset = [t[1] / s, -t[0] / s, t[2] / s]
    else:
        offset = [t[0] / s, t[1] / s, t[2] / s]
    return [o + 0.0 for o in offset]


# ---- the mesh -------------------------------------------------------------- #


class _State:
    def __init__(self, want_data, arrays):
        self.points = []  # list of (n, 3) arrays
        self.npoints = 0
        self.cells = ([], [], [])  # triangle, line, vertex: lists of int64 rows
        self.cell_counts = [0, 0, 0]
        self.regions = {}  # name -> ([tri ids], [line ids], [vertex ids])
        self.fields = {}  # name -> [ncomp, [chunks], dropped]
        self.feature_meta = {}
        self.warned = set()
        self.morph_weights = []  # the first morphed mesh's default weights
        self.morph_nodes = set()  # the nodes whose mesh has that many targets
        self.want_data = want_data
        self.arrays = arrays

    def wants(self, name):
        return self.arrays is None or name in self.arrays


def _field_name(attr, accessor, mode):
    if attr == "COLOR_0":
        return "gltf:color"
    if attr == "NORMAL":
        return "normals" if mode == 0 else ""
    if attr == "TEXCOORD_0":
        return "uv" if accessor.ncomp == 2 else ""
    if len(attr) > 1 and attr[0] == "_":
        return accessor.name or attr[1:]
    return ""


def _primitive(ctx, prim, world, offset, region, state):
    mode = _uint_or(prim, "mode", 4, "primitive")
    if mode > 6:
        _fail(f"unknown primitive mode {mode}")
    attrs = _object(prim.get("attributes"), "primitive.attributes")
    if "POSITION" not in attrs:
        if "noposition" not in state.warned:
            state.warned.add("noposition")
            warn("gltf: a primitive without POSITION is skipped.")
        return
    # A Draco primitive decodes its own points, triangles and attributes.
    draco = None
    ext = prim.get("extensions")
    if isinstance(ext, dict) and "KHR_draco_mesh_compression" in ext:
        if mode not in (0, 4, 5):
            _fail("a Draco primitive is not POINTS, TRIANGLES or TRIANGLE_STRIP")
        draco = _draco(ctx, _object(ext["KHR_draco_mesh_compression"], "draco"), attrs)

    def accessor(key, ref):
        if draco is not None and key in draco[2]:
            return draco[2][key]
        return _read_accessor(ctx, _uint(ref, key))

    pos = accessor("POSITION", attrs["POSITION"])
    if pos.ncomp != 3:
        _fail("POSITION is not VEC3")
    nv = pos.count
    base = state.npoints
    if base + nv > _MAX_COUNT:
        _fail("the file holds too many vertices")

    if draco is not None and mode != 0:
        if draco[1] is None:
            _fail("a Draco TRIANGLES primitive decodes to a point cloud")
        index = draco[1]
        if index.size and index.max() >= nv:
            _fail("an index is out of range")
        mode = 4  # Draco gives a triangle list
    elif draco is not None:
        index = np.arange(nv, dtype=np.int64)
    elif "indices" in prim:
        acc = _read_accessor(ctx, _uint(prim["indices"], "indices"))
        if acc.ncomp != 1 or acc.component_type not in (5121, 5123, 5125):
            _fail("indices must be unsigned SCALAR")
        flat = acc.values[:, 0]
        if flat.size and flat.max() >= nv:
            _fail("an index is out of range")
        index = flat.astype(np.int64)
    else:
        index = np.arange(nv, dtype=np.int64)

    p = pos.values @ world[:3, :3].T + world[:3, 3] + np.asarray(offset)
    if not np.all(np.isfinite(p)):
        _fail("a vertex position is not finite")
    state.points.append(p + 0.0)
    state.npoints += nv

    local = {}
    consumed_attrs = set()
    if state.want_data:
        pext = prim.get("extensions")
        if isinstance(pext, dict) and "EXT_mesh_features" in pext:
            mf_obj = _object(pext["EXT_mesh_features"], "EXT_mesh_features")
            for fi, fid_raw in enumerate(_list(mf_obj, "featureIds")):
                fid = _object(fid_raw, "EXT_mesh_features.featureIds")
                if "featureCount" not in fid:
                    _fail("EXT_mesh_features.featureIds entry has no featureCount")
                _uint(fid["featureCount"], "featureId.featureCount")
                lb = fid.get("label")
                label = lb if isinstance(lb, str) and lb else str(fi)
                name = f"gltf:feature_id:{label}"
                if "attribute" in fid:
                    akey = (
                        f"_FEATURE_ID_{_uint(fid['attribute'], 'featureId.attribute')}"
                    )
                    consumed_attrs.add(akey)
                    if akey not in attrs:
                        _fail(f"EXT_mesh_features names missing attribute {akey}")
                    if state.wants(name):
                        acc = accessor(akey, attrs[akey])
                        if acc.count != nv or acc.ncomp != 1:
                            _fail(
                                f"EXT_mesh_features attribute {akey} "
                                "must be one SCALAR per vertex"
                            )
                        local[name] = acc.values
                elif "texture" in fid:
                    if "ext_mf_tex" not in state.warned:
                        state.warned.add("ext_mf_tex")
                        warn("gltf: EXT_mesh_features texture feature IDs are skipped.")
                    continue
                else:
                    if state.wants(name):
                        local[name] = np.arange(nv, dtype=np.float64).reshape(-1, 1)
                if "propertyTable" in fid:
                    state.feature_meta.setdefault(
                        f"{name}:property_table",
                        int(_uint(fid["propertyTable"], "featureId.propertyTable")),
                    )
                if "nullFeatureId" in fid:
                    state.feature_meta.setdefault(
                        f"{name}:null",
                        int(_uint(fid["nullFeatureId"], "featureId.nullFeatureId")),
                    )
        for key, ref in attrs.items():
            if key == "POSITION" or key in consumed_attrs or isinstance(ref, bool):
                continue
            if not isinstance(ref, (int, float)):
                continue
            if not key or (
                key[0] != "_" and key not in ("COLOR_0", "NORMAL", "TEXCOORD_0")
            ):
                continue
            acc = accessor(key, ref)
            if acc.count != nv:
                _fail(f"attribute {key} does not have one value per vertex")
            name = _field_name(key, acc, mode)
            if not name or acc.ncomp > 4 or not state.wants(name):
                continue
            if name in local:
                if "dup:" + name not in state.warned:
                    state.warned.add("dup:" + name)
                    warn(f"gltf: two attributes map to '{name}'; the first is kept.")
                continue
            values = acc.values
            if key == "TEXCOORD_0":  # back to a bottom-left origin
                values = values.astype(np.float64, copy=True)
                values[:, 1] = 1.0 - values[:, 1]
            local[name] = values
        # morph targets: POSITION displacements, turned like directions
        targets = prim.get("targets")
        if targets is not None and not isinstance(targets, list):
            _fail("primitive.targets is not an array")
        for k, target in enumerate(targets or []):
            target = _object(target, "primitive.targets")
            name = f"gltf:morph:{k}"
            if "POSITION" not in target or not state.wants(name):
                continue
            acc = _read_accessor(ctx, _uint(target["POSITION"], "targets.POSITION"))
            if acc.ncomp != 3 or acc.count != nv:
                _fail("a morph target's POSITION is not one VEC3 per vertex")
            local[name] = acc.values @ world[:3, :3].T + 0.0
    for name, values in local.items():
        entry = state.fields.get(name)
        if entry is None:
            entry = [values.shape[1], [], False]
            if base:
                entry[1].append(np.full((base, values.shape[1]), np.nan))
            state.fields[name] = entry
        elif entry[0] != values.shape[1] and not entry[2]:
            entry[2] = True
            warn(
                f"gltf: attribute '{name}' changes its component count between "
                "primitives; dropped."
            )
    for name, entry in state.fields.items():
        values = local.get(name)
        if values is not None and values.shape[1] == entry[0]:
            entry[1].append(values)
        else:
            entry[1].append(np.full((nv, entry[0]), np.nan))

    n = len(index)
    kind = 0
    cells = np.zeros((0, 3), dtype=np.int64)
    if mode == 0:
        kind, cells = 2, index.reshape(-1, 1)
    elif mode == 1:
        if n % 2:
            _fail("a LINES primitive has an odd number of indices")
        kind, cells = 1, index.reshape(-1, 2)
    elif mode in (2, 3):
        kind = 1
        cells = (
            np.stack([index[:-1], index[1:]], axis=1)
            if n > 1
            else np.zeros((0, 2), np.int64)
        )
        if mode == 2 and n > 2:
            cells = np.vstack([cells, [[index[-1], index[0]]]])
    elif mode == 4:
        if n % 3:
            _fail("a TRIANGLES primitive has a count that is not a multiple of 3")
        cells = index.reshape(-1, 3)
    elif mode == 5:
        if n >= 3:
            a, b, c = index[:-2], index[1:-1], index[2:]
            odd = (np.arange(n - 2) % 2) == 1
            first = np.where(odd, b, a)
            second = np.where(odd, a, b)
            keep = (a != b) & (b != c) & (a != c)
            cells = np.stack([first, second, c], axis=1)[keep]
    else:
        if n >= 3:
            a, b, c = np.full(n - 2, index[0]), index[1:-1], index[2:]
            keep = (a != b) & (b != c) & (a != c)
            cells = np.stack([a, b, c], axis=1)[keep]
    cells = cells.astype(np.int64) + base
    state.cells[kind].append(cells)
    first_id = state.cell_counts[kind]
    state.cell_counts[kind] += len(cells)
    if region and region not in ("unassigned", "mesh"):
        entry = state.regions.setdefault(region, ([], [], []))
        entry[kind].append(np.arange(first_id, first_id + len(cells), dtype=np.int64))


def _walk(ctx, node_index, parent, offset, visited, state):
    nodes = _list(ctx.root, "nodes")
    if node_index >= len(nodes):
        _fail("a node index is out of range")
    if node_index in visited:
        _fail("the node graph is not a forest (a node is reached twice)")
    visited.add(node_index)
    node = _object(nodes[node_index], f"nodes[{node_index}]")
    world = parent @ _node_matrix(node)
    if "mesh" in node:
        meshes = _list(ctx.root, "meshes")
        mi = _uint(node["mesh"], "node.mesh")
        if mi >= len(meshes):
            _fail("a mesh index is out of range")
        m = _object(meshes[mi], f"meshes[{mi}]")
        name = node.get("name")
        region = name if isinstance(name, str) else ""
        targets = 0
        for prim in _list(m, "primitives"):
            prim = _object(prim, "primitive")
            targets = max(targets, len(_list(prim, "targets")))
            _primitive(ctx, prim, world, offset, region, state)
        if targets and (not state.morph_nodes or len(state.morph_weights) == targets):
            # The node's weights override the mesh's; both default to zero.
            w = node.get("weights", m.get("weights"))
            weights = [0.0] * targets
            if w is not None:
                weights = _numbers(w, targets, "mesh.weights")
            if not state.morph_nodes:
                state.morph_weights = list(weights)
            elif list(weights) != state.morph_weights and "weights" not in state.warned:
                state.warned.add("weights")
                warn(
                    "gltf: meshes disagree on their morph weights; the first are kept."
                )
            state.morph_nodes.add(node_index)
        elif targets and "ntargets" not in state.warned:
            state.warned.add("ntargets")
            warn("gltf: meshes disagree on their number of morph targets.")
    children = node.get("children")
    if children is not None:
        if not isinstance(children, list):
            _fail("node.children is not an array")
        for c in children:
            _walk(ctx, _uint(c, "node.children"), world, offset, visited, state)


def _importable(module):
    import importlib.util

    return importlib.util.find_spec(module) is not None


class _Ctx:
    def __init__(self, root, buffers):
        self.root = root
        self.buffers = buffers
        self.decoded = {}  # meshopt buffer views, by index


def read(filename, points_only=False, arrays=None, weld=False, time_step=0):
    """Read a glTF 2.0 / GLB file (the Python twin of ``read_gltf``)."""
    root, binary, directory = _load(filename)
    for ext in _list(root, "extensionsRequired"):
        if ext == "KHR_draco_mesh_compression" and not _importable("DracoPy"):
            _fail(
                "KHR_draco_mesh_compression needs the DracoPy package (or a core "
                "built with MESHIOPLUSPLUS_WITH_DRACO)"
            )
        if ext in (
            "EXT_meshopt_compression",
            "KHR_meshopt_compression",
        ) and not _importable("meshoptimizer"):
            _fail(
                f"{ext} needs the meshoptimizer package (or a core "
                "built with MESHIOPLUSPLUS_WITH_MESHOPT)"
            )
    ctx = _Ctx(root, _buffers(root, binary, directory))
    state = _State(not points_only and arrays != [], arrays)
    if arrays is not None:
        state.arrays = set(arrays)

    nodes = _list(root, "nodes")
    scenes = _list(root, "scenes")
    if scenes:
        si = _uint_or(root, "scene", 0, "document")
        if si >= len(scenes):
            _fail("the default scene index is out of range")
        roots = [
            _uint(n, "scene.nodes")
            for n in _list(_object(scenes[si], "scene"), "nodes")
        ]
    else:
        children = set()
        for n in nodes:
            for c in _list(n, "children"):
                children.add(_uint(c, "node.children"))
        roots = [i for i in range(len(nodes)) if i not in children]

    visited = set()
    zero = [0.0, 0.0, 0.0]
    for r in roots:
        if r >= len(nodes):
            _fail("a scene names a node that does not exist")
        node = _object(nodes[r], "node")
        offset = _writer_root(node) if len(roots) == 1 else None
        if offset is not None:
            visited.add(r)
            for c in _list(node, "children"):
                _walk(ctx, _uint(c, "node.children"), np.eye(4), offset, visited, state)
        else:
            _walk(ctx, r, np.eye(4), zero, visited, state)

    times, table, other_channels = _weights_animation(ctx, state)
    skipped = ["animations"] if other_channels else []
    if _list(root, "skins"):
        skipped.append("skins")
    if len(_list(root, "images")) > 1:
        skipped.append("images beyond the first")
    if skipped:
        warn("gltf: " + ", ".join(skipped) + " are skipped.")

    n = state.npoints
    points = np.vstack(state.points) if state.points else np.zeros((0, 3))
    fields = {}
    for name, (ncomp, chunks, dropped) in state.fields.items():
        if not dropped:
            fields[name] = np.vstack(chunks) if chunks else np.zeros((0, ncomp))
    cells = []
    for k in range(3):
        cells.append(
            np.vstack(state.cells[k])
            if state.cells[k]
            else np.zeros((0, (3, 2, 1)[k]), dtype=np.int64)
        )

    active_step = 0
    if times is not None and len(times) > 0:
        nsteps = len(times)
        step = int(time_step)
        if step < 0:
            step += nsteps
        if step < 0 or step >= nsteps:
            _fail(f"time_step {time_step} is out of range for {nsteps} steps")
        active_step = step
        nk = len(state.morph_weights)
        for k in range(nk):
            w = float(table[active_step, k])
            if w == 0.0:
                continue
            delta = fields.get(f"gltf:morph:{k}")
            if delta is None or delta.shape != (n, 3):
                continue
            mask = np.isfinite(delta)
            points = np.where(mask, (points + w * delta) + 0.0, points)

    if weld and n:
        _, first, inverse = np.unique(
            points + 0.0, axis=0, return_index=True, return_inverse=True
        )
        inverse = np.asarray(inverse).reshape(-1)
        # Keep first-occurrence order, as the core does.
        order = np.argsort(first, kind="stable")
        rank = np.empty_like(order)
        rank[order] = np.arange(len(order))
        remap = rank[inverse]
        keep = first[order]
        points = points[keep]
        fields = {k: v[keep] for k, v in fields.items()}
        cells = [remap[c] if len(c) else c for c in cells]
        n = len(keep)

    blocks = []
    offsets = [0, 0, 0]
    total = 0
    for k, name in enumerate(("triangle", "line", "vertex")):
        offsets[k] = total
        if len(cells[k]):
            total += len(cells[k])
            blocks.append(CellBlock(name, cells[k].astype(np.int64)))
    point_data = {}
    for name, values in fields.items():
        point_data[name] = values[:, 0] if values.shape[1] == 1 else values
    regions = []
    for name in sorted(state.regions):
        ids = []
        for k in range(3):
            for chunk in state.regions[name][k]:
                ids.append(chunk + offsets[k])
        entries = np.concatenate(ids) if ids else np.zeros(0, dtype=np.int64)
        regions.append(Region(name, "cell", entries))
    field_data = _texture(ctx, directory) if state.want_data else {}
    if state.want_data:
        for k, v in state.feature_meta.items():
            if state.wants(k):
                field_data[k] = np.array([v], dtype=np.int64)
        _structural_metadata(ctx, state, field_data)
    if state.want_data and state.morph_nodes:
        field_data["gltf:morph:weights"] = np.asarray(
            state.morph_weights, dtype=np.float64
        )
        if times is not None:
            field_data["gltf:morph:times"] = times
            field_data["gltf:morph:animation"] = table
            if state.wants("meshio:time"):
                field_data["meshio:time"] = np.array(
                    [times[active_step]], dtype=np.float64
                )
    mesh = Mesh(
        points,
        blocks,
        point_data=point_data or None,
        field_data=field_data or None,
        regions=regions or None,
    )
    if times is not None and len(times) > 0:
        mesh.time_values = times.copy()
    return mesh


_SM_COMP = {
    "INT8": (np.dtype("<i1"), 1, True, False, 127.0),
    "UINT8": (np.dtype("<u1"), 1, False, False, 255.0),
    "INT16": (np.dtype("<i2"), 2, True, False, 32767.0),
    "UINT16": (np.dtype("<u2"), 2, False, False, 65535.0),
    "INT32": (np.dtype("<i4"), 4, True, False, 2147483647.0),
    "UINT32": (np.dtype("<u4"), 4, False, False, 4294967295.0),
    "INT64": (np.dtype("<i8"), 8, True, False, 9223372036854775807.0),
    "UINT64": (np.dtype("<u8"), 8, False, False, 18446744073709551615.0),
    "FLOAT32": (np.dtype("<f4"), 4, True, True, 1.0),
    "FLOAT64": (np.dtype("<f8"), 8, True, True, 1.0),
}

_SM_TYPE_COMP = {
    "SCALAR": 1,
    "VEC2": 2,
    "VEC3": 3,
    "VEC4": 4,
    "MAT2": 4,
    "MAT3": 9,
    "MAT4": 16,
}


def _sm_transform(pval, pdef, key, total_comp, default):
    v = pval.get(key)
    if v is None:
        v = pdef.get(key)
    if v is None:
        return np.full(total_comp, default, dtype=np.float64), False
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return np.full(total_comp, float(v), dtype=np.float64), True
    if isinstance(v, list):
        return (
            np.asarray(
                _numbers(v, total_comp, f"EXT_structural_metadata.{key}"),
                dtype=np.float64,
            ),
            True,
        )
    _fail(f"EXT_structural_metadata {key} must be a number or array")


def _structural_metadata(ctx, state, field_data):
    root_ext = ctx.root.get("extensions")
    if not isinstance(root_ext, dict) or "EXT_structural_metadata" not in root_ext:
        return
    sm_obj = _object(root_ext["EXT_structural_metadata"], "EXT_structural_metadata")
    schema_val = sm_obj.get("schema")
    if schema_val is None:
        if "schemaUri" in sm_obj and "ext_sm_uri" not in state.warned:
            state.warned.add("ext_sm_uri")
            warn("gltf: EXT_structural_metadata external schemaUri is skipped.")
        return
    schema = _object(schema_val, "EXT_structural_metadata.schema")
    classes_val = schema.get("classes")
    enums_val = schema.get("enums")
    tables = _list(sm_obj, "propertyTables")
    if not tables or classes_val is None:
        return
    classes = _object(classes_val, "schema.classes")

    for ti, tbl_raw in enumerate(tables):
        table = _object(tbl_raw, "EXT_structural_metadata.propertyTables")
        cls_name = table.get("class")
        if not isinstance(cls_name, str):
            _fail("EXT_structural_metadata propertyTable has no class")
        if "count" not in table:
            _fail("EXT_structural_metadata propertyTable has no count")
        count = int(_uint(table["count"], "propertyTable.count"))
        if count > _MAX_COUNT:
            _fail("EXT_structural_metadata propertyTable count is too large")
        if cls_name not in classes:
            _fail(
                f"EXT_structural_metadata propertyTable references unknown class '{cls_name}'"
            )
        cls_def = _object(classes[cls_name], f"schema.classes.{cls_name}")
        cls_props_val = cls_def.get("properties")
        tbl_props_val = table.get("properties")
        if cls_props_val is None or tbl_props_val is None:
            continue
        cls_props = _object(cls_props_val, "class.properties")
        tbl_props = _object(tbl_props_val, "propertyTable.properties")
        nm = table.get("name")
        table_label = nm if isinstance(nm, str) and nm else str(ti)

        for prop_name, pval_raw in tbl_props.items():
            field_key = f"gltf:metadata:{table_label}:{prop_name}"
            if not state.wants(field_key) or prop_name not in cls_props:
                continue
            pdef = _object(cls_props[prop_name], f"class.properties.{prop_name}")
            pval = _object(pval_raw, f"propertyTable.properties.{prop_name}")
            ptype = pdef.get("type")
            if not isinstance(ptype, str):
                _fail(f"EXT_structural_metadata property '{prop_name}' has no type")
            is_array = bool(pdef.get("array")) and isinstance(pdef.get("array"), bool)
            arr_len = 1
            if is_array:
                if "count" not in pdef:
                    if "ext_sm_vararr" not in state.warned:
                        state.warned.add("ext_sm_vararr")
                        warn(
                            "gltf: EXT_structural_metadata variable-length array "
                            "properties are skipped."
                        )
                    continue
                arr_len = int(_uint(pdef["count"], "property.count"))
                if arr_len == 0 or arr_len > 1024:
                    _fail("EXT_structural_metadata fixed array count is out of range")
            if "values" not in pval:
                _fail(f"EXT_structural_metadata property '{prop_name}' has no values")
            val_view = _uint(pval["values"], "property.values")

            if ptype == "BOOLEAN":
                total = count * arr_len
                nbytes = (total + 7) // 8
                buf, off, _ = _span(ctx, val_view, 0, 1, nbytes, False)
                raw = np.frombuffer(buf, dtype=np.uint8, count=nbytes, offset=off)
                bits = np.unpackbits(raw, bitorder="little")[:total].astype(bool)
                field_data[field_key] = (
                    bits if arr_len == 1 else bits.reshape(count, arr_len)
                )
                continue

            if ptype == "STRING":
                if is_array:
                    if "ext_sm_strarr" not in state.warned:
                        state.warned.add("ext_sm_strarr")
                        warn(
                            "gltf: EXT_structural_metadata string-array properties "
                            "are skipped."
                        )
                    continue
                if "stringOffsets" not in pval:
                    _fail(
                        f"EXT_structural_metadata STRING property '{prop_name}' "
                        "has no stringOffsets"
                    )
                off_view = _uint(pval["stringOffsets"], "property.stringOffsets")
                ot = pval.get("stringOffsetType")
                off_type = ot if isinstance(ot, str) else "UINT32"
                if off_type not in _SM_COMP:
                    _fail(
                        f"EXT_structural_metadata unsupported stringOffsetType '{off_type}'"
                    )
                odtype, osize, osigned, ofloat, _ = _SM_COMP[off_type]
                if osigned or ofloat:
                    _fail(
                        f"EXT_structural_metadata unsupported stringOffsetType '{off_type}'"
                    )
                obuf, ooff, _ = _span(ctx, off_view, 0, osize, count + 1, False)
                offsets = np.frombuffer(
                    obuf, dtype=odtype, count=count + 1, offset=ooff
                )
                if np.any(np.diff(offsets.astype(np.int64)) < 0):
                    _fail("EXT_structural_metadata stringOffsets are not monotonic")
                total_bytes = int(offsets[-1])
                vbuf, voff, _ = _span(ctx, val_view, 0, 1, total_bytes, False)
                raw_bytes = bytes(vbuf[voff : voff + total_bytes])
                field_data[field_key] = [
                    raw_bytes[int(offsets[i]) : int(offsets[i + 1])].decode(
                        "utf-8", errors="replace"
                    )
                    for i in range(count)
                ]
                continue

            if ptype == "ENUM":
                ncomp = 1
                comp_type = "UINT16"
                et = pdef.get("enumType")
                if (
                    isinstance(et, str)
                    and isinstance(enums_val, dict)
                    and et in enums_val
                ):
                    vt = enums_val[et].get("valueType")
                    if isinstance(vt, str):
                        comp_type = vt
            else:
                ncomp = _SM_TYPE_COMP.get(ptype, 0)
                if ncomp == 0:
                    _fail(
                        f"EXT_structural_metadata unsupported property type '{ptype}'"
                    )
                ct = pdef.get("componentType")
                if not isinstance(ct, str):
                    _fail(
                        f"EXT_structural_metadata property '{prop_name}' has no componentType"
                    )
                comp_type = ct

            if comp_type not in _SM_COMP:
                _fail(
                    f"EXT_structural_metadata unsupported componentType '{comp_type}'"
                )
            dtype, csize, signed, is_float, norm_denom = _SM_COMP[comp_type]
            total_comp = ncomp * arr_len
            elem_bytes = total_comp * csize
            buf, off, _ = _span(ctx, val_view, 0, elem_bytes, count, False)
            arr = np.frombuffer(
                buf, dtype=dtype, count=count * total_comp, offset=off
            ).copy()
            shape = (count,) if total_comp == 1 else (count, total_comp)
            arr = arr.reshape(shape)
            normalized = (
                isinstance(pdef.get("normalized"), bool)
                and pdef["normalized"]
                and not is_float
            )
            scale, has_scale = _sm_transform(pval, pdef, "scale", total_comp, 1.0)
            offset, has_offset = _sm_transform(pval, pdef, "offset", total_comp, 0.0)
            if not normalized and not has_scale and not has_offset:
                field_data[field_key] = arr.astype(
                    arr.dtype.newbyteorder("="), copy=False
                )
            else:
                out = arr.astype(np.float64)
                if normalized:
                    out = out / norm_denom
                    if signed:
                        out = np.maximum(out, -1.0)
                s = scale[0] if total_comp == 1 else scale
                o = offset[0] if total_comp == 1 else offset
                field_data[field_key] = out * s + o


def _weights_animation(ctx, state):
    """The first sampler driving a morphed node's weights, as (times, table)."""
    times = table = None
    other = False
    for anim in _list(ctx.root, "animations"):
        a = _object(anim, "animation")
        for ch in _list(a, "channels"):
            channel = _object(ch, "animation.channel")
            target = _object(channel.get("target"), "channel.target")
            node = target.get("node")
            weights = (
                target.get("path") == "weights"
                and node is not None
                and _uint(node, "channel.target.node") in state.morph_nodes
            )
            if not weights or not state.want_data:
                other = True
                continue
            if times is not None:
                continue
            if "sampler" not in channel:
                _fail("an animation channel has no sampler")
            samplers = _list(a, "samplers")
            si = _uint(channel["sampler"], "channel.sampler")
            if si >= len(samplers):
                _fail("an animation sampler index is out of range")
            sampler = _object(samplers[si], "animation.sampler")
            if "input" not in sampler or "output" not in sampler:
                _fail("an animation sampler has no input or output")
            how = sampler.get("interpolation")
            how = how if isinstance(how, str) else "LINEAR"
            ti = _read_accessor(ctx, _uint(sampler["input"], "sampler.input"))
            to = _read_accessor(ctx, _uint(sampler["output"], "sampler.output"))
            nk = len(state.morph_weights)
            per = 3 if how == "CUBICSPLINE" else 1
            if ti.ncomp != 1 or to.ncomp != 1 or to.count != ti.count * nk * per:
                _fail(
                    "a weights animation does not hold one weight per target and key time"
                )
            if how != "LINEAR":
                warn(f"gltf: a {how} weights animation is read as its key values.")
            values = np.asarray(to.values[:, 0], dtype=np.float64)
            values = values.reshape(ti.count, per, nk)[:, 1 if per == 3 else 0, :]
            if ti.count:
                times = np.asarray(ti.values[:, 0], dtype=np.float64)
                table = np.ascontiguousarray(values)
    return times, table, other


def _texture(ctx, directory):
    """The first image's bytes as ``texture:png`` (or ``texture:jpeg``), undecoded:
    the twin of ``gltfr_add_texture``."""
    images = _list(ctx.root, "images")
    if not images:
        return {}
    image = _object(images[0], "images[0]")
    mime = image.get("mimeType") if isinstance(image.get("mimeType"), str) else ""
    if "bufferView" in image:
        index = _uint(image["bufferView"], "image.bufferView")
        views = _list(ctx.root, "bufferViews")
        if index >= len(views):
            _fail("an image names a bufferView that does not exist")
        length = _uint_or(
            _object(views[index], "bufferView"), "byteLength", 0, "bufferView"
        )
        buffer, offset, _ = _span(ctx, index, 0, 1, length, False)
        data = bytes(buffer[offset : offset + length])
    elif isinstance(image.get("uri"), str):
        data = _uri_bytes(image["uri"], directory)
    else:
        return {}
    jpeg = mime == "image/jpeg" or data[:2] == b"\xff\xd8"
    return {
        "texture:jpeg" if jpeg else "texture:png": np.frombuffer(data, np.uint8).copy()
    }
