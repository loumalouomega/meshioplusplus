"""``EXT_meshopt_compression`` applied to a rendered glTF file.

The Python twin of ``gltf_compress_meshopt`` (``formats/gltf_meshopt.cpp``),
with the ``meshoptimizer`` package.
"""

from __future__ import annotations

import json

import numpy as np

_EXTENSION = "EXT_meshopt_compression"
_COMPONENTS = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4}
_BYTES = {5120: 1, 5121: 1, 5122: 2, 5123: 2}


def _package():
    try:
        import meshoptimizer
    except ImportError:
        raise NotImplementedError(
            "meshio++: gltf: meshopt compression needs the meshoptimizer package "
            "(or a core built with MESHIOPLUSPLUS_WITH_MESHOPT)"
        ) from None
    return meshoptimizer


def _roles(root):
    """Per buffer view, ``(mode, element size)`` or ``None``: only a view that
    one kind of accessor uses, from its first byte, has one."""
    accessors = root.get("accessors", [])
    out = [None] * len(root.get("bufferViews", []))
    shared = set()

    def use(index, mode):
        accessor = accessors[index]
        view = accessor.get("bufferView")
        if view is None:
            return
        size = _BYTES.get(accessor["componentType"], 4) * _COMPONENTS.get(
            accessor["type"], 0
        )
        role = (mode, size)
        if accessor.get("byteOffset", 0) or out[view] not in (None, role):
            shared.add(view)
        out[view] = role

    for mesh in root.get("meshes", []):
        for primitive in mesh.get("primitives", []):
            if "indices" in primitive:
                triangles = primitive.get("mode", 4) == 4
                use(primitive["indices"], "TRIANGLES" if triangles else "INDICES")
            for attributes in [
                primitive.get("attributes", {}),
                *primitive.get("targets", []),
            ]:
                for index in attributes.values():
                    use(index, "ATTRIBUTES")
    return [None if v in shared else role for v, role in enumerate(out)]


def _encode(package, data, mode, stride):
    if mode == "ATTRIBUTES":
        if stride % 4 or not 0 < stride <= 256 or len(data) % stride:
            return b""
        rows = np.frombuffer(data, np.uint8).reshape(-1, stride)
        return package.encode_vertex_buffer(rows, len(rows), stride)
    if stride not in (2, 4) or len(data) % stride:
        return b""
    indices = np.frombuffer(data, "<u2" if stride == 2 else "<u4").astype(np.uint32)
    if mode == "TRIANGLES":
        return b"" if len(indices) % 3 else package.encode_index_buffer(indices)
    return package.encode_index_sequence(indices)


def compress(json_bytes, bin_bytes):
    """The two chunks with their vertex and index views compressed, losslessly;
    unchanged when nothing gets smaller."""
    from ._gltf import _dumps

    package = _package()
    root = json.loads(json_bytes)
    views = root.get("bufferViews")
    buffers = root.get("buffers")
    if not views or not buffers or len(buffers) != 1:
        return json_bytes, bin_bytes
    # the versions the extension takes
    package.encode_vertex_version(0)
    package.encode_index_version(1)
    out = bytearray()

    def append(data):
        out.extend(b"\0" * (-len(out) % 8))
        out.extend(data)
        return len(out) - len(data)

    fallback = 0  # the bytes the compressed views decode to
    for view, role in zip(views, _roles(root)):
        offset, length = view.get("byteOffset", 0), view["byteLength"]
        data = bin_bytes[offset : offset + length]
        packed = b""
        if role is not None and length:
            mode, size = role
            stride = view.get("byteStride", size)
            packed = _encode(package, data, mode, stride)
        if not packed or len(packed) >= length:
            view["byteOffset"] = append(data)
            continue
        fallback += -fallback % 8
        content = {
            "buffer": 0,
            "byteOffset": append(packed),
            "byteLength": len(packed),
            "byteStride": stride,
            "count": length // stride,
            "mode": mode,
        }
        view["buffer"] = 1
        view["byteOffset"] = fallback
        view["extensions"] = {_EXTENSION: content}
        fallback += length
    if not fallback:
        return json_bytes, bin_bytes
    buffers[0]["byteLength"] = len(out)
    buffers.append(
        {"byteLength": fallback, "extensions": {_EXTENSION: {"fallback": True}}}
    )
    for key in ("extensionsUsed", "extensionsRequired"):
        root.setdefault(key, []).append(_EXTENSION)
    return _dumps(root).encode("utf-8"), bytes(out)
