"""FreeSurfer surfaces, curv overlays and annot parcellations: the Python reference of
``formats/freesurfer.cpp`` (roadmap 2.4.4)."""

from __future__ import annotations

import os
import struct

import numpy as np

from .._exceptions import ReadError, WriteError
from .._mesh import Mesh
from .._regions import Region


class _Cursor:
    def __init__(self, path, what):
        try:
            with open(path, "rb") as f:
                self.data = f.read()
        except OSError:
            raise ReadError(
                f"meshio++: freesurfer: could not open file: {path}"
            ) from None
        self.at = 0
        self.what = f"{what} '{path}'"

    def need(self, n):
        if len(self.data) - self.at < n:
            raise ReadError(f"meshio++: freesurfer: {self.what} is truncated")

    def i32(self, n=None):
        count = 1 if n is None else n
        self.need(4 * count)
        out = np.frombuffer(self.data, dtype=">i4", count=count, offset=self.at)
        self.at += 4 * count
        return int(out[0]) if n is None else out.astype(np.int64)

    def f32(self, n):
        self.need(4 * n)
        out = np.frombuffer(self.data, dtype=">f4", count=n, offset=self.at)
        self.at += 4 * n
        return out

    def magic(self):
        self.need(3)
        b = self.data[self.at : self.at + 3]
        self.at += 3
        return (b[0] << 16) | (b[1] << 8) | b[2]

    def string(self):
        n = self.i32()
        if n < 0:
            raise ReadError(
                f"meshio++: freesurfer: a negative string length in {self.what}"
            )
        self.need(n)
        s = self.data[self.at : self.at + n]
        self.at += n
        return s.split(b"\0", 1)[0].decode("latin-1")


def _overlay_name(path):
    base = os.path.basename(str(path))
    if base.startswith(("lh.", "rh.")):
        base = base[3:]
    return base or "curv"


def _add_curv(mesh, path):
    c = _Cursor(path, "curv file")
    if c.magic() != 0xFFFFFF:
        raise ReadError(
            f"meshio++: freesurfer: '{path}' is not a new-format curv file (old-format "
            "curv is not read)"
        )
    nv = c.i32()
    c.i32()
    per = c.i32()
    if nv != len(mesh.points):
        raise ReadError(
            f"meshio++: freesurfer: '{path}' has {nv} values but the surface has "
            f"{len(mesh.points)} vertices"
        )
    if per != 1:
        raise ReadError(
            f"meshio++: freesurfer: '{path}' has {per} values per vertex; meshio++ reads one"
        )
    mesh.point_data[_overlay_name(path)] = c.f32(nv).astype(np.float32)


def _add_annot(mesh, path):
    c = _Cursor(path, "annot file")
    nv = c.i32()
    if nv != len(mesh.points):
        raise ReadError(
            f"meshio++: freesurfer: '{path}' labels {nv} vertices but the surface has "
            f"{len(mesh.points)}"
        )
    pairs = c.i32(2 * nv).reshape(-1, 2) if nv else np.zeros((0, 2), np.int64)
    if len(pairs) and (pairs[:, 0].min() < 0 or pairs[:, 0].max() >= nv):
        raise ReadError(f"meshio++: freesurfer: '{path}' names a vertex out of range")
    colour = np.zeros(nv, dtype=np.int64)
    colour[pairs[:, 0]] = pairs[:, 1]
    entries = []
    lut_name = ""
    if c.at < len(c.data) and c.i32() == 1:
        n = c.i32()

        def rgba():
            r, g, b, t = (c.i32() for _ in range(4))
            return r + g * 256 + b * 65536, r, g, b, t

        if n > 0:
            lut_name = c.string()
            if n > len(c.data):
                raise ReadError(
                    "meshio++: freesurfer: colour-table entry count out of range"
                )
            for k in range(n):
                name = c.string()
                col, r, g, b, t = rgba()
                entries.append((k, name, col, r, g, b, t))
        else:
            if -n != 2:
                raise ReadError(
                    f"meshio++: freesurfer: colour table version {-n} is not read"
                )
            c.i32()
            lut_name = c.string()
            count = c.i32()
            if count < 0 or count > len(c.data):
                raise ReadError(
                    "meshio++: freesurfer: colour-table entry count out of range"
                )
            for _ in range(count):
                index = c.i32()
                name = c.string()
                col, r, g, b, t = rgba()
                entries.append((index, name, col, r, g, b, t))
    by_colour = {}
    for index, _, col, _, _, _, _ in entries:
        by_colour.setdefault(col, index)
    labels = np.array([by_colour.get(int(v), -1) for v in colour], dtype=np.int32)
    if entries:
        ctab = np.array(
            [[index, r, g, b, t] for index, _, _, r, g, b, t in entries],
            dtype=np.int32,
        )
        mesh.field_data["freesurfer:annot_ctab"] = ctab
        if lut_name:
            mesh.field_data["freesurfer:annot_lut_name"] = np.frombuffer(
                lut_name.encode("latin-1"), np.uint8
            ).copy()
    for index, name, _, _, _, _, _ in entries:
        mesh.regions.append(
            Region(name, "point", np.flatnonzero(labels == index), tag=index)
        )
    mesh.point_data["freesurfer:annot"] = labels


def read(filename, curv=None, annot=None):
    c = _Cursor(filename, "surface")
    magic = c.magic()
    if magic in (0xFFFFFF, 0xFFFFFD):
        raise ReadError(
            f"meshio++: freesurfer: '{filename}' is a quad surface; meshio++ reads "
            "triangle surfaces"
        )
    if magic != 0xFFFFFE:
        raise ReadError(
            f"meshio++: freesurfer: '{filename}' is not a FreeSurfer surface"
        )
    end = c.data.find(b"\n\n", c.at)
    if end < 0:
        raise ReadError(f"meshio++: freesurfer: '{filename}' has no creator line")
    created = c.data[c.at : end]
    c.at = end + 2
    nv, nf = c.i32(), c.i32()
    limit = len(c.data) // 12
    for what, n in (("vertex", nv), ("face", nf)):
        if n < 0 or n > limit:
            raise ReadError(
                f"meshio++: freesurfer: {what} count {n} exceeds what the file holds"
            )
    points = c.f32(3 * nv).astype(np.float64).reshape(nv, 3)
    faces = c.i32(3 * nf).reshape(nf, 3) if nf else np.zeros((0, 3), np.int64)
    if faces.size and (faces.min() < 0 or faces.max() >= nv):
        raise ReadError("meshio++: freesurfer: a face names a vertex out of range")
    field_data = {"freesurfer:created_by": np.frombuffer(created, np.uint8).copy()}
    if c.at < len(c.data):
        field_data["freesurfer:tail"] = np.frombuffer(c.data[c.at :], np.uint8).copy()
    mesh = Mesh(points, [("triangle", faces)] if nf else [], field_data=field_data)
    for path in curv or []:
        _add_curv(mesh, path)
    if annot:
        _add_annot(mesh, annot)
    return mesh


def write(filename, mesh):
    if len(mesh.cells) != 1 or mesh.cells[0].type != "triangle":
        raise WriteError(
            "meshio++: freesurfer: a FreeSurfer surface is one triangle block"
        )
    tri = np.asarray(mesh.cells[0].data, dtype=np.int64)
    created = mesh.field_data.get("freesurfer:created_by")
    created = (
        b"created by meshio++"
        if created is None
        else np.asarray(created, np.uint8).tobytes()
    )
    pts = np.asarray(mesh.points, dtype=np.float64)
    full = np.zeros((len(pts), 3))
    full[:, : min(3, pts.shape[1])] = pts[:, :3]
    out = [
        b"\xff\xff\xfe",
        created + b"\n\n",
        struct.pack(">2i", len(pts), len(tri)),
        full.astype(">f4").tobytes(),
        tri.astype(">i4").tobytes(),
    ]
    tail = mesh.field_data.get("freesurfer:tail")
    if tail is not None:
        out.append(np.asarray(tail, np.uint8).tobytes())
    with open(filename, "wb") as f:
        f.write(b"".join(out))


def write_curv(filename, mesh, array_name):
    if array_name not in mesh.point_data:
        raise WriteError(
            f"meshio++: freesurfer: point_data has no array '{array_name}'"
        )
    values = np.asarray(mesh.point_data[array_name], dtype=">f4").ravel()
    np_ = len(mesh.points)
    if values.size != np_:
        raise WriteError(
            f"meshio++: freesurfer: curv array '{array_name}' has {values.size} "
            f"values, expected {np_}"
        )
    nf = sum(len(cb.data) for cb in mesh.cells if cb.type == "triangle")
    out = [
        b"\xff\xff\xff",
        struct.pack(">3i", np_, nf, 1),
        values.tobytes(),
    ]
    with open(filename, "wb") as f:
        f.write(b"".join(out))


def _pack_fs_string(text):
    raw = text.encode("latin-1") + b"\x00"
    return struct.pack(">i", len(raw)) + raw


def write_annot(filename, mesh, array_name="freesurfer:annot"):
    if array_name not in mesh.point_data:
        raise WriteError(
            f"meshio++: freesurfer: point_data has no array '{array_name}'"
        )
    labels = np.asarray(mesh.point_data[array_name], dtype=np.int32).ravel()
    np_ = len(mesh.points)
    if labels.size != np_:
        raise WriteError(
            f"meshio++: freesurfer: annot array '{array_name}' has {labels.size} "
            f"values, expected {np_}"
        )

    region_names = {}
    for r in mesh.regions:
        if r.kind == "point" and r.tag is not None and r.tag >= 0:
            region_names.setdefault(int(r.tag), r.name)

    entries = []
    id_to_colour = {}
    ctab = mesh.field_data.get("freesurfer:annot_ctab")
    if ctab is not None:
        arr = np.asarray(ctab, dtype=np.int32)
        if arr.ndim == 2 and arr.shape[1] == 5:
            for row in arr:
                idx, r, g, b, t = (int(v) for v in row)
                name = region_names.get(idx, f"region_{idx}")
                entries.append((idx, name, r, g, b, t))
                id_to_colour[idx] = r + g * 256 + b * 65536

    if not entries:
        ids = sorted({int(v) for v in labels if v >= 0})
        for seq, idx in enumerate(ids):
            r = (seq * 53 + 37) & 0xFF
            g = (seq * 97 + 113) & 0xFF
            b = (seq * 193 + 61) & 0xFF
            name = region_names.get(idx, f"region_{idx}")
            entries.append((idx, name, r, g, b, 0))
            id_to_colour[idx] = r + g * 256 + b * 65536

    lut_raw = mesh.field_data.get("freesurfer:annot_lut_name")
    lut_name = (
        np.asarray(lut_raw, np.uint8).tobytes().decode("latin-1")
        if lut_raw is not None and np.asarray(lut_raw).size > 0
        else "meshio++"
    )

    pairs = np.empty((np_, 2), dtype=">i4")
    pairs[:, 0] = np.arange(np_, dtype=np.int32)
    pairs[:, 1] = np.array(
        [id_to_colour.get(int(v), 0) for v in labels], dtype=np.int32
    )

    max_id = max((e[0] for e in entries), default=0)
    out = [
        struct.pack(">i", np_),
        pairs.tobytes(),
        struct.pack(">3i", 1, -2, max_id + 1),
        _pack_fs_string(lut_name),
        struct.pack(">i", len(entries)),
    ]
    for idx, name, r, g, b, t in entries:
        out.append(struct.pack(">i", idx))
        out.append(_pack_fs_string(name))
        out.append(struct.pack(">4i", r, g, b, t))

    with open(filename, "wb") as f:
        f.write(b"".join(out))
