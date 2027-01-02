"""
I/O for the OFF surface format, cf.
<https://en.wikipedia.org/wiki/OFF_(file_format)>,
<http://www.geomview.org/docs/html/OFF.html>.
"""

import re
from itertools import chain, groupby, islice

import numpy as np

from .. import _provenance
from .._common import warn
from .._exceptions import ReadError
from .._files import open_file
from .._mesh import CellBlock, Mesh

_TYPES = {1: "vertex", 2: "line", 3: "triangle", 4: "quad"}


def read(filename):
    with open_file(filename) as f:
        return _read_mesh(f)


def read_buffer(f):
    mesh = _read_mesh(f)
    return mesh.points, mesh.cells


def _numbers(tokens, kind=float):
    try:
        return [kind(t) for t in tokens]
    except ValueError as exc:
        raise ReadError(f"OFF: {exc}") from None


def _header(line):
    """``[ST][C][N]OFF`` as (texture, color, normal), and the counts' text if
    they share its line."""
    if line[0].isdigit() and "OFF" not in line:
        return (False, False, False), line  # the keyword may be left out
    match = re.match(r"(ST)?(C)?(N)?(4?n?)OFF\s*(.*)", line)
    if not match:
        raise ReadError("Expected the first line to be `OFF`.")
    if match[4]:
        raise ReadError(f"OFF: only files of three dimensions are read, not '{line}'")
    if match[5].startswith("BINARY"):
        raise ReadError("OFF: binary files are not read")
    return tuple(bool(match[k]) for k in (1, 2, 3)), match[5]


def _face_size(token):
    n = _numbers([token], int)[0]
    if n < 1:
        raise ReadError(f"OFF: a face of {n} vertices")
    return n


def _read_rows(lines, num_verts, num_faces, base):
    """Every vertex and every face on a line of its own, as files have them, each
    perhaps with a color after it. ``None`` when a line is too short for that."""
    if len(lines) < num_verts + num_faces:
        return None
    verts = [line.split() for line in lines[:num_verts]]
    width = 0
    if verts and len(verts[0]) > base:
        width = len(verts[0]) - base
        if width not in (1, 3, 4):
            warn(
                f"OFF: {width} values after the first vertex are not a color; ignored."
            )
            width = 0
    if any(len(row) < base + width for row in verts):
        return None
    verts = [_numbers(row[: base + width]) for row in verts]
    faces, colors = [], []
    for line in lines[num_verts : num_verts + num_faces]:
        row = line.split()
        n = _face_size(row[0])
        if len(row) <= n:
            return None
        faces.append(_numbers(row[1 : n + 1], int))
        extra = row[n + 1 :]
        colors.append(_numbers(extra) if len(extra) in (1, 3, 4) else [])
    return verts, width, faces, colors


def _read_stream(lines, num_verts, num_faces, width, color):
    """Values wherever the lines break, as the format allows; then no face has a
    color."""
    tokens = iter([t for line in lines for t in line.split()])

    def take(n, what):
        row = list(islice(tokens, n))
        if len(row) < n:
            raise ReadError(f"OFF: not enough {what}")
        return row

    width += color
    verts = [_numbers(take(width, "vertex coordinates")) for _ in range(num_verts)]
    faces = []
    for _ in range(num_faces):
        n = _face_size(take(1, "faces")[0])
        faces.append(_numbers(take(n, "face vertex indices"), int))
    return verts, color, faces, [[]] * num_faces


def _colors(rows, width):
    out = np.full((len(rows), width), np.nan)
    for k, row in enumerate(rows):
        out[k, : len(row)] = row
    return out[:, 0] if width == 1 else out


def _read_mesh(f):
    head = f.readline()
    if isinstance(head, (bytes, bytearray)):
        raise ReadError("Expected text buffer, not bytes.")
    content = (line.partition("#")[0].strip() for line in chain([head], f))
    lines = [line for line in content if line]
    if not lines:
        raise ReadError("Expected the first line to be `OFF`.")
    (texture, color, normal), counts = _header(lines[0])
    start = 1
    if not counts and len(lines) > 1:
        counts, start = lines[1], 2
    lines = lines[start:]
    counts = _numbers(counts.split()[:2], int)
    if len(counts) < 2:
        raise ReadError("OFF: expected the numbers of vertices and faces")
    num_verts, num_faces = counts
    size = sum(len(line) + 1 for line in lines)
    if not 0 <= num_verts <= size or not 0 <= num_faces <= size:
        raise ReadError("OFF: the header declares more than the file can hold")

    base = 3 + 3 * normal + 2 * texture
    rows = _read_rows(lines, num_verts, num_faces, base)
    if rows is None:
        rows = _read_stream(lines, num_verts, num_faces, base, 4 * color)
    verts, width, faces, colors = rows
    verts = np.array(verts, dtype=float).reshape(num_verts, base + width)
    for face in faces:
        for index in face:
            if not 0 <= index < num_verts:
                raise ReadError(
                    f"OFF: face vertex index {index} is not one of the "
                    f"{num_verts} vertices"
                )

    point_data = {}
    at = 3
    if normal:
        point_data["off:normal"] = verts[:, 3:6]
        at = 6
    if width and num_verts:
        values = verts[:, at : at + width]
        point_data["off:color"] = values[:, 0] if width == 1 else values
    if texture:
        point_data["off:texture"] = verts[:, at + width :]

    # Faces are grouped into blocks by vertex count; a run of same-count faces is
    # one block.
    cells, block_colors = [], []
    face_width = max(map(len, colors), default=0)
    first = 0
    for n, group in groupby(faces, key=len):
        run = list(group)
        cells.append(CellBlock(_TYPES.get(n, "polygon"), np.array(run, dtype=int)))
        if face_width:
            rows = colors[first : first + len(run)]
            block_colors.append(_colors(rows, face_width))
        first += len(run)
    cell_data = {"off:color": block_colors} if block_colors else {}
    return Mesh(verts[:, :3], cells, point_data=point_data, cell_data=cell_data)


def _rows(mesh, name, columns):
    data = mesh.point_data.get(name)
    if data is None or np.shape(data) != (len(mesh.points), columns):
        return None
    return np.asarray(data)


def _color_text(data, count, always):
    """The color of each of ``count`` rows as text, or ``None`` if ``data`` holds no
    colors. Integers are 0 to 255 and reals 0 to 1, so reals keep a decimal point;
    without ``always`` a row of NaN has no color."""
    data = np.asarray(data, dtype=float)
    shape = data.shape
    if shape[:1] != (count,) or not (
        len(shape) == 1 or (len(shape) == 2 and shape[1] in (1, 3, 4))
    ):
        return None
    data = data.reshape(count, -1)
    integers = data.shape[1] == 1 or bool(np.any(data > 1.0))
    out = []
    for row in data.tolist():
        text = ""
        if always or row[0] == row[0]:
            for value in row:
                if value != value:
                    if not always:
                        break
                    value = 0.0
                token = f"{value:.17g}"
                if not integers and "." not in token and "e" not in token:
                    token += ".0"
                text += " " + token
        out.append(text)
    return out


def write(filename, mesh):
    if mesh.points.shape[1] == 2:
        warn(
            "OFF requires 3D points, but 2D points given. "
            "Appending 0 as third component."
        )
        _provenance.note(
            "point-padding", "2D points padded with a zero third component"
        )
        points = np.column_stack([mesh.points, np.zeros_like(mesh.points[:, 0])])
    else:
        points = mesh.points

    writable = ("triangle", "quad", "polygon", "line", "vertex")
    face_blocks = [(k, c) for k, c in enumerate(mesh.cells) if c.type in writable]
    skip = [c for c in mesh.cells if c.type not in writable]
    if skip:
        string = ", ".join(item.type for item in skip)
        warn(
            "OFF only supports triangle/quad/polygon faces, lines and vertices. "
            f"Skipping {string}."
        )
        _provenance.note(
            "cells-dropped", f"cell block(s) of type {string} have no OFF equivalent"
        )

    num_faces = sum(len(c.data) for _, c in face_blocks)

    # The `off:` data a file had goes back into it.
    normals = _rows(mesh, "off:normal", 3)
    texture = _rows(mesh, "off:texture", 2)
    colors = None
    if "off:color" in mesh.point_data:
        colors = _color_text(mesh.point_data["off:color"], len(points), True)
    prefix = (
        ("ST" if texture is not None else "")
        + ("C" if colors is not None else "")
        + ("N" if normals is not None else "")
    )

    with open(filename, "wb") as fh:
        fh.write(f"{prefix}OFF\n".encode())
        fh.write(
            (_provenance.render_lines(_provenance.SlotTier.BLOCK, "# ") + "\n").encode()
        )

        # counts
        c = f"{mesh.points.shape[0]} {num_faces} {0}\n\n"
        fh.write(c.encode())

        # vertices
        # np.savetxt(fh, mesh.points, "%r")  # slower
        fmt = " ".join(["{}"] * points.shape[1])
        rows = [fmt.format(*row) for row in points]
        if normals is not None:
            rows = [a + " {} {} {}".format(*b) for a, b in zip(rows, normals)]
        if colors is not None:
            rows = [a + b for a, b in zip(rows, colors)]
        if texture is not None:
            rows = [a + " {} {}".format(*b) for a, b in zip(rows, texture)]
        out = "\n".join(rows) + "\n"
        fh.write(out.encode())

        # faces (each block may be a uniform ndarray or, for a ragged
        # "polygon" block, a Python list of per-face node arrays)
        lines = []
        face_colors = mesh.cell_data.get("off:color")
        for k, block in face_blocks:
            text = None
            if face_colors is not None:
                text = _color_text(face_colors[k], len(block.data), False)
            for n, row in enumerate(block.data):
                line = f"{len(row)} " + " ".join(str(i) for i in row)
                lines.append(line + text[n] if text else line)
        if lines:
            fh.write(("\n".join(lines) + "\n").encode())


# NOTE: format registration now lives in meshioplusplus/off/__init__.py, which wraps the
# reader/writer below with the C++-backed fast paths.
