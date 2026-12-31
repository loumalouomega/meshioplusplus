"""Pure-Python reference for Nek5000 / NekRS binary .re2 meshes and #std .fld files."""

import pathlib
import re
import struct

import numpy as np

from .._common import warn
from .._exceptions import ReadError, WriteError
from .._lagrange import _tensor_index as vtk_tensor_index
from .._mesh import CellBlock, Mesh
from .._regions import Region

# Nek numbers a hexahedron's sides y-, x+, y+, x-, z-, z+; meshio++ x-, x+, y-, y+, z-,
# z+. A quadrilateral's sides agree.
_HEX_SIDES = (2, 1, 3, 0, 4, 5)


def _read_exact(f, n, what):
    data = f.read(n)
    if len(data) != n:
        raise ReadError(f"meshio++: nek5000: unexpected EOF reading {what}")
    return data


def _detect_endian(f):
    raw = _read_exact(f, 4, "endianness tag")
    le = struct.unpack("<f", raw)[0]
    if abs(le - 6.54321) < 1e-3:
        return "<"
    be = struct.unpack(">f", raw)[0]
    if abs(be - 6.54321) < 1e-3:
        return ">"
    raise ReadError("meshio++: nek5000: invalid endianness tag (expected 6.54321)")


def _words(raw):
    """The words of a header, which Fortran pads with blanks and C with NULs."""
    raw = raw.replace(b"\x00", b" ").split()
    return [word.decode("utf-8", errors="replace") for word in raw]


def _int(token, what):
    value = int(token) if re.fullmatch("-?[0-9]{1,30}", token) else None
    if value is None or not -(2**63) <= value < 2**63:
        raise ReadError(f"meshio++: nek5000: '{token}' is not a {what}")
    return value


# --- .re2 meshes ------------------------------------------------------------------------


def _read_re2(f, header, is_v4):
    toks = _words(header)
    if len(toks) < 3:
        raise ReadError("meshio++: nek5000: malformed .re2 header")
    ne = _int(toks[0], "number of elements")
    ndim = _int(toks[1], "dimension")
    if ne < 0 or ndim not in (2, 3):
        raise ReadError("meshio++: nek5000: invalid .re2 element count or dimension")
    endian = _detect_endian(f)
    nverts = 4 if ndim == 2 else 8

    group = "i4" if is_v4 else "f8"
    size = np.dtype(group).itemsize + 8 * ndim * nverts
    here = f.tell()
    left = f.seek(0, 2) - here
    f.seek(here)
    if ne > left // size:
        raise ReadError("meshio++: nek5000: unexpected EOF reading elements")
    corner = np.dtype([("group", endian + group), ("x", endian + "f8", (ndim, nverts))])
    xyz = np.frombuffer(_read_exact(f, ne * size, "elements"), dtype=corner)["x"]
    flat = np.zeros((ne * nverts, 3))
    flat[:, :ndim] = xyz.transpose(0, 2, 1).reshape(-1, ndim)
    flat += 0.0  # -0.0 is 0.0
    # The points in the order the elements name them first.
    rows = flat.view("i8").reshape(-1, 3)
    _, first, inverse = np.unique(rows, axis=0, return_index=True, return_inverse=True)
    order = np.argsort(first)
    rank = np.empty(len(order), dtype=np.int64)
    rank[order] = np.arange(len(order))
    points = flat[first[order]]
    conn = rank[inverse.reshape(-1)].reshape(ne, nverts)

    def count(what):
        raw = f.read(8)
        if not raw:
            return None
        if len(raw) != 8:
            raise ReadError(f"meshio++: nek5000: unexpected EOF reading the {what}")
        value = struct.unpack(endian + ("q" if is_v4 else "d"), raw)[0]
        if not 0 <= value < 2**53:
            raise ReadError(f"meshio++: nek5000: invalid {what}")
        return int(round(value))

    record = np.dtype(
        [
            ("cell", endian + ("i4" if is_v4 else "f8")),
            ("side", endian + ("i4" if is_v4 else "f8")),
            ("p", endian + "f8", 5),
            ("tag", "V8"),
        ]
    )

    def records(n, what):
        here = f.tell()
        left = f.seek(0, 2) - here
        f.seek(here)
        if n > left // record.itemsize:
            raise ReadError(f"meshio++: nek5000: unexpected EOF reading {what}")
        return np.frombuffer(_read_exact(f, n * record.itemsize, what), dtype=record)

    field_data = {}
    ncurve = count("curved-side count")
    if ncurve:
        records(ncurve, "curved side records")
        field_data["nek5000:num_curved"] = np.array([ncurve], dtype=np.int64)
        warn(
            f"nek5000: {ncurve} curved side(s) are read as straight ones; the field "
            "files hold the curved geometry"
        )

    # One list of conditions per solved field: velocity, temperature, scalars.
    sides = _HEX_SIDES if ndim == 3 else (0, 1, 2, 3)
    regions, periodic, valued = {}, [], set()
    field = 0
    while True:
        nbc = count("boundary condition count")
        if nbc is None:
            break
        field += 1
        prefix = "" if field == 1 else f"bc{field}:"
        for r in records(nbc, "boundary conditions"):
            tag = r["tag"].tobytes().split(b"\x00", 1)[0]
            tag = tag.decode("ascii", errors="ignore").strip()
            cell, side = float(r["cell"]), float(r["side"])
            if not (1 <= cell <= ne and 1 <= side <= len(sides)):
                continue
            if tag in ("", "E"):  # a side between two elements
                continue
            here = (int(round(cell)) - 1, sides[int(round(side)) - 1])
            regions.setdefault(prefix + tag, []).append(here)
            if tag == "P":
                other, there = float(r["p"][0]), float(r["p"][1])
                if field == 1 and 1 <= other <= ne and 1 <= there <= len(sides):
                    periodic.append(
                        (*here, int(round(other)) - 1, sides[int(round(there)) - 1])
                    )
            elif r["p"].any():
                valued.add(prefix + tag)
    if periodic:
        field_data["nek5000:periodic"] = np.array(periodic, dtype=np.int64)
    if valued:
        warn(
            "nek5000: the values of the boundary conditions "
            f"{', '.join(sorted(valued))} are not read"
        )
    return Mesh(
        points,
        [CellBlock("quad" if ndim == 2 else "hexahedron", conn)],
        field_data=field_data,
        regions=[
            Region(name, "side", np.asarray(regions[name], dtype=np.int64))
            for name in sorted(regions)
        ],
    )


# --- #std field files -------------------------------------------------------------------


class _Part:
    """The header of one field file, and where its arrays are."""

    def __init__(self, path):
        self.path = path
        try:
            f = open(path, "rb")
        except OSError as exc:
            raise ReadError(f"meshio++: nek5000: cannot open '{path}'") from exc
        with f:
            head = _read_exact(f, 132, ".fld header")
            if head[:5] != b"#std ":
                raise ReadError(f"meshio++: nek5000: '{path}' is not a #std field file")
            toks = _words(head[5:])
            if len(toks) < 11:
                raise ReadError("meshio++: nek5000: malformed #std .fld header")
            self.word = _int(toks[0], "word size")
            self.n = tuple(_int(t, "number of points") for t in toks[1:4])
            self.elements = _int(toks[4], "number of elements")
            self.total = _int(toks[5], "number of elements")
            try:
                self.time = float(toks[6].replace("_", "x"))
            except ValueError as exc:
                raise ReadError(
                    f"meshio++: nek5000: '{toks[6]}' is not a time"
                ) from exc
            self.files = _int(toks[9], "number of files")
            self.code = toks[10]
            nx, ny, nz = self.n
            if self.word not in (4, 8):
                raise ReadError(
                    f"meshio++: nek5000: unsupported float word size {self.word}"
                )
            if not (2 <= nx <= 1024 and ny == nx and nz in (1, nx)):
                raise ReadError(
                    f"meshio++: nek5000: elements of {nx} x {ny} x {nz} points are not "
                    "read"
                )
            if self.elements < 0 or self.total < 1:
                raise ReadError("meshio++: nek5000: invalid element count")
            self.dim = 2 if nz == 1 else 3
            self.size = nx * ny * nz
            self.endian = _detect_endian(f)
            size = f.seek(0, 2)
            f.seek(136)
            if self.elements > max(size - 136, 0) // 4:
                raise ReadError("meshio++: nek5000: unexpected EOF reading element map")
            self.ids = np.frombuffer(
                _read_exact(f, 4 * self.elements, "element map"), self.endian + "i4"
            ).astype(np.int64)
        # The arrays in file order: name, components and offset.
        self.fields = {}
        offset = 136 + 4 * self.elements
        for name, width in self._names():
            length = self.elements * self.size * width * self.word
            if length > size - offset:
                raise ReadError(f"meshio++: nek5000: unexpected EOF reading fld {name}")
            self.fields[name] = (width, offset)
            offset += length

    def _names(self):
        code = self.code
        if "X" in code:
            yield "coordinates", self.dim
        if "U" in code:
            yield "velocity", self.dim
        if "P" in code:
            yield "pressure", 1
        if "T" in code:
            yield "temperature", 1
        at = re.search(r"S([0-9]{2})", code)
        for k in range(int(at.group(1)) if at else 0):
            yield f"scalar_{k}", 1

    def values(self, name):
        """(elements, components, points) of one array."""
        width, offset = self.fields[name]
        n = self.elements * width * self.size
        with open(self.path, "rb") as f:
            f.seek(offset)
            raw = _read_exact(f, n * self.word, f"fld {name}")
        values = np.frombuffer(raw, f"{self.endian}f{self.word}").astype(np.float64)
        return values.reshape(self.elements, width, self.size)


class _Series:
    """The files of a run: one per step and writing rank."""

    def __init__(self, path):
        path = pathlib.Path(path)
        self.steps = None  # what a .nek5000 file says; else the one step asked for
        with open(path, "rb") as f:
            start = f.read(4096)
        if start[:5] == b"#std ":
            self._from_field_file(path)
        else:
            self._from_metafile(path)

    def _from_field_file(self, path):
        self.folder, name = path.parent, path.name
        self.one = path
        part = _Part(path)
        found = re.fullmatch(r"(.*)\.f([0-9]+)", name, re.DOTALL)
        self.specs = None
        self.number = 0
        if not found:
            return
        self.number = int(found.group(2))
        digits = len(str(max(part.files, 1)))
        stem = found.group(1)
        if len(stem) < digits or not re.fullmatch("[0-9]+", stem[-digits:]):
            return
        self.specs = [stem[:-digits], digits, ".f", len(found.group(2)), ""]
        # Many writers: a folder each, `A0/run0.f00001`, unless they share one that
        # happens to end in the same digits.
        folder = re.fullmatch(f"(.*[^0-9])([0-9]{{{digits}}})", self.folder.name)
        other = 1 if int(stem[-digits:]) == 0 else 0
        if (
            part.files > 1
            and folder
            and folder.group(2) == stem[-digits:]
            and not self.path(self.number, other).exists()
        ):
            self.specs[0] = "/" + self.specs[0]
            self.specs[:0] = [folder.group(1), digits]
            self.folder = self.folder.parent

    def _from_metafile(self, path):
        self.folder, self.one, self.number = path.parent, None, 0
        words = _words(path.read_bytes()[: 1 << 16])
        keys = dict(zip(words, words[1:]))
        template = keys.get("filetemplate:")
        if template is None:
            raise ReadError(
                "meshio++: nek5000: neither a mesh (#v002, #v004), a field file (#std) "
                "nor a .nek5000 file with a filetemplate"
            )
        first = _int(keys.get("firsttimestep:", "0"), "first time step")
        count = _int(keys.get("numtimesteps:", "1"), "number of time steps")
        specs = re.split(r"%0?([0-9]*)d", template)
        if len(specs) < 3 or "%" in "".join(specs[::2]):
            raise ReadError(f"meshio++: nek5000: the filetemplate '{template}'")
        for k in range(1, len(specs), 2):
            specs[k] = min(_int(specs[k] or "0", "width"), 32)
        if first < 0 or not 1 <= count <= 10**7:
            raise ReadError("meshio++: nek5000: invalid time steps")
        self.specs = specs
        self.steps = range(first, first + count)

    def path(self, step, rank=0):
        """The name's last number is the step; those before it are the rank."""
        if self.specs is None:
            return self.one
        name = self.specs[0]
        for k in range(1, len(self.specs), 2):
            value = step if k == len(self.specs) - 2 else rank
            name += str(value).zfill(self.specs[k]) + self.specs[k + 1]
        return self.folder / name

    def parts(self, step, named=True):
        first = _Part(self.one if named and self.one else self.path(step))
        if first.files <= 1:
            return [first]
        if self.specs is None:
            raise ReadError(
                f"meshio++: nek5000: '{first.path}' is one of {first.files} files, and "
                "its name does not tell the others'"
            )
        out = []
        for rank in range(first.files):
            path = self.path(step, rank)
            if not path.exists():
                raise ReadError(
                    f"meshio++: nek5000: the step is in {first.files} files, and "
                    f"'{path}' is missing"
                )
            part = _Part(path)
            if (part.n, part.total, part.files, part.code) != (
                first.n,
                first.total,
                first.files,
                first.code,
            ):
                raise ReadError(f"meshio++: nek5000: '{path}' is of another step")
            out.append(part)
        return out

    def with_geometry(self, step):
        """The parts of the nearest step that has the coordinates.

        Nek writes them in a run's first file, and again when the mesh moves.
        """
        if self.specs is not None:
            if self.steps is not None:
                numbers = list(self.steps)
            else:
                k = len(self.specs) - 2
                name = pathlib.Path(self.path(step)).name
                tail = len(str(step).zfill(self.specs[k])) + len(self.specs[-1])
                numbers = []
                for other in pathlib.Path(self.path(step)).parent.iterdir():
                    number = other.name[len(name) - tail :]
                    if other.name[: len(name) - tail] == name[:-tail] and re.fullmatch(
                        "[0-9]{1,9}", number
                    ):
                        numbers.append(int(number))
            before = sorted((n for n in numbers if n < step), reverse=True)
            order = before[:1] + before[-1:] + before[1:-1]
            for other in order + sorted(n for n in numbers if n > step):
                try:
                    if "X" in _Part(self.path(other)).code:
                        return self.parts(other, named=False)
                except ReadError:
                    continue
        raise ReadError(
            "meshio++: nek5000: the file has no coordinates ('X' absent from rdcode), "
            "and no other step of the run beside it has them"
        )


def _order(parts):
    """The elements by their number in the mesh, else in file order."""
    ids = np.concatenate([p.ids for p in parts])
    order = np.argsort(ids, kind="stable")
    if len(ids) and ids[order[0]] > 0 and (np.diff(ids[order]) > 0).all():
        return order, ids[order]
    return np.arange(len(ids)), None


def _gather(parts, name, order, lex_to_vtk):
    values = np.concatenate([p.values(name) for p in parts])[order]
    out = np.empty_like(values)
    out[:, :, lex_to_vtk] = values
    return out.transpose(0, 2, 1).reshape(-1, values.shape[1])


def _pad(values):
    return np.pad(values, ((0, 0), (0, 3 - values.shape[1])))


def _read_fields(series, step, points_only, arrays):
    parts = series.parts(step)
    first = parts[0]
    order, ids = _order(parts)
    if not len(order):
        raise ReadError("meshio++: nek5000: the file has no elements")
    if first.files > 1 and len(order) != first.total:
        raise ReadError(
            f"meshio++: nek5000: the step's files have {len(order)} of the mesh's "
            f"{first.total} elements"
        )
    lex_to_vtk = np.array(
        [vtk_tensor_index(k, first.n[0] - 1, first.dim) for k in range(first.size)],
        dtype=np.int64,
    )
    if "coordinates" in first.fields:
        points = _gather(parts, "coordinates", order, lex_to_vtk)
    else:
        there = series.with_geometry(step)
        their_order, their_ids = _order(there)
        if there[0].n != first.n or not (
            np.array_equal(ids, their_ids)
            if ids is not None and their_ids is not None
            else len(order) == len(their_order)
        ):
            raise ReadError(
                "meshio++: nek5000: the coordinates in "
                f"'{there[0].path}' are of another mesh"
            )
        points = _gather(there, "coordinates", their_order, lex_to_vtk)

    point_data = {}
    for name, (width, _) in first.fields.items():
        if name == "coordinates" or points_only:
            continue
        if arrays is not None and name not in arrays:
            continue
        values = _gather(parts, name, order, lex_to_vtk)
        point_data[name] = _pad(values) if width > 1 else values[:, 0]
    n = first.size
    name = {
        (2, 2): "quad",
        (2, 3): "quad9",
        (3, 2): "hexahedron",
        (3, 3): "hexahedron27",
    }.get((first.dim, first.n[0]))
    if name is None:  # `quad16` and the like are in Gmsh's node order
        shape = "QUADRILATERAL" if first.dim == 2 else "HEXAHEDRON"
        name = f"VTK_LAGRANGE_{shape}"
    conn = np.arange(len(points), dtype=np.int64).reshape(-1, n)
    return Mesh(
        _pad(points),
        [CellBlock(name, conn)],
        point_data=point_data,
        field_data={"meshio:time": np.array([first.time])},
    )


def _is_mesh(filename):
    try:
        with open(filename, "rb") as f:
            return f.read(5) in (b"#v002", b"#v004")
    except OSError as exc:
        raise ReadError(f"meshio++: nek5000: cannot open '{filename}'") from exc


def _steps(series):
    return series.steps if series.steps is not None else [series.number]


def time_values(filename):
    """The times of the steps a ``.nek5000`` file lists, or of a field file."""
    if _is_mesh(filename):
        return []
    series = _Series(filename)
    return [_Part(series.one or series.path(k)).time for k in _steps(series)]


def read(filename, points_only=False, arrays=None, time_step=0):
    if _is_mesh(filename):
        if time_step not in (0, -1):
            raise ReadError(
                f"meshio++: time step {time_step} out of range (the file has 1)"
            )
        with open(filename, "rb") as f:
            magic = f.read(5)
            rest = _read_exact(f, 75, ".re2 header")
            return _read_re2(f, rest, magic == b"#v004")
    series = _Series(filename)
    steps = _steps(series)
    if not -len(steps) <= time_step < len(steps):
        raise ReadError(
            f"meshio++: time step {time_step} out of range (the file has {len(steps)})"
        )
    return _read_fields(series, steps[time_step], points_only, arrays)


# --- writing ----------------------------------------------------------------------------


def _conditions(mesh, hexahedra):
    """The side regions as (cell, side, partner cell, partner side, tag), per field."""
    number = np.empty(6, dtype=np.int64)
    number[list(_HEX_SIDES if hexahedra else range(6))] = np.arange(6)
    links = {}
    table = np.asarray(mesh.field_data.get("nek5000:periodic", np.empty((0, 4))))
    if table.ndim == 2 and table.shape[1] == 4:
        links = {(int(a), int(b)): (int(c), int(d)) for a, b, c, d in table}
    fields = {}
    alone = 0
    for region in sorted(mesh.regions, key=lambda r: r.name):
        if region.kind != "side":
            continue
        found = re.fullmatch(r"bc([2-9]|[1-9][0-9]):(.*)", region.name, re.DOTALL)
        field, tag = (int(found[1]), found[2]) if found else (1, region.name)
        out = fields.setdefault(field, [])
        raw = tag.encode("ascii", errors="ignore")[:8].ljust(8, b" ")
        for cell, side in np.asarray(region.entries, dtype=np.int64).reshape(-1, 2):
            here, partner = (int(cell), int(side)), (-1, -1)
            if not 0 <= side < 6:
                raise WriteError(
                    f"meshio++: nek5000: the region '{region.name}' names side {side}"
                )
            if tag == "P":
                other = links.get(here)
                # A table the mesh's cells no longer fit does not name sides both ways.
                if other is not None and links.get(other) == here:
                    partner = other
                else:
                    alone += 1
            out.append(
                (
                    here[0] + 1,
                    number[here[1]] + 1,
                    partner[0] + 1,
                    number[partner[1]] + 1 if partner[1] >= 0 else 0,
                    raw,
                )
            )
    if alone:
        warn(
            f"nek5000: {alone} periodic side(s) are written without the side they meet: "
            'field_data["nek5000:periodic"] does not say it'
        )
    return [fields.get(k, []) for k in range(1, max(fields, default=1) + 1)]


def write(filename, mesh):
    kinds = {cb.type for cb in mesh.cells}
    for kind in kinds - {"quad", "hexahedron"}:
        raise WriteError(
            f"meshio++: nek5000: unsupported cell type '{kind}' "
            "(write quad or hexahedron)"
        )
    if len(kinds) == 2:
        raise WriteError(
            "meshio++: nek5000: cannot mix 2-D quad and 3-D hexahedron blocks"
        )
    if not kinds:
        raise WriteError("meshio++: nek5000: mesh has no quad or hexahedron cells")
    ndim = 2 if kinds == {"quad"} else 3
    nel = sum(len(cb.data) for cb in mesh.cells)

    points = np.asarray(mesh.points, dtype=np.float64)
    points = np.pad(points, ((0, 0), (0, 3 - points.shape[1])))[:, :ndim]
    conditions = _conditions(mesh, ndim == 3)
    with open(filename, "wb") as f:
        # Fortran's (a5,i9,i3,i9).
        f.write(f"#v002{nel:9d}{ndim:3d}{nel:9d}".encode("ascii").ljust(80, b" "))
        f.write(struct.pack("<f", 6.54321))
        for cb in mesh.cells:
            conn = np.asarray(cb.data, dtype=np.int64)
            xyz = points[conn].transpose(0, 2, 1).reshape(len(conn), -1)
            f.write(np.pad(xyz, ((0, 0), (1, 0))).astype("<f8").tobytes())
        f.write(struct.pack("<d", 0.0))  # no curved sides
        for records in conditions:
            f.write(struct.pack("<d", float(len(records))))
            for cell, side, other, there, tag in records:
                f.write(struct.pack("<7d", cell, side, other, there, 0, 0, 0) + tag)
