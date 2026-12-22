"""
I/O for EnSight Gold (.case/.geo), c.f.
<https://vis.lbl.gov/archive/NERSC/Software/ensight/doc/OnlineHelp/UM-C11.pdf>

Handles the FORMAT/GEOMETRY/TIME/VARIABLE sections of the .case file and the
Gold geometry file in ASCII, C-binary and Fortran-binary form (32-bit ints/floats, 80-char
string records, framed as Fortran sequential records in Fortran binary;
a foreign byte order is auto-detected from the plausibility of the
part-number/node-count records). Per the Gold specification connectivity is
positional (1-based index into the part's coordinate list), so "node id
given/ignore" id arrays are skipped. Multi-part files are concatenated into
one point array with the owning part recorded as the ``ensight:part``
cell_data field (only when there are two or more parts). The writer emits a
single part with ``node id assign`` / ``element id assign``, one variable file
per point/cell array and a ``constant per case`` line per scalar field_data
entry. ``VARIABLE`` entries are read back (one file per step, the ``TIME``
section selecting the step) as ``point_data``/``cell_data``/``field_data``. ``polygon`` blocks are written as
``nsided`` and ``polyhedron<N>`` blocks as ``nfaced``, the exact inverse of
what the reader parses (counts, then for ``nfaced`` the face sizes, then the
node ids).
"""

import pathlib

import numpy as np

from .. import _provenance
from .._common import warn
from .._exceptions import ReadError, WriteError
from .._fortran_records import fortran_records, sniff_fortran_records
from .._grid import lattice_cells
from .._mesh import CellBlock, Mesh

ensight_to_meshio_type = {
    "point": "vertex",
    "bar2": "line",
    "bar3": "line3",
    "tria3": "triangle",
    "tria6": "triangle6",
    "quad4": "quad",
    "quad8": "quad8",
    "tetra4": "tetra",
    "tetra10": "tetra10",
    "pyramid5": "pyramid",
    "pyramid13": "pyramid13",
    "penta6": "wedge",
    "penta15": "wedge15",
    "hexa8": "hexahedron",
    "hexa20": "hexahedron20",
}
meshio_to_ensight_type = {v: k for k, v in ensight_to_meshio_type.items()}
ensight_type_num_nodes = {
    "point": 1,
    "bar2": 2,
    "bar3": 3,
    "tria3": 3,
    "tria6": 6,
    "quad4": 4,
    "quad8": 8,
    "tetra4": 4,
    "tetra10": 10,
    "pyramid5": 5,
    "pyramid13": 13,
    "penta6": 6,
    "penta15": 15,
    "hexa8": 8,
    "hexa20": 20,
}

# meshio (== VTK) <-> EnSight node order differs only in the prism triangle
# winding of penta15 vs wedge15 — the same involution VTK's EnSight readers
# apply, so one table serves both directions.
_wedge15_permutation = [0, 2, 1, 3, 5, 4, 8, 7, 6, 11, 10, 9, 12, 14, 13]

_PLAUSIBLE_MAX = 100_000_000


def _permute(cell_type, conn):
    if cell_type == "wedge15":
        return conn[:, _wedge15_permutation]
    return conn


def _case_geo_paths(filename):
    filename = pathlib.Path(filename)
    if filename.suffix == ".case":
        return filename, filename.parent / (filename.stem + ".geo")
    if filename.suffix == ".geo":
        return filename.parent / (filename.stem + ".case"), filename
    return None, None


_CASE_SECTIONS = (
    "FORMAT",
    "GEOMETRY",
    "VARIABLE",
    "TIME",
    "FILE",
    "MATERIAL",
    "SCRIPTS",
)
_VARIABLE_KINDS = (
    "scalar per node:",
    "vector per node:",
    "tensor symm per node:",
    "tensor asym per node:",
    "scalar per element:",
    "vector per element:",
    "tensor symm per element:",
    "tensor asym per element:",
    "scalar per measured node:",
    "vector per measured node:",
    "tensor symm per measured node:",
    "tensor asym per measured node:",
)


def _tokens_after_leading_ints(value):
    """The tokens of a record without its leading ``[ts] [fs]`` integers."""
    tokens = value.split()
    while tokens:
        try:
            int(tokens[0])
        except ValueError:
            break
        tokens.pop(0)
    return tokens


def _leading_ints_and_tokens(value):
    """Return ``(ts_id_or_None, tokens)`` from a record with optional ``[ts] [fs]`` prefix."""
    tokens = value.split()
    ints = []
    while tokens:
        try:
            ints.append(int(tokens[0]))
        except ValueError:
            break
        tokens.pop(0)
    return (ints[0] if ints else None), tokens


def _leading_int(text):
    """``strtol``-style: the integer a string starts with, else 0."""
    digits = ""
    text = text.strip()
    for i, ch in enumerate(text):
        if ch.isdigit() or (i == 0 and ch in "+-"):
            digits += ch
        else:
            break
    try:
        return int(digits)
    except ValueError:
        return 0


def _parse_case_info(case_path):
    """The .case file's GEOMETRY, TIME and VARIABLE sections."""
    section = None
    format_type = ""
    model_value = ""
    measured_value = ""
    info = {
        "time_values": [],
        "start": 0,
        "increment": 1,
        "variables": [],
        "constants": [],
        "time_sets": {},
        "geo_pattern": "",
        "geo_path": None,
        "geo_time_set": None,
        "change_coords_only": False,
        "measured_pattern": "",
        "measured_path": None,
        "measured_time_set": None,
    }
    in_time_values = False
    cur_ts_id = None
    first_ts_id = None
    with open(case_path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                in_time_values = False
                continue
            if line in _CASE_SECTIONS:
                section = line
                in_time_values = False
                continue
            if section == "FORMAT" and line.startswith("type:"):
                format_type = line[5:].strip()
            elif section == "GEOMETRY" and line.startswith("model:"):
                model_value = line[6:].strip()
            elif section == "GEOMETRY" and line.startswith("measured:"):
                measured_value = line[9:].strip()
            elif section == "VARIABLE" and line.startswith("constant per case:"):
                toks = _tokens_after_leading_ints(line[len("constant per case:") :])
                if len(toks) < 2:
                    raise ReadError(
                        f"EnSight: malformed 'constant per case' line: {line}"
                    )
                try:
                    value = float(toks[-1])
                except ValueError:
                    raise ReadError(
                        f"EnSight: malformed 'constant per case' line: {line}"
                    )
                info["constants"].append((" ".join(toks[:-1]), value))
            elif section == "VARIABLE":
                is_complex = line.startswith("complex ")
                rest_line = line[8:] if is_complex else line
                for kind in _VARIABLE_KINDS:
                    if not rest_line.startswith(kind):
                        continue
                    ts_id, toks = _leading_ints_and_tokens(rest_line[len(kind) :])
                    if is_complex:
                        if len(toks) >= 4:
                            try:
                                float(toks[-1])
                                toks = toks[:-1]
                            except ValueError:
                                pass
                        if len(toks) < 3:
                            raise ReadError(
                                f"EnSight: malformed 'complex {kind[:-1]}' line: {line}"
                            )
                        base_name = " ".join(toks[:-2])
                        info["variables"].append(
                            {
                                "kind": kind[:-1],
                                "name": f"{base_name}_real",
                                "pattern": toks[-2],
                                "time_set": ts_id,
                            }
                        )
                        info["variables"].append(
                            {
                                "kind": kind[:-1],
                                "name": f"{base_name}_imag",
                                "pattern": toks[-1],
                                "time_set": ts_id,
                            }
                        )
                    else:
                        if len(toks) < 2:
                            raise ReadError(
                                f"EnSight: malformed '{kind[:-1]}' line: {line}"
                            )
                        info["variables"].append(
                            {
                                "kind": kind[:-1],
                                "name": " ".join(toks[:-1]),
                                "pattern": toks[-1],
                                "time_set": ts_id,
                            }
                        )
                    break
            elif section == "TIME":
                if line.startswith("time set:"):
                    ts_val = _leading_int(line[len("time set:") :])
                    cur_ts_id = (
                        ts_val if ts_val is not None else len(info["time_sets"]) + 1
                    )
                    if first_ts_id is None:
                        first_ts_id = cur_ts_id
                    info["time_sets"][cur_ts_id] = {
                        "start": 0,
                        "increment": 1,
                        "time_values": [],
                        "num_steps": -1,
                    }
                    in_time_values = False
                elif cur_ts_id is not None:
                    ts = info["time_sets"][cur_ts_id]
                    if line.startswith("number of steps:"):
                        ts["num_steps"] = _leading_int(line[len("number of steps:") :])
                    elif line.startswith("filename start number:"):
                        ts["start"] = _leading_int(
                            line[len("filename start number:") :]
                        )
                    elif line.startswith("filename increment:"):
                        ts["increment"] = _leading_int(
                            line[len("filename increment:") :]
                        )
                    elif line.startswith("time values:"):
                        in_time_values = True
                        ts["time_values"] += _floats_prefix(line[len("time values:") :])
                    elif in_time_values:
                        ts["time_values"] += _floats_prefix(line)
                        if (
                            ts["num_steps"] >= 0
                            and len(ts["time_values"]) >= ts["num_steps"]
                        ):
                            in_time_values = False

    if first_ts_id is not None:
        first_ts = info["time_sets"][first_ts_id]
        info["start"] = first_ts["start"]
        info["increment"] = first_ts["increment"]
        info["time_values"] = list(first_ts["time_values"])

    if "ensight gold" not in format_type:
        raise ReadError(
            f"EnSight: case file is not 'type: ensight gold' (got '{format_type}')"
        )
    if not model_value and not measured_value:
        raise ReadError(
            "EnSight: case file has no GEOMETRY 'model:' or 'measured:' entry"
        )

    parent = pathlib.Path(case_path).parent
    if model_value:
        geo_ts, tokens = _leading_ints_and_tokens(model_value)
        if not tokens:
            raise ReadError("EnSight: malformed 'model:' line in case file")
        geo_name = tokens[0]
        info["geo_pattern"] = geo_name
        info["geo_time_set"] = geo_ts
        info["change_coords_only"] = "change_coords_only" in tokens[1:]
        info["geo_path"] = parent / geo_name
    if measured_value:
        meas_ts, mtoks = _leading_ints_and_tokens(measured_value)
        if not mtoks:
            raise ReadError("EnSight: malformed 'measured:' line in case file")
        mname = mtoks[0]
        info["measured_pattern"] = mname
        info["measured_time_set"] = meas_ts
        info["measured_path"] = parent / mname
    return info


def _floats_prefix(text):
    """The leading run of numbers of a line (``>>`` into a double stops at a non-number)."""
    out = []
    for tok in text.split():
        try:
            out.append(float(tok))
        except ValueError:
            break
    return out


def _parse_case(case_path):
    """Parse the .case file and return the resolved geometry file path."""
    return _parse_case_info(case_path)["geo_path"]


def _resolve_wildcard(pattern, number):
    """Replace the run of ``*`` with ``number``, zero-padded to the run's width."""
    star = pattern.find("*")
    if star < 0:
        return pattern
    width = 0
    while star + width < len(pattern) and pattern[star + width] == "*":
        width += 1
    digits = f"{number:0{width}d}"
    if len(digits) > width:
        digits = digits[-width:]
    return pattern[:star] + digits + pattern[star + width :]


class _AsciiCursor:
    """Record/number stream over an ASCII Gold geometry file."""

    def __init__(self, text):
        self.lines = text.splitlines()
        self.li = 0
        self.toks = []

    def at_end(self):
        if self.toks:
            return False
        for line in self.lines[self.li :]:
            if line.strip():
                return False
        return True

    def next_record(self):
        # A string record always starts on a fresh line.
        self.toks = []
        while self.li < len(self.lines):
            line = self.lines[self.li].strip()
            self.li += 1
            if line:
                return line
        raise ReadError("EnSight: unexpected end of geometry file")

    def peek_record(self):
        if self.at_end():
            return ""
        saved_li, saved_toks = self.li, self.toks
        rec = self.next_record()
        self.li, self.toks = saved_li, saved_toks
        return rec

    def _next_token(self):
        while not self.toks:
            if self.li >= len(self.lines):
                raise ReadError("EnSight: unexpected end of geometry file")
            self.toks = self.lines[self.li].split()
            self.li += 1
        return self.toks.pop(0)

    def next_int(self):
        try:
            return int(self._next_token())
        except ValueError:
            raise ReadError("EnSight: expected an integer in geometry file")

    def read_ints(self, n):
        return np.array([self.next_int() for _ in range(n)], dtype=np.int64)

    def read_floats(self, n):
        try:
            return np.array(
                [float(self._next_token()) for _ in range(n)], dtype=np.float64
            )
        except ValueError:
            raise ReadError("EnSight: expected a number in geometry file")

    def skip_ints(self, n):
        for _ in range(n):
            self._next_token()

    def check_swap(self, maximum, prefer_smaller=False):
        pass


class _BinaryCursor:
    """Record/number stream over a C-binary Gold geometry file (or a
    Fortran-binary one with its record markers stripped)."""

    def __init__(self, data, order="=", start=80):
        # `order` seeds the byte order when the file says it (Fortran markers).
        self.data = data
        self.pos = start  # past the leading "C Binary"/"Fortran Binary" record
        self.i4 = np.dtype(np.int32).newbyteorder(order)
        self.f4 = np.dtype(np.float32).newbyteorder(order)

    def at_end(self):
        return self.pos >= len(self.data)

    def next_record(self):
        if self.pos + 80 > len(self.data):
            raise ReadError("EnSight: truncated binary geometry file")
        rec = self.data[self.pos : self.pos + 80]
        self.pos += 80
        return rec.split(b"\0", 1)[0].decode("ascii", errors="replace").strip()

    def peek_record(self):
        if self.pos + 80 > len(self.data):
            return ""
        saved = self.pos
        rec = self.next_record()
        self.pos = saved
        return rec

    def next_int(self):
        return int(self.read_ints(1)[0])

    def read_ints(self, n):
        if self.pos + 4 * n > len(self.data):
            raise ReadError("EnSight: truncated binary geometry file")
        out = np.frombuffer(self.data, dtype=self.i4, count=n, offset=self.pos)
        self.pos += 4 * n
        return out.astype(np.int64)

    def read_floats(self, n):
        if self.pos + 4 * n > len(self.data):
            raise ReadError("EnSight: truncated binary geometry file")
        out = np.frombuffer(self.data, dtype=self.f4, count=n, offset=self.pos)
        self.pos += 4 * n
        return out.astype(np.float64)

    def skip_ints(self, n):
        if self.pos + 4 * n > len(self.data):
            raise ReadError("EnSight: truncated binary geometry file")
        self.pos += 4 * n

    def check_swap(self, maximum, prefer_smaller=False):
        """Enable byte-swapping when the next int32 is implausible as-is but
        plausible with the opposite byte order. With ``prefer_smaller`` (used
        at the tiny part-number record, where e.g. bswap(1) = 16777216 is
        still "plausible"), the smaller of two plausible interpretations
        wins."""
        if self.pos + 4 > len(self.data):
            return
        v = int(np.frombuffer(self.data, dtype=self.i4, count=1, offset=self.pos)[0])
        swapped = self.i4.newbyteorder("S")
        s = int(np.frombuffer(self.data, dtype=swapped, count=1, offset=self.pos)[0])
        v_ok = 0 <= v <= maximum
        s_ok = 0 <= s <= maximum
        if (not v_ok and s_ok) or (prefer_smaller and v_ok and s_ok and s < v):
            self.i4 = swapped
            self.f4 = self.f4.newbyteorder("S")


def _ids_in_file(record, what):
    # "given" and "ignore" both put id arrays in the file; only the presence
    # matters — Gold connectivity is positional, so ids are always skipped.
    mode = record.split()[-1]
    if mode in ("given", "ignore"):
        return True
    if mode in ("off", "assign"):
        return False
    raise ReadError(f"EnSight: malformed '{what} id' record: {record}")


def _parse_geo(cur, layout=None):
    cur.next_record()  # description line 1
    cur.next_record()  # description line 2
    node_id_rec = cur.next_record()
    if not node_id_rec.startswith("node id"):
        raise ReadError(f"EnSight: expected 'node id' record, got: {node_id_rec}")
    elem_id_rec = cur.next_record()
    if not elem_id_rec.startswith("element id"):
        raise ReadError(f"EnSight: expected 'element id' record, got: {elem_id_rec}")
    node_ids_in_file = _ids_in_file(node_id_rec, "node")
    elem_ids_in_file = _ids_in_file(elem_id_rec, "element")

    if cur.peek_record().startswith("extents"):
        cur.next_record()
        cur.read_floats(6)

    all_points = []
    blocks = []  # (cell_type, data, num_cells, part_id)
    parts = []  # (part_id, point_offset, num_points), in file order
    iblank_parts = []  # (point_offset, iblank array or None) of the block parts
    structured_dims = {}  # block_index -> (ni, nj, nk)
    num_parts = 0

    while not cur.at_end():
        rec = cur.next_record()
        if not rec.startswith("part"):
            raise ReadError(f"EnSight: expected 'part' record, got: {rec}")
        cur.check_swap(_PLAUSIBLE_MAX, prefer_smaller=True)
        part_id = cur.next_int()
        num_parts += 1
        cur.next_record()  # part description

        rec = cur.next_record()
        if rec.startswith("block"):
            point_offset = sum(p.shape[0] for p in all_points)
            xyz, cell_type, conn, iblank, dims = _read_block(
                cur, rec, node_ids_in_file, return_dims=True
            )
            parts.append((part_id, point_offset, xyz.shape[0]))
            all_points.append(xyz)
            structured_dims[len(blocks)] = dims
            blocks.append((cell_type, conn + point_offset, len(conn), part_id))
            iblank_parts.append((point_offset, iblank))
            continue
        if not rec.startswith("coordinates"):
            raise ReadError(f"EnSight: expected 'coordinates' record, got: {rec}")
        cur.check_swap(_PLAUSIBLE_MAX)
        nn = cur.next_int()
        if nn < 0:
            raise ReadError("EnSight: negative node count")
        point_offset = sum(p.shape[0] for p in all_points)
        parts.append((part_id, point_offset, nn))

        if node_ids_in_file:
            cur.skip_ints(nn)
        x = cur.read_floats(nn)
        y = cur.read_floats(nn)
        z = cur.read_floats(nn)
        all_points.append(np.column_stack([x, y, z]))

        def resolve(conn, nn=nn, point_offset=point_offset):
            # 1-based positional index within this part -> global 0-based.
            out = np.asarray(conn, dtype=np.int64) - 1
            if out.size > 0 and (out.min() < 0 or out.max() >= nn):
                raise ReadError("EnSight: connectivity index out of range")
            return out + point_offset

        while not cur.at_end():
            kw = cur.peek_record()
            if not kw or kw.startswith("part"):
                break
            cur.next_record()
            if kw.startswith("g_"):  # ghost cells carry the same data
                kw = kw[2:]

            cur.check_swap(_PLAUSIBLE_MAX)
            ne = cur.next_int()
            if ne < 0:
                raise ReadError("EnSight: negative element count")
            if elem_ids_in_file:
                cur.skip_ints(ne)

            if kw == "nsided":
                sizes = cur.read_ints(ne)
                flat = resolve(cur.read_ints(int(sizes.sum())))
                offsets = np.concatenate([[0], np.cumsum(sizes)])
                rows = [flat[offsets[c] : offsets[c + 1]] for c in range(ne)]
                blocks.append(("polygon", rows, ne, part_id))
            elif kw == "nfaced":
                nfaces = cur.read_ints(ne)
                fsizes = cur.read_ints(int(nfaces.sum()))
                flat = resolve(cur.read_ints(int(fsizes.sum())))
                cells = []
                face_at = 0
                node_at = 0
                for c in range(ne):
                    faces = []
                    for _ in range(int(nfaces[c])):
                        size = int(fsizes[face_at])
                        face_at += 1
                        faces.append(flat[node_at : node_at + size])
                        node_at += size
                    cells.append(faces)
                # Group by unique node count into "polyhedron<N>" blocks,
                # preserving first-seen order (the openfoam convention).
                groups = {}
                order = []
                for cell in cells:
                    n = np.unique(np.concatenate(cell)).size
                    if n not in groups:
                        groups[n] = []
                        order.append(n)
                    groups[n].append(cell)
                for n in order:
                    blocks.append(
                        (f"polyhedron{n}", groups[n], len(groups[n]), part_id)
                    )
            else:
                if kw not in ensight_to_meshio_type:
                    raise ReadError(f"EnSight: unsupported element keyword: {kw}")
                npc = ensight_type_num_nodes[kw]
                cell_type = ensight_to_meshio_type[kw]
                conn = cur.read_ints(ne * npc).reshape(ne, npc)
                conn = resolve(_permute(cell_type, conn))
                blocks.append((cell_type, conn, ne, part_id))

    points = (
        np.concatenate(all_points) if all_points else np.empty((0, 3), dtype=np.float64)
    )
    cells = [CellBlock(cell_type, data) for cell_type, data, _, _ in blocks]
    if layout is not None:
        for part_id, offset, count in parts:
            layout.append(
                {
                    "id": part_id,
                    "offset": offset,
                    "count": count,
                    "blocks": [
                        (i, ne)
                        for i, b in enumerate(blocks)
                        if b[3] == part_id
                        for ne in (b[2],)
                    ],
                }
            )
    cell_data = {}
    if num_parts >= 2:
        cell_data["ensight:part"] = [
            np.full(ne, part_id, dtype=np.int64) for _, _, ne, part_id in blocks
        ]
    point_data = {}
    if any(ib is not None for _, ib in iblank_parts):
        # EnSight's iblank array is per node: 0 blanked, 1 visible, others
        # (ghost, boundary markers) kept as they are.
        mask = np.ones(points.shape[0], dtype=np.uint8)
        for offset, ib in iblank_parts:
            if ib is not None:
                mask[offset : offset + len(ib)] = ib
        point_data["ensight:iblank"] = mask
    field_data = {
        f"meshio:structured:{bi}": np.asarray(dims, dtype=np.int64)
        for bi, dims in structured_dims.items()
    }
    return Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
    )


def _read_block(cur, record, node_ids_in_file, return_dims=False):
    """A structured ``block`` part: ``(points, cell type, connectivity, iblank)``.

    ``block`` is curvilinear (every coordinate given), ``block uniform`` is an
    origin and a spacing, ``block rectilinear`` one coordinate line per axis;
    ``iblanked`` adds a per-node integer array. The points are expanded with
    ``i`` fastest, and the lattice becomes hexahedra, quads or lines.
    """
    words = record.split()[1:]
    kind = "curvilinear"
    for w in words:
        if w in ("uniform", "rectilinear"):
            kind = w
    iblanked = "iblanked" in words
    cur.check_swap(_PLAUSIBLE_MAX)
    ni, nj, nk = (int(v) for v in cur.read_ints(3))
    if min(ni, nj, nk) < 1:
        raise ReadError("EnSight: a block needs at least one node in each direction")
    n = ni * nj * nk
    if kind == "uniform":
        org = cur.read_floats(3)
        delta = cur.read_floats(3)
        z, y, x = np.meshgrid(
            org[2] + delta[2] * np.arange(nk),
            org[1] + delta[1] * np.arange(nj),
            org[0] + delta[0] * np.arange(ni),
            indexing="ij",
        )
        xyz = np.column_stack([x.reshape(-1), y.reshape(-1), z.reshape(-1)])
    elif kind == "rectilinear":
        xs = cur.read_floats(ni)
        ys = cur.read_floats(nj)
        zs = cur.read_floats(nk)
        z, y, x = np.meshgrid(zs, ys, xs, indexing="ij")
        xyz = np.column_stack([x.reshape(-1), y.reshape(-1), z.reshape(-1)])
    else:
        if node_ids_in_file:
            cur.skip_ints(n)
        xyz = np.column_stack(
            [cur.read_floats(n), cur.read_floats(n), cur.read_floats(n)]
        )
    iblank = None
    if iblanked:
        iblank = np.asarray(cur.read_ints(n), dtype=np.uint8)
    cell_type, conn = lattice_cells(ni, nj, nk)
    if return_dims:
        return xyz, cell_type, conn.astype(np.int64), iblank, (ni, nj, nk)
    return xyz, cell_type, conn.astype(np.int64), iblank


def _unframe_fortran(data):
    """The joined payloads of a Fortran-binary geometry file and their byte order
    (``"<"`` or ``">"``), or ``None``.

    Fortran binary is the C-binary stream with every WRITE framed as a Fortran
    sequential unformatted record; its first record is the 80-byte ``Fortran
    Binary`` string. Joining the payloads gives the C-binary stream back.
    """
    layout = sniff_fortran_records(data)
    if layout is None:
        return None
    width = layout[0]
    if not data[width : width + 80].startswith(b"Fortran Binary"):
        return None
    records = fortran_records(data, layout, "EnSight geometry file")
    return b"".join(data[off : off + size] for off, size in records), layout[1]


def _unframe_variable_fortran(data):
    """Like :func:`_unframe_fortran` for a variable file, which has no format record."""
    layout = sniff_fortran_records(data)
    if layout is None:
        return None
    records = fortran_records(data, layout, "EnSight variable file")
    return b"".join(data[off : off + size] for off, size in records), layout[1]


def _variable_ncomp(kind):
    if kind.startswith("vector"):
        return 3
    if kind.startswith("tensor symm"):
        return 6
    if kind.startswith("tensor asym"):
        return 9
    return 1


def _read_variable_file(cur, per_node, ncomp, layout, total_points):
    """One variable file against the geometry's part/block layout."""
    cur.next_record()  # description line
    point_out = None
    if per_node:
        shape = (total_points,) if ncomp == 1 else (total_points, ncomp)
        point_out = np.zeros(shape, dtype=np.float64)
    block_out = {}
    for part in layout:
        rec = cur.next_record()
        if not rec.startswith("part"):
            raise ReadError(
                f"EnSight: expected 'part' record in variable file, got: {rec}"
            )
        cur.check_swap(_PLAUSIBLE_MAX, prefer_smaller=True)
        if cur.next_int() != part["id"]:
            raise ReadError(
                "EnSight: variable file's part sequence does not match the geometry's"
            )
        if per_node:
            rec = cur.next_record()
            if not rec.startswith("coordinates"):
                raise ReadError(
                    "EnSight: expected 'coordinates' record in variable file, "
                    f"got: {rec}"
                )
            lo, n = part["offset"], part["count"]
            for c in range(ncomp):
                values = cur.read_floats(n)
                if ncomp == 1:
                    point_out[lo : lo + n] = values
                else:
                    point_out[lo : lo + n, c] = values
            continue
        for block_index, num_cells in part["blocks"]:
            cur.next_record()  # element type; not re-validated by name
            shape = (num_cells,) if ncomp == 1 else (num_cells, ncomp)
            block = np.zeros(shape, dtype=np.float64)
            for c in range(ncomp):
                values = cur.read_floats(num_cells)
                if ncomp == 1:
                    block[:] = values
                else:
                    block[:, c] = values
            block_out[block_index] = block
    return point_out if per_node else block_out


def _read_variable_file_auto(path, encoding, per_node, ncomp, layout, total_points):
    data = pathlib.Path(path).read_bytes()
    binary_layout = (
        len(data) >= 160 and data[80:].startswith(b"part") and b"\n" not in data[:80]
    ) or data.startswith(b"C Binary")
    if encoding != "ascii" and not binary_layout:
        head = data[:1024]
        eol = head.find(b"\n")
        if b"\0" not in head and 0 <= eol < 81:
            encoding = "ascii"
    if encoding == "fortran":
        unframed = _unframe_variable_fortran(data)
        if unframed is None:
            raise ReadError(
                f"EnSight: variable file '{path}' is not Fortran binary like its "
                "geometry file"
            )
        cur = _BinaryCursor(unframed[0], unframed[1], start=0)
    elif encoding == "cbinary":
        standard = len(data) >= 160 and data[80:].startswith(b"part")
        start = 80 if (not standard and data.startswith(b"C Binary")) else 0
        cur = _BinaryCursor(data, start=start)
    else:
        cur = _AsciiCursor(data.decode("utf-8", errors="replace"))
    return _read_variable_file(cur, per_node, ncomp, layout, total_points)


def _swap_tensor_symm(arr):
    """EnSight's ``11 22 33 12 13 23`` <-> meshio++'s ``xx yy zz xy yz zx``."""
    out = np.array(arr, copy=True)
    if out.size:
        out[:, [4, 5]] = out[:, [5, 4]]
    return out


def _step_file_number(case_info, time_step, time_set=None):
    """The file number of a time step: ``start + step * increment``."""
    ts = case_info.get("time_sets", {}).get(time_set) if time_set is not None else None
    times = ts["time_values"] if ts is not None else case_info["time_values"]
    start = ts["start"] if ts is not None else case_info["start"]
    increment = ts["increment"] if ts is not None else case_info["increment"]
    step = 0
    if times:
        step = time_step
        if step < 0:
            step += len(times)
        if not 0 <= step < len(times):
            raise ReadError(
                f"EnSight: time step {time_step} out of range for {len(times)} step(s)"
            )
    elif time_step != 0:
        raise ReadError(
            "EnSight: mTimeStep requested but the case file has no TIME section to "
            "resolve it against"
        )
    return start + step * increment


def _read_geo_file(geo_path, layout):
    with open(geo_path, "rb") as f:
        data = f.read()
    unframed = _unframe_fortran(data)
    if unframed is not None:
        return "fortran", _parse_geo(_BinaryCursor(*unframed), layout)
    if len(data) >= 80 and data.startswith(b"C Binary"):
        return "cbinary", _parse_geo(_BinaryCursor(data), layout)
    return "ascii", _parse_geo(
        _AsciiCursor(data.decode("utf-8", errors="replace")), layout
    )


def _read_measured_geo_file(path):
    """Read an EnSight Gold measured geometry (`particle coordinates`) file."""
    data = pathlib.Path(path).read_bytes()

    def _parse_bin(cur):
        cur.next_record()  # description
        hdr = cur.next_record().strip()
        if "particle coordinates" not in hdr:
            raise ReadError(
                "EnSight: measured geometry file missing 'particle coordinates' header"
            )
        n = int(cur.next_int())
        if n < 0:
            raise ReadError("EnSight: negative measured particle count")
        cur.skip_ints(n)  # particle IDs
        coords = np.asarray(cur.read_floats(n * 3), dtype=np.float64).reshape(n, 3)
        return coords

    unframed = _unframe_fortran(data)
    if unframed is not None:
        return "fortran", _parse_bin(_BinaryCursor(*unframed))
    if len(data) >= 80 and data[:8] == b"C Binary":
        return "cbinary", _parse_bin(_BinaryCursor(data))

    lines = data.decode("utf-8", errors="replace").splitlines()
    if len(lines) < 3 or "particle coordinates" not in lines[1]:
        raise ReadError(
            "EnSight: measured geometry file missing 'particle coordinates' header"
        )
    try:
        n = int(lines[2].strip().split()[0])
    except (ValueError, IndexError) as exc:
        raise ReadError(
            "EnSight: invalid particle count in measured geometry file"
        ) from exc
    if n < 0:
        raise ReadError("EnSight: negative measured particle count")
    toks = " ".join(lines[3:]).split()
    if len(toks) < n * 4:
        raise ReadError("EnSight: truncated ASCII measured particle coordinates")
    pts = np.empty((n, 3), dtype=np.float64)
    for i in range(n):
        pts[i, 0] = float(toks[i * 4 + 1])
        pts[i, 1] = float(toks[i * 4 + 2])
        pts[i, 2] = float(toks[i * 4 + 3])
    return "ascii", pts


def _read_measured_variable_file(path, preferred, num_measured, ncomp):
    """Read an EnSight Gold `per measured node` variable file."""
    data = pathlib.Path(path).read_bytes()
    total = num_measured * ncomp

    unframed = _unframe_fortran(data)
    if unframed is not None:
        payload, swap = unframed
        if len(payload) >= 80 + total * 4:
            cur = _BinaryCursor(payload, swap=swap, start=80)
            vals = np.asarray(cur.read_floats(total), dtype=np.float64)
            return vals if ncomp == 1 else vals.reshape(num_measured, ncomp)

    head = data[:80]
    has_nul = b"\x00" in head
    has_nl = b"\n" in head
    exact_bin = len(data) == 80 + total * 4
    looks_bin = (
        (preferred == "cbinary" and (exact_bin or (has_nul and not has_nl)))
        or (has_nul and not has_nl)
        or (exact_bin and not has_nl)
    )
    if looks_bin and len(data) >= 80 + total * 4:
        cur = _BinaryCursor(data, start=80)
        vals = np.asarray(cur.read_floats(total), dtype=np.float64)
        return vals if ncomp == 1 else vals.reshape(num_measured, ncomp)

    lines = data.decode("utf-8", errors="replace").splitlines()
    if not lines:
        raise ReadError("EnSight: empty measured variable file")
    toks = " ".join(lines[1:]).split()
    if len(toks) < total:
        raise ReadError("EnSight: truncated ASCII measured variable file")
    vals = np.array([float(t) for t in toks[:total]], dtype=np.float64)
    return vals if ncomp == 1 else vals.reshape(num_measured, ncomp)


def read(filename, time_step=0):
    filename = pathlib.Path(filename)
    case_info = None
    file_number = None
    if filename.suffix == ".case":
        case_info = _parse_case_info(filename)
        geo_path = case_info["geo_path"]
        if (
            "*" in case_info["geo_pattern"]
            or "*" in case_info["measured_pattern"]
            or case_info["variables"]
        ):
            file_number = _step_file_number(case_info, time_step)
        if geo_path is None:
            layout = []
            encoding = "ascii"
            mesh = Mesh(np.zeros((0, 3), dtype=np.float64), [])
            return _finish_read(
                mesh, case_info, filename, encoding, layout, file_number, time_step
            )
        if "*" in case_info["geo_pattern"]:
            parent = filename.parent
            geo_path = parent / _resolve_wildcard(case_info["geo_pattern"], file_number)
            if case_info["change_coords_only"]:
                # Connectivity from the first file, coordinates from the step's.
                first = parent / _resolve_wildcard(
                    case_info["geo_pattern"], case_info["start"]
                )
                layout = []
                encoding, mesh = _read_geo_file(first, layout)
                if geo_path != first:
                    _, moved = _read_geo_file(geo_path, [])
                    if moved.points.shape != mesh.points.shape:
                        raise ReadError(
                            "EnSight: a change_coords_only geometry file holds a "
                            "different number of points than the first"
                        )
                    mesh.points = moved.points
                return _finish_read(
                    mesh, case_info, filename, encoding, layout, file_number, time_step
                )
    else:
        geo_path = filename
    layout = []
    encoding, mesh = _read_geo_file(geo_path, layout)
    return _finish_read(
        mesh, case_info, filename, encoding, layout, file_number, time_step
    )


def _finish_read(mesh, case_info, filename, encoding, layout, file_number, time_step=0):
    if case_info is None:
        return mesh

    model_npts = len(mesh.points)
    model_nblocks = len(mesh.cells)
    measured_npts = 0
    measured_encoding = encoding
    if case_info["measured_path"] is not None:
        meas_path = case_info["measured_path"]
        if "*" in case_info["measured_pattern"]:
            meas_ts = case_info.get("measured_time_set")
            meas_num = (
                _step_file_number(case_info, time_step, meas_ts)
                if meas_ts is not None
                else file_number
            )
            meas_path = filename.parent / _resolve_wildcard(
                case_info["measured_pattern"], meas_num
            )
        measured_encoding, meas_pts = _read_measured_geo_file(meas_path)
        measured_npts = len(meas_pts)
        if measured_npts > 0:
            if model_npts > 0:
                base = np.zeros((model_npts, 3), dtype=np.float64)
                d = min(mesh.points.shape[1], 3)
                base[:, :d] = mesh.points[:, :d]
                mesh.points = np.vstack([base, meas_pts])
            else:
                mesh.points = meas_pts
            vconn = np.arange(
                model_npts, model_npts + measured_npts, dtype=np.int64
            ).reshape(-1, 1)
            mesh.cells.append(CellBlock("vertex", vconn))
            if "ensight:part" in mesh.cell_data:
                mesh.cell_data["ensight:part"].append(
                    np.zeros(measured_npts, dtype=np.int64)
                )

    if not (case_info["variables"] or case_info["constants"]):
        return mesh

    for name, value in case_info["constants"]:
        mesh.field_data[name] = np.array([value], dtype=np.float64)
    if not case_info["variables"]:
        return mesh

    total_npts = model_npts + measured_npts
    for var in case_info["variables"]:
        per_measured = "per measured node" in var["kind"]
        per_node = not per_measured and "per node" in var["kind"]
        per_element = "per element" in var["kind"]
        if not per_node and not per_element and not per_measured:
            continue
        ncomp = _variable_ncomp(var["kind"])
        tensor_symm = var["kind"].startswith("tensor symm")
        var_ts = var.get("time_set")
        var_num = (
            _step_file_number(case_info, time_step, var_ts)
            if var_ts is not None
            else file_number
        )
        resolved = _resolve_wildcard(var["pattern"], var_num)
        var_path = filename.parent / resolved
        if per_measured:
            if measured_npts == 0:
                continue
            mvals = _read_measured_variable_file(
                var_path, measured_encoding, measured_npts, ncomp
            )
            if tensor_symm and mvals.size:
                mvals = _swap_tensor_symm(mvals)
            out = np.full(
                (total_npts,) if ncomp == 1 else (total_npts, ncomp),
                np.nan,
                dtype=np.float64,
            )
            out[model_npts:] = mvals
            mesh.point_data[var["name"]] = out
        elif per_node:
            values = _read_variable_file_auto(
                var_path, encoding, True, ncomp, layout, model_npts
            )
            if tensor_symm:
                values = _swap_tensor_symm(values)
            if measured_npts > 0:
                out = np.full(
                    (total_npts,) if ncomp == 1 else (total_npts, ncomp),
                    np.nan,
                    dtype=np.float64,
                )
                out[:model_npts] = values
                mesh.point_data[var["name"]] = out
            else:
                mesh.point_data[var["name"]] = values
        else:
            values = _read_variable_file_auto(
                var_path, encoding, False, ncomp, layout, model_npts
            )
            blocks = []
            for i in range(model_nblocks):
                blk = values.get(i)
                if blk is None:
                    blk = np.zeros(
                        (len(mesh.cells[i]),)
                        if ncomp == 1
                        else (len(mesh.cells[i]), ncomp)
                    )
                blocks.append(
                    _swap_tensor_symm(blk) if tensor_symm and blk.size else blk
                )
            if measured_npts > 0:
                pad = np.full(
                    (measured_npts,) if ncomp == 1 else (measured_npts, ncomp),
                    np.nan,
                    dtype=np.float64,
                )
                blocks.append(pad)
            mesh.cell_data[var["name"]] = blocks
    return mesh


def _str80(s):
    return s.encode("ascii")[:79].ljust(80, b"\0")


def _ragged_layout(cell_block):
    """The ``nsided`` / ``nfaced`` runs of a ``polygon`` / ``polyhedron`` block.

    Returns ``(keyword, counts, sizes, rings)``: the per-cell node count
    (``nsided``) or face count (``nfaced``), the per-face node count (``nfaced``
    only, else empty), and the 0-based node-id arrays in file order (one per
    polygon, or one per face).
    """
    if cell_block.type.startswith("polyhedron"):
        rings = [
            np.asarray(face, dtype=np.int64)
            for cell in cell_block.data
            for face in cell
        ]
        counts = [len(cell) for cell in cell_block.data]
        return "nfaced", counts, [ring.size for ring in rings], rings
    rings = [np.asarray(row, dtype=np.int64) for row in cell_block.data]
    return "nsided", [ring.size for ring in rings], [], rings


class _Part:
    """One ``part`` of a geometry file: its id and description, its points,
    its cell blocks and where they come from in the mesh (``node_idx`` indexes
    the mesh's points, ``block_idx`` its cell blocks)."""

    def __init__(
        self,
        part_id,
        name,
        points,
        cells,
        node_idx,
        block_idx,
        structured_dims=None,
        iblank=None,
    ):
        self.id = part_id
        self.name = name
        self.points = points
        self.cells = cells
        self.node_idx = node_idx
        self.block_idx = block_idx
        self.structured_dims = structured_dims
        self.iblank = iblank


def _remap_block(cell_block, lookup):
    """``cell_block`` with its node ids mapped through ``lookup``."""
    if cell_block.type.startswith("polyhedron"):
        data = [
            [lookup[np.asarray(face, dtype=np.int64)] for face in cell]
            for cell in cell_block.data
        ]
    elif cell_block.type.startswith("polygon"):
        data = [lookup[np.asarray(row, dtype=np.int64)] for row in cell_block.data]
    else:
        data = lookup[np.asarray(cell_block.data, dtype=np.int64)]
    return CellBlock(cell_block.type, data)


def _block_nodes(cell_block):
    if cell_block.type.startswith("polyhedron"):
        rings = [np.asarray(f, dtype=np.int64) for c in cell_block.data for f in c]
    elif cell_block.type.startswith("polygon"):
        rings = [np.asarray(r, dtype=np.int64) for r in cell_block.data]
    else:
        return np.asarray(cell_block.data, dtype=np.int64).reshape(-1)
    return np.concatenate(rings) if rings else np.empty(0, dtype=np.int64)


def _part_structured_info(mesh, block_idx, node_idx, num_pts):
    if len(block_idx) != 1:
        return None, None
    key = f"meshio:structured:{block_idx[0]}"
    raw = (mesh.field_data or {}).get(key)
    if raw is None:
        return None, None
    arr = np.asarray(raw, dtype=np.int64).ravel()
    if arr.size != 3 or int(arr[0]) <= 0 or int(arr[1]) <= 0 or int(arr[2]) <= 0:
        return None, None
    if int(arr[0] * arr[1] * arr[2]) != num_pts:
        return None, None
    dims = (int(arr[0]), int(arr[1]), int(arr[2]))
    ghost = (mesh.point_data or {}).get("vtkGhostType")
    iblank = None
    if ghost is not None:
        g = np.asarray(ghost).ravel()
        vals = g[node_idx] if node_idx is not None else g
        iblank = np.where(vals == 0, 1, 0).astype(np.int32)
    return dims, iblank


def _parts_to_write(mesh, points):
    """The parts a mesh is written as: one per distinct ``cell_data["ensight:part"]``
    value, in first-seen order, each with the points its blocks use; a mesh
    without the array is one part holding every point and block."""
    ids = mesh.cell_data.get("ensight:part")
    if ids is None or len(ids) != len(mesh.cells) or len(mesh.cells) == 0:
        dims, iblank = _part_structured_info(
            mesh, list(range(len(mesh.cells))), None, points.shape[0]
        )
        return [
            _Part(
                1,
                "Mesh",
                points,
                list(mesh.cells),
                None,
                None,
                structured_dims=dims,
                iblank=iblank,
            )
        ]
    block_part = []
    for arr in ids:
        arr = np.asarray(arr)
        block_part.append(int(arr[0]) if arr.size else None)
    order = []
    for pid in block_part:
        if pid is not None and pid not in order:
            order.append(pid)
    if len(order) < 2:
        dims, iblank = _part_structured_info(
            mesh, list(range(len(mesh.cells))), None, points.shape[0]
        )
        return [
            _Part(
                1,
                "Mesh",
                points,
                list(mesh.cells),
                None,
                None,
                structured_dims=dims,
                iblank=iblank,
            )
        ]
    parts = []
    for pid in order:
        block_idx = [i for i, p in enumerate(block_part) if p == pid]
        used = np.unique(
            np.concatenate([_block_nodes(mesh.cells[i]) for i in block_idx])
        )
        lookup = np.full(points.shape[0], -1, dtype=np.int64)
        lookup[used] = np.arange(used.size)
        cells = [_remap_block(mesh.cells[i], lookup) for i in block_idx]
        dims, iblank = _part_structured_info(mesh, block_idx, used, used.size)
        parts.append(
            _Part(
                pid,
                f"Part {pid}",
                points[used],
                cells,
                used,
                block_idx,
                structured_dims=dims,
                iblank=iblank,
            )
        )
    return parts


def _write_geo_ascii(fh, parts):
    fh.write(b"EnSight Gold Geometry File\n")
    fh.write(f"{_provenance.lines(_provenance.SlotTier.BOUNDED)[0]}\n".encode())
    fh.write(b"node id assign\n")
    fh.write(b"element id assign\n")
    for part in parts:
        _write_part_ascii(fh, part)


def _write_part_ascii(fh, part):
    points, cells = part.points, part.cells
    fh.write(b"part\n")
    fh.write(f"{part.id:10d}\n".encode())
    fh.write(f"{part.name}\n".encode())
    if part.structured_dims is not None:
        ni, nj, nk = part.structured_dims
        fh.write(b"block iblanked\n" if part.iblank is not None else b"block\n")
        fh.write(f"{ni:10d}{nj:10d}{nk:10d}\n".encode())
        for c in range(3):
            fh.write("".join(f"{v:12.5e}\n" for v in points[:, c]).encode())
        if part.iblank is not None:
            fh.write("".join(f"{int(v):10d}\n" for v in part.iblank).encode())
        return
    fh.write(b"coordinates\n")
    fh.write(f"{points.shape[0]:10d}\n".encode())
    for c in range(3):
        fh.write("".join(f"{v:12.5e}\n" for v in points[:, c]).encode())
    for cell_block in cells:
        if cell_block.type.startswith(("polygon", "polyhedron")):
            keyword, counts, sizes, rings = _ragged_layout(cell_block)
            fh.write(f"{keyword}\n".encode())
            fh.write(f"{len(counts):10d}\n".encode())
            fh.write("".join(f"{n:10d}\n" for n in counts + sizes).encode())
            fh.write(
                "".join(
                    "".join(f"{v + 1:10d}" for v in ring) + "\n" for ring in rings
                ).encode()
            )
            continue
        conn = _permute(cell_block.type, np.asarray(cell_block.data)) + 1
        fh.write(f"{meshio_to_ensight_type[cell_block.type]}\n".encode())
        fh.write(f"{conn.shape[0]:10d}\n".encode())
        fh.write(
            "".join("".join(f"{v:10d}" for v in row) + "\n" for row in conn).encode()
        )


def _write_geo_binary(fh, parts, fortran=False):
    # One record per string, count or array: Fortran binary frames each as a
    # Fortran sequential unformatted record (native 4-byte length markers), the
    # layout vtkEnSightGoldBinaryReader reads.
    def record(payload):
        if fortran:
            if len(payload) > np.iinfo(np.int32).max:
                raise WriteError(
                    "EnSight: a Fortran-binary record over 2 GiB cannot be written"
                )
            marker = np.int32(len(payload)).tobytes()
            fh.write(marker + payload + marker)
        else:
            fh.write(payload)

    int32_max = np.iinfo(np.int32).max
    record(_str80("Fortran Binary" if fortran else "C Binary"))
    record(_str80("EnSight Gold Geometry File"))
    record(_str80(_provenance.lines(_provenance.SlotTier.BOUNDED)[0]))
    record(_str80("node id assign"))
    record(_str80("element id assign"))
    for part in parts:
        _write_part_binary(record, part, int32_max)


def _write_part_binary(record, part, int32_max):
    points, cells = part.points, part.cells
    if points.shape[0] > int32_max:
        raise WriteError("EnSight: mesh too large for 32-bit binary EnSight output")
    record(_str80("part"))
    record(np.int32(part.id).tobytes())
    record(_str80(part.name))
    if part.structured_dims is not None:
        ni, nj, nk = part.structured_dims
        record(_str80("block iblanked" if part.iblank is not None else "block"))
        record(np.array([ni, nj, nk], dtype=np.int32).tobytes())
        for c in range(3):
            record(np.ascontiguousarray(points[:, c], dtype=np.float32).tobytes())
        if part.iblank is not None:
            record(np.ascontiguousarray(part.iblank, dtype=np.int32).tobytes())
        return
    record(_str80("coordinates"))
    record(np.int32(points.shape[0]).tobytes())
    for c in range(3):
        record(np.ascontiguousarray(points[:, c], dtype=np.float32).tobytes())
    for cell_block in cells:
        if cell_block.type.startswith(("polygon", "polyhedron")):
            keyword, counts, sizes, rings = _ragged_layout(cell_block)
            if len(counts) > int32_max:
                raise WriteError(
                    "EnSight: mesh too large for 32-bit binary EnSight output"
                )
            record(_str80(keyword))
            record(np.int32(len(counts)).tobytes())
            nodes = np.concatenate(rings) + 1 if rings else np.empty(0, dtype=np.int64)
            # Each non-empty run is one record, as the C++ writer emits them.
            for run in (counts, sizes, nodes):
                if len(run):
                    record(np.asarray(run, dtype=np.int32).tobytes())
            continue
        conn = _permute(cell_block.type, np.asarray(cell_block.data)) + 1
        if conn.shape[0] > int32_max:
            raise WriteError("EnSight: mesh too large for 32-bit binary EnSight output")
        record(_str80(meshio_to_ensight_type[cell_block.type]))
        record(np.int32(conn.shape[0]).tobytes())
        record(np.ascontiguousarray(conn, dtype=np.int32).tobytes())


def _block_keyword(cell_block):
    if cell_block.type.startswith("polygon"):
        return "nsided"
    if cell_block.type.startswith("polyhedron"):
        return "nfaced"
    return meshio_to_ensight_type[cell_block.type]


def _kind_for_ncomp(ncomp):
    """``(kind word, written component count)`` or ``None`` for an unsupported count."""
    return {
        1: ("scalar", 1),
        2: ("vector", 3),
        3: ("vector", 3),
        6: ("tensor symm", 6),
        9: ("tensor asym", 9),
    }.get(ncomp)


def _variable_extension(kind, per_node):
    ext = {
        "scalar": "scl",
        "vector": "vec",
        "tensor symm": "tsym",
        "tensor asym": "tasym",
    }[kind]
    return ext if per_node else "e" + ext


def _ncomp(arr):
    arr = np.asarray(arr)
    return arr.shape[1] if arr.ndim >= 2 else 1


def _collect_variables(mesh):
    """The arrays this writer can express: (variables, constants)."""
    variables = []
    constants = []
    for name in sorted(mesh.point_data):
        ncomp = _ncomp(mesh.point_data[name])
        kind = _kind_for_ncomp(ncomp)
        if kind is None:
            warn(
                f"EnSight: skipping point data '{name}' with {ncomp} components "
                "(1, 2, 3, 6 or 9 are supported)"
            )
            continue
        variables.append((name, kind[0], kind[1], True))
    for name in sorted(mesh.cell_data):
        blocks = mesh.cell_data[name]
        if len(blocks) != len(mesh.cells):
            warn(
                f"EnSight: skipping cell data '{name}': not present on every cell block"
            )
            continue
        ncomp = _ncomp(blocks[0]) if len(blocks) else 1
        kind = _kind_for_ncomp(ncomp)
        if kind is None:
            warn(
                f"EnSight: skipping cell data '{name}' with {ncomp} components "
                "(1, 2, 3, 6 or 9 are supported)"
            )
            continue
        variables.append((name, kind[0], kind[1], False))
    for name in sorted(mesh.field_data):
        arr = np.asarray(mesh.field_data[name])
        if arr.size != 1:
            warn(
                f"EnSight: skipping field data '{name}': only a single scalar can "
                "become a 'constant per case'"
            )
            continue
        constants.append((name, float(arr.reshape(-1)[0])))
    return variables, constants


def _variable_columns(array, kind, written):
    """The ``written`` components of ``array`` (n,) or (n, k), in EnSight file order."""
    array = np.asarray(array, dtype=np.float64)
    stored = array.shape[1] if array.ndim >= 2 else 1
    columns = []
    for comp in range(written):
        source = comp
        if kind == "tensor symm" and comp in (4, 5):
            source = 9 - comp
        if source < stored:
            columns.append(array if array.ndim < 2 else array[:, source])
        else:
            columns.append(np.zeros(array.shape[0]))
    return columns


def _write_variable(path, mesh, variable, parts, binary, fortran):
    name, kind, written, per_node = variable
    with open(path, "wb") as fh:

        def record(payload):
            if fortran:
                marker = np.int32(len(payload)).tobytes()
                fh.write(marker + payload + marker)
            else:
                fh.write(payload)

        if binary:
            record(_str80("variable"))
        else:
            fh.write(b"variable\n")
        for part in parts:
            if per_node:
                data = np.asarray(mesh.point_data[name])
                if part.node_idx is not None:
                    data = data[part.node_idx]
                sections = [("coordinates", _variable_columns(data, kind, written))]
            else:
                idx = (
                    range(len(mesh.cells)) if part.block_idx is None else part.block_idx
                )
                sections = [
                    (
                        _block_keyword(mesh.cells[i]),
                        _variable_columns(mesh.cell_data[name][i], kind, written),
                    )
                    for i in idx
                ]
            if binary:
                record(_str80("part"))
                record(np.int32(part.id).tobytes())
                for keyword, columns in sections:
                    record(_str80(keyword))
                    for column in columns:
                        record(np.ascontiguousarray(column, dtype=np.float32).tobytes())
            else:
                fh.write(b"part\n" + f"{part.id:10d}\n".encode())
                for keyword, columns in sections:
                    fh.write(f"{keyword}\n".encode())
                    for column in columns:
                        fh.write("".join(f"{v:12.5e}\n" for v in column).encode())


def write(filename, mesh, binary=True, fortran=False):
    if fortran and not binary:
        raise WriteError("EnSight: Fortran binary is a binary encoding (binary=True)")
    case_path, geo_path = _case_geo_paths(filename)
    if case_path is None:
        raise WriteError(f"EnSight: must specify a .case or .geo file. Got {filename}.")

    if mesh.points.shape[1] > 3:
        raise WriteError("EnSight: points must have at most three components")
    for cell_block in mesh.cells:
        if cell_block.type.startswith(("polygon", "polyhedron")):
            continue  # nsided / nfaced
        if cell_block.type not in meshio_to_ensight_type:
            raise WriteError(
                f"EnSight: cell type '{cell_block.type}' has no EnSight keyword"
            )
    variables, constants = _collect_variables(mesh)

    points = np.asarray(mesh.points, dtype=np.float64)
    if points.shape[1] < 3:
        points = np.column_stack(
            [points, np.zeros((points.shape[0], 3 - points.shape[1]))]
        )

    text = (
        "FORMAT\n" "type: ensight gold\n" "\n" "GEOMETRY\n" f"model: {geo_path.name}\n"
    )
    if variables or constants:
        from .._complex import find_complex_pairs

        text += "\nVARIABLE\n"
        pt_idx = {v[0]: i for i, v in enumerate(variables) if v[3]}
        cell_idx = {v[0]: i for i, v in enumerate(variables) if not v[3]}
        pt_by_real = {
            re_k: (base, im_k) for base, re_k, im_k in find_complex_pairs(pt_idx.keys())
        }
        cell_by_real = {
            re_k: (base, im_k)
            for base, re_k, im_k in find_complex_pairs(cell_idx.keys())
        }
        emitted = [False] * len(variables)
        for i, (name, kind, _, per_node) in enumerate(variables):
            if emitted[i]:
                continue
            ext = _variable_extension(kind, per_node)
            by_real = pt_by_real if per_node else cell_by_real
            idx_map = pt_idx if per_node else cell_idx
            if name in by_real:
                base, im_k = by_real[name]
                j = idx_map.get(im_k)
                if (
                    j is not None
                    and variables[j][1] == kind
                    and variables[j][3] == per_node
                ):
                    emitted[i] = True
                    emitted[j] = True
                    text += (
                        f"complex {kind} per {'node' if per_node else 'element'}: "
                        f"{base} {name}.{ext} {im_k}.{ext} 0\n"
                    )
                    continue
            emitted[i] = True
            text += (
                f"{kind} per {'node' if per_node else 'element'}: "
                f"{name} {name}.{ext}\n"
            )
        for name, value in constants:
            text += f"constant per case: {name} {format(value, '.17g')}\n"
    with open(case_path, "wb") as fh:
        fh.write(text.encode())

    parts = _parts_to_write(mesh, points)
    with open(geo_path, "wb") as fh:
        if binary:
            _write_geo_binary(fh, parts, fortran)
        else:
            _write_geo_ascii(fh, parts)

    for variable in variables:
        name, kind, _, per_node = variable
        var_path = geo_path.parent / f"{name}.{_variable_extension(kind, per_node)}"
        _write_variable(var_path, mesh, variable, parts, binary, fortran)


def _numbered_file(name, step):
    """``name.ext`` with its step number put in: ``name.NNNN.ext``."""
    stem, dot, ext = name.rpartition(".")
    return f"{stem}.{step:04d}.{ext}" if dot else f"{name}.{step:04d}"


def _wildcard_file(name):
    stem, dot, ext = name.rpartition(".")
    return f"{stem}.****.{ext}" if dot else f"{name}.****"


class SeriesWriter:
    """The Python twin of ``EnsightSeriesWriter``: the geometry once, one numbered
    variable file per step and a ``TIME`` section in the ``.case`` file, written on
    :meth:`close`. Use as a context manager."""

    def __init__(self, filename, binary=True, fortran=False):
        if fortran and not binary:
            raise WriteError(
                "EnSight: Fortran binary is a binary encoding (binary=True)"
            )
        case_path, geo_path = _case_geo_paths(filename)
        if case_path is None:
            raise WriteError(
                f"EnSight: must specify a .case or .geo file. Got {filename}."
            )
        self._case = case_path
        self._geo = geo_path
        self._binary = binary
        self._fortran = fortran
        self._times = []
        self._variables = None
        self._constants = []
        self._shape = None
        self._closed = False

    def write(self, time, mesh):
        import shutil
        import tempfile

        if self._closed:
            raise WriteError("EnSight series: the writer is finalized")
        step = len(self._times)
        if step >= 10000:
            raise WriteError(
                "EnSight series: at most 10000 steps (the files are numbered with "
                "four digits)"
            )
        shape = (len(mesh.points), [len(c.data) for c in mesh.cells])
        if step and shape != self._shape:
            raise WriteError(
                f"EnSight series: step {step}'s points or cells differ from the first "
                "step's; the geometry is written once -- write one file per step "
                "with '{step}'"
            )
        scratch = pathlib.Path(tempfile.mkdtemp(dir=self._geo.parent or "."))
        try:
            write(scratch / "s.case", mesh, binary=self._binary, fortran=self._fortran)
            variables, constants = [], []
            in_variable = False
            for raw in (scratch / "s.case").read_text().splitlines():
                line = raw.strip()
                if line == "VARIABLE":
                    in_variable = True
                elif in_variable and line.startswith("constant per case:"):
                    constants.append(line)
                elif in_variable and ":" in line:
                    kind, _, rest = line.partition(":")
                    tokens = rest.split()
                    variables.append((kind, " ".join(tokens[:-1]), tokens[-1]))
            if step == 0:
                self._variables, self._constants = variables, constants
                self._shape = shape
                shutil.move(str(scratch / "s.geo"), str(self._geo))
            elif [v[:2] for v in variables] != [v[:2] for v in self._variables]:
                raise WriteError(
                    f"EnSight series: step {step}'s variables differ from the first "
                    "step's"
                )
            for _, _, file in variables:
                shutil.move(
                    str(scratch / file),
                    str(self._geo.parent / _numbered_file(file, step)),
                )
        finally:
            shutil.rmtree(scratch, ignore_errors=True)
        self._times.append(float(time))

    def close(self):
        if self._closed:
            return
        if not self._times:
            raise WriteError("EnSight series: no step was written")
        text = "FORMAT\ntype: ensight gold\n\nGEOMETRY\n" f"model: {self._geo.name}\n"
        if self._variables or self._constants:
            text += "\nVARIABLE\n"
            for kind, name, file in self._variables:
                text += f"{kind}: {name} {_wildcard_file(file)}\n"
            for line in self._constants:
                text += line + "\n"
        text += (
            "\nTIME\ntime set: 1\n"
            f"number of steps: {len(self._times)}\n"
            "filename start number: 0\nfilename increment: 1\ntime values:"
        )
        for t in self._times:
            text += f"\n{t:.17g}"
        text += "\n"
        with open(self._case, "wb") as fh:
            fh.write(text.encode())
        self._closed = True

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if exc[0] is None:
            self.close()
        else:
            self._closed = True
        return False
