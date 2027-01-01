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
from .._common import flat_rows, fortran_real, warn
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


_CASE_SUFFIXES = (".case", ".encas")


def _case_geo_paths(filename):
    filename = pathlib.Path(filename)
    if filename.suffix in _CASE_SUFFIXES:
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
        "main_time_set": None,
        "variables": [],
        "constants": [],
        "time_sets": {},
        "geo_pattern": "",
        "geo_time_set": None,
        "change_coords_only": False,
        "measured_pattern": "",
        "measured_time_set": None,
    }
    numbers_of = None  # the time set's list that a line of numbers continues
    cur_ts_id = None
    with open(case_path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                numbers_of = None
                continue
            if line in _CASE_SECTIONS:
                section = line
                numbers_of = None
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
                    info["time_sets"][cur_ts_id] = {
                        "start": 0,
                        "increment": 1,
                        "time_values": [],
                        "numbers": [],
                        "num_steps": -1,
                    }
                    numbers_of = None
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
                    elif line.startswith("filename numbers:"):
                        numbers_of = "numbers"
                        ts["numbers"] += _numbers_prefix(
                            line[len("filename numbers:") :], int
                        )
                    elif line.startswith("time values:"):
                        numbers_of = "time_values"
                        ts["time_values"] += _numbers_prefix(
                            line[len("time values:") :], float
                        )
                    elif numbers_of is not None:
                        ts[numbers_of] += _numbers_prefix(
                            line, int if numbers_of == "numbers" else float
                        )
                        if (
                            numbers_of == "time_values"
                            and ts["num_steps"] >= 0
                            and len(ts["time_values"]) >= ts["num_steps"]
                        ):
                            numbers_of = None

    # A requested step counts in the first time set with the most steps.
    for ts_id, ts in info["time_sets"].items():
        main = info["main_time_set"]
        if main is None or len(ts["time_values"]) > len(info["time_values"]):
            info["main_time_set"] = ts_id
            info["time_values"] = list(ts["time_values"])

    # "ensight gold", or "ensight" for EnSight 6; the geometry file shows which.
    if not format_type.startswith("ensight"):
        raise ReadError(
            "EnSight: case file is not 'type: ensight gold' or 'type: ensight' "
            f"(got '{format_type}')"
        )
    if not model_value and not measured_value:
        raise ReadError(
            "EnSight: case file has no GEOMETRY 'model:' or 'measured:' entry"
        )

    if model_value:
        geo_ts, tokens = _leading_ints_and_tokens(model_value)
        if not tokens:
            raise ReadError("EnSight: malformed 'model:' line in case file")
        geo_name = tokens[0]
        info["geo_pattern"] = geo_name
        info["geo_time_set"] = geo_ts
        info["change_coords_only"] = "change_coords_only" in tokens[1:]
    if measured_value:
        meas_ts, mtoks = _leading_ints_and_tokens(measured_value)
        if not mtoks:
            raise ReadError("EnSight: malformed 'measured:' line in case file")
        mname = mtoks[0]
        info["measured_pattern"] = mname
        info["measured_time_set"] = meas_ts
    return info


def _numbers_prefix(text, kind):
    """The numbers a line starts with (``>>`` stops at anything else)."""
    out = []
    for tok in text.split():
        try:
            out.append(kind(tok))
        except ValueError:
            break
    return out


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


# The columns of EnSight's ASCII files: ``12.5e`` numbers, and EnSight 6's ``i8``
# ids. A number that fills its columns leaves no blank before the next one.
_FLOAT_WIDTH = 12
_ID_WIDTH = 8


def _real(text):
    try:
        return fortran_real(text)
    except ValueError:
        raise ReadError(f"EnSight: expected a number, got: {text}")


class _AsciiCursor:
    """Record/number stream over an ASCII geometry or variable file."""

    swapped = False
    binary = False

    def __init__(self, text):
        self.lines = text.splitlines()
        self.size = len(text)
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

    def most_numbers(self):
        """At most how many numbers the file can hold."""
        return self.size // 2 + 1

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
        out = []
        while len(out) < n:
            token = self._next_token()
            try:
                out.append(float(token))
                continue
            except ValueError:
                pass
            # Full columns run together: cut them from the end, the first being
            # the one that may be shorter.
            first = len(token) % _FLOAT_WIDTH or _FLOAT_WIDTH
            cuts = [0, *range(first, len(token) + 1, _FLOAT_WIDTH)]
            if len(out) + len(cuts) - 1 > n:
                raise ReadError(f"EnSight: expected a number, got: {token}")
            out += [_real(token[a:b]) for a, b in zip(cuts, cuts[1:])]
        return np.array(out, dtype=np.float64)

    def skip_ints(self, n):
        for _ in range(n):
            self._next_token()

    def read_point_rows(self, n, with_ids):
        """EnSight 6: ``(ids or None, xyz)`` of ``n`` rows of ``[id] x y z``."""
        if not with_ids:
            return None, self.read_floats(3 * n).reshape(n, 3)
        ids = np.empty(n, dtype=np.int64)
        xyz = np.empty((n, 3), dtype=np.float64)
        for i in range(n):
            while self.li < len(self.lines) and not self.lines[self.li].strip():
                self.li += 1
            if self.li >= len(self.lines):
                raise ReadError("EnSight: unexpected end of geometry file")
            row = self.lines[self.li]
            self.li += 1
            fields = row.split()
            if len(fields) != 4:
                # Fields run together: read them by their columns.
                at = [0] + [_ID_WIDTH + c * _FLOAT_WIDTH for c in range(4)]
                fields = [row[a:b].strip() for a, b in zip(at, at[1:])]
            try:
                ids[i] = int(fields[0])
            except ValueError:
                raise ReadError(f"EnSight: malformed coordinate row: {row}")
            xyz[i] = [_real(field) for field in fields[1:]]
        return ids, xyz

    def read_element_rows(self, n, npc, with_ids):
        """EnSight 6: ``n`` rows of ``[id] node1 ... nodeN``, without the ids."""
        width = npc + bool(with_ids)
        return self.read_ints(n * width).reshape(n, width)[:, width - npc :]

    def check_swap(self, maximum, prefer_smaller=False):
        pass

    def check_swap_of_rows(self, numbers_per_row):
        pass


class _BinaryCursor:
    """Record/number stream over a C-binary file (or a Fortran-binary one with
    its record markers stripped), from its first record after the
    ``C Binary``/``Fortran Binary`` one."""

    binary = True

    def __init__(self, data, order="="):
        # `order` seeds the byte order when something says it: a Fortran file's
        # markers, or the geometry file a variable file belongs to.
        self.data = data
        self.pos = 0
        self.i4 = np.dtype(np.int32).newbyteorder(order)
        self.f4 = np.dtype(np.float32).newbyteorder(order)

    @property
    def swapped(self):
        return not self.i4.isnative

    def at_end(self):
        return self.pos >= len(self.data)

    def most_numbers(self):
        """At most how many numbers the rest of the file can hold."""
        return (len(self.data) - self.pos) // 4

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

    def _read(self, n, dtype):
        if self.pos + 4 * n > len(self.data):
            raise ReadError("EnSight: truncated binary geometry file")
        out = np.frombuffer(self.data, dtype=dtype, count=n, offset=self.pos)
        self.pos += 4 * n
        return out

    def read_ints(self, n):
        return self._read(n, self.i4).astype(np.int64)

    def read_floats(self, n):
        return self._read(n, self.f4).astype(np.float64)

    def skip_ints(self, n):
        self._read(n, self.i4)

    def read_point_rows(self, n, with_ids):
        """EnSight 6: every id, if there are any, then every ``x y z`` row."""
        ids = self.read_ints(n) if with_ids else None
        return ids, self.read_floats(3 * n).reshape(n, 3)

    def read_element_rows(self, n, npc, with_ids):
        """EnSight 6: every id, if there are any, then every row of nodes."""
        if with_ids:
            self.skip_ints(n)
        return self.read_ints(n * npc).reshape(n, npc)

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

    def check_swap_of_rows(self, numbers_per_row):
        """EnSight 6's count of points, whose records follow it: keep the byte
        order in which ``numbers_per_row`` numbers per point lead to a ``part``
        record or to the end of the file. A count alone may be plausible in both."""
        for dtype in (self.i4, self.i4.newbyteorder("S")):
            raw = self.data[self.pos : self.pos + 4]
            n = int(np.frombuffer(raw, dtype=dtype)[0]) if len(raw) == 4 else -1
            end = self.pos + 4 + 4 * numbers_per_row * n
            if 0 <= n and end <= len(self.data):
                if self.data[end : end + 4] in (b"", b"part"):
                    if dtype != self.i4:
                        self.i4 = dtype
                        self.f4 = self.f4.newbyteorder("S")
                    return


_BEGIN_STEP = b"BEGIN TIME STEP"
_END_STEP = b"END TIME STEP"


def _step_of(data, step, binary, path):
    """One step of a file that holds several: what lies between its ``BEGIN TIME
    STEP`` and ``END TIME STEP`` records.

    ``data`` starts at the file's first record; without that record it is
    returned whole, and a file with one step serves every ``step``.
    """
    lead = 0 if binary else len(data) - len(data.lstrip())
    if not data.startswith(_BEGIN_STEP, lead):
        return data
    begin = lead
    count = 1
    while count <= step:
        after = data.find(_BEGIN_STEP, begin + 1)
        if after < 0:
            break
        begin = after
        count += 1
    if 1 < count <= step:
        raise ReadError(
            f"EnSight: '{path}' holds {count} time step(s), fewer than the case "
            "file gives"
        )
    if binary:
        first = begin + 80
    else:
        eol = data.find(b"\n", begin)
        first = len(data) if eol < 0 else eol + 1
    last = data.find(_END_STEP, first)
    return data[first:] if last < 0 else data[first:last]


def _ids_in_file(record, what):
    # "given" and "ignore" both put id arrays in the file; only the presence
    # matters in Gold files, whose connectivity is positional.
    mode = record.split()[-1]
    if mode in ("given", "ignore"):
        return True
    if mode in ("off", "assign"):
        return False
    raise ReadError(f"EnSight: malformed '{what} id' record: {record}")


def _v6_part_number(record):
    """The number in an EnSight 6 part record (``part 1``)."""
    try:
        if record.startswith("part"):
            return int(record[4:])
    except ValueError:
        pass
    raise ReadError(f"EnSight: expected 'part <number>' record, got: {record}")


class _Layout:
    """What a variable file is read against.

    ``parts`` holds, in file order, one dictionary per part: ``id``, ``offset``
    and ``count`` of its points, whether it is ``structured``, and its
    ``sections``, each ``(keyword, number of cells, [(block, rows or None)])``
    (an ``nfaced`` section is split over several blocks by node count).
    ``shared`` is the size of an EnSight 6 file's ``coordinates`` list, which
    every unstructured part indexes, and ``None`` for EnSight Gold.
    """

    def __init__(self):
        self.parts = []
        self.shared = None


class _Geometry:
    """A geometry file as it is read."""

    def __init__(self):
        self.points = []
        self.num_points = 0
        self.blocks = []  # (cell_type, data, num_cells, part_id)
        self.iblank = []  # (point_offset, array)
        self.structured_dims = {}  # block index -> (ni, nj, nk)
        self.layout = _Layout()

    def add_points(self, xyz):
        """Append points and return the offset of the first."""
        offset = self.num_points
        self.points.append(xyz)
        self.num_points += len(xyz)
        return offset

    def add_part(self, part_id, offset, count, structured=False):
        self.layout.parts.append(
            {
                "id": part_id,
                "offset": offset,
                "count": count,
                "structured": structured,
                "sections": [],
            }
        )

    def add_section(self, keyword, num_cells):
        self.layout.parts[-1]["sections"].append((keyword, num_cells, []))

    def add_block(self, cell_type, data, rows=None):
        """A block holding the cells ``rows`` of the section last added."""
        part = self.layout.parts[-1]
        part["sections"][-1][2].append((len(self.blocks), rows))
        self.blocks.append((cell_type, data, len(data), part["id"]))

    def finish(self):
        points = (
            np.concatenate(self.points)
            if self.points
            else np.empty((0, 3), dtype=np.float64)
        )
        cell_data = {}
        if len(self.layout.parts) >= 2:
            cell_data["ensight:part"] = [
                np.full(ne, part_id, dtype=np.int64)
                for _, _, ne, part_id in self.blocks
            ]
        point_data = {}
        if self.iblank:
            # EnSight's iblank array is per node: 0 blanked, 1 visible, others
            # (ghost, boundary markers) kept as they are.
            mask = np.ones(len(points), dtype=np.uint8)
            for offset, values in self.iblank:
                mask[offset : offset + len(values)] = values
            point_data["ensight:iblank"] = mask
        return Mesh(
            points,
            [CellBlock(cell_type, data) for cell_type, data, _, _ in self.blocks],
            point_data=point_data,
            cell_data=cell_data,
            field_data={
                f"meshio:structured:{i}": np.asarray(dims, dtype=np.int64)
                for i, dims in self.structured_dims.items()
            },
        )


def _read_count(cur, what):
    """A count that a file gives, checked before it sizes anything."""
    cur.check_swap(_PLAUSIBLE_MAX)
    n = cur.next_int()
    if n < 0:
        raise ReadError(f"EnSight: negative {what} count")
    if n > cur.most_numbers():
        raise ReadError(f"EnSight: the file is too short for its {what} count")
    return n


def _read_offsets(cur, n, what):
    """``n`` sizes, as the offsets of the rows they give."""
    sizes = cur.read_ints(n)
    if (sizes < 0).any():
        raise ReadError(f"EnSight: negative {what} count")
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    if offsets[-1] > cur.most_numbers():
        raise ReadError(f"EnSight: the file is too short for its {what} counts")
    return offsets


def _resolve(conn, count, offset):
    """1-based positions among ``count`` entries, as indices from ``offset``."""
    out = np.asarray(conn, dtype=np.int64) - 1
    if out.size > 0 and (out.min() < 0 or out.max() >= count):
        raise ReadError("EnSight: connectivity index out of range")
    return out + offset


def _base_keyword(keyword):
    """Ghost cells (``g_tria3``) are read as their base type."""
    return keyword[2:] if keyword.startswith("g_") else keyword


def _section_type(keyword):
    cell_type = ensight_to_meshio_type.get(_base_keyword(keyword))
    if cell_type is None:
        raise ReadError(f"EnSight: unsupported element keyword: {keyword}")
    return cell_type, ensight_type_num_nodes[_base_keyword(keyword)]


def _parse_geo(cur):
    """``(mesh, layout)`` of a geometry file."""
    cur.next_record()  # description line 1
    cur.next_record()  # description line 2
    node_id_rec = cur.next_record()
    if not node_id_rec.startswith("node id"):
        raise ReadError(f"EnSight: expected 'node id' record, got: {node_id_rec}")
    elem_id_rec = cur.next_record()
    if not elem_id_rec.startswith("element id"):
        raise ReadError(f"EnSight: expected 'element id' record, got: {elem_id_rec}")
    node_ids = _ids_in_file(node_id_rec, "node")
    elem_ids = _ids_in_file(elem_id_rec, "element")

    if cur.peek_record().startswith("extents"):
        cur.next_record()
        cur.read_floats(6)

    geo = _Geometry()
    if cur.peek_record().startswith("coordinates"):
        named = node_id_rec.endswith("given")
        _parse_v6_parts(cur, node_ids, named, elem_ids, geo)
    else:
        _parse_gold_parts(cur, node_ids, elem_ids, geo)
    return geo.finish(), geo.layout


def _parse_gold_parts(cur, node_ids, elem_ids, geo):
    """The parts of an EnSight Gold geometry file: each with its own coordinates,
    one component after the other, and connectivity by position in them."""
    while not cur.at_end():
        rec = cur.next_record()
        if not rec.startswith("part"):
            raise ReadError(f"EnSight: expected 'part' record, got: {rec}")
        cur.check_swap(_PLAUSIBLE_MAX, prefer_smaller=True)
        part_id = cur.next_int()
        cur.next_record()  # part description

        rec = cur.next_record()
        if rec.startswith("block"):
            _read_block(cur, rec, part_id, node_ids, elem_ids, geo)
            continue
        if not rec.startswith("coordinates"):
            raise ReadError(f"EnSight: expected 'coordinates' record, got: {rec}")
        nn = _read_count(cur, "node")
        if node_ids:
            cur.skip_ints(nn)
        offset = geo.add_points(np.column_stack([cur.read_floats(nn) for _ in "xyz"]))
        geo.add_part(part_id, offset, nn)

        while not cur.at_end():
            kw = cur.peek_record()
            if not kw or kw.startswith("part"):
                break
            cur.next_record()
            ne = _read_count(cur, "element")
            if elem_ids:
                cur.skip_ints(ne)
            geo.add_section(kw, ne)
            if _base_keyword(kw) == "nsided":
                offsets = _read_offsets(cur, ne, "nsided node")
                flat = _resolve(cur.read_ints(int(offsets[-1])), nn, offset)
                geo.add_block("polygon", np.split(flat, offsets[1:-1]) if ne else [])
            elif _base_keyword(kw) == "nfaced":
                _read_nfaced(cur, ne, nn, offset, geo)
            else:
                cell_type, npc = _section_type(kw)
                conn = cur.read_ints(ne * npc).reshape(ne, npc)
                geo.add_block(
                    cell_type, _resolve(_permute(cell_type, conn), nn, offset)
                )


def _read_nfaced(cur, ne, nn, offset, geo):
    face_offsets = _read_offsets(cur, ne, "nfaced face")
    node_offsets = _read_offsets(cur, int(face_offsets[-1]), "nfaced face node")
    flat = _resolve(cur.read_ints(int(node_offsets[-1])), nn, offset)
    # Group by unique node count into "polyhedron<N>" blocks, preserving
    # first-seen order (the openfoam convention).
    groups = {}
    for c in range(ne):
        faces = [
            flat[node_offsets[f] : node_offsets[f + 1]]
            for f in range(face_offsets[c], face_offsets[c + 1])
        ]
        n = np.unique(np.concatenate(faces)).size if faces else 0
        cells, rows = groups.setdefault(n, ([], []))
        cells.append(faces)
        rows.append(c)
    for n, (cells, rows) in groups.items():
        geo.add_block(f"polyhedron{n}", cells, rows)


def _parse_v6_parts(cur, node_ids, named, elem_ids, geo):
    """An EnSight 6 geometry file from its ``coordinates`` record on: one list of
    points that every unstructured part indexes, then the parts, whose records
    hold their number. Connectivity names nodes by their ids when the file says
    ``node id given`` (``named``), and by position otherwise."""
    cur.next_record()  # coordinates
    cur.check_swap_of_rows(4 if node_ids else 3)
    nn = _read_count(cur, "node")
    if 3 * nn > cur.most_numbers():
        raise ReadError("EnSight: the file is too short for its node count")
    ids, xyz = cur.read_point_rows(nn, node_ids)
    geo.add_points(xyz)
    geo.layout.shared = nn
    position = {}
    if named:
        for i, node in enumerate(ids.tolist()):
            position.setdefault(node, i + 1)

    while not cur.at_end():
        part_id = _v6_part_number(cur.next_record())
        cur.next_record()  # part description
        if cur.at_end():
            break
        rec = cur.peek_record()
        if rec.startswith("block"):
            cur.next_record()
            _read_block(cur, rec, part_id, False, False, geo)
            continue
        geo.add_part(part_id, 0, nn)
        while not cur.at_end():
            kw = cur.peek_record()
            if not kw or kw.startswith("part"):
                break
            cur.next_record()
            cell_type, npc = _section_type(kw)
            ne = _read_count(cur, "element")
            conn = cur.read_element_rows(ne, npc, elem_ids)
            if named:
                try:
                    flat = [position[node] for node in conn.reshape(-1).tolist()]
                except KeyError:
                    raise ReadError(
                        "EnSight: an element names a node the file does not have"
                    )
                conn = np.array(flat, dtype=np.int64).reshape(ne, npc)
            geo.add_section(kw, ne)
            geo.add_block(cell_type, _resolve(_permute(cell_type, conn), nn, 0))


def _read_block(cur, record, part_id, node_ids, elem_ids, geo):
    """A structured ``block`` part.

    ``block`` is curvilinear (every coordinate given), ``block uniform`` is an
    origin and a spacing, ``block rectilinear`` one coordinate line per axis;
    ``iblanked`` adds a per-node integer array and ``with_ghost`` a per-cell
    one. The points are expanded with ``i`` fastest, and the lattice becomes
    hexahedra, quads or lines.
    """
    if "range" in record:
        raise ReadError(
            "EnSight: a block given as a 'range' of a larger one is not supported"
        )
    cur.check_swap(_PLAUSIBLE_MAX)
    ni, nj, nk = (int(v) for v in cur.read_ints(3))
    if min(ni, nj, nk) < 1:
        raise ReadError("EnSight: a block needs at least one node in each direction")
    n = ni * nj * nk
    if n > _PLAUSIBLE_MAX:
        raise ReadError("EnSight: implausible block size")
    if "uniform" in record or "rectilinear" in record:
        if "uniform" in record:
            org = cur.read_floats(3)
            delta = cur.read_floats(3)
            xs, ys, zs = (
                org[d] + delta[d] * np.arange(m) for d, m in enumerate((ni, nj, nk))
            )
        else:
            xs, ys, zs = (cur.read_floats(m) for m in (ni, nj, nk))
        z, y, x = np.meshgrid(zs, ys, xs, indexing="ij")
        xyz = np.column_stack([x.reshape(-1), y.reshape(-1), z.reshape(-1)])
    else:
        xyz = np.column_stack([cur.read_floats(n) for _ in "xyz"])
    offset = geo.add_points(xyz)
    geo.add_part(part_id, offset, n, structured=True)
    if "iblanked" in record:
        geo.iblank.append((offset, np.asarray(cur.read_ints(n), dtype=np.uint8)))
    cell_type, conn = lattice_cells(ni, nj, nk)
    geo.structured_dims[len(geo.blocks)] = (ni, nj, nk)
    geo.add_section("block", len(conn))
    geo.add_block(cell_type, conn.astype(np.int64) + offset)
    if "with_ghost" in record:
        cur.skip_ints(len(conn))
    # The header may announce ids that the block does not carry (EnSight 7.3
    # writes such files): they are there when no part follows.
    if (
        (node_ids or elem_ids)
        and not cur.at_end()
        and not cur.peek_record().startswith("part")
    ):
        cur.skip_ints((n if node_ids else 0) + (len(conn) if elem_ids else 0))


def _is_c_binary(data):
    """Whether ``data`` starts with a C-binary file's record ("C Binary", which
    some producers write "C binary")."""
    return len(data) >= 80 and data[:8] in (b"C Binary", b"C binary")


def _unframe_fortran(data):
    """The joined payloads of a Fortran-binary geometry file after its first
    record, and their byte order (``"<"`` or ``">"``), or ``None``.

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
    return b"".join(data[off : off + size] for off, size in records)[80:], layout[1]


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


def _rows_are_whole(cur, layout, part):
    """Whether a section's vectors and tensors are written one after the other.

    In EnSight 6 they are, except in the structured parts of ASCII files; that
    the structured parts of binary files have them so is how VTK reads and
    writes them.
    """
    return layout.shared is not None and (cur.binary or not part["structured"])


def _read_values(cur, record, n, ncomp, rows):
    """The values of one variable section as ``(n, ncomp)``, NaN where the file
    gives none.

    ``undef`` after the section's keyword puts a value that stands for "none"
    first, ``partial`` the entries that have values. Every component follows the
    one before it, unless ``rows`` are whole (see :func:`_rows_are_whole`).
    """
    if rows:
        return cur.read_floats(n * ncomp).reshape(n, ncomp)
    words = record.split()
    if "partial" in words and "undef" not in words:
        count = _read_count(cur, "value")
        if count > n:
            raise ReadError(
                "EnSight: a partial variable gives more values than there are entries"
            )
        entries = _resolve(cur.read_ints(count), n, 0)
        out = np.full((n, ncomp), np.nan)
        for c in range(ncomp):
            out[entries, c] = cur.read_floats(count)
        return out
    undef = cur.read_floats(1)[0] if "undef" in words else None
    out = np.empty((n, ncomp), dtype=np.float64)
    for c in range(ncomp):
        out[:, c] = cur.read_floats(n)
    if undef is not None:
        out[out == undef] = np.nan
    return out


def _find_section(part, keyword, read):
    """The section of ``part`` that a variable file's keyword names: the first
    not read yet, by the same keyword or, for ghost cells, by the same base
    type."""
    for spell in (str, _base_keyword):
        for i, section in enumerate(part["sections"]):
            if i not in read and spell(section[0]) == spell(keyword):
                read.add(i)
                return section
    raise ReadError(
        f"EnSight: a variable file has values for '{keyword}' elements that part "
        f"{part['id']} does not have"
    )


def _read_variable_file(cur, per_node, ncomp, layout, total_points):
    """One variable file against the geometry's layout: the values per node, or
    a dictionary of the values per block. Entries the file leaves out are NaN."""
    cur.next_record()  # description line
    v6 = layout.shared is not None
    point_out = np.full((total_points if per_node else 0, ncomp), np.nan)
    block_out = {}
    if per_node:
        if v6:
            point_out[: layout.shared] = cur.read_floats(layout.shared * ncomp).reshape(
                -1, ncomp
            )
    else:
        for part in layout.parts:
            for _, num_cells, slices in part["sections"]:
                for block, rows in slices:
                    n = num_cells if rows is None else len(rows)
                    block_out[block] = np.full((n, ncomp), np.nan)

    parts_read = set()
    while not cur.at_end():
        rec = cur.next_record()
        if not rec.startswith("part"):
            raise ReadError(
                f"EnSight: expected 'part' record in variable file, got: {rec}"
            )
        if v6:
            part_id = _v6_part_number(rec)
        else:
            cur.check_swap(_PLAUSIBLE_MAX, prefer_smaller=True)
            part_id = cur.next_int()
        for index, part in enumerate(layout.parts):
            if index not in parts_read and part["id"] == part_id:
                parts_read.add(index)
                break
        else:
            raise ReadError(
                f"EnSight: a variable file has values for part {part_id}, which the "
                "geometry does not have"
            )
        if per_node:
            # A part without nodes may have no section at all.
            if cur.at_end() or cur.peek_record().startswith("part"):
                continue
            rec = cur.next_record()
            if not rec.startswith(("coordinates", "block")):
                raise ReadError(
                    "EnSight: expected 'coordinates' record in variable file, "
                    f"got: {rec}"
                )
            lo, n = part["offset"], part["count"]
            point_out[lo : lo + n] = _read_values(
                cur, rec, n, ncomp, _rows_are_whole(cur, layout, part)
            )
            continue
        sections_read = set()
        while not cur.at_end():
            rec = cur.peek_record()
            if not rec or rec.startswith("part"):
                break
            cur.next_record()
            _, num_cells, slices = _find_section(part, rec.split()[0], sections_read)
            values = _read_values(
                cur, rec, num_cells, ncomp, _rows_are_whole(cur, layout, part)
            )
            for block, rows in slices:
                block_out[block] = values if rows is None else values[rows]
    if per_node:
        return point_out[:, 0] if ncomp == 1 else point_out
    return {b: v[:, 0] if ncomp == 1 else v for b, v in block_out.items()}


def _read_variable_file_auto(
    path, numbers, step, per_node, ncomp, layout, total_points
):
    encoding, order = numbers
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
        cur = _BinaryCursor(_step_of(unframed[0], step, True, path), unframed[1])
    elif encoding == "cbinary":
        standard = len(data) >= 160 and data[80:].startswith(b"part")
        if not standard and data.startswith(b"C Binary"):
            data = data[80:]
        cur = _BinaryCursor(_step_of(data, step, True, path), order)
    else:
        text = _step_of(data, step, False, path)
        cur = _AsciiCursor(text.decode("utf-8", errors="replace"))
    return _read_variable_file(cur, per_node, ncomp, layout, total_points)


def _swap_tensor_symm(arr):
    """EnSight's ``11 22 33 12 13 23`` <-> meshio++'s ``xx yy zz xy yz zx``."""
    out = np.array(arr, copy=True)
    if out.size:
        out[:, [4, 5]] = out[:, [5, 4]]
    return out


def _resolve_step(case_info, time_step, time_set):
    """``(step, file number)`` of an entry of time set ``time_set`` (``None``: the
    main one, which ``time_step`` counts in). A set with other steps gives its
    last one that is not after the requested time."""
    times = case_info["time_values"]
    step = 0
    if times:
        step = time_step + len(times) if time_step < 0 else time_step
        if not 0 <= step < len(times):
            raise ReadError(
                f"EnSight: time step {time_step} out of range for {len(times)} step(s)"
            )
    elif time_step != 0:
        raise ReadError(
            "EnSight: mTimeStep requested but the case file has no TIME section to "
            "resolve it against"
        )
    time_sets = case_info["time_sets"]
    ts = time_sets.get(time_set, time_sets.get(case_info["main_time_set"]))
    if ts is None:
        return step, 0
    own = ts["time_values"]
    if len(own) != len(times):
        now = times[step] if times else 0.0
        now += 1e-6 * abs(now)
        step = 0
        while step + 1 < len(own) and own[step + 1] <= now:
            step += 1
    if not ts["numbers"]:
        return step, ts["start"] + step * ts["increment"]
    if step >= len(ts["numbers"]):
        raise ReadError(
            "EnSight: the case file has fewer 'filename numbers:' than steps"
        )
    return step, ts["numbers"][step]


def _step_file(case_info, parent, pattern, time_step, time_set):
    """The path of a case file's entry at a step, and which of the steps in that
    file to read: a name with ``*`` is one file per step."""
    step, number = _resolve_step(case_info, time_step, time_set)
    if "*" not in pattern:
        return parent / pattern, step
    return parent / _resolve_wildcard(pattern, number), 0


def _read_geo_file(geo_path, step=0):
    """``((encoding, byte order), mesh, layout)`` of a geometry file."""
    data = pathlib.Path(geo_path).read_bytes()
    unframed = _unframe_fortran(data)
    if unframed is not None:
        cur = _BinaryCursor(_step_of(unframed[0], step, True, geo_path), unframed[1])
        encoding = "fortran"
    elif _is_c_binary(data):
        cur = _BinaryCursor(_step_of(data[80:], step, True, geo_path))
        encoding = "cbinary"
    else:
        text = _step_of(data, step, False, geo_path)
        cur = _AsciiCursor(text.decode("utf-8", errors="replace"))
        encoding = "ascii"
    mesh, layout = _parse_geo(cur)
    return (encoding, "S" if cur.swapped else "="), mesh, layout


def _read_measured_geo_file(path, step):
    """``((encoding, byte order), points)`` of a measured geometry (`particle
    coordinates`) file."""
    data = pathlib.Path(path).read_bytes()

    def _parse_bin(cur):
        cur.next_record()  # description
        if "particle coordinates" not in cur.next_record():
            raise ReadError(
                "EnSight: measured geometry file missing 'particle coordinates' header"
            )
        n = _read_count(cur, "measured particle")
        cur.skip_ints(n)  # particle IDs
        return cur.read_floats(n * 3).reshape(n, 3)

    unframed = _unframe_fortran(data)
    if unframed is not None:
        cur = _BinaryCursor(_step_of(unframed[0], step, True, path), unframed[1])
        pts = _parse_bin(cur)
        return ("fortran", "S" if cur.swapped else "="), pts
    if _is_c_binary(data):
        cur = _BinaryCursor(_step_of(data[80:], step, True, path))
        pts = _parse_bin(cur)
        return ("cbinary", "S" if cur.swapped else "="), pts

    text = _step_of(data, step, False, path)
    lines = text.decode("utf-8", errors="replace").splitlines()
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
        pts[i] = [_real(tok) for tok in toks[i * 4 + 1 : i * 4 + 4]]
    return ("ascii", "="), pts


def _read_measured_variable_file(path, preferred, step, num_measured, ncomp):
    """Read an EnSight Gold `per measured node` variable file."""
    data = pathlib.Path(path).read_bytes()
    total = num_measured * ncomp
    encoding, order = preferred

    def _shape(values):
        return values if ncomp == 1 else values.reshape(num_measured, ncomp)

    unframed = _unframe_variable_fortran(data) if encoding == "fortran" else None
    if unframed is not None:
        payload = _step_of(unframed[0], step, True, path)
        if len(payload) >= 80 + total * 4:
            return _shape(_BinaryCursor(payload[80:], unframed[1]).read_floats(total))

    data = _step_of(data, step, encoding == "cbinary", path)
    head = data[:80]
    has_nul = b"\x00" in head
    has_nl = b"\n" in head
    exact_bin = len(data) == 80 + total * 4
    looks_bin = (
        (encoding == "cbinary" and (exact_bin or (has_nul and not has_nl)))
        or (has_nul and not has_nl)
        or (exact_bin and not has_nl)
    )
    if looks_bin and len(data) >= 80 + total * 4:
        return _shape(_BinaryCursor(data[80:], order).read_floats(total))

    lines = data.decode("utf-8", errors="replace").splitlines()
    if not lines:
        raise ReadError("EnSight: empty measured variable file")
    toks = " ".join(lines[1:]).split()
    if len(toks) < total:
        raise ReadError("EnSight: truncated ASCII measured variable file")
    return _shape(np.array([_real(t) for t in toks[:total]], dtype=np.float64))


def _read_case_geo(case_info, parent, time_step):
    """``(numbers, mesh, layout)`` of a case file's geometry at a step."""
    pattern = case_info["geo_pattern"]
    if not pattern:
        mesh = Mesh(np.zeros((0, 3), dtype=np.float64), [])
        return ("ascii", "="), mesh, _Layout()
    ts = case_info["geo_time_set"]
    path, step = _step_file(case_info, parent, pattern, time_step, ts)
    if not case_info["change_coords_only"]:
        return _read_geo_file(path, step)
    # Connectivity from the first step, coordinates from the requested one.
    first, first_step = _step_file(case_info, parent, pattern, 0, ts)
    numbers, mesh, layout = _read_geo_file(first, first_step)
    if (path, step) != (first, first_step):
        _, moved, _ = _read_geo_file(path, step)
        if moved.points.shape != mesh.points.shape:
            raise ReadError(
                "EnSight: a change_coords_only geometry file holds a "
                "different number of points than the first"
            )
        mesh.points = moved.points
    return numbers, mesh, layout


def read(filename, time_step=0):
    filename = pathlib.Path(filename)
    if filename.suffix not in _CASE_SUFFIXES:
        return _read_geo_file(filename, max(time_step, 0))[1]
    case_info = _parse_case_info(filename)
    parent = filename.parent
    numbers, mesh, layout = _read_case_geo(case_info, parent, time_step)

    model_npts = len(mesh.points)
    model_nblocks = len(mesh.cells)
    measured_npts = 0
    measured_numbers = numbers
    if case_info["measured_pattern"]:
        meas_path, in_file = _step_file(
            case_info,
            parent,
            case_info["measured_pattern"],
            time_step,
            case_info["measured_time_set"],
        )
        measured_numbers, meas_pts = _read_measured_geo_file(meas_path, in_file)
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

    for name, value in case_info["constants"]:
        mesh.field_data[name] = np.array([value], dtype=np.float64)

    total_npts = model_npts + measured_npts
    for var in case_info["variables"]:
        per_measured = "per measured node" in var["kind"]
        per_node = not per_measured and "per node" in var["kind"]
        per_element = "per element" in var["kind"]
        if not per_node and not per_element and not per_measured:
            continue
        ncomp = _variable_ncomp(var["kind"])
        tensor_symm = var["kind"].startswith("tensor symm")
        var_path, in_file = _step_file(
            case_info, parent, var["pattern"], time_step, var["time_set"]
        )
        if per_measured:
            if measured_npts == 0:
                continue
            mvals = _read_measured_variable_file(
                var_path, measured_numbers, in_file, measured_npts, ncomp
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
                var_path, numbers, in_file, True, ncomp, layout, model_npts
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
                var_path, numbers, in_file, False, ncomp, layout, model_npts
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
    arr = flat_rows(arr)
    return arr.shape[1] if arr.ndim == 2 else 1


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
        if name.startswith("meshio:structured:"):
            continue  # a `block` part, which the geometry file says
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
    array = flat_rows(array).astype(np.float64)
    stored = array.shape[1] if array.ndim == 2 else 1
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
