"""Eclipse binary ``.egrid`` grids with their ``.init`` and ``.unrst`` results: the
Python reference of ``src/cpp/src/formats/egrid.cpp`` (roadmap 2.4.11). See
``doc/formats/egrid.md``."""

from __future__ import annotations

import os
import re

import numpy as np

from .._common import warn
from .._corner_point import CornerPointGrid, check_dims, grid_to_mesh, mesh_to_grid
from .._exceptions import ReadError, WriteError
from .._fortran_records import fortran_record, fortran_records, sniff_fortran_records
from .._read_limits import check_expansion

_INT32 = np.iinfo(np.int32)
_KINDS = {"INTE": "i4", "LOGI": "i4", "REAL": "f4", "DOUB": "f8"}


def _error(what):
    return ReadError(f"meshio++: egrid: {what}")


def _type_size(kind):
    if kind in ("INTE", "REAL", "LOGI"):
        return 4
    if kind in ("DOUB", "CHAR"):
        return 8
    if kind == "MESS":
        return 0
    if re.fullmatch(r"C[0-9]{3}", kind):
        return int(kind[1:])
    raise _error(f"an array has the type '{kind}', which is not one of Eclipse's")


class _Array:
    def __init__(self, name, kind, count, spans):
        self.name, self.kind, self.count, self.spans = name, kind, count, spans

    @property
    def is_number(self):
        return self.kind in _KINDS


class _File:
    """An Eclipse unformatted output file and the list of its arrays: each a 16-byte
    header record (the name in eight characters, the count, the type in four), then its
    values in records of up to 1000."""

    def __init__(self, path):
        self.path = str(path)
        try:
            with open(self.path, "rb") as f:
                self.data = f.read()
        except OSError:
            raise _error(f"could not open file: {path}") from None
        layout = sniff_fortran_records(self.data)
        if layout is None:
            raise _error(
                f"'{path}' is not an unformatted Eclipse file (formatted, `F` files are "
                "not read)"
            )
        self.order = layout[1]
        # A run stopped in the middle of a write leaves a last array cut short.
        self.records = fortran_records(self.data, layout, "egrid", lenient=True)
        self.arrays = []
        at = 0
        while at < len(self.records):
            at = self._add(at)

    def _add(self, header):
        offset, size = self.records[header]
        if size != 16:
            raise _error(
                f"'{self.path}' has a record of {size} bytes where an array's 16-byte "
                "header belongs"
            )
        head = self.data[offset : offset + 16]
        name = head[:8].decode("latin-1").rstrip(" \0")
        count = int(np.frombuffer(head, self.order + "i4", 1, 8)[0])
        kind = head[12:].decode("latin-1")
        if count < 0:
            raise _error(f"array '{name}' has {count} values")
        need, have, at = count * _type_size(kind), 0, header + 1
        while have < need:
            if at == len(self.records):
                warn(
                    f"egrid: '{self.path}' ends inside its array '{name}', which is "
                    "left out"
                )
                return at
            have += self.records[at][1]
            at += 1
        if have != need:
            raise _error(
                f"array '{name}' has {have} bytes where its header promises {need}"
            )
        self.arrays.append(_Array(name, kind, count, self.records[header + 1 : at]))
        return at

    def bytes(self, array):
        return b"".join(self.data[o : o + n] for o, n in array.spans)

    def values(self, array):
        out = np.frombuffer(self.bytes(array), self.order + _KINDS[array.kind])
        if array.kind == "LOGI":
            out = out != 0
            return out.astype(np.int32)
        return out.astype(_KINDS[array.kind])

    def texts(self, array):
        text = self.bytes(array).decode("latin-1")
        return [text[i : i + 8].rstrip(" \0") for i in range(0, len(text), 8)]

    def find(self, name, first=0, last=None):
        for array in self.arrays[first:last]:
            if array.name == name:
                return array
        return None

    def global_end(self, first=0):
        """The first LGR's place: what follows belongs to refined grids."""
        for i in range(first, len(self.arrays)):
            if self.arrays[i].name == "LGR":
                return i
        return len(self.arrays)


def _add_nnc(file, grid):
    owner, pairs = 0, []
    for one, two in zip(file.arrays, file.arrays[1:]):
        if one.name == "NNCHEAD" and one.is_number:
            head = file.values(one)
            owner = int(head[1]) if len(head) > 1 else 0
        if owner or one.name != "NNC1" or two.name != "NNC2":
            continue
        if not (one.is_number and two.is_number):
            continue
        a = file.values(one).astype(np.int64)
        b = file.values(two).astype(np.int64)
        if len(a) != len(b):
            raise _error("NNC1 and NNC2 have different lengths")
        pairs.append(np.column_stack([a, b]))
    if not pairs:
        return
    nnc = np.concatenate(pairs)
    if ((nnc < 1) | (nnc > grid.num_cells)).any():
        raise _error("a non-neighbour connection names a cell outside the grid")
    grid.nnc = nnc - 1


def _read_grid(file):
    end = file.global_end()
    head = file.find("GRIDHEAD", 0, end)
    if head is None or head.kind != "INTE" or head.count < 4:
        raise _error(f"'{file.path}' has no GRIDHEAD")
    h = file.values(head).tolist()
    if h[0] != 1:
        raise _error(f"the grid is not a corner-point one (GRIDHEAD type {h[0]})")
    if (len(h) > 24 and h[24] > 1) or (len(h) > 26 and h[26] != 0):
        raise _error(
            "the grid is cylindrical or has several coordinate line sets, which is not "
            "supported"
        )
    check_dims(h[1:4], "egrid")
    grid = CornerPointGrid(h[1:4])

    def doubles(name):
        array = file.find(name, 0, end)
        if array is None or not array.is_number:
            return np.zeros(0)
        return file.values(array).astype(float)

    def need(name, count):
        values = doubles(name)
        if len(values) != count:
            raise _error(f"{name} has {len(values)} values but the grid needs {count}")
        return values

    grid.coord = need("COORD", 6 * grid.num_pillars)
    grid.zcorn = need("ZCORN", 8 * grid.num_cells)
    active = file.find("ACTNUM", 0, end)
    if active is not None:
        if not active.is_number or active.count != grid.num_cells:
            raise _error("ACTNUM does not have one value per cell")
        grid.actnum = file.values(active).astype(np.int32)
    unit = file.find("GRIDUNIT")
    in_map = unit is not None and unit.kind == "CHAR" and "MAP" in file.texts(unit)[1:2]
    axes = doubles("MAPAXES")
    if not in_map and len(axes) == 6:
        grid.mapaxes = axes
    if end != len(file.arrays):
        warn(f"egrid: '{file.path}' has local grid refinements, which are not read")
    _add_nnc(file, grid)
    return grid


def _sibling(path, extension):
    """The file beside the grid with another extension, in the case of the grid's own
    first, or ``None``."""
    base, own = os.path.splitext(path)
    names = [extension, extension.lower()]
    if not own[1:2].isupper():
        names.reverse()
    for name in names:
        if os.path.isfile(base + name):
            return base + name
    return None


def _steps(file, number):
    """``(file, first, last, time)`` of each report step of a restart file."""
    starts = [i for i, a in enumerate(file.arrays) if a.name == "SEQNUM"] or [0]
    out = []
    for first, last in zip(starts, starts[1:] + [len(file.arrays)]):
        seq = file.find("SEQNUM", first, last)
        if seq is not None and seq.count and seq.is_number:
            number = float(file.values(seq)[0])
        head = file.find("DOUBHEAD", first, last)
        has_time = head is not None and head.count and head.is_number
        time = float(file.values(head)[0]) if has_time else number
        out.append((file, first, last, time))
    return out


def _restart(path):
    """The report steps beside a grid: its ``.UNRST``, else its ``.X0000``..."""
    unified = _sibling(path, ".UNRST")
    if unified is not None:
        return _steps(_File(unified), 0.0)
    folder, name = os.path.split(path)
    stem = re.escape(os.path.splitext(name)[0])
    found = []
    for other in os.listdir(folder or "."):
        m = re.fullmatch(stem + r"\.[Xx]([0-9]{4})", other)
        if m:
            found.append((int(m.group(1)), os.path.join(folder, other)))
    out = []
    for number, other in sorted(found):
        out += _steps(_File(other), float(number))
    return out


def _add_properties(file, first, last, arrays, grid):
    """The arrays with one value per cell, or per active cell; those of inactive cells
    are NaN, or 0 for integers."""
    active = None if grid.actnum is None else np.flatnonzero(grid.actnum != 0)
    cells = grid.num_cells
    expanded = 0
    for array in file.arrays[first : min(last, file.global_end(first))]:
        full = array.count == cells
        packed = active is not None and array.count == len(active)
        if not array.is_number or not array.count or not (full or packed):
            continue
        if arrays is not None and array.name not in arrays:
            continue
        expanded += 8 * cells
        check_expansion(expanded, len(file.data), f"'{file.path}'")
        values = file.values(array)
        if not full:
            out = np.full(
                cells, np.nan if values.dtype.kind == "f" else 0, dtype=values.dtype
            )
            out[active] = values
            values = out
        grid.properties[array.name] = values


def _resolve(count, time_step):
    if count == 0:
        if time_step in (0, -1):
            return 0
        raise ReadError(
            f"meshio++: time step {time_step} requested, but this file carries no time "
            "steps"
        )
    k = time_step + count if time_step < 0 else time_step
    if not 0 <= k < count:
        raise ReadError(
            f"meshio++: time step {time_step} is out of range: this file has {count} "
            f"step{'' if count == 1 else 's'}"
        )
    return k


def read(
    filename,
    pinch_tolerance=0.0,
    drop_inactive=False,
    mapaxes=False,
    siblings=True,
    points_only=False,
    arrays=None,
    time_step=0,
):
    path = str(filename)
    if arrays is not None:
        arrays = list(arrays)
    any_data = not points_only and (arrays is None or len(arrays) > 0)
    grid = _read_grid(_File(path))
    time, steps = None, []
    if siblings:
        name = _sibling(path, ".INIT")
        if name is not None:
            init = _File(name)
            if any_data:
                _add_properties(init, 0, len(init.arrays), arrays, grid)
            trans = init.find("TRANNNC")
            if (
                trans is not None
                and trans.is_number
                and trans.count == len(grid.nnc)
                and trans.count
            ):
                grid.nnc_trans = init.values(trans).astype(float)
        steps = _restart(path)
        k = _resolve(len(steps), time_step)
        if steps:
            file, first, last, time = steps[k]
            if any_data:
                _add_properties(file, first, last, arrays, grid)
    mesh = grid_to_mesh(
        grid, "egrid", pinch_tolerance, drop_inactive, mapaxes, points_only, arrays
    )
    if time is not None:
        mesh.field_data["meshio:time"] = np.array([time])
    mesh.time_values = [step[3] for step in steps]
    return mesh


def time_values(filename):
    return [step[3] for step in _restart(str(filename))]


def _array(name, kind, values):
    """One array, big-endian as Eclipse writes them."""
    if kind == "CHAR":
        count, per, width = len(values), 105, 8
        data = "".join(v.ljust(8) for v in values).encode("latin-1")
    else:
        values = np.asarray(values)
        count, per = len(values), 1000
        data = values.astype(">" + _KINDS[kind]).tobytes()
        width = _type_size(kind)
    if count > _INT32.max:
        raise WriteError(
            f"meshio++: egrid: array '{name}' has more values than the format can count"
        )
    head = name.ljust(8).encode("latin-1")
    head += int(count).to_bytes(4, "big") + kind.encode("latin-1")
    out = [fortran_record(head)]
    for at in range(0, len(data), per * width):
        out.append(fortran_record(data[at : at + per * width]))
    return b"".join(out)


def _save(path, parts):
    try:
        with open(path, "wb") as f:
            f.write(b"".join(parts))
    except OSError:
        raise WriteError(
            f"meshio++: egrid: could not open file for writing: {path}"
        ) from None


def _property(name, values, actnum):
    if values.dtype.kind == "i" and len(values):
        if values.min() < _INT32.min or values.max() > _INT32.max:
            raise WriteError(
                f"meshio++: egrid: cell data '{name}' has a value outside the format's "
                "32-bit range"
            )
    if name != "PORV" and actnum is not None:
        values = values[actnum != 0]
    kind = {"i": "INTE", "f": "REAL" if values.dtype == np.float32 else "DOUB"}
    return _array(name, kind[values.dtype.kind], values)


def _write_init(path, grid):
    """The ``.init`` beside a grid: a header other tools look for, then the
    properties."""
    if not grid.properties and grid.nnc_trans is None:
        return
    head = np.zeros(95, dtype=np.int64)
    head[2] = 1  # metric
    head[8:11] = grid.dims
    head[11] = grid.num_cells if grid.actnum is None else np.count_nonzero(grid.actnum)
    head[14] = 7  # oil, water and gas
    head[64:67] = 1, 1, 2000  # a date, which the format has no way to leave out
    head[94] = 100  # the program these files belong to
    out = [
        _array("INTEHEAD", "INTE", head),
        _array("LOGIHEAD", "LOGI", np.zeros(121, dtype=np.int64)),
    ]
    for name, values in grid.properties.items():
        out.append(_property(name, values, grid.actnum))
    if grid.nnc_trans is not None:
        out.append(_array("TRANNNC", "DOUB", grid.nnc_trans))
    base, own = os.path.splitext(path)
    _save(base + (".INIT" if own[1:2].isupper() else ".init"), out)


def write(filename, mesh, dims=None):
    path = str(filename)
    grid = mesh_to_grid(mesh, dims, "egrid")
    head = np.zeros(100, dtype=np.int64)
    # The file's version, the year of the release that has it, and a corner-point grid.
    head[0], head[1], head[6] = 3, 2007, 1
    out = [_array("FILEHEAD", "INTE", head)]
    if grid.mapaxes is not None:
        out.append(_array("MAPAXES", "REAL", grid.mapaxes))
    out.append(_array("GRIDUNIT", "CHAR", ["METRES", ""]))
    head = np.zeros(100, dtype=np.int64)
    head[0] = 1
    head[1:4] = grid.dims
    head[24:26] = 1  # one coordinate line set, of one segment
    out.append(_array("GRIDHEAD", "INTE", head))
    out.append(_array("COORD", "REAL", grid.coord))
    out.append(_array("ZCORN", "REAL", grid.zcorn))
    if grid.actnum is not None:
        out.append(_array("ACTNUM", "INTE", grid.actnum))
    out.append(_array("ENDGRID", "INTE", []))
    if len(grid.nnc):
        head = np.zeros(10, dtype=np.int64)
        head[0] = len(grid.nnc)
        out.append(_array("NNCHEAD", "INTE", head))
        out.append(_array("NNC1", "INTE", grid.nnc[:, 0] + 1))
        out.append(_array("NNC2", "INTE", grid.nnc[:, 1] + 1))
    _save(path, out)
    _write_init(path, grid)
