"""Eclipse ``.grdecl`` corner-point decks: the Python reference of
``src/cpp/src/formats/grdecl.cpp`` (roadmap 2.4.11). See ``doc/formats/grdecl.md``."""

from __future__ import annotations

import os
import re

import numpy as np

from .. import _provenance
from .._common import fortran_exponent, info, warn
from .._corner_point import (
    CornerPointGrid,
    check_dims,
    grid_to_mesh,
    is_integer_keyword,
    mesh_to_grid,
)
from .._exceptions import ReadError, WriteError
from .._read_limits import check_expansion

_MAX_DEPTH = 32
_MAX_INCLUDES = 10000
_INT32 = np.iinfo(np.int32)

#: Keywords that edit arrays other keywords gave.
_EDITS = frozenset(
    "ADD ADDREG ADDZCORN COPY COPYREG EQUALREG EQUALS MAXVALUE MINVALUE MULTIPLY "
    "MULTIREG OPERATE OPERATER EQLZCORN MULTREGP".split()
)
#: Keywords of several records, closed by an empty one.
_LISTS = frozenset(
    "AQUANCON AQUCT AQUNUM EDITNNC FAULTS MULTFLT MULTREGT PINCHREG THPRES CARFIN "
    "RPTISOL AQUCON".split()
)
_BLANK = " \t\n\v\f\r"
_TOKEN = re.compile(
    rf"--[^\n]*|/[^\n]*|'[^'\n]*'|\"[^\"\n]*\"|[^{_BLANK}/]+",
)
_NUMBER_CHARS = frozenset("0123456789+-.eEdD")
_COUNT = re.compile(r"\+?[0-9]+\Z")


def _error(what):
    return ReadError(f"meshio++: grdecl: {what}")


def _number(tok):
    if not tok or not _NUMBER_CHARS.issuperset(tok):
        return None
    try:
        return float(tok)
    except ValueError:
        pass
    try:
        return float(fortran_exponent(tok))
    except ValueError:
        return None


class _Scanner:
    """The tokens of one deck: ``--`` comments are skipped, and so is what follows a
    ``/``, which itself is the token ``"/"``."""

    def __init__(self, text):
        self.text = text
        self.pos = 0

    def next(self):
        while True:
            m = _TOKEN.search(self.text, self.pos)
            if m is None:
                self.pos = len(self.text)
                return None
            self.pos = m.end()
            tok = m.group()
            if tok.startswith("--"):
                continue
            if tok[0] == "/":
                return "/"
            if tok[0] in "'\"" and (len(tok) < 2 or tok[-1] != tok[0]):
                raise _error("a quoted name is not closed on its line")
            return tok

    def path(self):
        """The name after ``INCLUDE``, whose slashes are its own unless it is quoted."""
        start = self.pos
        tok = self.next()
        if tok is None:
            raise _error("INCLUDE names no file")
        if tok[0] in "'\"":
            return tok[1:-1]
        m = re.compile(rf"[^{_BLANK}]+").search(self.text, start)
        self.pos = m.end()
        return m.group()

    def skip_line(self):
        end = self.text.find("\n", self.pos)
        self.pos = len(self.text) if end < 0 else end + 1


class _Deck:
    def __init__(self, folder):
        self.folder = folder
        self.dims = None
        self.arrays = []  # (name, values, box)
        self.nnc = []
        self.box = None
        self.map_coordinates = False
        self.ended = False
        self.edits = []
        self.skipped = []
        self.includes = 0
        self.stored = 0
        self.expanded = 0


def _append(tok, deck, out):
    """One token of numbers onto ``out``: ``v``, ``n*v`` or ``n*``."""
    count, star, rest = tok.partition("*")
    if not star:
        value = _number(tok)
        if value is None:
            return False
        out.append(value)
        return True
    if not _COUNT.match(count):
        return False
    value = _number(rest) if rest else float("nan")
    if value is None:
        return False
    deck.expanded += 8 * int(count)
    check_expansion(deck.expanded, deck.stored, "a grdecl deck's repeat counts")
    out.extend([value] * int(count))
    return True


def _numbers(scan, deck):
    """The numbers up to the next ``/``; ``None``, and the scanner back where it was,
    when what follows is not a record of numbers."""
    start = scan.pos
    out = []
    while True:
        tok = scan.next()
        if tok is None:
            scan.pos = start
            return None if out else []
        if tok == "/":
            return out
        if tok[0] in "'\"" or not _append(tok, deck, out):
            scan.pos = start
            return None


def _need(scan, deck, keyword, count):
    out = _numbers(scan, deck)
    if out is None or len(out) < count:
        raise _error(f"{keyword} needs {count} numbers and a '/'")
    return out


def _integer(value, keyword):
    if not abs(value) < 9.0e15 or value != np.floor(value):
        raise _error(f"{keyword} has a value that is not an integer")
    return int(value)


def _skip_list(scan):
    empty = True
    while True:
        tok = scan.next()
        if tok is None:
            return
        if tok != "/":
            empty = False
        elif empty:
            return
        else:
            empty = True


def _skip_unknown(scan):
    start = scan.pos
    tok = scan.next()
    if tok is not None and "A" <= tok[0] <= "Z":
        scan.pos = start
        return
    while tok not in (None, "/"):
        tok = scan.next()


def _read_dims(scan, deck, keyword):
    values, radial = [], False
    while True:
        tok = scan.next()
        if tok in (None, "/"):
            break
        if tok in ("T", "t"):
            radial = True
        elif not _append(tok, deck, values) and tok not in ("F", "f"):
            raise _error(f"{keyword} has '{tok}' where a number belongs")
    if len(values) < 3:
        raise _error(f"{keyword} needs the cells along each axis")
    if radial:
        raise _error("the grid is in cylindrical coordinates, which is not supported")
    if len(values) > 3 and values[3] > 1:
        raise _error(
            "the grid has more than one coordinate line set (NUMRES), which is not "
            "supported"
        )
    deck.dims = tuple(_integer(v, keyword) for v in values[:3])
    check_dims(deck.dims, "grdecl")


def _read_box(scan, deck):
    v = [_integer(x, "BOX") for x in _need(scan, deck, "BOX", 6)[:6]]
    dims = deck.dims or (0, 0, 0)
    for d in range(3):
        if v[2 * d] < 1 or v[2 * d + 1] < v[2 * d] or v[2 * d + 1] > dims[d]:
            raise _error("a BOX lies outside the grid")
    return v


def _read_nnc(scan, deck):
    while True:
        v = _need(scan, deck, "NNC", 0)
        if not v:
            return
        if len(v) < 6:
            raise _error("an NNC record needs the i, j and k of two cells")
        trans = v[6] if len(v) > 6 and v[6] == v[6] else 0.0
        deck.nnc.append((v[:6], trans))


def _include(scan, path, deck, depth):
    name = scan.path()
    after = scan.pos
    if scan.next() != "/":
        scan.pos = after
    # Relative to the deck being read, as Eclipse has it, else to the including file.
    target = os.path.join(deck.folder, name)
    if not os.path.isfile(target):
        target = os.path.join(os.path.dirname(path), name)
    if not os.path.isfile(target):
        raise _error(f"the included file '{name}' does not exist")
    deck.includes += 1
    if depth >= _MAX_DEPTH or deck.includes > _MAX_INCLUDES:
        raise _error("too many INCLUDEs, or files that include each other")
    _parse(target, deck, depth + 1)


def _note(names, name):
    if name not in names:
        names.append(name)


def _keyword(keyword, scan, path, deck, depth):
    """What a keyword does to the deck. False ends the file."""
    if keyword in ("END", "ENDINC"):
        deck.ended = keyword == "END"
        return False
    if keyword == "INCLUDE":
        _include(scan, path, deck, depth)
        return not deck.ended
    if keyword in ("SPECGRID", "DIMENS"):
        _read_dims(scan, deck, keyword)
    elif keyword == "BOX":
        deck.box = _read_box(scan, deck)
    elif keyword == "ENDBOX":
        deck.box = None
    elif keyword == "NNC":
        _read_nnc(scan, deck)
    elif keyword == "GRIDUNIT":
        tok = scan.next()
        while tok not in (None, "/"):
            deck.map_coordinates |= tok.strip("'\"") == "MAP"
            tok = scan.next()
    elif keyword == "TITLE":
        scan.skip_line()
        scan.skip_line()
    elif keyword in _EDITS:
        _note(deck.edits, keyword)
        _skip_list(scan)
    elif keyword in _LISTS:
        _note(deck.skipped, keyword)
        _skip_list(scan)
    else:
        values = _numbers(scan, deck)
        if values:
            deck.arrays.append((keyword, np.array(values), deck.box))
        else:
            _skip_unknown(scan)
    return True


def _parse(path, deck, depth):
    try:
        with open(path, "rb") as f:
            data = f.read()
    except OSError:
        raise _error(f"could not open file: {path}") from None
    deck.stored += len(data)
    scan = _Scanner(data.decode("latin-1"))
    while True:
        tok = scan.next()
        if tok is None:
            return
        if tok[0] in "/'\"":
            continue
        if not "A" <= tok[0] <= "Z":
            raise _error(f"'{tok[:40]}' where a keyword belongs, in {path}")
        if not _keyword(tok, scan, path, deck, depth):
            return


def _merge(deck, name, cells):
    """The values of one keyword over the whole grid, or ``None`` when none of its
    records has one value per cell."""
    out = None
    nx, ny, nz = deck.dims
    for key, values, box in deck.arrays:
        if key != name:
            continue
        if box is None:
            if len(values) == cells:
                out = values.copy()
            continue
        i0, i1, j0, j1, k0, k1 = box
        shape = (k1 - k0 + 1, j1 - j0 + 1, i1 - i0 + 1)
        if len(values) != shape[0] * shape[1] * shape[2]:
            continue
        if out is None:
            out = np.full(cells, np.nan)
        part = out.reshape(nz, ny, nx)[k0 - 1 : k1, j0 - 1 : j1, i0 - 1 : i1]
        values = values.reshape(shape)
        # A default (`n*`) keeps what an earlier keyword gave.
        np.copyto(part, values, where=~np.isnan(values))
    return out


def _take(deck, name, count):
    out = None
    for key, values, _ in deck.arrays:
        if key != name:
            continue
        if len(values) != count:
            raise _error(f"{name} has {len(values)} values but the grid needs {count}")
        out = values
    deck.arrays = [a for a in deck.arrays if a[0] != name]
    return out


def _integers(name, values, missing):
    values = np.where(np.isnan(values), missing, values)
    if not (np.abs(values) < 9.0e15).all() or (values != np.floor(values)).any():
        raise _error(f"{name} has a value that is not an integer")
    return values.astype(np.int64)


def _property(name, values):
    if not is_integer_keyword(name):
        return values
    values = _integers(name, values, 0)
    if values.min() < _INT32.min or values.max() > _INT32.max:
        raise _error(f"{name} has a value outside the 32-bit range")
    return values.astype(np.int32)


def _add_nnc(deck, grid):
    if not deck.nnc:
        return
    nx, ny, _ = grid.dims
    cells = []
    for record, _ in deck.nnc:
        for ijk in (record[:3], record[3:]):
            ijk = [_integer(v, "NNC") - 1 for v in ijk]
            if any(not 0 <= v < n for v, n in zip(ijk, grid.dims)):
                raise _error("an NNC names a cell outside the grid")
            cells.append((ijk[2] * ny + ijk[1]) * nx + ijk[0])
    grid.nnc = np.array(cells, dtype=np.int64).reshape(-1, 2)
    grid.nnc_trans = np.array([t for _, t in deck.nnc])


def read(
    filename,
    pinch_tolerance=0.0,
    drop_inactive=False,
    mapaxes=False,
    points_only=False,
    arrays=None,
    time_step=0,
):
    if time_step not in (0, -1):
        raise ReadError(
            f"meshio++: time step {time_step} requested, but this file carries no time "
            "steps"
        )
    deck = _Deck(os.path.dirname(str(filename)))
    _parse(str(filename), deck, 0)
    if deck.dims is None:
        raise _error(f"the deck has no SPECGRID or DIMENS: {filename}")
    grid = CornerPointGrid(deck.dims)
    grid.coord = _take(deck, "COORD", 6 * grid.num_pillars)
    grid.zcorn = _take(deck, "ZCORN", 8 * grid.num_cells)
    if grid.coord is None or grid.zcorn is None:
        raise _error(
            "the deck has no COORD and ZCORN: only corner-point grids are read, not "
            "DX/DY/DZ/TOPS ones"
        )
    grid.mapaxes = _take(deck, "MAPAXES", 6)
    if deck.map_coordinates:
        grid.mapaxes = None
    _add_nnc(deck, grid)
    for name in dict.fromkeys(a[0] for a in deck.arrays):
        values = _merge(deck, name, grid.num_cells)
        if values is None:
            _note(deck.skipped, name)
        elif name == "ACTNUM":
            # A cell the deck does not mention is active.
            active = np.clip(_integers(name, values, 1), 0, _INT32.max)
            grid.actnum = active.astype(np.int32)
        else:
            grid.properties[name] = _property(name, values)
    if deck.edits:
        warn(
            f"grdecl: {', '.join(deck.edits)} not applied: the arrays are those the deck "
            "lists, before these keywords edit them"
        )
    if deck.skipped:
        info(
            f"grdecl: skipped {', '.join(deck.skipped)}, which do not have one value per "
            "cell"
        )
    return grid_to_mesh(
        grid, "grdecl", pinch_tolerance, drop_inactive, mapaxes, points_only, arrays
    )


def _text(value):
    text = f"{value:.15g}"
    return text if float(text) == value else f"{value:.17g}"


def _put_numbers(values):
    """The numbers four to a line, runs as ``n*v`` and NaN as the default, ``n*``."""
    values = np.asarray(values, dtype=float)
    same = (values[1:] == values[:-1]) | (np.isnan(values[1:]) & np.isnan(values[:-1]))
    first = np.concatenate([[0], np.flatnonzero(~same) + 1])
    runs = np.diff(np.append(first, len(values)))
    words = []
    for value, run in zip(values[first].tolist(), runs.tolist()):
        if value != value:
            words.append(f"{run}*")
        else:
            words.append(f"{run}*{_text(value)}" if run > 1 else _text(value))
    return "".join(" ".join(words[i : i + 4]) + "\n" for i in range(0, len(words), 4))


def write(filename, mesh, dims=None):
    grid = mesh_to_grid(mesh, dims, "grdecl")
    nx, ny, nz = grid.dims
    out = [f"-- {ln}\n" for ln in _provenance.lines(_provenance.SlotTier.BLOCK)]
    out.append(f"\nSPECGRID\n{nx} {ny} {nz} 1 F /\n\n")

    def put(name, values):
        out.append(f"{name}\n{_put_numbers(values)}/\n\n")

    if grid.mapaxes is not None:
        put("MAPAXES", grid.mapaxes)
    put("COORD", grid.coord)
    put("ZCORN", grid.zcorn)
    if grid.actnum is not None:
        put("ACTNUM", grid.actnum)
    for name, values in grid.properties.items():
        put(name, values)
    if len(grid.nnc):
        out.append("NNC\n")
        trans = grid.nnc_trans if grid.nnc_trans is not None else [0.0] * len(grid.nnc)
        for pair, t in zip(grid.nnc.tolist(), trans):
            ijk = " ".join(
                f"{c % nx + 1} {c // nx % ny + 1} {c // nx // ny + 1}" for c in pair
            )
            out.append(f"{ijk} {_put_numbers([t])[:-1]} /\n")
        out.append("/\n")
    try:
        with open(filename, "w", encoding="latin-1", newline="\n") as f:
            f.write("".join(out))
    except OSError:
        raise WriteError(
            f"meshio++: grdecl: could not open file for writing: {filename}"
        ) from None
