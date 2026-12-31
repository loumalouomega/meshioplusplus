"""AMReX (BoxLib) plotfiles, the reference implementation.

A plotfile is a directory: a ``Header``, and per level a ``Level_<l>`` directory whose
``Cell_H`` lists the level's boxes and whose ``Cell_D_<n>`` files hold their values, x
fastest and component after component. The layouts follow AMReX's own
``WriteMultiLevelPlotfile`` and ``VisMF``. The twin of ``src/cpp/src/formats/amrex.cpp``.
"""

import math
import pathlib
import re

import numpy as np

from .._amr import AMR_BLANKED, AMR_LEVEL, box_cells, build, recover
from .._common import warn
from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh

TIME = "meshio:time"
VECTOR = "amrexvec_"

_REALS = {
    (64, 11, 52, 0, 1, 12, 0, 1023): 8,
    (32, 8, 23, 0, 1, 9, 0, 127): 4,
}


_INT = re.compile(r"[+-]?[0-9]+")


def _fail(what):
    raise ReadError(f"meshio++: amrex: {what}")


def _decode(line):
    """UTF-8, or Latin-1 when it is not that."""
    try:
        return line.decode("utf-8")
    except UnicodeDecodeError:
        return line.decode("latin-1")


class _Lines:
    """A text file by lines, none past its end."""

    def __init__(self, path, data=None):
        self.name = str(path)
        if data is None:
            try:
                data = pathlib.Path(path).read_bytes()
            except (OSError, ValueError):
                _fail(f"cannot open '{path}'")
        self.lines = [_decode(line) for line in data.split(b"\n")]
        if self.lines and not self.lines[-1]:
            self.lines.pop()
        self.at = 0

    def left(self):
        return len(self.lines) - self.at

    def fail(self, what):
        _fail(f"'{self.name}' line {self.at}: {what}")

    def next(self, what):
        if self.at >= len(self.lines):
            _fail(f"'{self.name}' ends before {what}")
        self.at += 1
        line = self.lines[self.at - 1]
        return line[:-1] if line.endswith("\r") else line

    def all_ints(self, line):
        """The integers of ``line``, whatever brackets and commas are between them."""
        out = []
        for token in re.split(r"[(),\s]+", line.strip("(), \t\r\v\f")):
            if not token:
                continue
            if not _INT.fullmatch(token):
                self.fail(f"'{token}' is no whole number")
            out.append(int(token))
        return out

    def ints(self, what, count):
        out = self.all_ints(self.next(what))
        if len(out) < count:
            self.fail(f"expected {what}")
        return out

    def doubles(self, what, count):
        try:
            out = [float(token) for token in self.next(what).split()]
        except ValueError:
            self.fail(f"expected {what}")
        if len(out) < count or not all(map(math.isfinite, out)):
            self.fail(f"expected {what}")
        return out

    def count(self, what, most):
        n = self.ints(what, 1)[0]
        if not 0 <= n <= most:
            self.fail(f"{n} is no {what}")
        return n


def _box(text, ints, dim):
    """``((lo, hi), nodal)`` of ``3 * dim`` integers; the box is the one of its cells."""
    lo, hi, kind = (np.array(ints[a * dim : (a + 1) * dim]) for a in range(3))
    if (
        np.any(np.abs(lo) > 2**31 - 1)
        or np.any(np.abs(hi) > 2**31 - 1)
        or np.any(hi - kind < lo)
        or not set(kind.tolist()) <= {0, 1}
    ):
        text.fail("a box is empty or damaged")
    if kind.sum() not in (0, dim):
        text.fail("data on faces or edges are not supported")
    full_lo = np.zeros(3, dtype=np.int64)
    full_hi = np.full(3, -1, dtype=np.int64)
    full_lo[:dim], full_hi[:dim] = lo, hi - kind
    return (full_lo, full_hi), bool(kind.sum())


def _real(text, ints):
    """``(dtype, integers taken)`` of ``(8, (64 11 ...)),(8, (8 7 6 5 4 3 2 1))``."""
    size = _REALS.get(tuple(ints[1:9])) if ints[:1] == [8] else None
    order = ints[10 : 10 + size] if size and len(ints) > 9 else []
    up = list(range(1, (size or 0) + 1))
    if not size or ints[9:10] != [size] or order not in (up, up[::-1]):
        text.fail("reals that are neither 32- nor 64-bit IEEE ones are not supported")
    return np.dtype(f"{'>' if order == up else '<'}f{size}"), 10 + size


class _MultiFab:
    """The header of a multifab: its boxes and where their values are."""

    def __init__(self, prefix, dim):
        self.dir = prefix.parent
        self.name = f"{prefix}_H"
        self.dim = dim
        text = _Lines(self.name)
        self.version = text.count("multifab version", 1000)
        if self.version not in (1, 2, 3, 4):
            text.fail(f"multifab version {self.version} is not supported")
        text.next("how it was written")
        self.num_comp = text.count("number of components", 2**20)
        grow = text.ints("number of ghost cells", 1)
        self.grow = np.zeros(3, dtype=np.int64)
        self.grow[:dim] = grow[:dim] if len(grow) >= dim else grow[0]
        if np.any(self.grow < 0) or np.any(self.grow > 1000):
            text.fail("damaged number of ghost cells")
        n = text.count("number of boxes", text.left())
        self.boxes, self.nodal = [], False
        for b in range(n):
            box, nodal = _box(text, text.ints("box", 3 * dim), dim)
            if b and nodal != self.nodal:
                text.fail("mixes cell and node data")
            self.nodal = nodal
            self.boxes.append(box)
        text.next("end of the boxes")
        if text.count("number of FABs", text.left()) != n:
            text.fail("there is not one FAB per box")
        self.fabs = []
        for _ in range(n):
            parts = text.next("FAB").split()
            if (
                len(parts) != 3
                or parts[0] != "FabOnDisk:"
                or not _INT.fullmatch(parts[2])
                or int(parts[2]) < 0
            ):
                text.fail("expected 'FabOnDisk: file offset'")
            self.fabs.append((parts[1], int(parts[2])))
        self.dtype = None
        if self.version > 1:
            # The least and greatest values, when there, come before the kind of real.
            line = ""
            while not line.startswith("(("):
                line = text.next("the kind of its reals")
            self.dtype, _ = _real(text, text.all_ints(line))

    def values(self, box):
        """The box of the values wanted of cell box ``box``: its cells or its nodes."""
        lo, hi = box
        flat = hi < lo
        return lo, np.where(flat, lo, hi + int(self.nodal))

    def read(self):
        """Per box its ``(num_comp, values)``, x fastest."""
        files, out = {}, []
        for b, (name, offset) in enumerate(self.fabs):
            path = self.dir / name
            if path not in files:
                try:
                    files[path] = np.fromfile(path, dtype=np.uint8)
                except (OSError, ValueError):
                    _fail(f"cannot open '{path}'")
            data = files[path]
            where = f"box {b} of '{self.name}' "
            if offset > len(data):
                _fail(f"{where}is past the end of '{path}'")
            want = self.values(self.boxes[b])
            dtype, box = self.dtype, want
            if self.version == 1:
                head = data[offset : offset + 4096].tobytes()
                eol = head.find(b"\n")
                if not head.startswith(b"FAB ((") or eol < 0:
                    _fail(f"{where}has no FAB header AMReX still writes")
                line = _Lines(path, b"")
                ints = line.all_ints(head[4:eol].decode("latin-1"))
                dtype, at = _real(line, ints)
                if len(ints) != at + 3 * self.dim + 1:
                    _fail(f"{where}has a damaged FAB header")
                box, nodal = _box(line, ints[at:-1], self.dim)
                if nodal != self.nodal or ints[-1] != self.num_comp:
                    _fail(f"{where}does not agree with its FAB header")
                box = self.values(box)
                offset += eol + 1
            else:
                box = (want[0] - self.grow, want[1] + self.grow)
            if np.any(box[0] > want[0]) or np.any(box[1] < want[1]):
                _fail(f"{where}is not covered by its FAB")
            shape = [int(n) for n in box[1] - box[0] + 1]
            count = math.prod(shape) * self.num_comp
            if count * dtype.itemsize > len(data) - offset:
                _fail(f"'{path}' ends before the values of {where}")
            raw = data[offset : offset + count * dtype.itemsize].view(dtype)
            raw = raw.reshape(self.num_comp, *shape[::-1])
            cut = tuple(
                slice(int(want[0][a] - box[0][a]), int(want[1][a] - box[0][a] + 1))
                for a in (2, 1, 0)
            )
            native = dtype.newbyteorder("=")
            out.append(
                raw[(slice(None),) + cut].reshape(self.num_comp, -1).astype(native)
            )
        return out


def _arrays(names, dim):
    """``{name: components}`` of the variables: vectors where the names say so."""
    out, at = {}, 0
    while at < len(names):
        name, comps = names[at], [at]
        if name.startswith(VECTOR) and name.endswith("_x"):
            stem = name[:-1]
            n = 1
            while n < 3 and names[at + n : at + n + 1] == [stem + "xyz"[n]]:
                n += 1
            if n >= max(dim, 2) and len(stem) > len(VECTOR) + 1:
                name, comps = stem[len(VECTOR) : -1], list(range(at, at + n))
        at += len(comps)
        if name in out:
            warn(f"amrex: the variable '{name}' is there twice; the first is read")
        else:
            out[name] = comps
    return out


class _Header:
    """A plotfile's ``Header``."""

    def __init__(self, path):
        path = pathlib.Path(path)
        self.dir = path if path.is_dir() else path.parent
        name = path / "Header" if path.is_dir() else path
        text = _Lines(name)
        if "-V1.1" not in text.next("its version"):
            _fail(f"'{name}' is not the header of a plotfile")
        self.names = self._names(text)
        self.dim = dim = text.count("dimension", 3)
        if dim == 0:
            text.fail("0 is no dimension")
        self.time = text.doubles("time", 1)[0]
        levels = text.count("finest level", 1000) + 1
        prob_lo = np.array(text.doubles("least corner", dim)[:dim])
        text.doubles("greatest corner", dim)
        text.next("refinement ratios")
        domain_lo = np.array(text.ints("domains", 3 * dim * levels)[:dim])
        text.next("steps")
        self.spacing = []
        for _ in range(levels):
            spacing = np.ones(3)
            spacing[:dim] = text.doubles("cell sizes", dim)[:dim]
            if np.any(spacing <= 0):
                text.fail("a cell size is not positive")
            self.spacing.append(spacing)
        if text.count("coordinate system", 2) != 0:
            warn(
                f"amrex: '{name}' is in curvilinear coordinates; they are read as they "
                "are, (r, z) or (r, theta) as x and y"
            )
        text.next("boundary width")
        first_low = np.zeros(dim)
        self.num_grids, self.paths = [], []
        for lv in range(levels):
            line = text.next("level").split()
            if (
                len(line) < 2
                or not all(map(_INT.fullmatch, line[:2]))
                or int(line[0]) != lv
                or not 0 <= int(line[1]) <= text.left() // dim
            ):
                text.fail(f"expected level {lv} and its number of boxes")
            text.next("step")
            self.num_grids.append(int(line[1]))
            for g in range(self.num_grids[lv]):
                for a in range(dim):
                    low = text.doubles("extent of a box", 2)[0]
                    if lv == 0 and g == 0:
                        first_low[a] = low
            self.paths.append(self.dir / text.next("path of a multifab"))

        self.cells = self.multifabs(self.names, self.paths, False)
        # Codes that do not start at index 0 count from prob_lo or from the domain's
        # first index: the extent the header gives of the first box tells which.
        self.origin = np.zeros(3)
        self.origin[:dim] = prob_lo - domain_lo * self.spacing[0][:dim]
        if self.cells[0].boxes:
            step = self.cells[0].boxes[0][0][:dim] * self.spacing[0][:dim]
            zero = np.abs(first_low - (prob_lo + step)) < np.abs(
                first_low - (self.origin[:dim] + step)
            )
            self.origin[:dim] = np.where(zero, prob_lo, self.origin[:dim])

        # The nodal multifabs AMR-Wind adds: sets of names, and a path per level.
        self.nodes = []
        while text.left() and not text.lines[text.at].split():
            text.at += 1
        if text.left():
            for _ in range(text.count("number of nodal multifabs", text.left())):
                names = self._names(text)
                paths = [
                    self.dir / text.next("path of a multifab") for _ in range(levels)
                ]
                self.nodes.append((names, paths))

    @staticmethod
    def _names(text):
        n = text.count("number of variables", text.left())
        return [text.next("name of a variable") for _ in range(n)]

    def multifabs(self, names, paths, nodal):
        out = []
        for lv, path in enumerate(paths):
            fab = _MultiFab(path, self.dim)
            if len(fab.boxes) != self.num_grids[lv] or fab.num_comp != len(names):
                _fail(
                    f"'{fab.name}' does not have the boxes and variables the Header says"
                )
            if fab.boxes and fab.nodal != nodal:
                _fail(
                    f"'{fab.name}' has values of "
                    f"{'cells, not nodes' if nodal else 'nodes, not cells'}"
                )
            out.append(fab)
        return out


def _read_arrays(multifabs, names, dim, wants):
    """``{name: [values per level]}`` of the arrays asked for."""
    arrays = {n: c for n, c in _arrays(names, dim).items() if wants(n)}
    out = {name: [] for name in arrays}
    for multi in multifabs if arrays else ():
        fabs = multi.read()
        wide = np.result_type(*fabs) if fabs else np.float64
        for name, comps in arrays.items():
            parts = [fab[comps].T for fab in fabs] or [np.zeros((0, len(comps)))]
            values = np.concatenate(parts).astype(wide)
            out[name].append(values if len(comps) > 1 else values[:, 0])
    return out


def read(filename, points_only=False, arrays=None, time_step=0):
    if time_step not in (0, -1):
        raise ReadError(
            f"meshio++: time step {time_step} out of range (the file has 1)"
        )
    header = _Header(filename)
    dim = header.dim
    levels = [
        (fab.boxes, spacing) for fab, spacing in zip(header.cells, header.spacing)
    ]
    for fab in header.cells:
        # The files must be as long as the boxes say, whatever is read of them.
        cells = sum(math.prod(max(int(n), 1) for n in box_cells(b)) for b in fab.boxes)
        files = [fab.dir / name for name in {name for name, _ in fab.fabs}]
        size = sum(f.stat().st_size for f in files if f.is_file())
        if cells > (size / (4 * fab.num_comp) if fab.num_comp else 2**31 - 1):
            _fail(f"the files of '{fab.name}' are missing or too short")
    points, blocks, blanked, _ = build(header.origin, levels)
    cell_type = {1: "line", 2: "quad", 3: "hexahedron"}[dim]
    cells = [
        CellBlock(cell_type, c if len(c) else np.zeros((0, 2**dim), np.int64))
        for _, c in blocks
    ]

    def wants(name):
        return not points_only and (arrays is None or name in arrays)

    cell_data = _read_arrays(header.cells, header.names, dim, wants)
    if wants(AMR_LEVEL):
        cell_data[AMR_LEVEL] = [
            np.full(len(c.data), lv, dtype=np.int64) for lv, c in enumerate(cells)
        ]
    if wants(AMR_BLANKED):
        cell_data[AMR_BLANKED] = blanked
    point_data = {}
    for names, paths in () if points_only or arrays == [] else header.nodes:
        nodal = header.multifabs(names, paths, True)
        for fab, cell_fab in zip(nodal, header.cells):
            if any(
                np.any(a[0] != b[0]) or np.any(a[1] != b[1])
                for a, b in zip(fab.boxes, cell_fab.boxes)
            ):
                _fail(f"'{fab.name}' has other boxes than the cells")
        for name, values in _read_arrays(nodal, names, dim, wants).items():
            point_data[name] = np.concatenate(values)
    field_data = {TIME: np.array([header.time])} if wants(TIME) else {}
    return Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
    )


# --------------------------------------------------------------------- writing


def _text(value):
    return f"{float(value):.17g}"


def _tuple(values):
    return "(" + ",".join(str(int(v)) for v in values) + ")"


def _box_text(box, dim, nodal):
    kind = int(nodal)
    lo, hi = box
    return f"({_tuple(lo[:dim])} {_tuple(hi[:dim] + kind)} {_tuple([kind] * dim)})"


def _output_names(arrays, dim):
    """The variables ``{name: rows}`` become; a vector gets the names VTK's reader joins
    again."""
    out = []
    for name, values in arrays.items():
        if not name or "\n" in name or "\r" in name:
            raise WriteError("meshio++: amrex: a variable needs a name of one line")
        if " " in name or "\t" in name:
            warn(
                "amrex: VTK and ParaView cannot open a plotfile with a blank in a name: "
                f"'{name}'"
            )
        n = values.shape[1]
        if n == 1:
            out.append(name)
        elif max(dim, 2) <= n <= 3:
            out += [f"{VECTOR}{name}_{axis}" for axis in "xyz"[:n]]
        else:
            out += [f"{name}_{c}" for c in range(n)]
    return out


def _rows(values, name, rows):
    values = np.asarray(values)
    if values.ndim == 0 or len(values) != rows:
        raise WriteError(f"meshio++: amrex: '{name}' does not have one row per value")
    return values.reshape(rows, -1 if rows else math.prod(values.shape[1:]))


def _write_multifab(directory, name, boxes, dim, nodal, arrays):
    """``<directory>/<name>_{H,D_00000}`` of ``boxes``; ``arrays`` are the level's."""
    file = f"{name}_D_00000"
    num_comp = sum(a.shape[1] for a in arrays)
    head = [
        "1",
        "1",
        str(num_comp),
        "0",
        f"({len(boxes)} 0",
        *(_box_text(box, dim, nodal) for box in boxes),
        ")",
        str(len(boxes)),
    ]
    least, most, offset, row = [], [], 0, 0
    with open(directory / file, "wb") as f:
        for box in boxes:
            head.append(f"FabOnDisk: {file} {offset}")
            fab = (
                "FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))"
                f"{_box_text(box, dim, nodal)} {num_comp}\n"
            ).encode()
            cells = box_cells(box)
            n = math.prod(
                int(c) for c in (cells + 1 if nodal else np.maximum(cells, 1))
            )
            f.write(fab)
            offset += len(fab) + 8 * n * num_comp
            lows, highs = "", ""
            for values in arrays:
                part = values[row : row + n].astype("<f8")
                f.write(part.T.tobytes())
                for column in part.T:
                    # AMReX reads them back as numbers, which "nan" is not.
                    finite = column[np.isfinite(column)]
                    lows += (_text(finite.min()) if finite.size else "0") + ","
                    highs += (_text(finite.max()) if finite.size else "0") + ","
            least.append(lows)
            most.append(highs)
            row += n
    size = f"{len(boxes)},{num_comp}"
    lines = [*head, "", size, *least, "", size, *most, "", ""]
    _write_file(directory / f"{name}_H", lines)


def _write_file(path, lines):
    path.write_bytes("\n".join(lines).encode("utf-8"))


def write(filename, mesh):
    origin, levels, first_node = recover(mesh, True, "meshio++: amrex", "")
    dim = 2 if mesh.cells[0].type == "quad" else 3

    # Level 0 starts at index 0 of the corner of its boxes, which are the domain.
    size = np.max([hi + 1 for _, hi in levels[0][0]], axis=0)[:dim]
    ratios, scale = [], [1]
    for lv in range(1, len(levels)):
        ratio = np.rint(levels[lv - 1][1][:dim] / levels[lv][1][:dim]).astype(np.int64)
        if np.any(ratio != ratio[0]):
            raise WriteError(
                f"meshio++: amrex: level {lv} does not refine every axis by the same "
                "number"
            )
        ratios.append(int(ratio[0]))
        scale.append(scale[-1] * ratios[-1])
        for lo, hi in levels[lv][0]:
            if np.any(lo[:dim] < 0) or np.any(hi[:dim] >= size * scale[lv]):
                raise WriteError(f"meshio++: amrex: level {lv} reaches out of level 0")
    if dim == 2 and origin[2] != 0.0:
        warn(
            f"amrex: a 2-D plotfile has no z; the plane's {_text(origin[2])} is dropped"
        )

    cell_arrays = []  # per level
    for b, block in enumerate(mesh.cells):
        cell_arrays.append(
            {
                name: _rows(values[b], name, len(block.data))
                for name, values in sorted(mesh.cell_data.items())
                if name not in (AMR_LEVEL, AMR_BLANKED)
            }
        )
    for name, values in cell_arrays[0].items():
        if any(level[name].shape[1] != values.shape[1] for level in cell_arrays):
            raise WriteError(
                f"meshio++: amrex: '{name}' does not have as many components on every "
                "level"
            )
    point_arrays = {
        name: _rows(values, name, len(mesh.points))
        for name, values in sorted(mesh.point_data.items())
    }
    time = 0.0
    for name in sorted(mesh.field_data):
        values = np.asarray(mesh.field_data[name])
        if name == TIME and values.size:
            time = float(values.ravel()[0])
        else:
            warn(f"amrex: a plotfile has no field data; '{name}' is dropped")
    if mesh.regions:
        warn(f"amrex: a plotfile has no regions; {len(mesh.regions)} dropped")

    names = _output_names(cell_arrays[0], dim)
    node_names = _output_names(point_arrays, dim)

    def row(values):
        return "".join(f"{_text(v)} " for v in values[:dim])

    head = ["HyperCLaw-V1.1", str(len(names)), *names, str(dim), _text(time)]
    head += [str(len(levels) - 1), row(origin)]
    head.append(row(origin[:dim] + size * levels[0][1][:dim]))
    head.append("".join(f"{r} " for r in ratios))
    head.append(
        "".join(
            _box_text((np.zeros(dim, np.int64), size * factor - 1), dim, False) + " "
            for factor in scale
        )
    )
    head.append("0 " * len(levels))
    head += [row(spacing) for _, spacing in levels]
    head += ["0", "0"]
    for lv, (boxes, spacing) in enumerate(levels):
        head += [f"{lv} {len(boxes)} {_text(time)}", "0"]
        for lo, hi in boxes:
            for a in range(dim):
                low = origin[a] + lo[a] * spacing[a]
                high = origin[a] + (hi[a] + 1) * spacing[a]
                head.append(f"{_text(low)} {_text(high)}")
        head.append(f"Level_{lv}/Cell")
    if point_arrays:
        head += ["1", str(len(node_names)), *node_names]
        head += [f"Level_{lv}/Node" for lv in range(len(levels))]

    root = pathlib.Path(filename)
    for lv, (boxes, _) in enumerate(levels):
        directory = root / f"Level_{lv}"
        directory.mkdir(parents=True, exist_ok=True)
        _write_multifab(
            directory, "Cell", boxes, dim, False, list(cell_arrays[lv].values())
        )
        if point_arrays:
            part = slice(first_node[lv], first_node[lv + 1])
            _write_multifab(
                directory,
                "Node",
                boxes,
                dim,
                True,
                [values[part] for values in point_arrays.values()],
            )
    # Last, so that a plotfile with a Header is a whole one.
    _write_file(root / "Header", head + [""])
