"""
I/O for the PLY format, cf.
<https://en.wikipedia.org/wiki/PLY_(file_format)>.
<https://web.archive.org/web/20161221115231/http://www.cs.virginia.edu/~gfx/Courses/2001/Advanced.spring.01/plylib/Ply.txt>.
"""

import sys

import numpy as np

from .. import _provenance
from .._common import shallow_copy, warn
from .._exceptions import ReadError, WriteError
from .._files import open_file
from .._mesh import CellBlock, Mesh
from .._read_limits import check_count

# Reference dtypes
ply_to_numpy_dtype = {
    # [u]char is often used as [u]int, e.g., from Wikipedia:
    # > The word 'list' indicates that the data is a list of values, the first of which
    # > is the number of entries in the list (represented as a 'uchar' in this case).
    "char": np.int8,
    "uchar": np.uint8,
    "short": np.int16,
    "ushort": np.uint16,
    "int": np.int32,
    "int8": np.int8,
    "int32": np.int32,
    "int64": np.int64,
    "uint": np.uint32,
    "uint8": np.uint8,
    "uint16": np.uint16,
    "uint32": np.uint32,
    "uint64": np.uint64,
    "float": np.float32,
    "float32": np.float32,
    "float64": np.float64,
    "double": np.float64,
}
numpy_to_ply_dtype = {np.dtype(v): k for k, v in ply_to_numpy_dtype.items()}


def cell_type_from_count(count):
    if count == 1:
        return "vertex"
    elif count == 2:
        return "line"
    elif count == 3:
        return "triangle"
    elif count == 4:
        return "quad"

    return "polygon"


def read(filename):
    with open_file(filename, "rb") as f:
        mesh = read_buffer(f)
    return mesh


def _next_line(f):
    # fast forward to the next significant line
    while True:
        line = f.readline()
        if not line:
            raise ReadError("PLY: the file ends inside its header")
        line = line.decode(errors="replace").strip()
        if line and line[:7] != "comment":
            return line


def read_buffer(f):
    # assert that the first line reads `ply`
    line = f.readline().decode(errors="replace").strip()
    if line != "ply":
        raise ReadError("Expected ply")

    line = _next_line(f)
    endianness = None
    if line == "format ascii 1.0":
        is_binary = False
    elif line == "format binary_big_endian 1.0":
        is_binary = True
        endianness = ">"
    else:
        if line != "format binary_little_endian 1.0":
            raise ReadError()
        is_binary = True
        endianness = "<"

    elements = _read_header(f)
    rest = _Binary(f, endianness) if is_binary else _Ascii(f)
    verts = np.empty((0, 3))
    point_data, blocks, cell_data = {}, [], {}
    seen = set()
    for name, count, props in elements:
        if name == "vertex":
            verts, point_data = _read_vertices(rest, count, props)
        elif name == "face":
            if "vertex" not in seen:
                raise ReadError("PLY: the faces come before the vertices")
            blocks, cell_data = _read_faces(rest, count, props)
            break  # nothing is read after the faces
        else:
            if count:
                warn(f"PLY: skipping the {count} row(s) of the element '{name}'")
            rest.skip(count, props)
        seen.add(name)
    return Mesh(verts, blocks, point_data=point_data, cell_data=cell_data)


def _read_header(f):
    """The elements in file order, ``(name, count, properties)``; a property is
    ``(name, dtype, count dtype)``, with no count dtype when it is a scalar."""
    elements = []

    def dtype_of(name):
        try:
            return np.dtype(ply_to_numpy_dtype[name])
        except KeyError:
            raise ReadError(f"PLY: unknown property type '{name}'") from None

    while True:
        line = _next_line(f)
        words = line.split()
        if line == "end_header":
            return elements
        if words[0] == "obj_info":
            continue
        try:
            if words[0] == "element":
                count = int(words[2])
                if count < 0:
                    raise ReadError(f"Expected positive num_cells (got `{count}`.")
                check_count(count, f, "rows")
                elements.append((words[1], count, []))
                continue
            if words[0] == "property" and elements:
                if words[1] == "list":
                    if elements[-1][0] == "vertex":
                        raise ReadError(
                            "PLY: list-typed vertex properties are not supported"
                        )
                    prop = (words[4], dtype_of(words[3]), dtype_of(words[2]))
                    if prop[2].kind == "f":
                        raise ReadError("PLY: a list with a fractional count")
                else:
                    prop = (words[2], dtype_of(words[1]), None)
                elements[-1][2].append(prop)
                continue
        except (IndexError, ValueError):
            pass
        raise ReadError(f"PLY: unexpected header line `{line}`")


class _Ascii:
    """The rows of an ASCII body, one element per line."""

    def __init__(self, f):
        self._f = f
        self._row = []

    def skip(self, count, props):
        for _ in range(count):
            if not self._f.readline():
                break

    def table(self, count, dtype):
        rows = [self._f.readline().split() for _ in range(count)]
        out = np.empty(count, dtype=dtype)
        try:
            for k, name in enumerate(dtype.names or ()):
                out[name] = np.array([row[k] for row in rows], dtype=dtype[name])
        except (IndexError, ValueError, OverflowError) as exc:
            raise ReadError(f"PLY: a malformed vertex row ({exc})") from None
        return out

    def next_row(self):
        self._row = self._f.readline().split()

    def values(self, count, dtype):
        words, self._row = self._row[:count], self._row[count:]
        if len(words) != count:
            raise ReadError("PLY: a face row ends early")
        try:
            return np.array(words, dtype=dtype)
        except (ValueError, OverflowError) as exc:
            raise ReadError(f"PLY: a malformed face row ({exc})") from None


class _Binary:
    """The bytes of a binary body."""

    def __init__(self, f, endianness):
        # A copy, so that the arrays viewing it are writable.
        self.buffer = memoryview(bytearray(f.read()))
        self.at = 0
        self.endianness = endianness

    def skip(self, count, props):
        for _ in range(count):
            for _, dtype, count_dtype in props:
                n = 1 if count_dtype is None else int(self.values(1, count_dtype)[0])
                if n < 0:
                    raise ReadError("PLY: a negative list length")
                self.at += n * dtype.itemsize

    def table(self, count, dtype):
        fields = [(k, dtype[k].newbyteorder(self.endianness)) for k in dtype.names]
        return self.values(count, np.dtype(fields))

    def next_row(self):
        pass

    def values(self, count, dtype):
        end = self.at + count * dtype.itemsize
        if end > len(self.buffer):
            raise ReadError("PLY binary truncated")
        out = np.frombuffer(
            self.buffer[self.at : end], dtype=dtype.newbyteorder(self.endianness)
        )
        self.at = end
        return out


def _read_vertices(rest, count, props):
    """The points, from the columns x, y and z the file has, and the other
    columns as point data."""
    if not props:
        return np.empty((count, 0)), {}
    table = rest.table(count, np.dtype([(name, dtype) for name, dtype, _ in props]))
    coords = [table[name] for name in "xyz" if name in table.dtype.names]
    verts = np.column_stack(coords) if coords else np.empty((count, 0))
    data = {name: table[name] for name, *_ in props if name not in ("x", "y", "z")}
    return verts, data


def _read_faces(rest, count, props):
    """The cell blocks, one per run of faces of one size, and their cell data: the
    scalar properties, and the lists that are as long on every face."""
    lists = [k for k, prop in enumerate(props) if prop[2] is not None]
    if not lists:
        if count:
            raise ReadError("PLY: face element without vertex index list")
        return [], {}
    # The connectivity: the list of the usual name, or the first.
    usual = [k for k in lists if props[k][0] in ("vertex_indices", "vertex_index")]
    index_list = (usual or lists)[0]

    if len(props) == 1 and isinstance(rest, _Binary):
        _, dtype, count_dtype = props[0]
        return (
            _read_binary_list(
                rest.buffer[rest.at :],
                count_dtype.newbyteorder(rest.endianness),
                dtype.newbyteorder(rest.endianness),
                count,
                rest.endianness,
            )[1],
            {},
        )

    faces = []
    columns = [[] for _ in props]
    for _ in range(count):
        rest.next_row()
        for k, (_, dtype, count_dtype) in enumerate(props):
            n = 1 if count_dtype is None else int(rest.values(1, count_dtype)[0])
            if n < 0:
                raise ReadError("PLY: a negative list length")
            (faces if k == index_list else columns[k]).append(rest.values(n, dtype))

    sizes = np.array([len(face) for face in faces], dtype=np.int64)
    bounds = [0, *(np.flatnonzero(np.diff(sizes)) + 1), count] if count else []
    runs = list(zip(bounds[:-1], bounds[1:]))
    blocks = [
        CellBlock(cell_type_from_count(len(faces[a])), np.array(faces[a:b]))
        for a, b in runs
    ]
    cell_data = {}
    for k, (name, _, count_dtype) in enumerate(props):
        if k == index_list or not runs:
            continue
        widths = {len(value) for value in columns[k]}
        if widths == {0} or len(widths) > 1:
            warn(f"PLY: the list '{name}' is not of one length on every face; not read")
            continue
        column = np.array(columns[k])
        if count_dtype is None:
            column = column[:, 0]
        cell_data[name] = [column[a:b] for a, b in runs]
    return blocks, cell_data


def _read_binary_list(buffer, count_dtype, data_dtype, num_cells, endianness):
    """Parse a ply ragged list into a :class:`CellBlock` for each change in row
    length. The only way to know how many bytes the list takes up is to parse
    it. Hence this function also returns the number of bytes consumed.
    """
    count_dtype, data_dtype = np.dtype(count_dtype), np.dtype(data_dtype)
    count_itemsize = count_dtype.itemsize
    data_itemsize = data_dtype.itemsize
    byteorder = "little" if endianness == "<" else "big"

    # Firstly, walk the buffer to extract all start and end ids (in bytes) of
    # each row into `byte_starts_ends`. Using `np.fromiter(generator)` is
    # 2-3x faster than list comprehension or manually populating an array with
    # a for loop. This is still very much the bottleneck - might be worth
    # ctype-ing in future?
    def parse_ragged(start, num_cells):
        at = start
        yield at
        for _ in range(num_cells):
            count = int.from_bytes(buffer[at : at + count_itemsize], byteorder)
            at += count * data_itemsize + count_itemsize
            yield at

    # Row `i` is given by `buffer[byte_starts_ends[i]: byte_starts_ends[i+1]]`.
    check_count(num_cells, len(buffer), "cells")
    byte_starts_ends = np.fromiter(parse_ragged(0, num_cells), np.intp, num_cells + 1)

    # Next, find where the row length changes and list the (start, end) row ids
    # of each homogeneous block into `block_bounds`.
    row_lengths = np.diff(byte_starts_ends)
    count_changed_ids = np.nonzero(np.diff(row_lengths))[0] + 1

    block_bounds = []
    start = 0
    for end in count_changed_ids:
        block_bounds.append((start, end))
        start = end
    block_bounds.append((start, len(byte_starts_ends) - 1))

    # Finally, parse each homogeneous block. Constructing an appropriate
    # `block_dtype` to include the initial counts in each row avoids any
    # wasteful copy operations.
    blocks = []
    for start, end in block_bounds:
        if start == end:
            # This should only happen if the element was empty to begin with.
            continue
        block_buffer = buffer[byte_starts_ends[start] : byte_starts_ends[end]]
        cells_per_row = (row_lengths[start] - count_itemsize) // data_itemsize
        block_dtype = np.dtype(
            [("count", count_dtype), ("data", data_dtype * cells_per_row)]
        )
        cells = np.frombuffer(block_buffer, dtype=block_dtype)["data"]

        cell_type = cell_type_from_count(cells.shape[1])

        blocks.append(CellBlock(cell_type, cells))

    return byte_starts_ends[-1], blocks


def write(filename, mesh: Mesh, binary: bool = True, skin: bool = True):  # noqa: C901
    from .._skin import _extract_skin_py, _has_skinnable_cells, _is_volume_type

    if skin and _has_skinnable_cells(mesh):
        dropped = sum(1 for block in mesh.cells if not _is_volume_type(block.type))
        if dropped > 0:
            warn(
                "PLY: writing the extracted skin of the volume cells; "
                f"{dropped} pre-existing non-volume cell block(s) dropped "
                "(pass skin=False for the legacy behavior)."
            )
            _provenance.note(
                "cells-dropped",
                f"{dropped} non-volume cell block(s) dropped in favour of the "
                "extracted skin of the volume cells",
            )
        mesh = _extract_skin_py(mesh, linearize=True)

    with open_file(filename, "wb") as fh:
        fh.write(b"ply\n")

        if binary:
            fh.write(f"format binary_{sys.byteorder}_endian 1.0\n".encode())
        else:
            fh.write(b"format ascii 1.0\n")

        fh.write(
            _provenance.render_lines(_provenance.SlotTier.BLOCK, "comment ").encode()
        )

        # counts
        fh.write(f"element vertex {mesh.points.shape[0]:d}\n".encode())
        #
        dim_names = ["x", "y", "z"]
        # From <https://en.wikipedia.org/wiki/PLY_(file_format)>:
        #
        # > The type can be specified with one of char uchar short ushort int uint float
        # > double, or one of int8 uint8 int16 uint16 int32 uint32 float32 float64.
        #
        # We're adding [u]int64 here.
        type_name_table = {
            np.dtype(np.int8): "int8",
            np.dtype(np.int16): "int16",
            np.dtype(np.int32): "int32",
            np.dtype(np.int64): "int64",
            np.dtype(np.uint8): "uint8",
            np.dtype(np.uint16): "uint16",
            np.dtype(np.uint32): "uint32",
            np.dtype(np.uint64): "uint64",
            np.dtype(np.float32): "float",
            np.dtype(np.float64): "double",
        }
        for k in range(mesh.points.shape[1]):
            type_name = type_name_table[mesh.points.dtype]
            fh.write(f"property {type_name} {dim_names[k]}\n".encode())

        pd = []
        for key, value in mesh.point_data.items():
            if len(value.shape) > 1:
                warn(
                    "PLY writer doesn't support multidimensional point data yet. "
                    f"Skipping {key}."
                )
                continue
            type_name = type_name_table[value.dtype]
            fh.write(f"property {type_name} {key}\n".encode())
            pd.append(value)

        num_cells = 0
        legal_cell_types = ["vertex", "line", "triangle", "quad", "polygon"]
        for cell_block in mesh.cells:
            if cell_block.type in legal_cell_types:
                num_cells += cell_block.data.shape[0]

        if num_cells > 0:
            fh.write(f"element face {num_cells:d}\n".encode())

            # possibly cast down to int32
            has_cast = False
            mesh = shallow_copy(mesh)
            for k, cell_block in enumerate(mesh.cells):
                if cell_block.data.dtype == np.int64:
                    if (
                        cell_block.data.size
                        and cell_block.data.max() > np.iinfo(np.int32).max
                    ):
                        raise WriteError(
                            "PLY: a point index exceeds the int32 range of the "
                            "vertex_indices list"
                        )
                    has_cast = True
                    mesh.cells[k] = CellBlock(
                        cell_block.type, cell_block.data.astype(np.int32)
                    )

            if has_cast:
                warn("PLY doesn't support 64-bit integers. Casting down to 32-bit.")
                _provenance.note(
                    "dtype",
                    "connectivity cast from int64 to int32 -- PLY has no 64-bit "
                    "integer type",
                )

            # assert that all cell dtypes are equal
            cell_dtype = None
            for cell_block in mesh.cells:
                if cell_dtype is None:
                    cell_dtype = cell_block.data.dtype
                if cell_block.data.dtype != cell_dtype:
                    raise WriteError()

            if cell_dtype is not None:
                ply_type = numpy_to_ply_dtype[cell_dtype]
                fh.write(f"property list uint8 {ply_type} vertex_indices\n".encode())

        # TODO other cell data
        fh.write(b"end_header\n")

        if binary:
            # points and point_data
            out = np.rec.fromarrays([coord for coord in mesh.points.T] + pd)
            fh.write(out.tobytes())

            # cells
            for cell_block in mesh.cells:
                if cell_block.type not in legal_cell_types:
                    warn(
                        f'cell_type "{cell_block.type}" is not supported by PLY format '
                        "- skipping"
                    )
                    continue
                # prepend with count
                d = cell_block.data
                out = np.rec.fromarrays(
                    [np.broadcast_to(np.uint8(d.shape[1]), d.shape[0]), *d.T]
                )
                fh.write(out.tobytes())
        else:
            # vertices
            # np.savetxt(fh, mesh.points, "%r")  # slower
            # out = np.column_stack([mesh.points] + list(mesh.point_data.values()))
            out = np.rec.fromarrays([coord for coord in mesh.points.T] + pd)
            fmt = " ".join(["{}"] * len(out[0]))
            out = "\n".join([fmt.format(*row) for row in out]) + "\n"
            fh.write(out.encode())

            # cells
            for cell_block in mesh.cells:
                if cell_block.type not in legal_cell_types:
                    warn(
                        f'cell_type "{cell_block.type}" is not supported by PLY format '
                        + "- skipping"
                    )
                    continue
                #                if cell_type not in cell_type_to_count.keys():
                #                    continue
                d = cell_block.data
                out = np.column_stack(
                    [np.full(d.shape[0], d.shape[1], dtype=d.dtype), d]
                )
                # savetxt is slower
                # np.savetxt(fh, out, "%d  %d %d %d")
                fmt = " ".join(["{}"] * out.shape[1])
                out = "\n".join([fmt.format(*row) for row in out]) + "\n"
                fh.write(out.encode())


# NOTE: format registration now lives in meshioplusplus/ply/__init__.py, which wraps the
# reader/writer above with the C++-backed fast paths.
