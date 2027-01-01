"""
I/O for VTU.
<https://vtk.org/Wiki/VTK_XML_Formats>
<https://vtk.org/wp-content/uploads/2015/04/file-formats.pdf>
"""

import base64
import io
import re
import sys
import warnings
import zlib

import numpy as np

from .. import _ghosts, _provenance
from .._common import flat_rows, raw_from_cell_data, shallow_copy, warn
from .._exceptions import CorruptionError, ReadError, WriteError
from .._mesh import CellBlock, Mesh
from .._read_limits import check_expansion, inflate, unxz, unzstd
from .._region_field_data import (
    FILE_INDEX_KEY,
    file_to_global_from,
    is_region_field_name,
    regions_from_field_arrays,
    regions_to_field_arrays,
)
from .._vtk_common import (
    HEX_ORDER_TYPES,
    FaceTable,
    hex_swap_stream,
    meshio_to_vtk_order,
    meshio_to_vtk_type,
    vtk_cells_from_data,
)


class _OptionalCodec:
    """A zlib-like ``compress``/``decompress`` pair backed by an optional module.

    lz4 and zstd are not in the standard library, so the pure-Python reference
    path can only handle them when the matching extra is installed. Failing here
    with a named, actionable error beats an ImportError from deep inside the
    parser -- and beats silently producing a different codec.

    Install with: ``pip install "meshioplusplus[codecs]"``.
    """

    def __init__(self, name: str, extra: str):
        self._name = name
        self._extra = extra

    def _missing(self):
        return ReadError(
            f"{self._name}-compressed VTK XML needs the '{self._extra}' package "
            f'(pip install "meshioplusplus[codecs]"), or a C++ core built with '
            f"-DMESHIOPLUSPLUS_WITH_{self._name.upper()}=ON"
        )

    def compress(self, data, *args, **kwargs):
        raise self._missing()

    def decompress(self, data, *args, **kwargs):
        raise self._missing()


class _Lz4Codec(_OptionalCodec):
    """LZ4 raw *block* format, matching ``vtkLZ4DataCompressor``."""

    def __init__(self):
        super().__init__("lz4", "lz4")

    def compress(self, data, *args, **kwargs):
        try:
            import lz4.block
        except ImportError:
            raise self._missing() from None
        return lz4.block.compress(data, mode="default", store_size=False)

    def decompress(self, data, uncompressed_size=None, **kwargs):
        try:
            import lz4.block
        except ImportError:
            raise self._missing() from None
        if uncompressed_size is None:
            raise ReadError("lz4 block decompression needs the decompressed size")
        return lz4.block.decompress(data, uncompressed_size=uncompressed_size)


class _ZstdCodec(_OptionalCodec):
    """Raw zstd frames, one per VTU block."""

    def __init__(self):
        super().__init__("zstd", "zstandard")

    def compress(self, data, *args, **kwargs):
        try:
            import zstandard
        except ImportError:
            raise self._missing() from None
        return zstandard.ZstdCompressor().compress(data)

    def decompress(self, data, uncompressed_size=None, **kwargs):
        try:
            return unzstd(data, "a VTK compressed block")
        except ImportError:
            raise self._missing() from None


_lz4 = _Lz4Codec()
_zstd = _ZstdCodec()

#: ``compression=`` keyword value -> the ``compressor=`` attribute it writes.
_COMPRESSION_TO_ATTR = {
    "zlib": "vtkZLibDataCompressor",
    "lzma": "vtkLZMADataCompressor",
    "lz4": "vtkLZ4DataCompressor",
    "zstd": "vtkZSTDDataCompressor",
}


class _SizeTolerantCodec:
    """Wraps a stdlib codec so it accepts (and ignores) ``uncompressed_size``.

    zlib and lzma record the decompressed size themselves; LZ4's raw block
    format does not. Passing the size unconditionally at the call site keeps
    that difference out of the reader loop.
    """

    def __init__(self, module, decompress):
        self._module = module
        self._decompress = decompress

    def compress(self, data, *args, **kwargs):
        return self._module.compress(data, *args, **kwargs)

    def decompress(self, data, uncompressed_size=None, **kwargs):
        return self._decompress(data)


def _compressor_for(name: str):
    """``compressor=`` attribute -> a zlib-like compress/decompress pair.

    Resolved lazily rather than as a module-level dict: ``lzma`` is imported on
    demand elsewhere in this file (it can be missing from a stripped CPython),
    so binding it at import time would break the module entirely.

    lz4 is a real VTK compressor; zstd is a meshio++ extension, since VTK ships
    no ZSTD compressor.
    """
    if name == "vtkZLibDataCompressor":
        return _SizeTolerantCodec(
            zlib, lambda d: inflate(d, what="a VTK compressed block")[0]
        )
    if name == "vtkLZ4DataCompressor":
        return _lz4
    if name == "vtkZSTDDataCompressor":
        return _zstd
    if name == "vtkLZMADataCompressor":
        import lzma

        return _SizeTolerantCodec(lzma, unxz)
    raise ReadError(f"Unknown VTK XML compressor '{name}'")


# Paraview 5.8.1's built-in Python doesn't have lzma.
try:
    import lzma
except ModuleNotFoundError:
    lzma = None


def _polyhedron_cells_from_data(
    offsets, faces, faceoffsets, cell_data_raw, face_starts=None
):
    # In general the number of faces will vary between cells, and the
    # number of nodes vary between faces for each cell. The information
    # will be stored as a List (one item per cell) of lists (one item
    # per face of the cell) of np-arrays of node indices.

    cells = {}
    cell_data = {}
    # Which bucket each cell (in file order) landed in, so cell_data can follow it.
    keys_per_cell = []

    # The data format for face-cells is:
    # num_faces_cell_0,
    #   num_nodes_face_0, node_ind_0, node_ind_1, ..
    #   num_nodes_face_1, node_ind_0, node_ind_1, ..
    #   ...
    # num_faces_cell_1,
    #   ...
    # See https://vtk.org/Wiki/VTK/Polyhedron_Support for more.

    # The faceoffsets describes the end of the face description for each
    # cell. Switch faceoffsets to give start points, not end points; a run that
    # does not open the stream passes its starts explicitly.
    if face_starts is None:
        face_starts = np.append([0], faceoffsets[:-1])

    # Double loop over cells then faces.
    # This will be slow, but seems necessary to cover all cases
    for cell_start in face_starts:
        num_faces_this_cell = faces[cell_start]
        faces_this_cell = []
        next_face = cell_start + 1
        for _ in range(num_faces_this_cell):
            num_nodes_this_face = faces[next_face]
            faces_this_cell.append(
                np.array(
                    faces[next_face + 1 : (next_face + num_nodes_this_face + 1)],
                    dtype=int,
                )
            )
            # Increase by number of nodes just read, plus the item giving
            # number of nodes per face
            next_face += num_nodes_this_face + 1

        # Done with this cell
        # Find number of nodes for this cell
        num_nodes_this_cell = np.unique(np.hstack([v for v in faces_this_cell])).size

        key = f"polyhedron{num_nodes_this_cell}"
        if key not in cells.keys():
            cells[key] = []
        cells[key].append(faces_this_cell)
        keys_per_cell.append(key)

    # The cells will be assigned to blocks according to their number of nodes.
    # This is potentially a reordering, compared to the ordering in faces.
    # Cell data must be reorganized accordingly.

    # One block of cell_data per bucket, in the buckets' own (first-seen) order and
    # gathering each bucket's cells from their FILE rows -- which are not contiguous
    # when the run mixes node counts. (This used to loop over np.unique of the row
    # sizes, an ascending order that only matched the buckets by coincidence.)
    keys = np.asarray(keys_per_cell)
    for key in cells:
        items = np.flatnonzero(keys == key)
        for name, d in cell_data_raw.items():
            if name not in cell_data:
                cell_data[name] = []
            cell_data[name].append(d[items])

    return cells, cell_data


def _organize_cells(point_offsets, cells, cell_data_raw):
    if len(point_offsets) != len(cells):
        raise ReadError("Inconsistent data!")

    out_cells = []

    # IMPLEMENTATION NOTE: The treatment of polyhedral cells is quite a bit different
    # from the other cells; moreover, there are some strong (?) assumptions on such
    # cells. The processing of such cells is therefore moved to a dedicated function for
    # the time being, while all other cell types are treated by the same function.
    # There are still similarities between processing of polyhedral and the rest, so it
    # may be possible to unify the implementations at a later stage.

    # Check if polyhedral cells are present.
    polyhedral_mesh = False
    for c in cells:
        if np.any(c["types"] == 42):  # vtk type 42 is polyhedral
            polyhedral_mesh = True
            break

    if len(cells) > 1:
        # Several <Piece>s: one stream, as the C++ reader builds it.
        cells, cell_data_raw = _merge_pieces(point_offsets, cells, cell_data_raw)
        point_offsets = [0]

    if polyhedral_mesh:
        types = cells[0]["types"].ravel()
        if np.all(types == 42):
            # Every cell is a polyhedron: the historical fast path, unchanged.
            cls, cell_data = _polyhedron_cells_from_data(
                cells[0]["offsets"],
                cells[0]["faces"],
                cells[0]["faceoffsets"],
                cell_data_raw[0],
            )
            for tp, c in cls.items():
                out_cells.append(CellBlock(tp, c))
        else:
            # MIXED. `faceoffsets` carries -1 for a cell that is not a
            # polyhedron, which is exactly how VTU expresses this -- an
            # OpenFOAM mesh always mixes hexahedra, polyhedra and boundary
            # faces. Before v9.19.0 this raised "Cannot handle combinations of
            # polyhedra with other cells"; the C++ reader handles it, and this
            # twin must agree or a no-core build (Windows CI) would refuse a
            # file every other build reads.
            offsets = cells[0]["offsets"].ravel()
            conn = cells[0]["connectivity"].ravel()
            faces = np.asarray(cells[0]["faces"]).ravel()
            faceoffsets = np.asarray(cells[0]["faceoffsets"]).ravel()
            cell_data = {}
            # Walk contiguous runs of same-"is it a polyhedron" so the output
            # block order follows the file's own cell order.
            is_poly = types == 42
            # Where each polyhedron's faces start: the previous one's end.
            face_ends = np.where(is_poly, faceoffsets, 0)
            face_starts = np.zeros(len(types), dtype=np.int64)
            last_end = 0
            for i in range(len(types)):
                if is_poly[i]:
                    face_starts[i] = last_end
                    last_end = face_ends[i]
            start = 0
            n = len(types)
            while start < n:
                end = start + 1
                while end < n and is_poly[end] == is_poly[start]:
                    end += 1
                sub_raw = {k: v[start:end] for k, v in cell_data_raw[0].items()}
                if is_poly[start]:
                    cls, cd = _polyhedron_cells_from_data(
                        offsets[start:end],
                        faces,
                        faceoffsets[start:end],
                        sub_raw,
                        face_starts[start:end],
                    )
                    for tp, c in cls.items():
                        out_cells.append(CellBlock(tp, c))
                else:
                    first_node = 0 if start == 0 else offsets[start - 1]
                    blocks, cd = vtk_cells_from_data(
                        conn[first_node : offsets[end - 1]],
                        offsets[start:end] - first_node,
                        types[start:end],
                        sub_raw,
                    )
                    for c in blocks:
                        # Node ids, not positions: nothing to shift.
                        out_cells.append(CellBlock(c.type, c.data))
                for k, v in cd.items():
                    cell_data.setdefault(k, []).extend(v)
                start = end

    else:
        cls, cell_data = vtk_cells_from_data(
            cells[0]["connectivity"].ravel(),
            cells[0]["offsets"].ravel(),
            cells[0]["types"].ravel(),
            cell_data_raw[0],
        )
        for c in cls:
            out_cells.append(CellBlock(c.type, c.data + point_offsets[0]))

    return out_cells, cell_data


def _shift_face_stream(faces, shift):
    """Add ``shift`` to every node id of a polyhedron face stream
    (``nf, n0, ids.., n1, ids.., ...`` per cell)."""
    faces = faces.copy()
    i = 0
    while i < len(faces):
        num_faces = int(faces[i])
        i += 1
        for _ in range(num_faces):
            n = int(faces[i])
            faces[i + 1 : i + 1 + n] += shift
            i += 1 + n
    return faces


def _merge_pieces(point_offsets, cells, cell_data_raw):
    """Concatenate the cells of several pieces into one piece's arrays, node ids
    shifted by each piece's first point. Cell data a piece lacks is dropped."""
    has_faces = any("faces" in c for c in cells)
    merged = {"connectivity": [], "offsets": [], "types": []}
    if has_faces:
        merged["faces"] = []
        merged["faceoffsets"] = []
    conn_base = 0
    face_base = 0
    for c, p0 in zip(cells, point_offsets):
        conn = np.asarray(c["connectivity"]).ravel().astype(np.int64)
        types = np.asarray(c["types"]).ravel()
        merged["connectivity"].append(conn + p0)
        merged["offsets"].append(
            np.asarray(c["offsets"]).ravel().astype(np.int64) + conn_base
        )
        merged["types"].append(types)
        conn_base += len(conn)
        if has_faces:
            faces = np.asarray(c.get("faces", np.empty(0))).ravel().astype(np.int64)
            fo = c.get("faceoffsets")
            fo = (
                np.full(len(types), -1, dtype=np.int64)
                if fo is None
                else np.asarray(fo).ravel().astype(np.int64)
            )
            merged["faces"].append(_shift_face_stream(faces, p0))
            merged["faceoffsets"].append(np.where(fo >= 0, fo + face_base, -1))
            face_base += len(faces)
    merged = {k: np.concatenate(v) for k, v in merged.items()}

    names = set(cell_data_raw[0]) if cell_data_raw else set()
    for cdr in cell_data_raw[1:]:
        names &= set(cdr)
    dropped = sorted(set().union(*cell_data_raw) - names) if cell_data_raw else []
    if dropped:
        warn(f"VTU: cell data {dropped} is missing from some pieces; dropped")
    data = {
        name: np.concatenate([np.asarray(cdr[name]) for cdr in cell_data_raw])
        for name in sorted(names)
    }
    return [merged], [data]


def get_grid(root, raw_appended=False):
    grid = None
    appended_data = None
    for c in root:
        if c.tag == "UnstructuredGrid":
            if grid is not None:
                raise ReadError("More than one UnstructuredGrid found.")
            grid = c
        else:
            if c.tag != "AppendedData":
                raise ReadError(f"Unknown main tag '{c.tag}'.")
            if appended_data is not None:
                raise ReadError("More than one AppendedData section found.")
            if raw_appended:
                # The payload was cut out as bytes before parsing.
                appended_data = ""
                continue
            if c.attrib["encoding"] != "base64":
                raise ReadError(
                    f"Unknown AppendedData encoding '{c.attrib['encoding']}'."
                )
            # Offsets count base64 characters only.
            appended_data = "".join(c.text.split())
            # The appended data always begins with a (meaningless) underscore.
            if not appended_data or appended_data[0] != "_":
                raise ReadError()
            appended_data = appended_data[1:]

    if grid is None:
        raise ReadError("No UnstructuredGrid found.")
    return grid, appended_data


class _RawSource:
    """Sequential reader over a raw ``<AppendedData>`` payload."""

    def __init__(self, buf, pos):
        if pos < 0 or pos > len(buf):
            raise ReadError("VTU: appended offset past the end of the data")
        self.buf = buf
        self.pos = pos

    def take(self, n):
        if self.pos + n > len(self.buf):
            raise ReadError("VTU: appended array runs past the end of the data")
        out = self.buf[self.pos : self.pos + n]
        self.pos += n
        return out


class _Base64Source:
    """Sequential reader over base64 text. A header and a body encoded apart
    (each padded, as VTK's appended writer does) and one stream that encodes
    both read the same: decoding stops at every padded group."""

    def __init__(self, text, pos):
        if pos < 0 or pos > len(text):
            raise ReadError("VTU: appended offset past the end of the data")
        self.text = text  # whitespace already removed (get_grid)
        self.pos = pos
        self.pending = b""

    def take(self, n):
        while len(self.pending) < n:
            need = -(-(n - len(self.pending)) // 3) * 4
            chunk = self.text[self.pos : self.pos + need]
            if len(chunk) < need or len(chunk) % 4:
                raise ReadError("VTU: base64 data ends early")
            pad = chunk.find("=")
            if pad >= 0:
                chunk = chunk[: (pad // 4 + 1) * 4]
            try:
                self.pending += base64.b64decode(chunk)
            except ValueError as exc:
                raise ReadError(f"VTU: invalid base64 data ({exc})")
            self.pos += len(chunk)
        out, self.pending = self.pending[:n], self.pending[n:]
        return out


def _load_root(filename):
    """The XML of a file, without the point and cell arrays of text and bits,
    which have no meshio++ dtype, and its raw appended data."""
    root, raw = _parse_root(filename)
    for tag in ("PointData", "CellData"):
        for section in root.findall(f"*/Piece/{tag}"):
            for array in section.findall("DataArray"):
                if array.get("type") in ("String", "Bit"):
                    warn(
                        f"VTK XML: skipping <{tag}> array '{array.get('Name')}' of "
                        f"type '{array.get('type')}' (only numeric arrays are read)"
                    )
                    section.remove(array)
    return root, raw


def _parse_root(filename):
    """Parse the XML; raw appended data is cut out first and returned as bytes
    (it is not XML text, and may hold any byte)."""
    from xml.etree import ElementTree as ET

    if hasattr(filename, "read"):
        raw = filename.read()
        if isinstance(raw, str):
            raw = raw.encode()
    else:
        with open(filename, "rb") as f:
            raw = f.read()

    tag = re.search(rb"<AppendedData\b[^>]*>", raw)
    is_raw = tag is not None and re.search(
        rb"""encoding\s*=\s*["']raw["']""", tag.group(0)
    )
    try:
        if not is_raw:
            return ET.fromstring(raw), None
        # The payload starts after the underscore that opens it and runs to
        # the closing tag; arrays are addressed by offset into it.
        start = tag.end()
        while start < len(raw) and raw[start : start + 1] in b" \t\r\n":
            start += 1
        if raw[start : start + 1] != b"_":
            raise ReadError("VTU: AppendedData does not start with '_'")
        start += 1
        stop = raw.rfind(b"</AppendedData>")
        if stop < start:
            raise ReadError("VTU: AppendedData is not closed")
        return ET.fromstring(raw[: tag.end()] + raw[stop:]), raw[start:stop]
    except (ET.ParseError, ValueError) as exc:
        raise ReadError(f"VTU: {exc}")


vtu_to_numpy_type = {
    "Float32": np.dtype(np.float32),
    "Float64": np.dtype(np.float64),
    "Int8": np.dtype(np.int8),
    "Int16": np.dtype(np.int16),
    "Int32": np.dtype(np.int32),
    "Int64": np.dtype(np.int64),
    "UInt8": np.dtype(np.uint8),
    "UInt16": np.dtype(np.uint16),
    "UInt32": np.dtype(np.uint32),
    "UInt64": np.dtype(np.uint64),
}
numpy_to_vtu_type = {v: k for k, v in vtu_to_numpy_type.items()}


class VtuReader:
    """Helper class for reading VTU files. Some properties are global to the file (e.g.,
    byte_order), and instead of passing around these parameters, make them properties of
    this class.
    """

    def __init__(self, filename):  # noqa: C901
        root, self.raw_appended = _load_root(filename)

        if root.tag != "VTKFile":
            raise ReadError(f"Expected tag 'VTKFile', found {root.tag}")
        if root.attrib["type"] != "UnstructuredGrid":
            tpe = root.attrib["type"]
            raise ReadError(f"Expected type UnstructuredGrid, found {tpe}")

        # 2.2 is the first version whose higher-order hexahedra are in the
        # order meshio++ holds (VTK 9.1); VTK writes 2.3 for them since 9.4.
        version = root.attrib.get("version", "0.1")
        parsed = re.fullmatch(r"(\d+)\.(\d+)", version)
        if parsed is None or int(parsed.group(1)) > 2:
            raise ReadError(f"Unknown VTU file version '{version}'.")
        file_version = (int(parsed.group(1)), int(parsed.group(2)))
        old_hex_order = file_version < (2, 2)

        # fix empty NumberOfComponents attributes as produced by Firedrake
        for da_tag in root.findall(".//DataArray[@NumberOfComponents='']"):
            da_tag.attrib.pop("NumberOfComponents")

        if "compressor" in root.attrib:
            assert root.attrib["compressor"] in [
                "vtkLZMADataCompressor",
                "vtkZLibDataCompressor",
                "vtkLZ4DataCompressor",
                "vtkZSTDDataCompressor",
            ]
            self.compression = root.attrib["compressor"]
        else:
            self.compression = None

        self.header_type = (
            root.attrib["header_type"] if "header_type" in root.attrib else "UInt32"
        )

        try:
            self.byte_order = root.attrib["byte_order"]
            if self.byte_order not in ["LittleEndian", "BigEndian"]:
                raise ReadError(f"Unknown byte order '{self.byte_order}'.")
        except KeyError:
            self.byte_order = None

        grid, self.appended_data = get_grid(root, self.raw_appended is not None)

        pieces = []
        field_data = {}

        def read_field_data(fd):
            # `type="String"` and friends have no numpy dtype here. Skipped with
            # a warning, as the C++ reader does, rather than failing a file whose
            # field data used to be ignored.
            for data_array in fd:
                if data_array.attrib.get("type") not in vtu_to_numpy_type:
                    warn(
                        f"VTU: skipping <FieldData> array "
                        f"'{data_array.attrib.get('Name')}' of type "
                        f"'{data_array.attrib.get('type')}' (only numeric "
                        "arrays are read)"
                    )
                    continue
                field_data[data_array.attrib["Name"]] = self.read_data(data_array)

        for c in grid:
            if c.tag == "Piece":
                pieces.append(c)
            elif c.tag == "FieldData":
                read_field_data(c)
            else:
                raise ReadError(f"Unknown grid subtag '{c.tag}'.")

        if not pieces:
            raise ReadError("No Piece found.")

        points = []
        cells = []
        point_data = []
        cell_data_raw = []

        for piece in pieces:
            piece_cells = {}
            piece_point_data = {}
            piece_cell_data_raw = {}
            point_data.append(piece_point_data)

            num_points = int(piece.attrib["NumberOfPoints"])
            num_cells = int(piece.attrib["NumberOfCells"])
            if num_points > 0 and piece.find("Points/DataArray") is None:
                raise ReadError("VTU: a Piece declares points but has no <Points>")

            for child in piece:
                if child.tag == "Points":
                    data_arrays = list(child)
                    if len(data_arrays) != 1:
                        raise ReadError()
                    data_array = data_arrays[0]

                    if data_array.tag != "DataArray":
                        raise ReadError()

                    pts = self.read_data(data_array)

                    num_components = int(data_array.attrib["NumberOfComponents"])
                    points.append(pts.reshape(num_points, num_components))

                elif child.tag == "Cells":
                    for data_array in child:
                        if data_array.tag != "DataArray":
                            raise ReadError()
                        piece_cells[data_array.attrib["Name"]] = self.read_data(
                            data_array
                        )

                    if len(piece_cells["offsets"]) != num_cells:
                        raise ReadError()
                    if len(piece_cells["types"]) != num_cells:
                        raise ReadError()

                    cells.append(piece_cells)
                    # Cell data belongs to a piece only when it has cells: a piece with
                    # points alone (NumberOfCells="0") adds nothing to either list.
                    cell_data_raw.append(piece_cell_data_raw)

                elif child.tag == "PointData":
                    for c in child:
                        if c.tag != "DataArray":
                            raise ReadError()
                        name = _marked_name(child, c, piece is pieces[0])
                        if name is None:
                            continue
                        try:
                            piece_point_data[name] = self.read_data(c)
                        except CorruptionError as e:
                            warn(e.args[0] + " Skipping.")

                elif child.tag == "CellData":
                    for c in child:
                        if c.tag != "DataArray":
                            raise ReadError()
                        name = _marked_name(child, c, piece is pieces[0])
                        if name is None:
                            continue
                        piece_cell_data_raw[name] = self.read_data(c)
                elif child.tag == "FieldData":
                    # VTK also accepts field data inside a piece; it is dataset
                    # metadata all the same, and overrides the grid's.
                    read_field_data(child)
                else:
                    raise ReadError(f"Unknown tag '{child.tag}'.")

        if len(cell_data_raw) != len(cells):
            raise ReadError()

        point_offsets = np.cumsum([0] + [pts.shape[0] for pts in points][:-1])

        # Now merge across pieces. No piece with <Points> means every one
        # declared NumberOfPoints="0" (checked above): a file of cells only,
        # such as the boundary groups GiD writes beside its main export (issue
        # #229), whose points are an empty (0, 3) array, as the core reads it.
        self.points = np.concatenate(points) if points else np.empty((0, 3))

        # A name some piece lacks is dropped, as the C++ reader does.
        names = set(point_data[0]).intersection(*point_data[1:])
        dropped = sorted(set().union(*point_data) - names)
        if dropped:
            warn(f"VTU: point data {dropped} is missing from some pieces; dropped")
        self.point_data = {
            key: np.concatenate([pd[key] for pd in point_data]) for key in sorted(names)
        } or None

        # A file older than VTK XML 2.2 lists the edges 10 and 11 of
        # higher-order hexahedra the other way round (``hex_swap_stream``).
        if old_hex_order:
            for raw, piece_cells in zip(cell_data_raw, cells):
                conn = np.array(piece_cells["connectivity"], dtype=np.int64).reshape(-1)
                hex_swap_stream(
                    conn,
                    np.asarray(piece_cells["offsets"]).reshape(-1),
                    piece_cells["types"],
                    raw.get("HigherOrderDegrees"),
                    "VTU",
                )
                piece_cells["connectivity"] = conn

        # VTK XML 2.3-2.5 four-array polyhedron layout (with signed shared-face
        # ids since 2.5). Refuse newer minor versions when polyhedra are present.
        for piece_cells in cells:
            types_arr = np.asarray(piece_cells["types"]).reshape(-1)
            has_poly = bool(np.any(types_arr == 42))
            if has_poly and file_version[0] == 2 and file_version[1] > 5:
                raise ReadError(
                    f"VTU: polyhedral file declares VTK XML version "
                    f"{file_version[0]}.{file_version[1]}, newer than 2.5 this reader knows"
                )
            has_four = any(
                k in piece_cells
                for k in (
                    "face_connectivity",
                    "face_offsets",
                    "polyhedron_to_faces",
                    "polyhedron_offsets",
                )
            )
            if has_four and "faces" not in piece_cells:
                f_conn = np.asarray(
                    piece_cells.get("face_connectivity", []), dtype=np.int64
                ).ravel()
                f_offs = np.asarray(
                    piece_cells.get("face_offsets", []), dtype=np.int64
                ).ravel()
                to_faces = np.asarray(
                    piece_cells.get("polyhedron_to_faces", []), dtype=np.int64
                ).ravel()
                p_offs = np.asarray(
                    piece_cells.get("polyhedron_offsets", []), dtype=np.int64
                ).ravel()
                # VTK's XML files give where each span ends and skip the first 0; a
                # leading 0 is accepted too (no face ends there).
                if f_offs.size == 0 or int(f_offs[0]) != 0:
                    f_offs = np.concatenate([[0], f_offs]).astype(np.int64)
                if p_offs.size == types_arr.size:
                    p_offs = np.concatenate([[0], p_offs]).astype(np.int64)
                n_faces = int(f_offs.size - 1)
                if np.any(np.diff(f_offs) < 0) or int(f_offs[-1]) > f_conn.size:
                    raise ReadError("VTU: 'face_offsets' entry out of range")
                if p_offs.size != types_arr.size + 1 or int(p_offs[0]) != 0:
                    raise ReadError(
                        "VTU: 'polyhedron_offsets' must have NumberOfCells entries"
                    )
                if np.any(p_offs[1:] < p_offs[:-1]) or int(p_offs[-1]) > to_faces.size:
                    raise ReadError("VTU: 'polyhedron_offsets' entry out of range")
                legacy_faces = []
                legacy_fo = np.full(types_arr.size, -1, dtype=np.int64)
                for c_idx in range(types_arr.size):
                    if int(types_arr[c_idx]) != 42:
                        continue
                    ps, pe = int(p_offs[c_idx]), int(p_offs[c_idx + 1])
                    legacy_faces.append(pe - ps)
                    for raw_f in to_faces[ps:pe]:
                        raw_f = int(raw_f)
                        rev = raw_f < 0
                        f_id = -(raw_f + 1) if rev else raw_f
                        if f_id < 0 or f_id >= n_faces:
                            raise ReadError(
                                f"VTU: polyhedron cell {c_idx} references out-of-range "
                                f"face id {raw_f} (piece has {n_faces} faces)"
                            )
                        fs, fe = int(f_offs[f_id]), int(f_offs[f_id + 1])
                        legacy_faces.append(fe - fs)
                        nodes = f_conn[fs:fe]
                        legacy_faces.extend(
                            nodes[::-1].tolist() if rev else nodes.tolist()
                        )
                    legacy_fo[c_idx] = len(legacy_faces)
                piece_cells["faces"] = np.asarray(legacy_faces, dtype=np.int64)
                piece_cells["faceoffsets"] = legacy_fo

        # A hidden file-index array rides through the cell reconstruction, so
        # region arrays (file cell order) can be translated to the built blocks.
        running = 0
        for raw, piece_cells in zip(cell_data_raw, cells):
            n = len(np.asarray(piece_cells["types"]).reshape(-1))
            raw[FILE_INDEX_KEY] = np.arange(running, running + n, dtype=np.int64)
            running += n
        if cells:
            self.cells, self.cell_data = _organize_cells(
                point_offsets, cells, cell_data_raw
            )
        else:
            # Points and no cells (every piece NumberOfCells="0"): as the native reader.
            self.cells, self.cell_data = [], {}
        file_to_global = file_to_global_from(self.cell_data)
        self.regions, self.field_data = regions_from_field_arrays(
            field_data, len(self.points), file_to_global, "vtu"
        )

    def _ordered(self, dtype):
        if self.byte_order is None:
            return dtype
        return dtype.newbyteorder("<" if self.byte_order == "LittleEndian" else ">")

    def read_appended(self, offset, dtype):
        """One array of the ``<AppendedData>`` payload (raw bytes or base64
        text), read from its offset."""
        if self.raw_appended is not None:
            src = _RawSource(self.raw_appended, offset)
        else:
            src = _Base64Source(self.appended_data, offset)
        return self._read_framed(src, dtype)

    def _read_framed(self, src, dtype):
        """One framed array from ``src``: a byte-count header (or, compressed,
        the block table), then the bytes. Base64 text reads alike whether the
        header and the body were encoded apart (VTK) or as one stream (GiD,
        issue #229), appended or inline."""
        header_dtype = self._ordered(vtu_to_numpy_type[self.header_type])
        hs = header_dtype.itemsize
        dtype = self._ordered(dtype)

        def header(count):
            return np.frombuffer(src.take(count * hs), header_dtype)

        if self.compression is None:
            return np.frombuffer(src.take(int(header(1)[0])), dtype=dtype)
        num_blocks = int(header(1)[0])
        max_size, last_size = (int(v) for v in header(2))
        # VTK writes 0 when the data fill the last block.
        last_size = last_size or max_size
        sizes = header(num_blocks) if num_blocks else []
        c = _compressor_for(self.compression)
        check_expansion(
            (num_blocks - 1) * max_size + last_size if num_blocks else 0,
            int(sum(int(size) for size in sizes)),
            "a VTK compressed array",
        )
        parts = [
            c.decompress(
                src.take(int(size)),
                uncompressed_size=last_size if k + 1 == num_blocks else max_size,
            )
            for k, size in enumerate(sizes)
        ]
        return np.frombuffer(b"".join(parts), dtype=dtype)

    def read_uncompressed_binary(self, data, dtype):
        """An inline ``format="binary"`` array with no compressor."""
        return self._read_framed(_Base64Source("".join(data.split()), 0), dtype)

    def read_compressed_binary(self, data, dtype):
        """An inline ``format="binary"`` array of compressed blocks."""
        return self._read_framed(_Base64Source("".join(data.split()), 0), dtype)

    def read_data(self, c):
        fmt = c.attrib["format"] if "format" in c.attrib else "ascii"

        data_type = c.attrib["type"]
        try:
            dtype = vtu_to_numpy_type[data_type]
        except KeyError:
            raise ReadError(f"Illegal data type '{data_type}'.")

        if fmt == "ascii":
            # ascii
            if not (c.text or "").strip():
                # https://github.com/numpy/numpy/issues/18435
                data = np.empty((0,), dtype=dtype)
            else:
                # A token numpy cannot parse raises (numpy >= 2.x; older numpy
                # warns and truncates, so the warning is made an error):
                # the read fails, as the core's does (roadmap 5.7.2).
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("error", DeprecationWarning)
                        data = np.fromstring(c.text, dtype=dtype, sep=" ")
                except (ValueError, DeprecationWarning) as exc:
                    raise ReadError(
                        f"VTK XML: malformed number in an ascii DataArray ({exc})"
                    ) from exc
        elif fmt == "binary":
            reader = (
                self.read_uncompressed_binary
                if self.compression is None
                else self.read_compressed_binary
            )
            try:
                data = reader(c.text or "", dtype)
            except ValueError as exc:
                raise ReadError(f"VTK XML: invalid binary array: {exc}") from exc
        elif fmt == "appended":
            if self.raw_appended is None and self.appended_data is None:
                raise ReadError("VTU: appended DataArray but no <AppendedData>")
            # int() skips the padding some writers put around the offset.
            offset = c.get("offset", "").strip()
            if not offset or not offset.isascii() or not offset.isdecimal():
                raise ReadError("VTK XML: invalid appended offset")
            try:
                data = self.read_appended(int(offset), dtype)
            except ValueError as exc:
                raise ReadError(f"VTK XML: invalid appended array: {exc}") from exc
        else:
            raise ReadError(f"Unknown data format '{fmt}'.")

        if data.dtype.byteorder not in "=|":
            # BigEndian on a little-endian host (or the reverse): native order.
            data = data.astype(data.dtype.newbyteorder("="))

        if "NumberOfComponents" in c.attrib:
            nc = int(c.attrib["NumberOfComponents"])
            if nc <= 0:
                raise ReadError("VTK XML: NumberOfComponents must be positive")
            try:
                # One component is a scalar, as the core reads it.
                data = data.reshape(-1, nc) if nc > 1 else data
            except ValueError:
                name = c.get("Name", "unnamed")
                raise CorruptionError(
                    "VTU file corrupt. "
                    + f"The size of the data array '{name}' is {data.size} "
                    + f"which doesn't fit the number of components {nc}."
                )
        return data


# The attribute VTK puts on a <PointData>/<CellData> section to name the array
# holding the rational weights or per-cell degrees of its Bezier cells.
_MARKERS = {"PointData": "RationalWeights", "CellData": "HigherOrderDegrees"}


def _marked_name(section, data_array, warn_once):
    """The name ``data_array`` is read under (the twin of the core's
    ``vtu_read_marked_name``): the marked array under the marker's own name;
    an unmarked array that already has that name gives way (``None``)."""
    marker = _MARKERS[section.tag]
    marked = section.attrib.get(marker, "")
    name = data_array.attrib["Name"]
    if not marked or marked == marker:
        return name
    if name == marked:
        return marker
    if name == marker:
        if warn_once:
            warn(
                f"VTU: the {section.tag} array '{marked}' is read as '{marker}'; "
                "the unmarked array of that name is skipped"
            )
        return None
    return name


def read(filename):
    reader = VtuReader(filename)
    mesh = Mesh(
        reader.points,
        reader.cells,
        point_data=reader.point_data,
        cell_data=reader.cell_data,
        field_data=reader.field_data,
    )
    if reader.regions:
        mesh.regions = reader.regions
    return mesh


def _chunk_it(array, n):
    k = 0
    while k * n < len(array):
        yield array[k * n : (k + 1) * n]
        k += 1


def write(
    filename,
    mesh,
    binary=True,
    compression="zlib",
    header_type=None,
    appended=False,
    share_faces=False,
):
    # Writing XML with an etree required first transforming the (potentially large)
    # arrays into string, which are much larger in memory still. This makes this writer
    # very memory hungry. See <https://stackoverflow.com/q/59272477/353337>.
    from .._cxml import etree as ET

    # Check if the mesh contains polyhedral cells, this will require special treatment
    # in certain places.
    is_polyhedron_grid = False
    for c in mesh.cells:
        if c.type.startswith("polyhedron"):
            is_polyhedron_grid = True
            break

    # Mixing polyhedra with other cell types IS expressible: `faceoffsets`
    # carries -1 for a non-polyhedral cell. See the reader above and
    # doc/polyhedra.md; the C++ writer does the same.

    if appended and not binary:
        raise WriteError(
            "VTU: appended data is binary; appended=True needs binary=True"
        )
    if not binary:
        warn("VTU ASCII files are only meant for debugging.")

    if mesh.points.shape[1] == 2:
        warn(
            "VTU requires 3D points, but 2D points given. "
            "Appending 0 third component."
        )
        points = np.column_stack([mesh.points, np.zeros_like(mesh.points[:, 0])])
    else:
        points = mesh.points

    # 2.2 (VTK 9.1) is the first version whose higher-order hexahedra are in
    # the order meshio++ holds; an older one tells VTK to swap edges 10 and 11.
    hex_order = any(
        meshio_to_vtk_type.get(c.type) in HEX_ORDER_TYPES for c in mesh.cells
    )
    vtk_file = ET.Element(
        "VTKFile",
        type="UnstructuredGrid",
        # 2.5 is the first with -(n + 1) ids for a shared polyhedron face.
        version=(
            "2.5"
            if share_faces and is_polyhedron_grid
            else ("2.2" if hex_order else "0.1")
        ),
        # Use the native endianness. Not strictly necessary, but this simplifies things
        # a bit.
        byte_order=("LittleEndian" if sys.byteorder == "little" else "BigEndian"),
    )

    if header_type is None:
        header_type = "UInt32"
    else:
        vtk_file.set("header_type", header_type)
    assert header_type is not None

    if binary and compression:
        # TODO lz4 <https://vtk.org/doc/nightly/html/classvtkDataCompressor.html>
        compressions = {
            "lzma": "vtkLZMADataCompressor",
            "zlib": "vtkZLibDataCompressor",
            "lz4": "vtkLZ4DataCompressor",
            "zstd": "vtkZSTDDataCompressor",
        }
        assert compression in compressions
        vtk_file.set("compressor", compressions[compression])

    # swap the data to match the system byteorder
    # Don't use byteswap to make sure that the dtype is changed; see
    # <https://github.com/numpy/numpy/issues/10372>.
    mesh = shallow_copy(mesh)
    points = points.astype(points.dtype.newbyteorder("="), copy=False)
    for k, cell_block in enumerate(mesh.cells):
        cell_type = cell_block.type
        data = cell_block.data
        # Treatment of polyhedra is different from other types
        if is_polyhedron_grid:
            new_cell_info = []
            for cell_info in data:
                new_face_info = []
                for face_info in cell_info:
                    face_info = np.asarray(face_info)
                    new_face_info.append(
                        face_info.astype(face_info.dtype.newbyteorder("="), copy=False)
                    )
                new_cell_info.append(new_face_info)
            mesh.cells[k] = CellBlock(cell_type, new_cell_info)
        else:
            mesh.cells[k] = CellBlock(
                cell_type, data.astype(data.dtype.newbyteorder("="), copy=False)
            )
    for key, data in mesh.point_data.items():
        mesh.point_data[key] = data.astype(data.dtype.newbyteorder("="), copy=False)

    for data in mesh.cell_data.values():
        for k, dat in enumerate(data):
            data[k] = dat.astype(dat.dtype.newbyteorder("="), copy=False)
    # Field data is dataset-global and goes on the grid element. Collected here
    # rather than written back into `mesh.field_data`, so the caller's mapping is
    # never modified; a value that is not a numeric array has no VTK type and is
    # skipped with a warning instead of failing the write.
    field_data = {}
    for key in sorted(mesh.field_data):
        if is_region_field_name(key):
            warn(
                f"VTU: field_data '{key}' uses the region naming convention; not written"
            )
            continue
        try:
            arr = np.asarray(mesh.field_data[key])
            arr = arr.astype(arr.dtype.newbyteorder("="), copy=False)
        except Exception:
            arr = None
        if arr is None or arr.dtype not in numpy_to_vtu_type:
            warn(f"VTU: field_data '{key}' is not a numeric array; not written")
            continue
        if 0 in arr.shape[1:]:
            warn(f"VTU: field_data '{key}' has zero components; not written")
            continue
        field_data[key] = flat_rows(arr)
    # Named regions, after the field data (the core's order); a VTU's file cell
    # order is block-major, so no translation.
    field_data.update(regions_to_field_arrays(mesh))

    appended_bytes = []  # the raw <AppendedData> payload, in array order

    def numpy_to_xml_array(parent, name, data, field=False):
        data = flat_rows(data)
        if name == _ghosts.VTK_GHOST_TYPE and data.dtype != np.uint8:
            # VTK's reserved ghost-flag name: a reader only recognises it as the
            # ghost array when it is an unsigned char array (ParaView ignores an
            # Int64 one), so it is always UInt8 on disk, as the C++ writer does.
            data = data.astype(np.uint8)
        vtu_type = numpy_to_vtu_type[data.dtype]
        fmt = "{:.11e}" if vtu_type.startswith("Float") else "{:d}"
        da = ET.SubElement(parent, "DataArray", type=vtu_type, Name=name)
        if field:
            # A field-data array is one row per tuple of the dataset, so VTK
            # requires the count explicitly (1 for a scalar).
            da.set("NumberOfTuples", f"{data.shape[0] if data.ndim else 1}")
        if len(data.shape) == 2:
            da.set("NumberOfComponents", f"{data.shape[1]}")

        def encoded_compressed():
            max_block_size = 32768
            data_bytes = data.tobytes()

            # round up
            num_blocks = -int(-len(data_bytes) // max_block_size)
            last_block_size = len(data_bytes) - (num_blocks - 1) * max_block_size

            # It's too bad that we have to keep all blocks in memory. This is
            # necessary because the header, written first, needs to know the
            # lengths of all blocks. Also, the blocks are encoded _after_ having
            # been concatenated.
            c = _compressor_for(_COMPRESSION_TO_ATTR[compression])
            compressed_blocks = [
                # This compress is the slowest part of the writer
                c.compress(block)
                for block in _chunk_it(data_bytes, max_block_size)
            ]

            # collect header
            header = np.array(
                [num_blocks, max_block_size, last_block_size]
                + [len(b) for b in compressed_blocks],
                dtype=vtu_to_numpy_type[header_type],
            )
            return header.tobytes(), b"".join(compressed_blocks)

        def encoded_uncompressed():
            data_bytes = data.tobytes()
            # collect header
            header = np.array(len(data_bytes), dtype=vtu_to_numpy_type[header_type])
            return header.tobytes(), data_bytes

        def text_writer_compressed(f):
            # The header and the blocks are base64-encoded separately.
            header, blocks = encoded_compressed()
            f.write(base64.b64encode(header).decode())
            f.write(base64.b64encode(blocks).decode())

        def text_writer_uncompressed(f):
            header, data_bytes = encoded_uncompressed()
            f.write(base64.b64encode(header + data_bytes).decode())

        def text_writer_ascii(f):
            # This write() loop is the bottleneck for the write. Alternatives:
            # savetxt is super slow:
            #   np.savetxt(f, data.reshape(-1), fmt=fmt)
            # joining and writing is a bit faster, but consumes huge amounts of
            # memory:
            #   f.write("\n".join(map(fmt.format, data.reshape(-1))))
            for item in data.reshape(-1):
                f.write((fmt + "\n").format(item))

        if appended:
            # Raw bytes in the trailing <AppendedData>, at this array's offset.
            header, payload = (
                encoded_compressed() if compression else encoded_uncompressed()
            )
            da.set("format", "appended")
            da.set("offset", f"{sum(len(b) for b in appended_bytes)}")
            appended_bytes.extend((header, payload))
        elif binary:
            da.set("format", "binary")
            da.text_writer = (
                text_writer_compressed if compression else text_writer_uncompressed
            )
        else:
            da.set("format", "ascii")
            da.text_writer = text_writer_ascii

    def _polyhedron_face_cells(face_cells):
        # Define the faces of each cell on the format specified for VTU Polyhedron
        # cells. These are defined in Mesh.polyhedron_faces, as block data. The block
        # consists of a nested list (outer list represents cell, inner is faces for this
        # cells), where the items of the inner list are the nodes of specific faces.
        #
        # The output format is specified at https://vtk.org/Wiki/VTK/Polyhedron_Support

        # Initialize array for size of data per cell.
        data_size_per_cell = np.zeros(len(face_cells), dtype=int)

        # The data itself is of unknown size, and cannot be initialized
        data = []
        for ci, cell in enumerate(face_cells):
            # Number of faces for this cell
            data.append(len(cell))
            for face in cell:
                # Number of nodes for this face
                data.append(face.size)
                # The nodes themselves
                data += face.tolist()

            data_size_per_cell[ci] = len(data)

        # The returned data corresponds to the faces and faceoffsets fields in the
        # vtu polyhedron data format
        return data, data_size_per_cell.tolist()

    comment = ET.Comment("\n".join(_provenance.lines(_provenance.SlotTier.BLOCK)))
    vtk_file.insert(1, comment)

    grid = ET.SubElement(vtk_file, "UnstructuredGrid")

    if field_data:
        # Before the <Piece>, where VTK's own writers put it.
        fd = ET.SubElement(grid, "FieldData")
        for key, arr in field_data.items():
            numpy_to_xml_array(fd, key, arr, field=True)

    total_num_cells = sum(len(c.data) for c in mesh.cells)
    piece = ET.SubElement(
        grid,
        "Piece",
        NumberOfPoints=f"{len(points)}",
        NumberOfCells=f"{total_num_cells}",
    )

    # points
    if points is not None:
        pts = ET.SubElement(piece, "Points")
        numpy_to_xml_array(pts, "Points", points)

    if mesh.cells is not None and len(mesh.cells) > 0:
        cls = ET.SubElement(piece, "Cells")

        faces = None
        faceoffsets = None

        if is_polyhedron_grid:
            # The VTK polyhedron format requires both Cell-node connectivity, and a
            # definition of faces. The cell-node relation must be recoved from the
            # cell-face-nodes currently in CellBlocks.
            # NOTE: If polyhedral cells are implemented for more mesh types, this code
            # block may be useful for those as well.
            con = []
            num_nodes_per_cell = []
            for block in mesh.cells:
                if not block.type.startswith("polyhedron"):
                    # A non-polyhedral block in a mixed grid keeps its ordinary
                    # connectivity; only its `faceoffsets` entry is special
                    # (-1, written below). Before v9.19.0 this loop assumed
                    # every block was polyhedral, because mixing was refused.
                    d = block.data
                    new_order = meshio_to_vtk_order(block.type)
                    if new_order is not None:
                        d = d[:, new_order]
                    for row in d:
                        con += row.tolist()
                        num_nodes_per_cell.append(len(row))
                    continue
                for cell in block.data:
                    nodes_this_cell = []
                    for face in cell:
                        nodes_this_cell += np.asarray(face).tolist()
                    unique_nodes = np.unique(nodes_this_cell).tolist()

                    con += unique_nodes
                    num_nodes_per_cell.append(len(unique_nodes))

            connectivity = np.array(con)
            # offsets = np.hstack(([0], np.cumsum(num_nodes_per_cell)[:-1]))
            offsets = np.cumsum(num_nodes_per_cell)

            # Initialize data structures for polyhedral cells
            faces = []
            faceoffsets = []

        else:
            # create connectivity, offset, type arrays
            connectivity = []
            for v in mesh.cells:
                d = v.data
                new_order = meshio_to_vtk_order(v.type)
                if new_order is not None:
                    d = d[:, new_order]
                connectivity.append(d.flatten())
            connectivity = np.concatenate(connectivity)

            # offset (points to the first element of the next cell); a block with
            # no cells adds nothing, so it must not restart the running total
            offsets = []
            base = connectivity.dtype.type(0)
            for v in mesh.cells:
                block = v.data.shape[1] * np.arange(
                    1, v.data.shape[0] + 1, dtype=connectivity.dtype
                )
                block += base
                offsets.append(block)
                if len(block):
                    base = block[-1]
            offsets = np.concatenate(offsets)

        # types
        types_array = []
        for cell_block in mesh.cells:
            key = cell_block.type
            # some adaptions for polyhedron
            if key.startswith("polyhedron"):
                # Get face-cell relation on the vtu format. See comments in helper
                # function for more information of how to specify this.
                faces_loc, faceoffsets_loc = _polyhedron_face_cells(cell_block.data)
                # Adjust offsets to global numbering: they end past the faces
                # already written (not past faceoffsets[-1], which is -1 after
                # a non-polyhedral block and made VTK reject the file).
                assert faceoffsets is not None and faces is not None
                faceoffsets_loc = [fi + len(faces) for fi in faceoffsets_loc]
                faces += faces_loc
                faceoffsets += faceoffsets_loc
                key = "polyhedron"
            elif is_polyhedron_grid:
                # -1 per cell: the format's own way of saying "this cell is not
                # a polyhedron, it has no entry in the faces stream". Without
                # these the faceoffsets array would be shorter than the cell
                # count and every polyhedron after the first ordinary block
                # would be mis-located.
                assert faceoffsets is not None
                faceoffsets += [-1] * len(cell_block)

            types_array.append(np.full(len(cell_block), meshio_to_vtk_type[key]))

        types = np.concatenate(
            types_array
            # [np.full(len(v), meshio_to_vtk_type[k]) for k, v in mesh.cells]
        )

        numpy_to_xml_array(cls, "connectivity", connectivity)
        numpy_to_xml_array(cls, "offsets", offsets)
        numpy_to_xml_array(cls, "types", types)

        if is_polyhedron_grid and share_faces:
            table = FaceTable(share=True)
            faces_per_cell = []
            for block in mesh.cells:
                if not block.type.startswith("polyhedron"):
                    faces_per_cell += [0] * len(block)
                    continue
                for cell in block.data:
                    faces_per_cell.append(len(cell))
                    for face in cell:
                        table.add(face)
            face_conn, face_offsets, to_faces = table.arrays()
            numpy_to_xml_array(cls, "face_connectivity", face_conn)
            # Where each span ends: VTK's XML files skip the first 0.
            numpy_to_xml_array(cls, "face_offsets", face_offsets[1:])
            numpy_to_xml_array(cls, "polyhedron_to_faces", to_faces)
            numpy_to_xml_array(
                cls, "polyhedron_offsets", np.cumsum(faces_per_cell, dtype=np.int64)
            )
        elif is_polyhedron_grid:
            # Also store face-node relation
            numpy_to_xml_array(cls, "faces", np.array(faces, dtype=int))
            numpy_to_xml_array(cls, "faceoffsets", np.array(faceoffsets, dtype=int))

    # A ``RationalWeights`` point array and a ``HigherOrderDegrees`` cell array
    # are marked as such, which is how VTK finds the weights and degrees of
    # Bezier cells (the core's writer does the same).
    if mesh.point_data:
        pd = ET.SubElement(piece, "PointData")
        if "RationalWeights" in mesh.point_data:
            pd.set("RationalWeights", "RationalWeights")
        for name, data in mesh.point_data.items():
            numpy_to_xml_array(pd, name, data)

    if mesh.cell_data:
        cd = ET.SubElement(piece, "CellData")
        if "HigherOrderDegrees" in mesh.cell_data:
            cd.set("HigherOrderDegrees", "HigherOrderDegrees")
        for name, data in raw_from_cell_data(mesh.cell_data).items():
            numpy_to_xml_array(cd, name, data)

    if appended:
        # The XML has no binary text, so serialize it to a string, then splice
        # the raw section in before the closing tag.
        text = io.StringIO()
        text.write('<?xml version="1.0"?>\n')
        vtk_file.write(text)
        head = text.getvalue()
        closing = "</VTKFile>\n"
        assert head.endswith(closing)
        with open(filename, "wb") as f:
            f.write(head[: -len(closing)].encode())
            f.write(b'<AppendedData encoding="raw">\n_')
            for b in appended_bytes:
                f.write(b)
            f.write(b"\n</AppendedData>\n")
            f.write(closing.encode())
        return

    # write_xml(filename, vtk_file, pretty_xml)
    tree = ET.ElementTree(vtk_file)
    tree.write(filename)


# NOTE: format registration now lives in meshioplusplus/vtu/__init__.py, which wraps the
# reader/writer below with the C++-backed fast paths.
