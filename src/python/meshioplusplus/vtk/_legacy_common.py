"""Readers the legacy VTK 4.2 and 5.1 layouts share.

The two version modules differ in their dtype names (5.1 adds the
``vtktype*`` spellings), their cell sections and their writers; what they read
alike lives here. A reader that maps a VTK type name takes the version's own
table as ``dtype_names``; the ``FIELD`` writer takes its inverse.
"""

import numpy as np

from .. import _provenance
from .. import _read_limits as read_limits
from .._common import num_nodes_per_cell, warn
from .._exceptions import ReadError, WriteError
from .._mesh import Mesh
from .._vtk_common import (
    Info,
    meshio_to_vtk_type,
    poly_cell_types,
    vtk_to_meshio_type,
)

# supported vtk dataset types
vtk_dataset_types = [
    "UNSTRUCTURED_GRID",
    "STRUCTURED_POINTS",
    "STRUCTURED_GRID",
    "RECTILINEAR_GRID",
    "POLYDATA",
]
# additional infos per dataset type
vtk_dataset_infos = {
    "UNSTRUCTURED_GRID": [],
    "STRUCTURED_POINTS": [
        "DIMENSIONS",
        "ORIGIN",
        "SPACING",
        "ASPECT_RATIO",  # alternative for SPACING in version 1.0 and 2.0
    ],
    "STRUCTURED_GRID": ["DIMENSIONS"],
    "RECTILINEAR_GRID": [
        "DIMENSIONS",
        "X_COORDINATES",
        "Y_COORDINATES",
        "Z_COORDINATES",
    ],
    "POLYDATA": [],
}
# the cell sections of a POLYDATA, in the order of its cell data
vtk_poly_sections = ["VERTICES", "LINES", "POLYGONS", "TRIANGLE_STRIPS"]

# "<section> <count> <count or type>", then the values
_LIST_SECTIONS = ["POINTS", "CELLS", *vtk_poly_sections]

# all main sections in vtk
vtk_sections = [
    "METADATA",
    "DATASET",
    "POINTS",
    "CELLS",
    "CELL_TYPES",
    "POINT_DATA",
    "CELL_DATA",
    "LOOKUP_TABLE",
    "COLOR_SCALARS",
    "VERTICES",
    "LINES",
    "POLYGONS",
    "TRIANGLE_STRIPS",
]


def read_buffer(f, read_section, check_mesh, cells_from_info, dtype_names):
    """One legacy file after its version line.

    ``read_section(f, info)`` and ``check_mesh(info)`` are the version's own
    (their messages differ); ``cells_from_info(info)`` turns the parsed cell
    sections into ``(cells, cell_data)``."""
    # initialize output data
    info = Info()

    # skip title comment
    f.readline()

    line = f.readline()
    while line and not line.strip():  # some files have blank lines here
        line = f.readline()
    data_type = line.decode().strip().upper()
    if data_type not in ["ASCII", "BINARY"]:
        raise ReadError(f"Unknown VTK data type '{data_type}'.")
    info.is_ascii = data_type == "ASCII"

    while True:
        line = f.readline()
        if not line:
            # EOF
            break

        info.split = line.decode().split()
        if len(info.split) == 0:
            continue
        info.section = info.split[0].upper()

        if info.section in _LIST_SECTIONS and info.is_ascii:
            unread_tokens(f, line, info.split, 3)
        if info.section in vtk_sections:
            read_section(f, info)
        else:
            read_subsection(f, info, dtype_names)

    check_mesh(info)

    cells, cell_data = cells_from_info(info)

    return Mesh(
        info.points,
        cells,
        point_data=info.point_data,
        cell_data=cell_data,
        field_data=info.field_data,
    )


def read_subsection(f, info, dtype_names):
    if info.active == "POINT_DATA":
        d = info.point_data
    elif info.active == "CELL_DATA":
        d = info.cell_data_raw
    elif info.active == "DATASET" and info.section != "FIELD":
        d = info.dataset
    else:
        d = info.field_data

    if info.section in vtk_dataset_infos.get(info.dataset.get("type"), []):
        if info.section[1:] == "_COORDINATES":
            info.num_points = int(info.split[1])
            data_type = info.split[2].lower()
            d[info.section] = _read_coords(
                f, data_type, info.is_ascii, info.num_points, dtype_names
            )
        else:
            if info.section == "DIMENSIONS":
                d[info.section] = list(map(int, info.split[1:]))
            else:
                d[info.section] = list(map(float, info.split[1:]))
            if len(d[info.section]) != 3:
                raise ReadError(
                    f"Wrong number of info in section '{info.section}'. "
                    f"Need 3, got {len(d[info.section])}."
                )
    elif info.section == "SCALARS":
        d.update(
            _read_scalar_field(
                f, info.num_items, info.split, info.is_ascii, dtype_names
            )
        )
    elif info.section in ("VECTORS", "NORMALS"):
        d.update(
            _read_field(f, info.num_items, info.split, [3], info.is_ascii, dtype_names)
        )
    elif info.section == "TENSORS":
        d.update(
            _read_field(
                f, info.num_items, info.split, [3, 3], info.is_ascii, dtype_names
            )
        )
    elif info.section == "TEXTURE_COORDINATES":
        name, components, data_type = info.split[1:4]
        d.update(
            _read_field(
                f,
                info.num_items,
                ["", name, data_type],
                [int(components)],
                info.is_ascii,
                dtype_names,
            )
        )
    elif info.section in ("GLOBAL_IDS", "PEDIGREE_IDS", "EDGE_FLAGS"):
        d.update(
            _read_field(f, info.num_items, info.split, [1], info.is_ascii, dtype_names)
        )
    elif info.section == "FIELD":
        d.update(_read_fields(f, int(info.split[2]), info.is_ascii, dtype_names))
    else:
        raise ReadError(f"Unknown section '{info.section}'.")


def write_field_data(f, data, binary, numpy_to_vtk_dtype):
    """One ``FIELD FieldData`` section; ``numpy_to_vtk_dtype`` is the version's
    numpy-name -> VTK type-name table."""
    f.write((f"FIELD FieldData {len(data)}\n").encode())
    for name, values in data.items():
        if isinstance(values, list):
            values = np.concatenate(values)
        if len(values.shape) == 1:
            num_tuples = values.shape[0]
            num_components = 1
        else:
            num_tuples = values.shape[0]
            num_components = values.shape[1]

        if " " in name:
            raise WriteError(f"VTK doesn't support spaces in field names ('{name}').")

        vtk_dtype = numpy_to_vtk_dtype[values.dtype.name]
        f.write(f"{name} {num_components} {num_tuples} {vtk_dtype}\n".encode())
        if binary:
            values.astype(values.dtype.newbyteorder(">")).tofile(f, sep="")
        else:
            # ascii
            values.tofile(f, sep=" ")
            # np.savetxt(f, points)
        f.write(b"\n")


def _generate_cells(dim):
    ele_dim = [d - 1 for d in dim if d > 1]
    # TODO use math.prod when requiring Python 3.8+? this would save the int conversion
    # <https://github.com/microsoft/pyright/issues/1226>
    ele_no = int(np.prod(ele_dim))
    spatial_dim = len(ele_dim)

    if spatial_dim == 0:
        return np.array([1, 0], dtype=np.int64), np.array([1], dtype=np.int64)
    if spatial_dim == 1:
        # cells are lines in 1D
        cells = np.empty((ele_no, 3), dtype=int)
        cells[:, 0] = 2
        cells[:, 1] = np.arange(ele_no, dtype=int)
        cells[:, 2] = cells[:, 1] + 1
        cell_types = np.full(ele_no, 3, dtype=int)
    elif spatial_dim == 2:
        # cells are quad in 2D
        cells = np.empty((ele_no, 5), dtype=int)
        cells[:, 0] = 4
        cells[:, 1] = np.arange(0, ele_no, dtype=int)
        cells[:, 1] += np.arange(0, ele_no, dtype=int) // ele_dim[0]
        cells[:, 2] = cells[:, 1] + 1
        cells[:, 3] = cells[:, 1] + 2 + ele_dim[0]
        cells[:, 4] = cells[:, 3] - 1
        cell_types = np.full(ele_no, 9, dtype=int)
    else:
        # cells are hex in 3D
        cells = np.empty((ele_no, 9), dtype=int)
        cells[:, 0] = 8
        cells[:, 1] = np.arange(ele_no)
        cells[:, 1] += (ele_dim[0] + ele_dim[1] + 1) * (
            np.arange(ele_no) // (ele_dim[0] * ele_dim[1])
        )
        cells[:, 1] += (np.arange(ele_no) % (ele_dim[0] * ele_dim[1])) // ele_dim[0]
        cells[:, 2] = cells[:, 1] + 1
        cells[:, 3] = cells[:, 1] + 2 + ele_dim[0]
        cells[:, 4] = cells[:, 3] - 1
        cells[:, 5] = cells[:, 1] + (1 + ele_dim[0]) * (1 + ele_dim[1])
        cells[:, 6] = cells[:, 5] + 1
        cells[:, 7] = cells[:, 5] + 2 + ele_dim[0]
        cells[:, 8] = cells[:, 7] - 1
        cell_types = np.full(ele_no, 12, dtype=int)

    return cells.reshape(-1), cell_types


def _generate_points(axis):
    x_dim = len(axis[0])
    y_dim = len(axis[1])
    z_dim = len(axis[2])
    pnt_no = x_dim * y_dim * z_dim
    x_id, y_id, z_id = np.mgrid[0:x_dim, 0:y_dim, 0:z_dim]
    points = np.empty((pnt_no, 3), dtype=axis[0].dtype)
    # VTK sorts points and cells in Fortran order
    points[:, 0] = axis[0][x_id.reshape(-1, order="F")]
    points[:, 1] = axis[1][y_id.reshape(-1, order="F")]
    points[:, 2] = axis[2][z_id.reshape(-1, order="F")]
    return points


def _dtype_of(data_type, dtype_names):
    try:
        return dtype_names[data_type.lower()]
    except KeyError:
        raise ReadError(f"VTK data type '{data_type}' is not read") from None


def _read_array(f, dtype, count, is_ascii):
    """``count`` values, big-endian when binary, and the end of their line.

    Binary data is big endian, see
    <https://vtk.org/Wiki/VTK/Writing_VTK_files_using_python#.22legacy.22>.
    """
    dtype = np.dtype(dtype)
    if is_ascii:
        try:
            data = read_limits.fromfile(f, count=count, sep=" ", dtype=dtype)
        except ValueError as exc:
            raise ReadError(f"VTK: {exc}") from None
    else:
        data = read_limits.fromfile(f, count=count, dtype=dtype.newbyteorder(">"))
    if len(data) != count:
        raise ReadError(f"VTK: {count} values announced, {len(data)} found")
    # A newline follows, which some writers leave out.
    while True:
        byte = f.read(1)
        if byte == b"\n" or not byte:
            break
        if not byte.isspace():
            f.seek(-1, 1)
            break
    return data


def unread_tokens(f, line, split, num_tokens):
    """Step back to what follows the first ``num_tokens`` tokens of ``line``, the line
    just read: VTK reads tokens, and some files start the values beside the keyword."""
    if len(split) > num_tokens:
        rest = line.split(None, num_tokens)[num_tokens]
        f.seek(-len(rest), 1)


def _read_coords(f, data_type, is_ascii, num_points, dtype_names):
    return _read_array(f, _dtype_of(data_type, dtype_names), num_points, is_ascii)


def _read_points(f, data_type, is_ascii, num_points, dtype_names):
    points = _read_array(f, _dtype_of(data_type, dtype_names), num_points * 3, is_ascii)
    return points.reshape((num_points, 3))


def _read_cell_types(f, is_ascii, num_items):
    return _read_array(f, int if is_ascii else "i4", int(num_items), is_ascii)


def _read_scalar_field(f, num_data, split, is_ascii, dtype_names):
    data_name = split[1]
    data_type = split[2].lower()
    try:
        num_comp = int(split[3])
    except IndexError:
        num_comp = 1

    # The standard says:
    # > The parameter numComp must range between (1,4) inclusive; [...]
    if not (0 < num_comp < 5):
        raise ReadError("The parameter numComp must range between (1,4) inclusive")

    lookup = f.readline().decode().split()
    if not lookup or lookup[0].upper() != "LOOKUP_TABLE":
        raise ReadError("VTK: SCALARS requires LOOKUP_TABLE")

    data = _read_array(
        f, _dtype_of(data_type, dtype_names), num_data * num_comp, is_ascii
    )
    data = data.reshape(-1, num_comp)
    return {data_name: data}


def _read_field(f, num_data, split, shape, is_ascii, dtype_names):
    data_name = split[1]
    data_type = split[2].lower()

    count = int(np.prod(shape)) * num_data
    data = _read_array(f, _dtype_of(data_type, dtype_names), count, is_ascii)
    data = data.reshape(-1, *shape)
    return {data_name: data}


def _read_fields(f, num_fields, is_ascii, dtype_names):
    data = {}
    for _ in range(num_fields):
        line = f.readline()
        while line and not line.strip():
            line = f.readline()
        line = line.decode().split()
        if len(line) == 0:
            raise ReadError("VTK: a FIELD ends early")
        if line[0] == "METADATA":
            _skip_meta(f)
            name, shape0, shape1, data_type = f.readline().decode().split()
        else:
            name, shape0, shape1, data_type = line

        shape0 = int(shape0)
        shape1 = int(shape1)
        dat = _read_array(
            f, _dtype_of(data_type, dtype_names), shape0 * shape1, is_ascii
        )
        if shape0 != 1:
            dat = dat.reshape((shape1, shape0))

        data[name] = dat

    return data


def _skip_meta(f):
    # skip possible metadata
    # https://vtk.org/doc/nightly/html/IOLegacyInformationFormat.html
    while True:
        line = f.readline().decode().strip()
        if not line:
            # end of metadata is a blank line
            break


# -- sections and writer pieces both versions share -------------------------------


def read_common_section(f, info, read_points, dataset_sep):
    """Read every section but ``CELLS``, whose layout differs by version.

    Returns ``False`` for a section left to the caller. ``read_points`` is the
    version's point reader (its dtype table bound); ``dataset_sep`` joins the
    supported dataset names in the unsupported-dataset message, which the two
    versions word apart (``"', '"`` in 4.2, ``", "`` in 5.1).
    """
    if info.section == "METADATA":
        _skip_meta(f)

    elif info.section == "DATASET":
        info.active = "DATASET"
        info.dataset["type"] = info.split[1].upper()
        if info.dataset["type"] not in vtk_dataset_types:
            legal = dataset_sep.join(vtk_dataset_types)
            raise ReadError(
                f"Only VTK '{legal}' supported (not {info.dataset['type']})."
            )

    elif info.section == "POINTS":
        info.active = "POINTS"
        info.num_points = int(info.split[1])
        data_type = info.split[2].lower()
        info.points = read_points(f, data_type, info.is_ascii, info.num_points)

    elif info.section == "CELL_TYPES":
        info.active = "CELL_TYPES"
        info.num_items = int(info.split[1])
        info.types = _read_cell_types(f, info.is_ascii, info.num_items)

    elif info.section == "POINT_DATA":
        info.active = "POINT_DATA"
        info.num_items = int(info.split[1])

    elif info.section == "CELL_DATA":
        info.active = "CELL_DATA"
        info.num_items = int(info.split[1])

    elif info.section == "LOOKUP_TABLE":
        info.num_items = int(info.split[2])
        _read_array(
            f, float if info.is_ascii else np.ubyte, info.num_items * 4, info.is_ascii
        )
        # rgba = data.reshape((info.num_items, 4))

    elif info.section == "COLOR_SCALARS":
        nValues = int(info.split[2])
        # re-use num_items from active POINT/CELL_DATA
        num_items = info.num_items
        dtype = float if info.is_ascii else np.ubyte
        _read_array(f, dtype, num_items * nValues, info.is_ascii)

    else:
        return False
    return True


def check_mesh(info):
    """Check an unstructured grid's sections, or build a structured one's cells.

    Structured datasets get points (where the file has none) and the counted
    legacy cell layout, ``(n, p0, p1, ...)`` per cell; a POLYDATA gets the one list
    of cells its sections make, with end offsets.
    """
    if "type" not in info.dataset:
        raise ReadError("VTK: missing DATASET")
    if info.dataset["type"] == "POLYDATA":
        join_poly_sections(info)
    elif info.dataset["type"] == "UNSTRUCTURED_GRID":
        if info.connectivity is None:
            raise ReadError("Required section CELLS not found.")
        if info.types is None:
            raise ReadError("Required section CELL_TYPES not found.")
    elif info.dataset["type"] == "STRUCTURED_POINTS":
        dim = info.dataset["DIMENSIONS"]
        ori = info.dataset["ORIGIN"]
        spa = (
            info.dataset["SPACING"]
            if "SPACING" in info.dataset
            else info.dataset["ASPECT_RATIO"]
        )
        axis = [
            np.linspace(ori[i], ori[i] + (dim[i] - 1.0) * spa[i], dim[i])
            for i in range(3)
        ]
        info.points = _generate_points(axis)
        info.connectivity, info.types = _generate_cells(dim=info.dataset["DIMENSIONS"])
    elif info.dataset["type"] == "RECTILINEAR_GRID":
        axis = [
            info.dataset["X_COORDINATES"],
            info.dataset["Y_COORDINATES"],
            info.dataset["Z_COORDINATES"],
        ]
        info.points = _generate_points(axis)
        info.connectivity, info.types = _generate_cells(dim=info.dataset["DIMENSIONS"])
    elif info.dataset["type"] == "STRUCTURED_GRID":
        info.connectivity, info.types = _generate_cells(dim=info.dataset["DIMENSIONS"])


def join_poly_sections(info):
    """Join a POLYDATA's sections in VTK's order, which is the one of its cell data."""
    conn, offsets, types, base = [], [], [], 0
    for kind, section in enumerate(vtk_poly_sections):
        if section not in info.poly:
            continue
        part, ends = info.poly[section]
        sizes = np.diff(ends, prepend=0)
        if np.any(sizes < 0) or (len(ends) and ends[-1] > len(part)):
            raise ReadError("VTK: cell offsets decrease or run past the connectivity")
        if kind == 2 and np.any(sizes < 3):
            raise ReadError("VTK: polygon has fewer than three points")
        part = part[: ends[-1]] if len(ends) else part[:0]
        conn.append(part)
        offsets.append(np.asarray(ends, dtype=np.int64) + base)
        types.append(poly_cell_types(kind, sizes))
        base += len(part)
    empty = np.zeros(0, dtype=np.int64)
    info.connectivity = np.concatenate(conn) if conn else empty
    info.offsets = np.concatenate(offsets) if offsets else empty
    info.types = np.concatenate(types) if types else empty


def counted_to_offsets(counted, num_cells, types=None):
    """``(connectivity, end offsets)`` of the layout before 5.1, ``(n, p0, p1, ...)``
    per cell."""
    counted = np.asarray(counted)
    sizes = None
    if types is not None and len(types) == num_cells:
        # Most types have one size: the counts are then where they say they are.
        fixed = np.zeros(256, dtype=np.int64)
        for vtk_type, name in vtk_to_meshio_type.items():
            fixed[vtk_type] = (
                0 if name == "polygon" else num_nodes_per_cell.get(name, 0)
            )
        in_table = (np.asarray(types) >= 0) & (np.asarray(types) < 256)
        if in_table.all() and (fixed[types] > 0).all():
            starts = np.cumsum(fixed[types] + 1) - (fixed[types] + 1)
            if len(starts) == 0 or starts[-1] < len(counted):
                if np.array_equal(counted[starts], fixed[types]):
                    sizes = fixed[types]
    if sizes is None:
        sizes, at = np.zeros(num_cells, dtype=np.int64), 0
        for cell in range(num_cells):
            if at >= len(counted):
                raise ReadError("VTK: a cell list ends early")
            sizes[cell] = counted[at]
            at += int(counted[at]) + 1
            if sizes[cell] < 0 or at > len(counted):
                raise ReadError("VTK: a cell's node count overruns its list")
    keep = np.ones(len(counted), dtype=bool)
    ends = np.cumsum(sizes + 1)
    keep[ends - (sizes + 1)] = False
    keep[ends[-1] if len(ends) else 0 :] = False
    return counted[keep], np.cumsum(sizes)


def _pad_3d(array):
    return np.pad(array, ((0, 0), (0, 1)), "constant")


def pad_2d_to_3d(mesh, binary):
    """The points to write, with 2-D points and vectors given a zero third component.

    2-D ``point_data`` and ``cell_data`` vectors are padded in place on ``mesh``,
    which is the writer's own shallow copy, each with a warning, and an ASCII write warns that it is for debugging.
    """
    if mesh.points.shape[1] == 2:
        warn(
            "VTK requires 3D points, but 2D points given. "
            "Appending 0 third component."
        )
        points = _pad_3d(mesh.points)
    else:
        points = mesh.points

    if mesh.point_data:
        for name, values in mesh.point_data.items():
            if len(values.shape) == 2 and values.shape[1] == 2:
                warn(
                    "VTK requires 3D vectors, but 2D vectors given. "
                    f"Appending 0 third component to {name}."
                )
                mesh.point_data[name] = _pad_3d(values)

    for name, data in mesh.cell_data.items():
        for k, values in enumerate(data):
            if len(values.shape) == 2 and values.shape[1] == 2:
                warn(
                    "VTK requires 3D vectors, but 2D vectors given. "
                    f"Appending 0 third component to {name}."
                )
                data[k] = _pad_3d(data[k])

    if not binary:
        warn("VTK ASCII files are only meant for debugging.")
    return points


def write_points(f, points, binary, numpy_to_vtk_dtype):
    """The ``POINTS`` section; binary data is big-endian, as the format requires."""
    dtype = numpy_to_vtk_dtype[points.dtype.name]
    f.write(f"POINTS {len(points)} {dtype}\n".encode())
    if binary:
        # <https://vtk.org/Wiki/VTK/Writing_VTK_files_using_python#.22legacy.22>
        points.astype(points.dtype.newbyteorder(">")).tofile(f, sep="")
    else:
        points.tofile(f, sep=" ")
    f.write(b"\n")


def write_cell_types(f, cells, binary):
    """The ``CELL_TYPES`` section, one VTK type per cell (big-endian int32)."""
    total_num_cells = sum(len(c.data) for c in cells)
    f.write(f"CELL_TYPES {total_num_cells}\n".encode())
    if binary:
        for c in cells:
            vtk_type = meshio_to_vtk_type[c.type]
            np.full(len(c.data), vtk_type, dtype=np.dtype(">i4")).tofile(f, sep="")
        f.write(b"\n")
    else:
        for c in cells:
            vtk_type = meshio_to_vtk_type[c.type]
            np.full(len(c.data), vtk_type).tofile(f, sep="\n")
            f.write(b"\n")


def refuse_polyhedra(mesh):
    """Raise ``WriteError`` for a mesh with polyhedra, before a file is opened."""
    if any(c.type.startswith("polyhedron") for c in mesh.cells):
        raise WriteError("VTK: polyhedra are not written to a .vtk file; use .vtu")


def write_unstructured(
    f, version, mesh, points, binary, write_cells, numpy_to_vtk_dtype
):
    """One ``UNSTRUCTURED_GRID`` file: header, points, cells and both data sections.

    ``write_cells(f, cells, binary)`` is the version's own ``CELLS`` writer.
    """
    f.write(f"# vtk DataFile Version {version}\n".encode())
    f.write(f"{_provenance.lines(_provenance.SlotTier.SINGLE_LINE)[0]}\n".encode())
    f.write(("BINARY\n" if binary else "ASCII\n").encode())
    f.write(b"DATASET UNSTRUCTURED_GRID\n")

    write_points(f, points, binary, numpy_to_vtk_dtype)
    write_cells(f, mesh.cells, binary)

    if mesh.point_data:
        num_points = mesh.points.shape[0]
        f.write(f"POINT_DATA {num_points}\n".encode())
        write_field_data(f, mesh.point_data, binary, numpy_to_vtk_dtype)

    if mesh.cell_data:
        total_num_cells = sum(len(c.data) for c in mesh.cells)
        f.write(f"CELL_DATA {total_num_cells}\n".encode())
        write_field_data(f, mesh.cell_data, binary, numpy_to_vtk_dtype)
