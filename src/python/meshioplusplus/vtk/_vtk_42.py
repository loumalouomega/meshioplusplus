"""
I/O for VTK <https://vtk.org/wp-content/uploads/2015/04/file-formats.pdf>.
"""

import functools

import numpy as np

from .._common import shallow_copy, warn
from .._exceptions import ReadError
from .._files import open_file
from .._mesh import CellBlock
from .._vtk_common import (
    HEX_ORDER_TYPES,
    SPLIT_TYPES,
    hex_swap_edges,
    hex_swap_stream,
    meshio_to_vtk_order,
    meshio_to_vtk_type,
    vtk_cells_from_data,
    vtk_to_meshio_type,
)
from . import _legacy_common as _legacy

# These are all VTK data types.
vtk_to_numpy_dtype_name = {
    "bit": "bool",
    "unsigned_char": "uint8",
    "char": "int8",
    "unsigned_short": "uint16",
    "short": "int16",
    "unsigned_int": "uint32",
    "int": "int32",
    "unsigned_long": "uint64",
    "long": "int64",
    "float": "float32",
    "double": "float64",
    "vtkidtype": "int32",  # written as an int, whatever the writer's own width
}

_read_points = functools.partial(
    _legacy._read_points, dtype_names=vtk_to_numpy_dtype_name
)
numpy_to_vtk_dtype = {
    v: k for k, v in vtk_to_numpy_dtype_name.items() if k != "vtkidtype"
}


def read(filename):
    with open_file(filename, "rb") as f:
        out = read_buffer(f)
    return out


def read_buffer(f):
    return _legacy.read_buffer(
        f, _read_section, _check_mesh, _cells_from_info, vtk_to_numpy_dtype_name
    )


def _cells_from_info(info):
    if info.offsets is None:
        info.connectivity, info.offsets = _legacy.counted_to_offsets(
            info.connectivity, len(info.types), info.types
        )
    known = np.isin(info.types, [*vtk_to_meshio_type, *SPLIT_TYPES])
    if not known.all():
        illegal_types = ", ".join(str(t) for t in np.unique(info.types[~known]))
        raise ReadError(
            f"File contains cells that meshio cannot handle (types {illegal_types})"
        )
    degrees = info.cell_data_raw.get("HigherOrderDegrees")
    hex_swap_stream(info.connectivity, info.offsets, info.types, degrees, "VTK")
    return vtk_cells_from_data(
        info.connectivity, info.offsets, info.types, info.cell_data_raw
    )


def _read_section(f, info):
    if _legacy.read_common_section(f, info, _read_points, "', '"):
        return
    num_cells, num_items = int(info.split[1]), int(info.split[2])
    counted = _legacy._read_array(f, "int32", num_items, info.is_ascii)
    if info.section == "CELLS":
        info.active = "CELLS"
        info.num_items = num_items
        info.connectivity = counted
    else:
        info.poly[info.section] = _legacy.counted_to_offsets(counted, num_cells)


_check_mesh = _legacy.check_mesh


def write(filename, mesh, binary=True):
    _legacy.refuse_polyhedra(mesh)
    mesh = shallow_copy(mesh)
    points = _legacy.pad_2d_to_3d(mesh, binary)
    degrees = mesh.cell_data.get("HigherOrderDegrees")
    with open_file(filename, "wb") as f:
        _legacy.write_unstructured(
            f,
            "4.2",
            mesh,
            points,
            binary,
            lambda f, cells, binary: _write_cells(f, cells, binary, degrees),
            numpy_to_vtk_dtype,
        )


def _old_hex_order(cells, degrees):
    """The blocks with their higher-order hexahedra in the order VTK reads
    from a 4.2 file: edges 10 and 11 swapped (``hex_swap_edges``)."""
    out, warned = [], False
    for k, c in enumerate(cells):
        if meshio_to_vtk_type.get(c.type) not in HEX_ORDER_TYPES:
            out.append(c)
            continue
        data = np.array(c.data, dtype=np.int64)
        deg = None
        if degrees is not None and len(degrees) == len(cells):
            deg = np.asarray(degrees[k]).reshape(-1)
            deg = deg.reshape(-1, 3) if deg.size == 3 * len(data) else None
        for r in range(len(data)):
            if (
                not hex_swap_edges(data[r], None if deg is None else deg[r])
                and not warned
            ):
                warn(
                    f"VTK 4.2 writer: a {c.type} of {data.shape[1]} nodes has no degrees "
                    "that explain its size; VTK will read its edges 10 and 11 swapped "
                    "(write 5.1)"
                )
                warned = True
        out.append(CellBlock(c.type, data))
    return out


def _write_cells(f, cells, binary, degrees=None):
    # VTK reads the higher-order hexahedra of a file older than 5.1 with edges
    # 10 and 11 swapped, so they are written so.
    cells = _old_hex_order(cells, degrees)
    total_num_cells = sum(len(c.data) for c in cells)
    total_num_idx = sum(c.data.size for c in cells)
    # For each cell, the number of nodes is stored
    total_num_idx += total_num_cells
    f.write(f"CELLS {total_num_cells} {total_num_idx}\n".encode())
    if binary:
        for c in cells:
            n = c.data.shape[1]
            d = c.data

            new_order = meshio_to_vtk_order(c.type)
            if new_order is not None:
                d = d[:, new_order]

            dtype = np.dtype(">i4")
            # One must force endianness here:
            # <https://github.com/numpy/numpy/issues/15088>
            np.column_stack(
                [np.full(d.shape[0], n, dtype=dtype), d.astype(dtype)],
            ).astype(dtype).tofile(f, sep="")
        f.write(b"\n")
    else:
        # ascii
        for c in cells:
            n = c.data.shape[1]

            d = c.data
            new_order = meshio_to_vtk_order(c.type)
            if new_order is not None:
                d = d[:, new_order]

            # prepend a column with the value n
            np.column_stack(
                [np.full(c.data.shape[0], n, dtype=c.data.dtype), d]
            ).tofile(f, sep="\n")
            f.write(b"\n")

    _legacy.write_cell_types(f, cells, binary)


def _write_field_data(f, data, binary):
    _legacy.write_field_data(f, data, binary, numpy_to_vtk_dtype)
