import numpy as np

from ._common import num_nodes_per_cell, warn
from ._exceptions import ReadError
from ._mesh import CellBlock

# https://vtk.org/doc/nightly/html/vtkCellType_8h_source.html
vtk_to_meshio_type = {
    0: "empty",  # 0, 2, 4 and 6: see split_cells
    1: "vertex",
    # 2: 'poly_vertex',
    3: "line",
    # 4: 'poly_line',
    5: "triangle",
    # 6: 'triangle_strip',
    7: "polygon",
    8: "quad",  # VTK_PIXEL: see vtk_to_meshio_order
    9: "quad",
    10: "tetra",
    11: "hexahedron",  # VTK_VOXEL: see vtk_to_meshio_order
    12: "hexahedron",
    13: "wedge",
    14: "pyramid",
    15: "penta_prism",
    16: "hexa_prism",
    21: "line3",
    22: "triangle6",
    23: "quad8",
    24: "tetra10",
    25: "hexahedron20",
    26: "wedge15",
    27: "pyramid13",
    28: "quad9",
    29: "hexahedron27",
    30: "quad6",
    31: "wedge12",
    32: "wedge18",
    33: "hexahedron24",
    34: "triangle7",
    35: "line4",
    42: "polyhedron",
    #
    # 60: VTK_HIGHER_ORDER_EDGE,
    # 61: VTK_HIGHER_ORDER_TRIANGLE,
    # 62: VTK_HIGHER_ORDER_QUAD,
    # 63: VTK_HIGHER_ORDER_POLYGON,
    # 64: VTK_HIGHER_ORDER_TETRAHEDRON,
    # 65: VTK_HIGHER_ORDER_WEDGE,
    # 66: VTK_HIGHER_ORDER_PYRAMID,
    # 67: VTK_HIGHER_ORDER_HEXAHEDRON,
    # Arbitrary order Lagrange elements
    68: "VTK_LAGRANGE_CURVE",
    69: "VTK_LAGRANGE_TRIANGLE",
    70: "VTK_LAGRANGE_QUADRILATERAL",
    71: "VTK_LAGRANGE_TETRAHEDRON",
    72: "VTK_LAGRANGE_HEXAHEDRON",
    73: "VTK_LAGRANGE_WEDGE",
    74: "VTK_LAGRANGE_PYRAMID",
    # Arbitrary order Bezier elements
    75: "VTK_BEZIER_CURVE",
    76: "VTK_BEZIER_TRIANGLE",
    77: "VTK_BEZIER_QUADRILATERAL",
    78: "VTK_BEZIER_TETRAHEDRON",
    79: "VTK_BEZIER_HEXAHEDRON",
    80: "VTK_BEZIER_WEDGE",
    81: "VTK_BEZIER_PYRAMID",
}


class _VtkTypes(dict):
    """``{meshio++ type: VTK id}``; ``polygon5`` and the like, polygons of one size,
    are ``VTK_POLYGON`` without an entry of their own."""

    def __missing__(self, key):
        if key.startswith("polygon") and key[7:].isdigit():
            return self["polygon"]
        raise KeyError(key)


# The later of two ids wins: a quad is written as VTK_QUAD, not as VTK_PIXEL.
meshio_to_vtk_type = _VtkTypes({v: k for k, v in vtk_to_meshio_type.items()})

#: The fixed-order types VTK has no id of its own for (``triangle10``,
#: ``quad16``, ``tetra20``, ``wedge40``, ``hexahedron64``, ... ) -> ``(VTK
#: Lagrange id, shape, order)``. They are written as VTK Lagrange cells,
#: their Gmsh node order permuted into VTK's (``_lagrange.gmsh_to_vtk_order``),
#: and read back as the ``VTK_LAGRANGE_*`` type. Only the orders whose Gmsh
#: order was checked against Gmsh itself: ``hexahedron1331`` (order 10) has no
#: Gmsh type to check against and is not here.
_LAGRANGE_IDS = {
    "line": 68,
    "triangle": 69,
    "quad": 70,
    "tetra": 71,
    "hexahedron": 72,
    "wedge": 73,
}
_MAX_ORDER = {"hexahedron": 9, "wedge": 9}


def _fixed_lagrange_types():
    from ._lagrange import num_nodes

    out = {}
    for shape, vtk_id in _LAGRANGE_IDS.items():
        for p in range(3, _MAX_ORDER.get(shape, 10) + 1):
            name = f"{shape}{num_nodes(shape, p)}"
            # line4 is VTK's own cubic line (35), whose order is Gmsh's.
            if name in num_nodes_per_cell and name not in meshio_to_vtk_type:
                out[name] = (vtk_id, shape, p)
    return out


FIXED_LAGRANGE = _fixed_lagrange_types()
meshio_to_vtk_type.update({k: v[0] for k, v in FIXED_LAGRANGE.items()})


def vtk_to_meshio_order(vtk_type, dtype=int):
    """Node permutation from VTK's order into meshio++'s, or ``None`` (identity).

    Only the axis-aligned cells differ: ``VTK_PIXEL`` (8) and ``VTK_VOXEL`` (11),
    which image data becomes when it is cast to an unstructured grid, list
    their corners x fastest, and are read as a ``quad`` and a ``hexahedron``.

    The linear wedge used to be permuted with
    ``[0, 2, 1, 3, 5, 4]``, after the ``vtkWedge`` documentation's statement
    that its (0, 1, 2) face's normal points outward; VTK's own reference
    element ``(0,0,0), (1,0,0), (0,1,0)`` / ``(0,0,1), (1,0,1), (0,1,1)``, its
    face table (base face ``[0, 2, 1]``), its interpolation Jacobian and the
    verdict volume ParaView's Mesh Quality reports all agree with Gmsh's prism
    instead, so the permutation turned every wedge inside out.
    """
    if vtk_type == 8:
        return np.array([0, 1, 3, 2], dtype=dtype)
    if vtk_type == 11:
        return np.array([0, 1, 3, 2, 4, 5, 7, 6], dtype=dtype)
    return None


def meshio_to_vtk_order(meshio_type, dtype=int):
    """Node permutation from meshio++'s order into VTK's, or ``None`` (identity):
    ``rows[:, perm]`` is the VTK connectivity. Only the fixed-order types of
    :data:`FIXED_LAGRANGE` have one (Gmsh's order into VTK Lagrange's); see
    :func:`vtk_to_meshio_order` for the linear wedge."""
    fixed = FIXED_LAGRANGE.get(meshio_type)
    if fixed is None:
        return None
    from ._lagrange import gmsh_to_vtk_order

    perm = gmsh_to_vtk_order(fixed[1], fixed[2])
    if (perm == np.arange(len(perm))).all():
        return None
    return perm.astype(dtype)


#: The VTK types :func:`split_cells` takes apart: empty cells, poly-vertices,
#: poly-lines and triangle strips.
SPLIT_TYPES = (0, 2, 4, 6)


def poly_cell_types(kind, sizes):
    """The VTK types of a PolyData section's cells, from their node counts.

    ``kind`` is VTK's order of the sections: 0 vertices, 1 lines, 2 polygons,
    3 strips."""
    sizes = np.asarray(sizes)
    if kind == 0:
        types = np.where(sizes == 1, 1, 2)
    elif kind == 1:
        types = np.where(sizes == 2, 3, 4)
    elif kind == 2:
        types = np.where(sizes == 3, 5, np.where(sizes == 4, 9, 7))
    else:
        types = np.full(sizes.shape, 6)
    return types.astype(np.int64)


def split_cells(connectivity, offsets, types):
    """Take apart the cells meshio++ has no type for (the twin of the core's
    ``detail/vtk_split.hpp``): a poly-vertex becomes its ``vertex`` cells, a
    poly-line its ``line`` cells and a triangle strip its ``triangle`` cells;
    an empty cell becomes nothing.

    Returns ``(connectivity, offsets, types, parent)``, ``parent[i]`` being the
    file cell that cell ``i`` is a part of, or ``None`` if there is none to take
    apart. ``offsets`` are end offsets.
    """
    types = np.asarray(types)
    if not np.isin(types, SPLIT_TYPES).any():
        return None
    connectivity = np.asarray(connectivity)
    conn, sizes, out_types, parent = [], [], [], []
    start = 0
    for c, (vtk_type, end) in enumerate(zip(types.tolist(), np.asarray(offsets))):
        nodes = connectivity[start : int(end)]
        start = int(end)
        if vtk_type not in SPLIT_TYPES:
            rows = nodes.reshape(1, -1)
        elif vtk_type == 2:
            rows = nodes.reshape(-1, 1)
        elif vtk_type == 4:
            rows = np.column_stack([nodes[:-1], nodes[1:]])
        elif vtk_type == 6:
            rows = np.column_stack([nodes[:-2], nodes[1:-1], nodes[2:]])
            # Every other triangle of a strip runs the other way round.
            rows[1::2, :2] = rows[1::2, 1::-1]
        else:
            continue
        conn.append(rows.reshape(-1))
        sizes += [rows.shape[1]] * len(rows)
        out_types += [vtk_type - (vtk_type in SPLIT_TYPES)] * len(rows)
        parent += [c] * len(rows)
    return (
        np.concatenate(conn) if conn else connectivity[:0],
        np.cumsum(sizes, dtype=np.int64),
        np.asarray(out_types, dtype=types.dtype),
        np.asarray(parent, dtype=np.int64),
    )


def vtk_cells_from_data(connectivity, offsets, types, cell_data_raw):
    # Translate it into the cells array.
    # `connectivity` is a one-dimensional vector with
    # (p00, p01, ... ,p0k, p10, p11, ..., p1k, ...
    # `offsets` is a pointer array that points to the first position of p0, p1, etc.
    if len(offsets) != len(types):
        raise ReadError(f"len(offsets) != len(types) ({len(offsets)} != {len(types)})")

    split = split_cells(connectivity, offsets, types)
    if split is not None:
        connectivity, offsets, types, parent = split
        cell_data_raw = {k: np.asarray(v)[parent] for k, v in cell_data_raw.items()}

    # A grid with no cells (an empty piece of a partitioned file) has no blocks.
    if len(types) == 0:
        return [], {}

    # identify cell blocks
    breaks = np.nonzero(types[:-1] != types[1:])[0] + 1
    # all cells with indices between start[k] and end[k] have the same type
    start_end = list(
        zip(
            np.concatenate([[0], breaks]),
            np.concatenate([breaks, [len(types)]]),
        )
    )

    cells = []
    cell_data = {}

    for start, end in start_end:
        try:
            meshio_type = vtk_to_meshio_type[types[start]]
        except KeyError:
            warn(
                f"File contains cells that meshio cannot handle (type {types[start]})."
            )
            continue

        # cells with varying number of points
        special_cells = [
            "polygon",
            "VTK_LAGRANGE_CURVE",
            "VTK_LAGRANGE_TRIANGLE",
            "VTK_LAGRANGE_QUADRILATERAL",
            "VTK_LAGRANGE_TETRAHEDRON",
            "VTK_LAGRANGE_HEXAHEDRON",
            "VTK_LAGRANGE_WEDGE",
            "VTK_LAGRANGE_PYRAMID",
            "VTK_BEZIER_CURVE",
            "VTK_BEZIER_TRIANGLE",
            "VTK_BEZIER_QUADRILATERAL",
            "VTK_BEZIER_TETRAHEDRON",
            "VTK_BEZIER_HEXAHEDRON",
            "VTK_BEZIER_WEDGE",
            "VTK_BEZIER_PYRAMID",
        ]
        if meshio_type in special_cells:
            # Polygons have unknown and varying number of nodes per cell.

            # Index where the previous block of cells stopped. Needed to know the number
            # of nodes for the first cell in the block.
            first_node = 0 if start == 0 else offsets[start - 1]

            # Start off the cell-node relation for each cell in this block
            start_cn = np.hstack((first_node, offsets[start:end]))
            # Find the size of each cell except the last
            sizes = np.diff(start_cn)

            # find where the cell blocks start and end
            b = np.diff(sizes)
            c = np.concatenate([[0], np.nonzero(b != 0)[0] + 1, [len(sizes)]])

            # Loop over all cell sizes, find all cells with this size, and assign
            # connectivity
            for cell_block_start, cell_block_end in zip(c, c[1:]):
                items = np.arange(cell_block_start, cell_block_end)
                sz = sizes[cell_block_start]

                new_order = vtk_to_meshio_order(types[start], dtype=offsets.dtype)
                if new_order is None:
                    new_order = np.arange(sz, dtype=offsets.dtype)
                new_order -= sz

                indices = np.add.outer(start_cn[items + 1], new_order)
                cells.append(CellBlock(meshio_type, connectivity[indices]))

                # Store cell data for this set of cells
                for name, d in cell_data_raw.items():
                    if name not in cell_data:
                        cell_data[name] = []
                    cell_data[name].append(d[start + items])
        else:
            # Non-polygonal cell. Same number of nodes per cell makes everything easier.
            n = num_nodes_per_cell.get(meshio_type)
            if n is None:
                raise ReadError(f"VTK: '{meshio_type}' cells need their faces")
            if np.any(np.diff(offsets[start:end], prepend=offsets[start] - n) != n):
                raise ReadError(f"VTK: a '{meshio_type}' cell does not have {n} nodes")

            new_order = vtk_to_meshio_order(types[start], dtype=offsets.dtype)
            if new_order is None:
                new_order = np.arange(n, dtype=offsets.dtype)
            new_order -= n

            indices = np.add.outer(offsets[start:end], new_order)
            cells.append(CellBlock(meshio_type, connectivity[indices]))
            for name, d in cell_data_raw.items():
                if name not in cell_data:
                    cell_data[name] = []
                cell_data[name].append(d[start:end])

    return cells, cell_data


class Info:
    """Info Container for the VTK reader."""

    def __init__(self):
        self.points = None
        self.field_data = {}
        self.cell_data_raw = {}
        self.point_data = {}
        self.dataset = {}
        self.poly = {}
        self.connectivity = None
        self.offsets = None
        self.types = None
        self.active = None
        self.is_ascii = False
        self.split = []
        self.num_items = 0
        # One of the problem in reading VTK files are POINT_DATA and CELL_DATA fields.
        # They can contain a number of SCALARS+LOOKUP_TABLE tables, without giving and
        # indication of how many there are. Hence, SCALARS must be treated like a
        # first-class section.  To associate it with POINT/CELL_DATA, we store the
        # `active` section in this variable.
        self.section = None


# VTK 9.1 swapped the nodes of edges 10 and 11 of its higher-order hexahedra
# (both run along the third direction) and marks files in the new order by
# version: XML 2.2 and later, legacy 5.1. meshio++ holds the new order, so a
# reader converts an older file and a writer of an older version converts on
# the way out (the twin of the core's detail/vtk_hex_order.hpp). The swap is
# its own inverse.
HEX_ORDER_TYPES = (72, 79)  # VTK_LAGRANGE_HEXAHEDRON, VTK_BEZIER_HEXAHEDRON


def hex_swap_edges(nodes, degrees=None):
    """Swap edges 10 and 11 of one higher-order hexahedron in place; False when
    the degrees (given, or from the node count) do not explain its size."""
    n = len(nodes)
    if degrees is None:
        q = int(round(n ** (1.0 / 3.0)))
        p = (q - 1, q - 1, q - 1)
    else:
        p = tuple(int(d) for d in degrees)
    if min(p) < 1 or (p[0] + 1) * (p[1] + 1) * (p[2] + 1) != n:
        return False
    m = p[2] - 1
    s = 8 + 4 * (p[0] - 1) + 4 * (p[1] - 1) + 2 * m
    a = nodes[s : s + m].copy()
    nodes[s : s + m] = nodes[s + m : s + 2 * m]
    nodes[s + m : s + 2 * m] = a
    return True


def hex_swap_stream(conn, offsets, types, degrees, what):
    """Swap edges 10 and 11 of every higher-order hexahedron of a VTK cell
    stream (``offsets`` are end offsets into ``conn``, changed in place);
    ``degrees`` is the ``HigherOrderDegrees`` cell array or None."""
    types = np.asarray(types).reshape(-1)
    if degrees is not None:
        degrees = np.asarray(degrees).reshape(-1)
        degrees = degrees.reshape(-1, 3) if degrees.size == 3 * len(types) else None
    warned = False
    for c in np.flatnonzero(np.isin(types, HEX_ORDER_TYPES)):
        start = 0 if c == 0 else int(offsets[c - 1])
        end = int(offsets[c])
        if end > start and not hex_swap_edges(
            conn[start:end], None if degrees is None else degrees[c]
        ):
            if not warned:
                warn(
                    f"{what}: a higher-order hexahedron of {end - start} nodes in a file "
                    "older than VTK 9.1 has no degrees that explain its size; its edge "
                    "order is left as written"
                )
                warned = True


class FaceTable:
    """The four-array face table of a polyhedral write (the twin of the core's
    ``VtkFaceTable``): faces in file order, and the cells' face ids.

    With ``share`` a face already in the table is referenced instead of stored
    again: as ``n`` when its nodes run the same way round, as ``-(n + 1)`` when
    they run the other way. Two faces are the same only when one is a rotation of
    the other or of its reverse.
    """

    def __init__(self, share):
        self._share = share
        self._seen = {}
        self._rows = []
        self._to_faces = []

    def add(self, face):
        """Add the next face of the current cell."""
        if self._share:
            ring = [int(n) for n in face]
            forward, backward = (self._from_smallest(r) for r in (ring, ring[::-1]))
            if forward in self._seen:
                self._to_faces.append(self._seen[forward])
                return
            if backward in self._seen:
                self._to_faces.append(-(self._seen[backward] + 1))
                return
            self._seen[forward] = len(self._rows)
        self._to_faces.append(len(self._rows))
        self._rows.append(np.asarray(face, dtype=np.int64))

    def arrays(self):
        """``(connectivity, offsets, to_faces)``; the offsets start at 0."""
        rows = self._rows
        return (
            np.concatenate(rows) if rows else np.zeros(0, dtype=np.int64),
            np.cumsum([0] + [len(r) for r in rows], dtype=np.int64),
            np.asarray(self._to_faces, dtype=np.int64),
        )

    @staticmethod
    def _from_smallest(ring):
        at = ring.index(min(ring)) if ring else 0
        return tuple(ring[at:] + ring[:at])
