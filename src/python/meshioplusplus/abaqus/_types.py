"""Abaqus element types and the meshio++ cells they map to.

The twin of ``detail/abaqus_types.hpp``, shared by the ``.inp`` reader and writer and the
``.fil`` reader.
"""

from __future__ import annotations

import re

from .._common import num_nodes_per_cell

abaqus_to_meshio_type = {
    "T2D2": "line",
    "T2D2H": "line",
    "T2D3": "line3",
    "T2D3H": "line3",
    "T3D2": "line",
    "T3D2H": "line",
    "T3D3": "line3",
    "T3D3H": "line3",
    "B21": "line",
    "B21H": "line",
    "B22": "line3",
    "B22H": "line3",
    "B31": "line",
    "B31H": "line",
    "B32": "line3",
    "B32H": "line3",
    "B33": "line",
    "B33H": "line",
    "FRAME2D": "line",
    "FRAME3D": "line",
    "CPS4": "quad",
    "CPS4R": "quad",
    "S4": "quad",
    "S4R": "quad",
    "S4RS": "quad",
    "S4RSW": "quad",
    "S4R5": "quad",
    "S8R": "quad8",
    "S8R5": "quad8",
    "S9R5": "quad9",
    "CPS3": "triangle",
    "STRI3": "triangle",
    "S3": "triangle",
    "S3R": "triangle",
    "S3RS": "triangle",
    "R3D3": "triangle",
    "STRI65": "triangle6",
    "C3D8": "hexahedron",
    "C3D8H": "hexahedron",
    "C3D8I": "hexahedron",
    "C3D8IH": "hexahedron",
    "C3D8R": "hexahedron",
    "C3D8RH": "hexahedron",
    "C3D20": "hexahedron20",
    "C3D20H": "hexahedron20",
    "C3D20R": "hexahedron20",
    "C3D20RH": "hexahedron20",
    "C3D4H": "tetra",
    "C3D4": "tetra",
    "C3D10": "tetra10",
    "C3D10H": "tetra10",
    "C3D10I": "tetra10",
    "C3D10M": "tetra10",
    "C3D10MH": "tetra10",
    "C3D6": "wedge",
    "C3D15": "wedge15",
    "CAX4P": "quad",
    "CPE6": "triangle6",
}

#: meshio++ cell type -> the element type a writer gives it, in space and in a plane. They are
#: general-purpose ones with displacements only, which CalculiX knows too but for ``STRI65``
#: (its ``S6``), ``S9R5`` and ``C3D5``.
meshio_to_abaqus_type = {
    "line": "B31",
    "line3": "B32",
    "triangle": "S3",
    "triangle6": "STRI65",
    "quad": "S4",
    "quad8": "S8R",
    "quad9": "S9R5",
    "tetra": "C3D4",
    "tetra10": "C3D10",
    "pyramid": "C3D5",
    "wedge": "C3D6",
    "wedge15": "C3D15",
    "hexahedron": "C3D8",
    "hexahedron20": "C3D20",
}
_PLANAR_TYPES = {
    "line": "B21",
    "line3": "B22",
    "triangle": "CPS3",
    "triangle6": "CPS6",
    "quad": "CPS4",
    "quad8": "CPS8",
}

# A family's prefix, which a digit follows: solids, surfaces and lines; the digit of the last
# group is the order of a line element, not its node count.
_SOLID = re.compile(r"(?:C3D|DC3D|AC3D|COH3D|SC|CSS|EC3D|CCL)(?=\d)")
_SURFACE = re.compile(
    r"(?:CPEG?|CPS|CAXA?|CGAX|DC2D|DCAX|AC2D|ACAX|COH2D|COHAX|M3D|R3D|SFM3D|D?S|STRI)(?=\d)"
)
_LINE = re.compile(r"(?:T[23]D|R2D|RAX|RB[23]D|DC1D)(?=\d)")
_LINE_ORDER = re.compile(r"(?:B[23]|PIPE[23]|ELBOW3|D?SAX)(?=\d)")
_SHAPES = (
    (
        _SOLID,
        {
            4: "tetra",
            5: "pyramid",
            6: "wedge",
            8: "hexahedron",
            10: "tetra10",
            13: "pyramid13",
            15: "wedge15",
            20: "hexahedron20",
        },
    ),
    (_SURFACE, {3: "triangle", 4: "quad", 6: "triangle6", 8: "quad8", 9: "quad9"}),
    (_LINE, {2: "line", 3: "line3"}),
    (_LINE_ORDER, {2: "line", 3: "line3"}),
)


def abaqus_cell_type(name, count):
    """The meshio++ type of an Abaqus element with ``count`` nodes, or ``None``.

    The twin of ``detail::abaqus_cell_type``: the table first, then the element family by
    prefix and the shape by node count.
    """
    t = abaqus_to_meshio_type.get(name)
    if t is not None and num_nodes_per_cell.get(t) == count:
        return t
    for family, shapes in _SHAPES:
        if family.match(name):
            return shapes.get(count)
    return None


def abaqus_named_cell_type(name):
    """The meshio++ type of an Abaqus element, its node count taken from ``name``: ``CPE8R``
    has eight nodes, ``B32`` is a beam of second order. ``None`` for an element without an
    equivalent or with a variable number of nodes (``C3D15V``). Twin of
    ``detail::abaqus_named_cell_type``.
    """
    t = abaqus_to_meshio_type.get(name)
    if t is not None:
        return t
    if name.endswith("V"):
        return None
    for family, shapes in _SHAPES:
        match = family.match(name)
        if match:
            count = int(re.match(r"\d+", name[match.end() :]).group())
            if family is _LINE_ORDER:
                count = {1: 2, 2: 3, 3: 2}.get(count)
            return shapes.get(count)
    return None


def written_type(cell_type, planar):
    """The element type of ``cell_type`` in a deck, or ``None``. Twin of
    ``detail::abaqus_written_type``."""
    if planar and cell_type in _PLANAR_TYPES:
        return _PLANAR_TYPES[cell_type]
    return meshio_to_abaqus_type.get(cell_type)
