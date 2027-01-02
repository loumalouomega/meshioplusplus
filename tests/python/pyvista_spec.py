"""What each cell type becomes through ``to_pyvista`` and ``from_pyvista``.

``test_interop.py`` checks these declarations against the installed PyVista, one
cell per type with point and cell data; ``tools/gen_interop_table.py`` renders
them into ``doc/interop.md``. Neither the declarations nor the renderer imports
PyVista, so the page can be checked without it.
"""

from __future__ import annotations

import re

#: meshio++ types that come back as they went in, with the PyVista type.
EXACT = {
    "vertex": "VERTEX",
    "line": "LINE",
    "line3": "QUADRATIC_EDGE",
    "line4": "CUBIC_LINE",
    "triangle": "TRIANGLE",
    "triangle6": "QUADRATIC_TRIANGLE",
    "triangle7": "BIQUADRATIC_TRIANGLE",
    "quad": "QUAD",
    "quad6": "QUADRATIC_LINEAR_QUAD",
    "quad8": "QUADRATIC_QUAD",
    "quad9": "BIQUADRATIC_QUAD",
    "polygon": "POLYGON",
    "tetra": "TETRA",
    "tetra10": "QUADRATIC_TETRA",
    "hexahedron": "HEXAHEDRON",
    "hexahedron20": "QUADRATIC_HEXAHEDRON",
    "hexahedron24": "BIQUADRATIC_QUADRATIC_HEXAHEDRON",
    "hexahedron27": "TRIQUADRATIC_HEXAHEDRON",
    "wedge": "WEDGE",
    "wedge12": "QUADRATIC_LINEAR_WEDGE",
    "wedge15": "QUADRATIC_WEDGE",
    "wedge18": "BIQUADRATIC_QUADRATIC_WEDGE",
    "pyramid": "PYRAMID",
    "pyramid13": "QUADRATIC_PYRAMID",
    "penta_prism": "PENTAGONAL_PRISM",
    "hexa_prism": "HEXAGONAL_PRISM",
    "polyhedron": "POLYHEDRON",
}
for _family in ("LAGRANGE", "BEZIER"):
    for _shape in (
        "CURVE",
        "TRIANGLE",
        "QUADRILATERAL",
        "TETRAHEDRON",
        "HEXAHEDRON",
        "WEDGE",
        "PYRAMID",
    ):
        EXACT[f"VTK_{_family}_{_shape}"] = f"{_family}_{_shape}"

#: The fixed types of order 3 and more: the Lagrange cell of their shape, whose
#: node order they come back in.
LAGRANGE = {
    "line": "LAGRANGE_CURVE",
    "triangle": "LAGRANGE_TRIANGLE",
    "quad": "LAGRANGE_QUADRILATERAL",
    "tetra": "LAGRANGE_TETRAHEDRON",
    "hexahedron": "LAGRANGE_HEXAHEDRON",
    "wedge": "LAGRANGE_WEDGE",
}

#: meshio++ types that cannot go through, and why.
DROPPED = {
    "pyramid14": "VTK has no 14-node pyramid (its quadratic ones have 13 and 19)",
    "hexahedron1331": "no VTK type is registered for order 10",
}

#: PyVista types read as another meshio++ type, and why.
READ_AS = {
    "PIXEL": ("quad", "the corners are put in counter-clockwise order"),
    "VOXEL": ("hexahedron", "the corners are put in hexahedron order"),
    "POLY_VERTEX": ("vertex", "one for each of its nodes"),
    "POLY_LINE": ("line", "one for each of its segments"),
    "TRIANGLE_STRIP": ("triangle", "every other one turned round"),
}

#: PyVista types ``from_pyvista`` skips with a warning, and why.
_NO_COUNT = "no meshio++ type has a free number of nodes of this kind"
_NEVER = "VTK declares the id and implements no such cell"
SKIPPED = {
    "EMPTY_CELL": "has no nodes",
    "QUADRATIC_POLYGON": _NO_COUNT,
    "CONVEX_POINT_SET": _NO_COUNT,
    "TRIQUADRATIC_PYRAMID": "meshio++ has no 19-node pyramid",
}
for _name in (
    "PARAMETRIC_CURVE",
    "PARAMETRIC_SURFACE",
    "PARAMETRIC_TRI_SURFACE",
    "PARAMETRIC_QUAD_SURFACE",
    "PARAMETRIC_TETRA_REGION",
    "PARAMETRIC_HEX_REGION",
    "HIGHER_ORDER_CURVE",
    "HIGHER_ORDER_TRIANGLE",
    "HIGHER_ORDER_QUADRILATERAL",
    "HIGHER_ORDER_POLYGON",
    "HIGHER_ORDER_TETRAHEDRON",
    "HIGHER_ORDER_WEDGE",
    "HIGHER_ORDER_PYRAMID",
    "HIGHER_ORDER_HEXAHEDRON",
):
    SKIPPED[_name] = _NEVER


def expected(cell_type):
    """The type ``cell_type`` comes back as, or ``None`` when it is dropped."""
    if cell_type in DROPPED:
        return None
    if cell_type in EXACT:
        return cell_type
    shape = re.match("[a-z]+", cell_type).group()
    return f"VTK_{LAGRANGE[shape]}"
