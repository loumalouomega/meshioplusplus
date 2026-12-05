"""
Integration-point rules in meshio++'s ``[0, 1]`` reference frame (roadmap 8.3).

The Python twin of ``reference_corner_coords``, ``fit_reference_affine`` and
``set_ip_rule`` in ``src/cpp/src/detail/integration_points.hpp``. A format
whose Gauss points are given in its own reference element (MED's ``[-1, 1]``
cube, Abaqus' and LS-DYNA's isoparametric coordinates) maps them here through
the affine map between the two elements' corners, and attaches them as

    field_data["meshio:ip_coords:<name>:<cell_type>"] = float64[points, dim]
    field_data["meshio:ip_weights:<name>:<cell_type>"] = float64[points]

beside ``field_data["meshio:ip:<name>"] = [points, width, rule_id]``.
"""

import numpy as np

__all__ = [
    "reference_corners",
    "fit_reference_affine",
    "ip_coords_key",
    "ip_weights_key",
    "set_ip_rule",
]

_HEX = [
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
]
_CORNERS = {
    "line": [(0,), (1,)],
    "triangle": [(0, 0), (1, 0), (0, 1)],
    "quad": [(0, 0), (1, 0), (1, 1), (0, 1)],
    "tetra": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
    "hexahedron": _HEX,
    "wedge": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)],
    "pyramid": [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1)],
}
# The cell types with a reference element in detail/reference_element.hpp
# (`reference_element_info`), by the shape of their corners.
_FAMILY = {
    "line": "line",
    "line3": "line",
    "triangle": "triangle",
    "triangle6": "triangle",
    "quad": "quad",
    "quad8": "quad",
    "quad9": "quad",
    "tetra": "tetra",
    "tetra10": "tetra",
    "hexahedron": "hexahedron",
    "hexahedron20": "hexahedron",
    "hexahedron27": "hexahedron",
    "wedge": "wedge",
    "pyramid": "pyramid",
}


def reference_corners(cell_type):
    """The corners of ``cell_type``'s reference element in meshio++'s ``[0, 1]``
    frame and node order, as a ``(corners, dim)`` float array, or ``None``."""
    family = _FAMILY.get(cell_type)
    if family is None:
        return None
    return np.asarray(_CORNERS[family], dtype=np.float64)


def fit_reference_affine(src, dst, tol=1e-9):
    """The affine map ``y = A x + b`` taking the reference nodes ``src`` to
    ``dst`` (same count and correspondence), as ``(A, b, abs(det A))``, or
    ``None`` when the two node sets are not affine images of each other."""
    src = np.asarray(src, dtype=np.float64)
    dst = np.asarray(dst, dtype=np.float64)
    if src.ndim != 2 or src.shape != dst.shape or src.shape[0] < src.shape[1] + 1:
        return None
    dim = src.shape[1]
    x = np.hstack([src, np.ones((src.shape[0], 1))])
    coef, *_ = np.linalg.lstsq(x, dst, rcond=None)
    a = coef[:dim].T
    b = coef[dim]
    det = abs(float(np.linalg.det(a)))
    if not np.isfinite(det) or det <= 0.0:
        return None
    scale = max(
        float(np.abs(src).max(initial=0.0)), float(np.abs(dst).max(initial=0.0))
    )
    if np.abs(src @ a.T + b - dst).max() > tol * (1.0 + scale):
        return None
    return a, b, det


def ip_coords_key(name, cell_type):
    return f"meshio:ip_coords:{name}:{cell_type}"


def ip_weights_key(name, cell_type):
    return f"meshio:ip_weights:{name}:{cell_type}"


def set_ip_rule(field_data, name, cell_type, points, weights):
    """Attach a rule's ``[0, 1]`` points and weights to ``field_data``."""
    field_data[ip_coords_key(name, cell_type)] = np.asarray(points, dtype=np.float64)
    field_data[ip_weights_key(name, cell_type)] = np.asarray(weights, dtype=np.float64)
