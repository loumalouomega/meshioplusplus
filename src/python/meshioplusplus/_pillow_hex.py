"""Insert a sheet of hexahedra under a skin (roadmap 16.4.2). See
``doc/pillow_hex.md``.

The C++ core does the work; there is no numpy twin.
"""

from __future__ import annotations

from ._extrude import _core_module, _count

__all__ = ["pillow_hex"]


def pillow_hex(
    mesh,
    *,
    region: str = "",
    thickness: float = 0.3,
    iterations: int = 3,
    rings: int = 4,
    hold_interfaces: bool = True,
    record_layer: bool = False,
    return_report: bool = False,
):
    """Insert a sheet of hexahedra under a skin.

    Double the points of the skin of a set of hexahedra, shrink the set away
    from it and fill the gap with one hexahedron per face, then optimise around
    the sheet.

    :param mesh: the mesh.
    :param region: a cell or side region to pillow; empty for the whole skin.
    :param thickness: the sheet's thickness over the shortest edge at a point;
        in (0, 0.5).
    :param iterations: rounds of optimisation; 0 leaves the points where they
        were put.
    :param rings: edges from the sheet the optimisation reaches.
    :param hold_interfaces: keep the points between cells of different cell
        regions or blocks.
    :param record_layer: attach ``pillow:layer`` cell data.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_pillows``,
        ``num_new_points``, ``num_added``, ``num_multi_face_before``,
        ``num_multi_face_after``, ``min_scaled_jacobian_before``,
        ``min_scaled_jacobian_after`` and ``warnings``.
    :raises ValueError: for a mesh without hexahedra, an unsuitable region, a
        skin that meets itself along an edge or a bad option.
    """
    prefix = "meshio++: pillow_hex: "
    res = _core_module("pillow_hex").pillow_hex(
        mesh,
        region=str(region),
        thickness=float(thickness),
        iterations=_count(iterations, "iterations", prefix),
        rings=_count(rings, "rings", prefix),
        hold_interfaces=bool(hold_interfaces),
        record_layer=bool(record_layer),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
