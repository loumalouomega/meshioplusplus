"""Mortar matrices between two non-matching surfaces (roadmap 15.11).

``mortar_interface(slave, master)`` integrates the shape functions of two
surface meshes over the intersections of their facets, into the matrices that
carry a field across without losing its integral. See
``doc/mortar_interface.md``.

**C++-core only, with no numpy fallback** (the ``conservative_interpolate``
precedent).
"""

from __future__ import annotations

__all__ = ["mortar_interface"]


def mortar_interface(
    slave,
    master,
    *,
    slave_region: str | None = None,
    master_region: str | None = None,
    basis: str = "dual",
    max_gap: float = 0.0,
    normal_angle: float = 45.0,
    order: int = 0,
    return_quadrature: bool = False,
    sparse=None,
):
    """The mortar coupling between the points of two surfaces.

    Every pair of facets that face each other is clipped in the slave facet's
    plane and integrated: ``d = int psi_i N_j`` (slave x master points) and ``m =
    int psi_i N_k`` (slave x slave). With the dual basis ``m`` is diagonal and
    ``p = m^-1 d`` is the projection: ``p @ u_master`` is the field on the slave's
    points, with the same integral over the interface.

    :param slave, master: the meshes; each contributes its triangles and quads,
        or the outer facets of its volume cells.
    :param slave_region, master_region: a ``side`` or ``cell`` region that
        limits its surface.
    :param basis: ``"dual"`` (Wohlmuth's biorthogonal multipliers) or
        ``"standard"`` (the shape functions themselves; ``p`` has no entries).
    :param max_gap: the greatest distance between the surfaces along the slave's
        normal; 0 is a tenth of the longer of the two mean edges.
    :param normal_angle: the greatest angle between two facets, in degrees.
    :param order: the degree the quadrature is exact to; 0 picks it.
    :param return_quadrature: also return the quadrature points as a mesh of
        ``vertex`` cells with ``mortar:weight``, ``mortar:slave_cell``,
        ``mortar:master_cell``, ``mortar:xi_slave``, ``mortar:xi_master`` and
        ``mortar:gap``.
    :param sparse: how the matrices come back, as in ``mesh_operator``.
    :returns: ``{"p", "d", "m", "quadrature", "num_slave_facets",
        "num_master_facets", "num_pairs", "num_quadrature", "num_partial",
        "num_uncovered", "num_lumped", "slave_area", "master_area",
        "overlap_area", "gap", "max_gap"}``; ``quadrature`` is ``None`` unless
        asked for.
    :raises ValueError: on a region that does not exist or holds no surface, a
        mesh without facets, or an option out of range.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op
    from ._mesh_operator import _as_matrix

    res = _core_op("mortar_interface")(
        slave,
        master,
        str(slave_region or ""),
        str(master_region or ""),
        str(basis),
        float(max_gap),
        float(normal_angle),
        int(order),
        bool(return_quadrature),
    )
    matrices = {key: _as_matrix(res.pop(key), sparse) for key in ("p", "d", "m")}
    return {**matrices, **res}
