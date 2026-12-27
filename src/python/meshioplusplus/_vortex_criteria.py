"""Vortex criteria and the wall shear stress of a velocity field (roadmap 15.7).

``vortex_criteria(mesh, "U")`` differentiates the velocity once per cell and
writes the Q-criterion, lambda2, the discriminant Delta, the enstrophy and the
normalized helicity, and on request the viscous shear stress on the walls. See
``doc/vortex_criteria.md``.

The C++ core does the work; a pure-numpy reference stands in for it without the
extension (not for ``wall_facets``, nor for the walls of a mesh with ragged
cells).
"""

from __future__ import annotations

import numpy as np

from ._data_average import (
    _cell_node_lists,
    _pad3,
    cell_data_to_point_data,
    point_data_to_cell_data,
)
from ._fallback import core_op_declined
from ._gradient import _apply_operator, gradient

__all__ = ["vortex_criteria", "VORTEX_CRITERIA"]

_PREFIX = "meshio++: vortex_criteria: "

#: The criteria, in the order they are written.
VORTEX_CRITERIA = ("q", "lambda2", "delta", "enstrophy", "helicity", "wall_shear")
_ALIASES = {"q_criterion": "q", "normalized_helicity": "helicity"}
_RAW = "__vortex_gradient__"
_MEAN = "__vortex_mean__"


def _criteria_names(criteria):
    """The requested criteria, canonical and in writing order."""
    if criteria is None:
        return VORTEX_CRITERIA[:5]
    names = [criteria] if isinstance(criteria, str) else list(criteria)
    wanted = set()
    for name in names:
        key = str(name).replace("-", "_")
        key = _ALIASES.get(key, key)
        if key == "all":
            wanted.update(VORTEX_CRITERIA)
        elif key in VORTEX_CRITERIA:
            wanted.add(key)
        else:
            raise ValueError(
                f"{_PREFIX}unknown criterion '{name}' (expected 'q', 'lambda2', "
                "'delta', 'enstrophy', 'helicity', 'wall_shear' or 'all')"
            )
    if not wanted:
        raise ValueError(f"{_PREFIX}select at least one criterion")
    return tuple(n for n in VORTEX_CRITERIA if n in wanted)


def _criterion(name, grad, mean):
    """One criterion of ``(cells, components, 3)`` gradients."""
    nc = grad.shape[1]
    if name in ("q", "lambda2"):
        operator = "q_criterion" if name == "q" else "lambda2"
        return _apply_operator(operator, grad, nc)[:, 0]
    if name == "delta":
        q = _apply_operator("q_criterion", grad, nc)[:, 0]
        det = np.linalg.det(grad) if nc == 3 else np.zeros(len(grad))
        return (q / 3.0) ** 3 + 0.25 * det**2
    curl = _apply_operator("curl", grad, nc)
    if name == "enstrophy":
        return 0.5 * (curl**2).sum(axis=1)
    u = _pad3(mean)
    scale = np.linalg.norm(u, axis=1) * np.linalg.norm(curl, axis=1)
    safe = np.where(scale > 0.0, scale, 1.0)
    return np.where(scale > 0.0, np.clip((u * curl).sum(axis=1) / safe, -1.0, 1.0), 0.0)


def _wall_facets(mesh, regions, dim):
    """The wall facets ``(cell, local facet)``, sorted."""
    from ._facets import FacetIndex
    from ._mesh import topological_dimension

    if regions:
        rows = []
        for name in regions:
            found = [r for r in mesh.regions if r.name == name and r.kind == "side"]
            if not found:
                other = any(r.name == name for r in mesh.regions)
                raise ValueError(
                    f"{_PREFIX}no side region named '{name}'"
                    + (" (walls are Side regions)" if other else "")
                )
            rows += [tuple(e) for e in np.asarray(found[0].entries).tolist()]
        return sorted(set(rows))
    index = FacetIndex(mesh, solid_faces=dim == 3, surface_edges=dim == 2)
    first, base = [], 0
    for block in mesh.cells:
        first.append((base, topological_dimension.get(block.type, -1) == dim))
        base += len(block)
    starts = np.array([f[0] for f in first])
    out = []
    for hit in index._map.values():
        if hit.count == 1:
            block = int(np.searchsorted(starts, hit.first[0], side="right")) - 1
            if first[block][1]:
                out.append(hit.first)
    return sorted(out)


def _wall_shear(mesh, velocity, viscosity, regions):
    """``(shear, magnitude, report)`` at the points."""
    from ._facets import facet_nodes
    from ._gradient import _corner_count, _mesh_dimension
    from ._patch_recovery import recover_gradient

    if any(isinstance(b.data, list) for b in mesh.cells):
        raise NotImplementedError(
            "vortex_criteria: the walls of ragged cells are C++-core only"
        )
    dim = _mesh_dimension(mesh)
    if dim < 2:
        raise ValueError(f"{_PREFIX}the wall shear needs 2-D or 3-D cells")
    points = _pad3(mesh.points)
    facets = _wall_facets(mesh, regions, dim)
    nodal, _, _ = recover_gradient(mesh, velocity, dim)
    grad = np.zeros((len(points), 3, 3))
    grad[:, : nodal.shape[1], :] = nodal
    centroids = np.array(
        [points[ids].mean(axis=0) for b in mesh.cells for ids in _cell_node_lists(b)]
    )
    force, area_total, done = np.zeros(3), 0.0, 0
    shear, weight = np.zeros((len(points), 3)), np.zeros(len(points))
    for cell, local in facets:
        found = facet_nodes(mesh, cell, local)
        if found is None:
            continue
        ids = np.asarray(found[1][: _corner_count(found[0])], dtype=np.int64)
        x = points[ids]
        inward = centroids[cell] - x.mean(axis=0)
        if len(ids) == 2:
            t = x[1] - x[0]
            area = np.linalg.norm(t)
            normal = inward - t * (inward @ t) / (t @ t) if area > 0.0 else inward * 0
        else:
            normal = np.cross(x[1:-1] - x[0], x[2:] - x[0]).sum(axis=0)
            area = 0.5 * np.linalg.norm(normal)
            if normal @ inward < 0.0:
                normal = -normal
        length = np.linalg.norm(normal)
        g = grad[ids].mean(axis=0)
        if not (area > 0.0 and length > 0.0 and np.isfinite(g).all()):
            continue
        normal = normal / length
        traction = viscosity * (g + g.T) @ normal
        tau = traction - normal * (traction @ normal)
        done += 1
        area_total += area
        force += area * tau
        shear[ids] += area * tau
        weight[ids] += area
    with np.errstate(invalid="ignore", divide="ignore"):
        shear = np.where(weight[:, None] > 0.0, shear / weight[:, None], np.nan)
    report = {
        "num_wall_facets": done,
        "num_wall_skipped": len(facets) - done,
        "wall_area": float(area_total),
        "wall_force": tuple(float(f) for f in force),
    }
    return shear, np.linalg.norm(shear, axis=1), report


def _vortex_criteria_py(
    mesh, velocity, names, method, location, viscosity, wall_regions, overwrite
):
    """Pure-numpy reference; ``(mesh, report)``."""
    if velocity in mesh.point_data:
        shape = np.shape(mesh.point_data[velocity])
        nc = int(np.prod(shape[1:], dtype=int))
        if nc not in (2, 3):
            raise ValueError(
                f"{_PREFIX}'{velocity}' has {nc} components; a velocity has 2 or 3"
            )
    volume = [n for n in names if n != "wall_shear"]
    outputs = [(f"vortex:{n}", location == "point") for n in volume]
    if "wall_shear" in names:
        outputs += [("vortex:wall_shear", True), ("vortex:tau_w", True)]
    for name, point in outputs:
        data = mesh.point_data if point else mesh.cell_data
        if name in data and not overwrite:
            raise ValueError(
                f"{_PREFIX}'{name}' already exists in "
                f"{'point_data' if point else 'cell_data'} (pass overwrite=True to "
                "replace it)"
            )
    raw, counts = gradient(
        mesh,
        velocity,
        method=method,
        output=_RAW,
        overwrite=True,
        return_report=True,
    )
    out = mesh.copy()
    if volume:
        mean = point_data_to_cell_data(
            mesh, keys=[velocity], prefix=_MEAN, overwrite=True
        ).cell_data[_MEAN + velocity]
        for name in volume:
            blocks = []
            for g, u in zip(raw.cell_data[_RAW], mean):
                g = np.asarray(g, dtype=float).reshape(len(g), -1, 3)
                ok = np.isfinite(g[:, 0, 0])
                values = _criterion(
                    name,
                    np.where(ok[:, None, None], g, 0.0),
                    np.asarray(u, dtype=float).reshape(len(g), -1),
                )
                blocks.append(np.where(ok, values, np.nan))
            key = f"vortex:{name}"
            if location == "point":
                holder = mesh.copy()
                holder.cell_data = {key: blocks}
                averaged = cell_data_to_point_data(holder, keys=[key], overwrite=True)
                out.point_data[key] = averaged.point_data[key]
            else:
                out.cell_data[key] = blocks
    report = {
        "num_skipped": counts["num_skipped"],
        "num_fallback": counts["num_fallback"],
        "num_wall_facets": 0,
        "num_wall_skipped": 0,
        "wall_area": 0.0,
        "wall_force": (0.0, 0.0, 0.0),
    }
    if "wall_shear" in names:
        shear, tau, walls = _wall_shear(
            mesh, mesh.point_data[velocity], viscosity, wall_regions
        )
        out.point_data["vortex:wall_shear"] = shear
        out.point_data["vortex:tau_w"] = tau
        report.update(walls)
    return out, report


def vortex_criteria(
    mesh,
    velocity: str,
    criteria=None,
    *,
    method: str = "green-gauss",
    location: str = "cell",
    viscosity: float = 1.0,
    wall_regions=None,
    wall_facets: bool = False,
    overwrite: bool = False,
    return_report: bool = False,
):
    """Vortex criteria and wall shear stress of a velocity field, from one
    gradient per cell.

    With ``G`` the velocity gradient, ``S`` and ``W`` its symmetric and
    antisymmetric parts and ``w`` the vorticity:

    - ``"q"``: ``(|W|^2 - |S|^2) / 2`` (Hunt, Wray and Moin);
    - ``"lambda2"``: the middle eigenvalue of ``S^2 + W^2`` (Jeong and Hussain);
    - ``"delta"``: ``(Q / 3)^3 + (det G / 2)^2``, positive where the velocity
      swirls (Chong, Perry and Cantwell);
    - ``"enstrophy"``: ``|w|^2 / 2``;
    - ``"helicity"``: the cosine of the angle between velocity and vorticity;
    - ``"wall_shear"``: the viscous traction ``2 mu S n`` less its normal part,
      ``n`` the wall's normal into the fluid, from gradients recovered at the
      wall's points.

    :param velocity: the 2- or 3-component ``point_data`` field.
    :param criteria: a name or several, or ``"all"``; ``None`` is every one but
        the wall shear.
    :param method: ``"green-gauss"`` or ``"least-squares"``, as ``gradient``.
    :param location: where the criteria go: ``"cell"`` or ``"point"``.
    :param viscosity: the dynamic viscosity of the wall shear.
    :param wall_regions: a ``side`` region's name or several; ``None`` is every
        outer facet of the mesh.
    :param wall_facets: also add the walls as cells with the stress of each
        facet and its owner (``meshio:side_of``).
    :param overwrite: allow replacing existing ``vortex:*`` arrays.
    :param return_report: also return ``{"num_skipped", "num_fallback",
        "num_wall_facets", "num_wall_skipped", "wall_area", "wall_force"}``.
    :returns: the mesh with ``vortex:q``, ``vortex:lambda2``, ``vortex:delta``,
        ``vortex:enstrophy``, ``vortex:helicity`` and, at the points,
        ``vortex:wall_shear`` and its length ``vortex:tau_w`` (NaN off the
        walls), or ``(mesh, report)``.
    :raises ValueError: on a missing or misshapen field, an unknown criterion or
        region, a negative viscosity, or an output that exists.
    """
    names = _criteria_names(criteria)
    regions = [wall_regions] if isinstance(wall_regions, str) else wall_regions
    regions = [str(r) for r in regions or ()]
    location = {"point_data": "point", "cell_data": "cell"}.get(location, location)
    if location not in ("point", "cell"):
        raise ValueError(f"{_PREFIX}the location is 'cell' or 'point'")
    if not (np.isfinite(viscosity) and viscosity >= 0.0):
        raise ValueError(f"{_PREFIX}the viscosity must not be negative")
    try:
        from . import _core

        res = _core.vortex_criteria(
            mesh,
            str(velocity),
            list(names),
            str(method),
            location,
            float(viscosity),
            regions,
            bool(wall_facets),
            bool(overwrite),
        )
        out = res.pop("mesh")
    except Exception as exc:
        if not core_op_declined(exc, "vortex_criteria"):
            raise
        if wall_facets:
            raise NotImplementedError(
                f"{_PREFIX}wall_facets needs the compiled meshioplusplus._core"
            ) from exc
        out, res = _vortex_criteria_py(
            mesh,
            str(velocity),
            names,
            method,
            location,
            float(viscosity),
            regions,
            overwrite,
        )
    return (out, res) if return_report else out
