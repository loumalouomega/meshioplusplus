"""Integration points, averaging methods and through-thickness profiles
(roadmap 20.34).  No Qt."""

from __future__ import annotations

import numpy as np

_G = 1 / 3**0.5
_QUAD = np.array([(-_G, -_G), (_G, -_G), (_G, _G), (-_G, _G)])


def _quad_shape(x, y):
    return (
        np.array(
            [(1 - x) * (1 - y), (1 + x) * (1 - y), (1 + x) * (1 + y), (1 - x) * (1 + y)]
        )
        / 4
    )


def quadrature_points(points, cells, kind: str) -> list:
    """Every point with its parent, local coordinates and weight."""
    pts = np.asarray(points, float)
    out = []
    for e, row in enumerate(np.asarray(cells)):
        x = pts[row]
        if kind == "quad":
            rule = [(tuple(p), 1.0, _quad_shape(*p)) for p in _QUAD]
        elif kind == "triangle":
            bary = [(1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3)]
            rule = [(p, 1 / 6, np.array([1 - p[0] - p[1], p[0], p[1]])) for p in bary]
        else:
            raise ValueError("quadrature points are known for triangle and quad")
        for k, (local, weight, n) in enumerate(rule):
            out.append(
                dict(
                    element=e,
                    point=k,
                    local=list(local),
                    weight=weight,
                    position=(n @ x).tolist(),
                )
            )
    return out


def extrapolate_quad(sample_values) -> np.ndarray:
    """Corner values from the four Gauss samples of a bilinear quad."""
    a = np.array([_quad_shape(*p) for p in _QUAD])
    return np.linalg.solve(a, np.asarray(sample_values, float))


def compare_methods(cells, sample_values, n_points: int, material=None) -> dict:
    """Raw, element mean, extrapolated and nodally averaged values.  With a
    ``material`` per cell the jump between materials is kept."""
    cells = np.asarray(cells)
    values = np.asarray(sample_values, float)
    material = [0] * len(cells) if material is None else list(material)
    element = values.mean(axis=1)
    corners = (
        np.array([extrapolate_quad(v) for v in values])
        if cells.shape[1] == 4 and values.shape[1] == 4
        else np.repeat(element[:, None], cells.shape[1], axis=1)
    )
    nodal: dict = {}
    contributions: dict = {}
    for e, row in enumerate(cells):
        for k, n in enumerate(row):
            contributions.setdefault(int(n), []).append(
                dict(
                    element=e,
                    material=material[e],
                    value=float(corners[e, k]),
                    weight=1.0,
                )
            )
    groups = sorted(set(material))
    for g in groups:
        field = np.full(n_points, np.nan)
        for n, items in contributions.items():
            mine = [c["value"] for c in items if c["material"] == g]
            if mine:
                field[n] = np.mean(mine)
        nodal[g] = field
    return dict(
        raw=values,
        element=element,
        extrapolated=corners,
        nodal=nodal,
        contributions=contributions,
        method="extrapolate, then average per material",
    )


def inspect_node(result, node: int) -> dict:
    """Who contributes at a node, and what averaging across materials would
    hide."""
    items = result["contributions"].get(int(node), [])
    materials = sorted({c["material"] for c in items})
    return dict(
        node=int(node),
        contributions=items,
        per_material={g: float(result["nodal"][g][node]) for g in materials},
        excluded=[c["element"] for c in items if len(materials) > 1],
    )


def gradient_of_linear_patch(points, values) -> np.ndarray:
    """Least-squares gradient of nodal values over a patch."""
    p = np.asarray(points, float)[:, :2]
    a = np.column_stack([p, np.ones(len(p))])
    coef, *_ = np.linalg.lstsq(a, np.asarray(values, float), rcond=None)
    return coef[:2]


def through_thickness(
    z,
    values,
    *,
    side: str = "bottom",
    layer: int | None = None,
    ply=None,
    normal=(0, 0, 1),
) -> dict:
    """A profile with its side, layer, ply and normal kept beside it."""
    order_ = np.argsort(z)
    if side == "top":
        order_ = order_[::-1]
    elif side != "bottom":
        raise ValueError("side is bottom or top")
    return dict(
        z=np.asarray(z, float)[order_].tolist(),
        values=np.asarray(values, float)[order_].tolist(),
        side=side,
        layer=layer,
        ply=ply,
        normal=list(map(float, normal)),
    )
