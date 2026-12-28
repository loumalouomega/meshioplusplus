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


#: Samples per cell of the element families :func:`patch_recovery` supports.
PATCH_SAMPLES = {"triangle": 3, "quad": 4}


def patch_supported(kind: str, values) -> bool:
    """Whether a block's samples can enter a superconvergent patch."""
    return np.ndim(values) == 2 and np.shape(values)[1] == PATCH_SAMPLES.get(kind)


def _patch_value(x, values, node, bilinear: bool) -> float:
    """The least-squares (bi)linear polynomial of a patch, at its node."""
    rel = x - node
    h = float(np.sqrt((rel**2).sum(axis=1).max())) or 1.0
    # A patch of a surface lies in the plane of its two leading directions.
    axes = np.linalg.svd(rel - rel.mean(axis=0), full_matrices=False)[2][:2]
    s, t = (rel / h) @ axes.T[:, 0], (rel / h) @ axes.T[:, 1]
    columns = [np.ones(len(rel)), s, t] + ([s * t] if bilinear else [])
    return float(np.linalg.lstsq(np.column_stack(columns), values, rcond=None)[0][0])


def patch_recovery(points, blocks, material=None) -> dict:
    """Superconvergent patch recovery of integration-point samples.

    ``blocks`` lists ``(kind, connectivity, samples)``. Around each node a
    polynomial is fitted by least squares to the samples of the cells that
    share it (Zienkiewicz and Zhu 1992) and evaluated at the node, one material
    at a time; a patch of fewer than two cells takes the next ring of its
    material. Returns the nodal field per material, exact for a linear field.
    Raises ``ValueError`` for a block :func:`patch_supported` refuses."""
    points = np.asarray(points, float)
    rows, positions, values, quads = [], [], [], []
    for kind, conn, samples in blocks:
        samples = np.asarray(samples, float)
        if not patch_supported(kind, samples):
            raise ValueError(f"patch recovery does not support {kind} samples")
        width = samples.shape[1]
        located = quadrature_points(points, conn, kind)
        where = np.array([p["position"] for p in located]).reshape(-1, width, 3)
        rows += [np.asarray(row) for row in conn]
        positions += list(where)
        values += list(samples)
        quads += [kind == "quad"] * len(samples)
    material = [0] * len(rows) if material is None else list(material)
    around: dict = {}
    for e, row in enumerate(rows):
        for n in row:
            around.setdefault((material[e], int(n)), set()).add(e)
    out = {g: np.full(len(points), np.nan) for g in sorted(set(material))}
    for (g, n), cells in around.items():
        for _ in range(3):
            if len(cells) >= 2:
                break
            grown = {c for e in cells for k in rows[e] for c in around[(g, int(k))]}
            if grown == cells:
                break
            cells = grown
        chosen = sorted(cells)
        out[g][n] = _patch_value(
            np.concatenate([positions[e] for e in chosen]),
            np.concatenate([values[e] for e in chosen]),
            points[n],
            any(quads[e] for e in chosen) and len(chosen) >= 2,
        )
    return out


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
