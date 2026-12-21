"""Integration-point extrapolation and discontinuity checks (no Qt)."""

from __future__ import annotations

import numpy as np


def nodal_average(connectivity, cell_values, n_points):
    """Average element values at shared nodes; returns the nodal values and
    the per-node spread (max - min of the contributing elements)."""
    conn = np.asarray(connectivity)
    v = np.asarray(cell_values, float)
    total = np.zeros(n_points)
    count = np.zeros(n_points)
    lo = np.full(n_points, np.inf)
    hi = np.full(n_points, -np.inf)
    for c, x in zip(conn, v):
        total[c] += x
        count[c] += 1
        lo[c] = np.minimum(lo[c], x)
        hi[c] = np.maximum(hi[c], x)
    out = np.full(n_points, np.nan)
    used = count > 0
    out[used] = total[used] / count[used]
    spread = np.where(used, hi - lo, np.nan)
    return out, spread


def extrapolate_gauss_line(g1, g2):
    """Values at the end nodes of a 2-point Gauss line element."""
    s = np.sqrt(3)
    a = (1 + s) / 2
    return (a * g1 + (1 - a) * g2), ((1 - a) * g1 + a * g2)


def discontinuity_index(spread, values):
    """Spread relative to the local scale; large values flag locations where
    averaging hides a real jump (material interface, singular corner)."""
    scale = np.maximum(np.abs(values), np.nanmax(np.abs(values)) * 1e-3 or 1.0)
    return spread / scale


def von_mises(s):
    s = np.asarray(s, float)
    sx, sy, sz, txy, tyz, tzx = s.T
    return np.sqrt(
        0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2)
        + 3 * (txy**2 + tyz**2 + tzx**2)
    )


def principal(s):
    """Principal stresses (descending) of (n, 6) tensors."""
    s = np.atleast_2d(s)
    out = np.empty((len(s), 3))
    for k, (sx, sy, sz, txy, tyz, tzx) in enumerate(s):
        out[k] = np.linalg.eigvalsh([[sx, txy, tzx], [txy, sy, tyz], [tzx, tyz, sz]])[
            ::-1
        ]
    return out


def nodal_average_blocks(blocks, block_values, n_points):
    """:func:`nodal_average` over several cell blocks (any cell widths)."""
    total = np.zeros(n_points)
    count = np.zeros(n_points)
    lo = np.full(n_points, np.inf)
    hi = np.full(n_points, -np.inf)
    for conn, vals in zip(blocks, block_values):
        for c, x in zip(np.asarray(conn), np.asarray(vals, float)):
            total[c] += x
            count[c] += 1
            lo[c] = np.minimum(lo[c], x)
            hi[c] = np.maximum(hi[c], x)
    out = np.full(n_points, np.nan)
    used = count > 0
    out[used] = total[used] / count[used]
    return out, np.where(used, hi - lo, np.nan)


def sample_report(field, cell):
    """Raw integration-point samples of one cell and what they recover to.

    ``field`` is cell data with a point-per-sample axis: ``(cells, samples)``
    for a scalar or ``(cells, samples, components)`` for a tensor or vector.
    Returns the ``samples`` of ``cell``, their ``mean`` (the cell's recovered
    value), ``minimum`` and ``maximum`` per component, and the ``spread``
    (maximum minus minimum) relative to the largest magnitude, the figure
    :func:`discontinuity_index` also judges. Raises ``ValueError`` for data
    without a sample axis and ``IndexError`` for a cell out of range."""
    data = np.asarray(field, float)
    if data.ndim not in (2, 3) or data.shape[1] < 1:
        raise ValueError(
            "integration-point data is (cells, samples) or (cells, samples, comps)"
        )
    if not 0 <= cell < len(data):
        raise IndexError(f"cell {cell} is out of range ({len(data)} cells)")
    samples = data[cell]
    low, high = samples.min(axis=0), samples.max(axis=0)
    scale = float(np.abs(samples).max()) or 1.0
    return dict(
        samples=samples,
        mean=samples.mean(axis=0),
        minimum=low,
        maximum=high,
        spread=float(np.max(high - low) / scale),
    )


def nodal_average_by_group(connectivity, cell_values, cell_groups, n_points):
    """Average element values per ``(group, node)`` so material jumps stay unblended (20.34.3).

    Returns ``(by_group, contributions)`` where ``by_group[g]`` is an array of
    length ``n_points`` and ``contributions[node]`` lists ``(group, cell_id, value)``.
    """
    conn = np.asarray(connectivity)
    vals = np.asarray(cell_values, dtype=float)
    groups = sorted({g for g in cell_groups})
    totals = {g: np.zeros(n_points, dtype=float) for g in groups}
    counts = {g: np.zeros(n_points, dtype=float) for g in groups}
    contributions: dict[int, list[tuple[object, int, float]]] = {}
    for cid, (row, val, grp) in enumerate(zip(conn, vals, cell_groups)):
        for nid in row:
            nid = int(nid)
            totals[grp][nid] += float(val)
            counts[grp][nid] += 1.0
            contributions.setdefault(nid, []).append((grp, cid, float(val)))
    by_group = {}
    for g in groups:
        out = np.full(n_points, np.nan, dtype=float)
        used = counts[g] > 0
        out[used] = totals[g][used] / counts[g][used]
        by_group[g] = out
    return by_group, contributions
