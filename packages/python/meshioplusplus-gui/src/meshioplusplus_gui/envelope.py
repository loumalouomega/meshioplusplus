"""Streaming, ID-aligned extrema for the desktop result explorer."""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from . import results_display as rd

EXTREMES = ("maximum", "minimum", "signed_peak")


def _order(reference, mesh, entity):
    """Indices into mesh in the reference's ID order."""
    imported = rd.id_source(mesh, entity) is not None
    if imported != (rd.id_source(reference, entity) is not None):
        raise ValueError(f"Inconsistent {entity} IDs")
    if not imported:
        if entity == "node":
            n, expected = len(mesh.points), len(reference.points)
        else:
            n = sum(map(len, mesh.cells))
            expected = sum(map(len, reference.cells))
        if n != expected:
            raise ValueError(f"Different {entity} counts")
        return np.arange(n)
    ids = rd.entity_ids(mesh, entity)
    wanted = rd.entity_ids(reference, entity)
    order = np.argsort(ids)
    if np.any(np.diff(ids[order]) == 0):
        raise ValueError(f"Duplicate {entity} IDs")
    if np.array_equal(ids, wanted):
        return np.arange(len(ids))
    if not np.array_equal(ids[order], np.sort(wanted)):
        raise ValueError(f"Different {entity} IDs")
    return order[np.searchsorted(ids[order], wanted)]


def aligned_nodes(reference, mesh):
    """Indices into mesh in reference node order, checking IDs and coordinates."""
    points = _order(reference, mesh, "node")
    if not np.array_equal(reference.points, mesh.points[points]):
        raise ValueError("Different node coordinates. Map results to one mesh first.")
    return points


def aligned_values(reference, mesh, field, component):
    """Refuse changed coordinates or connectivity, even with matching IDs."""
    points = aligned_nodes(reference, mesh)
    cells = _order(reference, mesh, "cell")
    if len(reference.cells) != len(mesh.cells):
        raise ValueError("Different cell blocks")
    offset = 0
    for a, b in zip(reference.cells, mesh.cells):
        if a.type != b.type or len(a) != len(b) or getattr(a.data, "ndim", None) != 2:
            raise ValueError("Expected matching, fixed-width cell blocks")
        local = cells[offset : offset + len(a)] - offset
        if np.any((local < 0) | (local >= len(b))) or not np.array_equal(
            points[a.data], b.data[local]
        ):
            raise ValueError("Different cell connectivity or block order")
        offset += len(a)
    assoc, values = rd.field_values(mesh, field, component)
    return values[points if assoc == "point" else cells]


def _exposure(results, previous, values, start, end, limit):
    """Integrate a piecewise linear history without filling missing intervals."""
    if not np.isfinite(end) or end <= start:
        raise ValueError("Exposure needs finite, strictly increasing times")
    valid = np.isfinite(previous) & np.isfinite(values)
    above = values > limit
    before = previous > limit
    crossing = valid & (above != before)
    fraction = np.zeros_like(values)
    fraction[crossing] = (limit - previous[crossing]) / (
        values[crossing] - previous[crossing]
    )
    dt = end - start
    duration = results["duration_above"]
    duration[valid & before & above] += dt
    duration[crossing & before] += dt * fraction[crossing & before]
    duration[crossing & above] += dt * (1 - fraction[crossing & above])
    first = results["first_above"]
    entered = crossing & above & np.isnan(first)
    first[entered] = start + dt * fraction[entered]
    first[above & np.isfinite(values) & np.isnan(first)] = end
    results["observed_duration"][valid] += dt


def reduce_frames(
    reference, frames, field, component, limit, series, progress, cancelled
):
    """Keep the first source on ties and count every finite observation."""
    if limit is not None and not np.isfinite(limit):
        raise ValueError("The limit must be finite")
    components = rd.field_components(reference, field)
    size = len(rd.field_values(reference, field, component)[1])
    counts = np.zeros(size, dtype=np.int64)
    results = {"samples": counts}
    for key in EXTREMES:
        results[key] = np.full(size, np.nan)
        results[key + "_source"] = np.zeros(size, dtype=np.int64)
    if limit is not None:
        results["above_limit"] = np.zeros(size, dtype=np.int64)
    if series and limit is not None:
        results["duration_above"] = np.zeros(size)
        results["observed_duration"] = np.zeros(size)
        results["first_above"] = np.full(size, np.nan)
    previous = None
    sources = []
    for i, (source, mesh) in enumerate(frames, 1):
        progress(i, source["name"])
        if cancelled():
            raise mio.CancelledError("Envelope cancelled")
        try:
            if components != rd.field_components(mesh, field):
                raise ValueError("Field component count changed")
            values = aligned_values(reference, mesh, field, component)
        except (KeyError, ValueError) as exc:
            raise ValueError(f"Source {i} ({source['name']}): {exc}") from exc
        valid = np.isfinite(values)
        for key, better in (
            ("minimum", values < results["minimum"]),
            ("maximum", values > results["maximum"]),
            ("signed_peak", np.abs(values) > np.abs(results["signed_peak"])),
        ):
            take = valid & ((counts == 0) | better)
            results[key][take] = values[take]
            results[key + "_source"][take] = i
        counts += valid
        if limit is not None:
            results["above_limit"] += valid & (values > limit)
            if series:
                time = source["time"]
                if not sources:
                    if not np.isfinite(time):
                        raise ValueError("Exposure needs finite times")
                    results["first_above"][valid & (values > limit)] = time
                else:
                    _exposure(
                        results, previous, values, sources[-1]["time"], time, limit
                    )
                previous = values
        sources.append(source)
    if cancelled():
        raise mio.CancelledError("Envelope cancelled")
    if not counts.any():
        raise ValueError("No finite values across the selected sources")
    results["span"] = results["maximum"] - results["minimum"]
    if all("time" in s for s in sources):
        times = np.array([np.nan] + [s["time"] for s in sources])
        for key in EXTREMES:
            results[key + "_time"] = times[results[key + "_source"]]
    return results, sources
