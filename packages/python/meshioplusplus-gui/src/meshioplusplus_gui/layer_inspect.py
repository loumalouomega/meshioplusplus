"""Previews and checks of boundary layers (roadmap 20.21).  No Qt."""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from . import section_drawing as sd
from . import sketch_geometry as sg

_FACES = {
    "tetra": [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)],
    "hexahedron": [
        (0, 3, 2, 1),
        (4, 5, 6, 7),
        (0, 1, 5, 4),
        (1, 2, 6, 5),
        (2, 3, 7, 6),
        (3, 0, 4, 7),
    ],
    "wedge": [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
    "pyramid": [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)],
}


def _triangles(mesh):
    out = []
    for block in mesh.cells:
        faces = _FACES.get(block.type)
        if faces is None:
            continue
        data = np.asarray(block.data)
        for face in faces:
            out.append(data[:, face[:3]])
            if len(face) == 4:
                out.append(data[:, [face[0], face[2], face[3]]])
    if not out:
        raise ValueError("the mesh has no volume cells")
    return np.vstack(out)


def layer_probe(mesh, origin, direction, length=None) -> dict:
    """The cells a ray from the wall crosses: their count and heights.

    ``direction`` points from the wall into the layers."""
    pts = np.asarray(mesh.points, float)
    tri = pts[_triangles(mesh)]
    o = np.asarray(origin, float)
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    # Nudge sideways off shared edges so that a hit is not counted twice.
    shift = np.cross(d, [0.572, 0.721, 0.392])
    o = o + 1e-7 * shift / np.linalg.norm(shift)
    e1, e2 = tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]
    h = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(det) > 1e-14
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    s = o - tri[:, 0]
    u = np.einsum("ij,ij->i", s, h) * inv
    q = np.cross(s, e1)
    v = (q @ d) * inv
    t = np.einsum("ij,ij->i", e2, q) * inv
    hit = ok & (u >= -1e-12) & (v >= -1e-12) & (u + v <= 1 + 1e-12) & (t > -1e-6)
    hit &= t <= (length if length is not None else np.inf)
    stations = np.sort(t[hit])
    stations = stations[np.concatenate([[True], np.diff(stations) > 1e-6])]
    heights = np.diff(stations)
    return dict(
        count=int(len(heights)),
        heights=[float(x) for x in heights],
        total=float(heights.sum()),
        stations=[float(x) for x in stations],
    )


def cell_layer_thickness(layers, wall) -> list:
    """How far each layer cell reaches from the wall, for any cell type."""
    probe = mio.Mesh(
        np.asarray(layers.points, float),
        [("vertex", np.arange(len(layers.points))[:, None])],
    )
    out = mio.distance_to_surface(probe, wall, sign="unsigned", watertight_check="off")
    key = next(k for k in out.point_data if "distance" in k)
    distance = np.abs(np.asarray(out.point_data[key], float))
    result = []
    for block in layers.cells:
        if block.dim == 3:
            d = distance[np.asarray(block.data)]
            result.append(d.max(axis=1) - d.min(axis=1))
    return result


def ribbon_preview(wall, origin, normal, heights, inward: bool = True) -> dict:
    """The stack's fronts on a section through the wall, and where the first
    one folds or crosses another wall (tight corners and narrow channels)."""
    points = np.asarray(wall.points, float)
    cells = [r for b in wall.cells if b.dim == 2 for r in np.asarray(b.data)]
    segments = sd.section_segments(points, cells, origin, normal)
    loops = sd.loops(segments, 1e-6)
    if not loops:
        raise ValueError("the plane does not cut a closed wall outline")
    base = [sg._entity("loop", _corners(ring), closed=True) for ring in loops]
    cumulative = np.cumsum(heights)
    ribbons, first = [], None
    for k, height in enumerate(cumulative):
        layer = []
        for i, ring in enumerate(base):
            sign = -1 if inward else 1  # positive offsets grow a ring
            out = sg.offset([ring], 0, sign * abs(height))[-1]
            layer.append(out)
        ribbons.append([p["points"] for p in layer])
        issues = [d for d in sg.defects(layer + base) if d["kind"] == "crossing"]
        if issues and first is None:
            u, v = sd.plane_basis(normal)
            x, y = issues[0]["point"]
            world = np.asarray(origin, float) + x * u + y * v
            first = dict(layer=k + 1, height=float(height), point=world.tolist())
    return dict(outline=[r["points"] for r in base], ribbons=ribbons, collision=first)


def _corners(ring):
    """A ring without its collinear vertices, which would fake folds."""
    before = ring - np.roll(ring, 1, axis=0)
    after = np.roll(ring, -1, axis=0) - ring
    turn = before[:, 0] * after[:, 1] - before[:, 1] * after[:, 0]
    scale = np.linalg.norm(before, axis=1) * np.linalg.norm(after, axis=1)
    return ring[np.abs(turn) > 1e-9 * np.maximum(scale, 1e-30)]


def yplus_overlay(mesh, field: str, target: float):
    """Solver wall y+ against the target: per value ratio and a summary."""
    if not target > 0:
        raise ValueError("the target y+ must be positive")
    if field in mesh.cell_data:
        values = np.concatenate([np.asarray(v, float) for v in mesh.cell_data[field]])
    elif field in mesh.point_data:
        values = np.asarray(mesh.point_data[field], float)
    else:
        raise KeyError(f"no field {field!r}")
    finite = values[np.isfinite(values) & (values > 0)]
    if not finite.size:
        raise ValueError("the field has no positive wall values")
    ratio = finite / target
    return dict(
        target=target,
        mean=float(finite.mean()),
        minimum=float(finite.min()),
        maximum=float(finite.max()),
        above=float(np.mean(ratio > 1.25)),
        below=float(np.mean(ratio < 0.8)),
        ratio=values / target,
    )


def layer_options(
    provider: str, *, first_height, growth, layers, roles=None, reverse=False
) -> dict:
    """What a provider can be given, and what it cannot express."""
    roles = roles or {}
    excluded = sorted(n for n, r in roles.items() if r == "exclude")
    symmetry = sorted(n for n, r in roles.items() if r == "symmetry")
    if provider == "native":
        options = dict(
            first_height=first_height,
            growth=growth,
            num_layers=layers,
            reverse=bool(reverse),
            faces_left_out=excluded,
            hold_on_plane=symmetry[0] if symmetry else None,
        )
        notes = []
        if len(symmetry) > 1:
            notes.append("only one symmetry plane can be held")
    elif provider == "netgen":
        options = dict(
            first_height=first_height,
            growth=growth,
            layers=layers,
            outward=bool(reverse),
            roles=dict(roles),
        )
        notes = [
            "netgen needs a CAD document and takes a growth side per run, not "
            "painted per-node directions"
        ]
    elif provider == "mmg":
        options = {}
        notes = [
            f"meshio++ does not pass layer settings to {provider}: grow the layers "
            "with the native engine first"
        ]
    else:
        raise ValueError("providers are native, netgen and mmg")
    return dict(provider=provider, options=options, unsupported=notes)


__all__ = [
    "cell_layer_thickness",
    "layer_options",
    "layer_probe",
    "ribbon_preview",
    "yplus_overlay",
]
