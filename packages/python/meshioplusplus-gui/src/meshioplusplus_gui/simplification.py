"""Simplification and midsurfaces of a CAD solid before meshing (roadmap
20.15).  Needs the CadQuery kernel; no Qt.

Candidates are judged against a target mesh size.  Faces under a keep rule
(load, sealing, bolt seat, port) are never removed; each removal is a solid
feature, so deleting it restores the exact source.
"""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from . import solid

#: Reasons a face can be kept.
KEEP_KINDS = ("load", "sealing", "bolt seat", "port")


def _cylinder(face):
    surface = face._geomAdaptor()
    if not hasattr(surface, "Cylinder"):
        surface = surface.BasisSurface()
    c = surface.Cylinder()
    axis = c.Axis().Direction()
    place = c.Location()
    return (
        np.array([axis.X(), axis.Y(), axis.Z()]),
        np.array([place.X(), place.Y(), place.Z()]),
        float(c.Radius()),
    )


def _concave(face) -> bool:
    """Whether a cylinder face is the inside of a hole or an inner blend."""
    axis, place, _ = _cylinder(face)
    point = np.array(face.Center().toTuple())
    # The centre of a full cylinder lies on the axis; use a surface point.
    corner = face.tessellate(0.1, 0.5)[0][0]
    point = np.array(corner.toTuple())
    radial = point - place - ((point - place) @ axis) * axis
    normal = np.array(face.normalAt(corner).toTuple())
    return float(normal @ radial) < 0


def _full_turn(face) -> bool:
    lo, hi = face._uvBounds()[:2]
    return hi - lo > 2 * np.pi - 1e-6


def pairs(shape, max_thickness: float = np.inf):
    """Opposed planar faces, ``[(a, b, distance, "wall" | "gap")]``: material
    between them is a wall, empty space a channel."""
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape

    faces = shape.Faces()
    planar = [
        (i, f, np.array(f.normalAt().toTuple()), np.array(f.Center().toTuple()))
        for i, f in enumerate(faces)
        if f.geomType() == "PLANE"
    ]
    out = []
    for k, (i, a, na, ca) in enumerate(planar):
        for j, b, nb, cb in planar[k + 1 :]:
            if na @ nb > -1 + 1e-6:
                continue
            offset = float((cb - ca) @ na)
            distance = abs(offset)
            if not 1e-9 < distance <= max_thickness:
                continue
            gap = BRepExtrema_DistShapeShape(a.wrapped, b.wrapped)
            if gap.Value() > distance * 1.001:  # they do not face each other
                continue
            out.append((i, j, distance, "gap" if offset > 0 else "wall"))
    return out


def inventory(shape, target: float, keep=None) -> list:
    """Simplification candidates relative to the target mesh size.

    ``keep`` is ``{kind: [face, ...]}`` with a kind of :data:`KEEP_KINDS`.
    Repeated candidates share a ``group``.
    """
    if not target > 0:
        raise ValueError("give a positive target mesh size")
    keep = keep or {}
    unknown = set(keep) - set(KEEP_KINDS)
    if unknown:
        raise ValueError(f"unknown keep kinds: {sorted(unknown)}")
    protected = {int(f): kind for kind, ids in keep.items() for f in ids}
    faces, edges = shape.Faces(), shape.Edges()
    out = []

    def add(kind, ids, size, edge_ids=()):
        reason = next((f"kept: {protected[i]}" for i in ids if i in protected), None)
        out.append(
            dict(
                kind=kind,
                faces=list(ids),
                edges=list(edge_ids),
                size=float(size),
                group=f"{kind} {size:.4g}",
                protected=reason,
            )
        )

    holes = {}
    for i, face in enumerate(faces):
        kind = face.geomType()
        if kind == "CYLINDER":
            axis, place, radius = _cylinder(face)
            if radius > target:
                continue
            if _full_turn(face) and _concave(face):
                key = (
                    *np.round(np.abs(axis), 4),
                    *np.round(place - (place @ axis) * axis, 4),
                    round(radius, 4),
                )
                holes.setdefault(tuple(key), []).append(i)
            elif not _full_turn(face):
                add("blend", [i], radius)
        elif kind == "TORUS" and face._geomAdaptor().Torus().MinorRadius() <= target:
            add("blend", [i], face._geomAdaptor().Torus().MinorRadius())
        else:
            width = 2 * face.Area() / sum(e.Length() for e in face.Edges())
            if width < 0.25 * target:
                add("sliver face", [i], width)
    for key, ids in holes.items():
        add("small hole", ids, 2 * key[-1])
    for i, edge in enumerate(edges):
        if 0 < edge.Length() < 0.25 * target and edge.geomType() == "LINE":
            add("short edge", [], edge.Length(), [i])
    for i, j, distance, side in pairs(shape, target):
        add("narrow channel" if side == "gap" else "thin wall", [i, j], distance)
    return out


def remove_faces(shape, ids):
    """Remove faces and let the neighbours close over them (OCCT
    defeaturing)."""
    import cadquery as cq
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Defeaturing
    from OCP.TopTools import TopTools_ListOfShape

    faces = shape.Faces()
    bad = [i for i in ids if not 0 <= i < len(faces)]
    if bad or not ids:
        raise ValueError(f"no such faces: {bad or 'none given'}")
    remove = TopTools_ListOfShape()
    for i in ids:
        remove.Append(faces[i].wrapped)
    maker = BRepAlgoAPI_Defeaturing()
    maker.SetShape(shape.wrapped)
    maker.AddFacesToRemove(remove)
    maker.Build()
    if not maker.IsDone():
        raise ValueError("the kernel cannot heal over these faces")
    result = cq.Shape.cast(maker.Shape())
    if len(result.Faces()) >= len(faces):
        raise ValueError("the kernel cannot heal over these faces")
    return result


def merge_edges(shape):
    """Merge faces and edges that lie on one surface or curve."""
    import cadquery as cq
    from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain

    maker = ShapeUpgrade_UnifySameDomain(shape.wrapped, True, True, True)
    maker.Build()
    return cq.Shape.cast(maker.Shape())


def metrics(shape) -> dict:
    """Volume, wetted area, centroid and the smallest channel clearance."""
    gaps = [d for _, _, d, side in pairs(shape) if side == "gap"]
    centre = shape.Center() if not shape.Solids() else shape.Solids()[0].Center()
    return dict(
        volume=float(shape.Volume()),
        area=float(shape.Area()),
        centroid=list(centre.toTuple()),
        clearance=float(min(gaps)) if gaps else None,
    )


def compare(before: dict, after: dict) -> dict:
    """Relative changes in volume and area, centroid movement and clearance."""
    return dict(
        volume=(after["volume"] - before["volume"]) / before["volume"],
        area=(after["area"] - before["area"]) / before["area"],
        centroid=float(
            np.linalg.norm(np.subtract(after["centroid"], before["centroid"]))
        ),
        clearance=(before["clearance"], after["clearance"]),
    )


def midsurface(shape, max_thickness: float, tolerance: float = 0.05):
    """A triangle mesh halfway through every thin wall.

    ``thickness`` and ``offset`` (distance from the source face) are point
    data; ``pair`` and ``ambiguous`` (junctions, bends and overhangs, where
    the partner face is not that far away) are cell data.
    """
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.gp import gp_Pnt

    faces = shape.Faces()
    box = shape.BoundingBox()
    deflection = box.DiagonalLength / 1000
    points, triangles, thick, shift, which, unsure = [], [], [], [], [], []
    walls = [p for p in pairs(shape, max_thickness) if p[3] == "wall"]
    used = set()
    for n, (i, j, distance, _) in enumerate(walls):
        source, partner = faces[i], faces[j]
        if source.Area() > partner.Area():
            source, partner, i, j = partner, source, j, i
        if i in used:
            continue
        used.add(i)
        normal = np.array(source.normalAt().toTuple())
        vertices, cells = source.tessellate(deflection, 0.2)
        base = len(points)
        for v in vertices:
            p = np.array(v.toTuple())
            points.append(p - normal * distance / 2)
            thick.append(distance)
            shift.append(distance / 2)
        for cell in cells:
            triangles.append([base + c for c in cell])
            middle = np.mean([np.array(vertices[c].toTuple()) for c in cell], axis=0)
            behind = middle - normal * distance
            vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*behind)).Vertex()
            reach = BRepExtrema_DistShapeShape(vertex, partner.wrapped).Value()
            unsure.append(int(reach > tolerance * distance))
            which.append(n)
    if not triangles:
        raise ValueError("no thin wall pairs at this thickness")
    return mio.Mesh(
        np.array(points),
        [("triangle", np.array(triangles))],
        point_data={"thickness": np.array(thick), "offset": np.array(shift)},
        cell_data={"pair": [np.array(which)], "ambiguous": [np.array(unsure)]},
    )


__all__ = [
    "KEEP_KINDS",
    "compare",
    "inventory",
    "merge_edges",
    "metrics",
    "midsurface",
    "pairs",
    "remove_faces",
]
