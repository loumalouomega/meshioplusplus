"""Recovered hole patterns: rebuild a plate with another diameter, pitch or
circle radius, and check the result before it is accepted (roadmap 17.5.3)."""

from __future__ import annotations

import math
import tempfile
from pathlib import Path

import numpy as np

import meshioplusplus as mio

VOLUME_TOLERANCE = 1e-6
MAX_SAMPLES = 200


def choose(report, pattern=None, model=None):
    """The pattern to edit, as ``(tool, parameters, data)`` of a feature.

    ``data`` holds what the parameters do not say: the holes to take out, the
    frame of the pattern and which of its sites are drilled.
    """
    patterns = report["patterns"]
    if not patterns:
        raise ValueError("No hole pattern was recognised")
    if pattern is None and len(patterns) > 1:
        found = "; ".join(
            f"{i}: {p['model']}, {len(p['members'])} holes of diameter {p['diameter']:.6g}"
            for i, p in enumerate(patterns)
        )
        raise ValueError(f"Choose one pattern by its index ({found})")
    index = 0 if pattern is None else pattern
    if not 0 <= index < len(patterns):
        raise ValueError("There is no hole pattern with this index")
    p = patterns[index]
    if model not in (None, "grid", "circle"):
        raise ValueError("model must be 'grid' or 'circle'")
    if p["model"] == "ambiguous" and model is None:
        raise ValueError(
            "A grid and a circle explain these holes alike: choose model='grid' or 'circle'"
        )
    model = model or p["model"]
    if p[model] is None:
        raise ValueError(f"These holes make no {model}")
    holes = [report["holes"][i] for i in p["members"]]
    if holes[0]["kind"] not in ("through", "blind"):
        raise ValueError(
            f"Only plain through and blind holes can be edited, not a {holes[0]['kind']}"
        )
    axis = np.asarray(p["axis"], dtype=float)
    centres = np.array([h["centre"] for h in holes], dtype=float)
    data = dict(
        model=model,
        axis=axis.tolist(),
        holes=centres.tolist(),
        hole_diameter=float(p["diameter"]),
        depth=0.0 if holes[0]["kind"] == "through" else float(p["depth"]),
        tolerance=float(report["tolerance"]),
    )
    if model == "grid":
        grid = p["grid"]
        origin, u = np.array(grid["origin"]), np.array(grid["direction"])
        v = np.cross(axis, u)
        pitch = np.array(grid["pitch"], dtype=float)
        count = np.array(grid["count"], dtype=int)
        # The second direction may run either way along v.
        if count[1] > 1 and np.sum((centres - origin) @ v) < 0:
            v = -v
        sites = np.column_stack(
            [
                np.rint((centres - origin) @ d / s) if n > 1 else np.zeros(len(holes))
                for d, s, n in zip((u, v), pitch, count)
            ]
        )
        middle = (count - 1) / 2.0
        centre = origin + middle[0] * pitch[0] * u + middle[1] * pitch[1] * v
        data.update(
            centre=centre.tolist(),
            u=u.tolist(),
            v=v.tolist(),
            sites=(sites - middle).tolist(),
            row=bool(count[1] == 1),
        )
        return (
            "HoleGrid",
            dict(diameter=p["diameter"], pitch_x=pitch[0], pitch_y=pitch[1]),
            data,
        )
    circle = p["circle"]
    centre = np.array(circle["centre"])
    u = (np.array(circle["start"]) - centre) / circle["radius"]
    v = np.cross(axis, u)
    turn = np.arctan2((centres - centre) @ v, (centres - centre) @ u)
    step = 2 * math.pi / circle["count"]
    angles = np.rint(turn / step) * step
    data.update(
        centre=centre.tolist(),
        u=u.tolist(),
        v=v.tolist(),
        sites=np.column_stack([np.cos(angles), np.sin(angles)]).tolist(),
        row=False,
    )
    return (
        "HoleCircle",
        dict(diameter=p["diameter"], radius=circle["radius"]),
        data,
    )


def centres_of(tool, p, data):
    """The centres of the drilled sites for these parameters."""
    if tool == "HoleGrid":
        if not data["row"] and p["pitch_y"] <= 0:
            raise ValueError("pitch_y must be positive")
        scale = np.array([p["pitch_x"], 0.0 if data["row"] else p["pitch_y"]])
    else:
        scale = np.array([p["radius"], p["radius"]])
    sites = np.asarray(data["sites"]) * scale
    return (
        np.asarray(data["centre"])
        + sites[:, :1] * np.asarray(data["u"])
        + sites[:, 1:] * np.asarray(data["v"])
    )


def _line_offset(point, origin, axis):
    d = np.subtract(point, origin)
    return float(np.linalg.norm(d - np.dot(d, axis) * axis))


def wall_faces(shape, centres, axis, diameter, tolerance):
    """The faces of the holes at ``centres``: their cylinder walls, then the
    floors only those walls bound. Lists of indices, one per hole."""
    axis = np.asarray(axis)
    faces = shape.Faces()
    cylinders = []
    for i, face in enumerate(faces):
        if face.geomType() != "CYLINDER":
            continue
        surface = face._geomAdaptor()
        if not hasattr(surface, "Cylinder"):  # trimmed surface (OCCT 7.9 reads)
            surface = surface.BasisSurface()
        cylinder = surface.Cylinder()
        line, place = cylinder.Axis().Direction(), cylinder.Location()
        direction = np.array([line.X(), line.Y(), line.Z()])
        location = np.array([place.X(), place.Y(), place.Z()])
        if abs(np.dot(direction, axis)) < math.cos(math.radians(1.0)):
            continue
        if abs(cylinder.Radius() - diameter / 2) > tolerance:
            continue
        cylinders.append((i, face, location))
    found = []
    for centre in centres:
        walls = [
            (i, face)
            for i, face, location in cylinders
            if _line_offset(centre, location, axis) <= tolerance
        ]
        edges = {e.hashCode() for _, face in walls for e in face.Edges()}
        floors = [
            i
            for i, face in enumerate(faces)
            if walls
            and face.geomType() == "PLANE"
            and all(e.hashCode() in edges for e in face.Edges())
        ]
        found.append([i for i, _ in walls] + floors)
    return found


def _without(cq, shape, faces):
    """``shape`` with ``faces`` taken out and their neighbours extended."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Defeaturing

    tool = BRepAlgoAPI_Defeaturing()
    tool.SetShape(shape.wrapped)
    for face in faces:
        tool.AddFaceToRemove(face.wrapped)
    tool.Build()
    if not tool.IsDone():
        raise ValueError("The original holes could not be removed")
    return cq.Shape.cast(tool.Shape())


def _chord(cq, shape, centre, axis):
    """Where the line through ``centre`` along ``axis`` crosses the solid next
    to ``centre``: distances along ``axis``, or an error for more than one run."""
    box = shape.BoundingBox()
    reach = box.DiagonalLength + float(np.linalg.norm(centre - box.center.toTuple()))
    line = cq.Edge.makeLine(tuple(centre - reach * axis), tuple(centre + reach * axis))
    runs = shape.intersect(line).Edges()
    if len(runs) != 1:
        raise ValueError("A hole of this pattern misses the solid or crosses a gap")
    ends = [np.dot(np.subtract(v.toTuple(), centre), axis) for v in runs[0].Vertices()]
    return min(ends), max(ends)


def _clear(cq, planes, point, radius, tolerance, side):
    """The disc at ``point`` must lie inside one planar face."""
    vertex = cq.Vertex.makeVertex(*point)
    face = min(planes, key=vertex.distance, default=None)
    if face is None or vertex.distance(face) > tolerance:
        raise ValueError(f"A hole {side} is not on a planar face")
    gap = min(vertex.distance(edge) for edge in face.Edges())
    if gap <= radius + tolerance:
        raise ValueError(
            f"A hole would break through an edge or a neighbour ({side}: "
            f"{gap:.6g} to the nearest edge, radius {radius:.6g})"
        )


def surface_distance(cq, a, b, count=MAX_SAMPLES):
    """The largest distance from samples of the surface of ``a`` to that of ``b``."""
    target = cq.Compound.makeCompound(b.Faces())
    faces = a.Faces()
    size = a.BoundingBox().DiagonalLength
    points = []
    for face in faces:
        vertices, _ = face.tessellate(size / 1000, 0.12)
        points.extend(vertices[:: max(1, len(vertices) * len(faces) // count)])
    points = points[:: max(1, len(points) // count)]
    return max(cq.Vertex.makeVertex(*p.toTuple()).distance(target) for p in points)


def _read_back(cq, shape):
    """The solid must survive a STEP file: same volume, same surface."""
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder) / "pattern.step")
        shape.exportStep(path)
        again = cq.Compound.makeCompound(cq.importers.importStep(path).vals())
    if not again.isValid() or len(again.Solids()) != len(shape.Solids()):
        raise ValueError("The solid does not survive a STEP file")
    if abs(again.Volume() - shape.Volume()) > VOLUME_TOLERANCE * shape.Volume():
        raise ValueError("The volume changes through a STEP file")
    limit = 1e-5 * shape.BoundingBox().DiagonalLength
    if (
        max(surface_distance(cq, shape, again), surface_distance(cq, again, shape))
        > limit
    ):
        raise ValueError("The surface moves through a STEP file")


def rebuild(cq, shape, tool, p, data):
    """Take the recovered holes out of ``shape`` and drill the pattern ``p``
    asks for. Any failed check raises, and the caller keeps its model."""
    axis = np.asarray(data["axis"], dtype=float)
    tolerance = max(data["tolerance"], 1e-7 * shape.BoundingBox().DiagonalLength)
    radius, depth = p["diameter"] / 2, data["depth"]
    faces = shape.Faces()
    groups = wall_faces(shape, data["holes"], axis, data["hole_diameter"], tolerance)
    if not all(groups):
        raise ValueError("The recovered holes are no longer on the solid")
    plain = _without(cq, shape, [faces[i] for i in sorted(set(sum(groups, [])))])
    if not plain.isValid() or len(plain.Solids()) != len(shape.Solids()):
        raise ValueError("The solid without its holes is not valid")
    # A face the kernel could not remove is only a warning to it.
    if any(wall_faces(plain, data["holes"], axis, data["hole_diameter"], tolerance)):
        raise ValueError("The original holes could not be removed")
    centres = centres_of(tool, p, data)
    for i, a in enumerate(centres):
        for b in centres[:i]:
            if np.linalg.norm(a - b) <= p["diameter"] + tolerance:
                raise ValueError("The holes would overlap each other")
    planes = [f for f in plain.Faces() if f.geomType() == "PLANE"]
    cutters, removed = [], 0.0
    for centre in centres:
        low, high = _chord(cq, plain, centre, axis)
        if abs(low) > tolerance:
            raise ValueError("A hole is not on the face the pattern was drilled in")
        _clear(cq, planes, centre + low * axis, radius, tolerance, "opening")
        end = low + depth
        if depth:
            if end >= high - tolerance:
                raise ValueError("A blind hole would go through the solid")
        else:
            _clear(cq, planes, centre + high * axis, radius, tolerance, "exit")
            end = high + p["diameter"]
        start = low - p["diameter"]
        cutters.append(
            cq.Solid.makeCylinder(
                radius, end - start, tuple(centre + start * axis), tuple(axis)
            )
        )
        removed += math.pi * radius**2 * (depth or high - low)
    result = plain.cut(*cutters)
    if not result.isValid() or len(result.Solids()) != len(shape.Solids()):
        raise ValueError("The drilled solid is not valid")
    # Exact for cylinders between planes: anything else in the way shows here.
    error = abs(plain.Volume() - result.Volume() - removed)
    if error > VOLUME_TOLERANCE * removed + 1e-9 * plain.Volume():
        raise ValueError("The holes run into another feature of the solid")
    _read_back(cq, result)
    return result


def pattern_faces(shape, feature):
    """The indices of the faces a pattern feature drilled in ``shape``."""
    p, data = feature["parameters"], feature["pattern"]
    size = shape.BoundingBox().DiagonalLength
    centres = centres_of(feature["tool"], p, data)
    groups = wall_faces(shape, centres, data["axis"], p["diameter"], 1e-6 * size)
    return sorted(set(sum(groups, [])))


def recognise(mesh, tolerance=0.0):
    """The fitted skin of ``mesh`` and its ``recognize_holes`` report; a mesh
    that is not fitted yet is segmented and fitted first."""
    if "fit:patch_type" not in mesh.field_data:
        if "segment:patch" not in mesh.cell_data:
            mesh = mio.segment(mesh)
        mesh = mio.fit_primitives(mesh)
    _, report = mio.recognize_holes(mesh, tolerance=tolerance, return_report=True)
    return mesh, report


def hole_rows(report):
    """``(number, kind, diameter, depth, axis, pattern, reason)`` per hole."""
    rows = []
    for i, hole in enumerate(report["holes"]):
        pattern = hole["pattern"]
        rows.append(
            (
                i + 1,
                hole["kind"],
                hole["diameter"],
                hole["depth"],
                ", ".join(f"{v:.3g}" for v in (np.round(hole["axis"], 9) + 0.0)),
                "" if pattern is None or pattern < 0 else pattern + 1,
                hole["reason"],
            )
        )
    return rows


def pattern_rows(report):
    """``(number, model, holes, diameter, spacing)`` per recognised pattern."""
    rows = []
    for i, p in enumerate(report["patterns"]):
        spacing = []
        if p["grid"]:
            grid = p["grid"]
            spacing.append(
                "grid {} x {}, pitch {:.5g} x {:.5g}".format(
                    *grid["count"], *grid["pitch"]
                )
            )
        if p["circle"]:
            circle = p["circle"]
            spacing.append(
                f"{circle['count']} on a circle of radius {circle['radius']:.5g}"
            )
        rows.append(
            (i + 1, p["model"], len(p["members"]), p["diameter"], "; ".join(spacing))
        )
    return rows


def outline(report, members, segments=32):
    """``(points, segments)`` drawing the holes ``members``: a rim circle at
    each end and the axis between them."""
    points, lines = [], []
    angle = 2 * np.pi * np.arange(segments) / segments
    for i in members:
        hole = report["holes"][i]
        axis = np.asarray(hole["axis"], float)
        axis = axis / np.linalg.norm(axis)
        side = np.cross(axis, np.eye(3)[int(np.argmin(np.abs(axis)))])
        side /= np.linalg.norm(side)
        other = np.cross(axis, side)
        ring = (hole["diameter"] / 2) * (
            np.outer(np.cos(angle), side) + np.outer(np.sin(angle), other)
        )
        start = np.asarray(hole["centre"], float)
        end = start + hole["depth"] * axis
        for centre in (start, end):
            first = len(points)
            points.extend(centre + ring)
            lines += [(first + k, first + (k + 1) % segments) for k in range(segments)]
        points.extend((start, end))
        lines.append((len(points) - 2, len(points) - 1))
    return np.array(points).reshape(-1, 3), np.array(lines).reshape(-1, 2)
