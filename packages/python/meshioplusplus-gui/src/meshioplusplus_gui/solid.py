"""Editable CAD solids. Load the optional CadQuery kernel only on demand."""

from __future__ import annotations

import io
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import meshioplusplus as mio

# The same definitions drive the form, command validation and feature history.
ORIGIN = dict(x=0.0, y=0.0, z=0.0)
AXES = ("Z", "X", "Y")
PROFILES = {
    "Box": dict(length=60.0, width=40.0, height=10.0),
    "Cylinder": dict(radius=10.0, height=20.0, axis=AXES),
    "Sphere": dict(radius=10.0),
    "Cone": dict(radius=15.0, top=4.0, height=20.0, axis=AXES),
    "Torus": dict(radius=15.0, tube=4.0, axis=AXES),
    "Prism": dict(sides=6, diameter=30.0, height=10.0),
    "Slot": dict(length=24.0, width=8.0, height=20.0, angle=0.0),
    "Sketch": dict(profile="0,0; 30,0; 30,10; 10,10; 10,25; 0,25", height=10.0),
    "Revolve": dict(profile="5,0; 15,0; 15,5; 10,5; 10,15; 5,15", angle=360.0),
}
TOOLS = {
    **{name: {**params, **ORIGIN} for name, params in PROFILES.items()},
    "Hole": dict(
        diameter=6.0,
        axis=AXES,
        **ORIGIN,
        end=("through all", "blind", "up to face"),
        depth=10.0,
        to_face=0,
    ),
    "Counterbore": dict(diameter=6.0, bore=10.0, depth=3.0, x=0.0, y=0.0),
    "Extrude": dict(
        distance=5.0,
        face=0,
        end=("blind", "symmetric", "through all", "up to face", "offset from face"),
        to_face=0,
        offset=0.0,
    ),
    "Fillet": dict(radius=2.0, edges="all"),
    "Chamfer": dict(distance=1.0, edges="all"),
    "Move": ORIGIN,
    "Rotate": dict(angle=45.0, axis=AXES, **ORIGIN),
    "Scale": dict(factor=1.5),
    "Mirror": dict(plane=("YZ", "XZ", "XY"), **ORIGIN),
    "Linear": dict(count=3, x=70.0, y=0.0, z=0.0),
    "Circular": dict(count=6, axis=AXES, **ORIGIN),
    "Combine": dict(source=""),
}
# Made by ``Session.recover_hole_pattern`` only, then edited like any feature.
PATTERNS = {
    "HoleGrid": dict(diameter=6.0, pitch_x=20.0, pitch_y=20.0),
    "HoleCircle": dict(diameter=6.0, radius=20.0),
}
ICONS = dict(
    zip(
        TOOLS,
        (
            "addBox",
            "addCylinder",
            "addSphere",
            "addCone",
            "addTorus",
            "addPrism",
            "addSlotProfile",
            "addPolygonProfile",
            "revolve",
            "addHole",
            "addCounterboreHole",
            "extrude",
            "fillet",
            "chamfer",
            "translate",
            "rotate",
            "scale",
            "mirror",
            "patternLinear",
            "patternCircular",
            "booleanSubtract",
        ),
    )
)
ICONS.update(HoleGrid="patternLinear", HoleCircle="patternCircular")
# Added after the icon table so that its order stays fixed.
TOOLS.update(
    Shell=dict(thickness=2.0, face=0),
    Draft=dict(angle=3.0, faces="0", neutral_z=0.0),
    Rib=dict(x=-10.0, y=0.0, z=0.0, x2=10.0, y2=0.0, thickness=2.0, height=10.0),
    Countersink=dict(diameter=6.0, sink=12.0, angle=90.0, x=0.0, y=0.0),
    VariableFillet=dict(radius=1.0, end_radius=3.0, edge=0),
    Defeature=dict(faces="", recipe=""),
    MergeEdges=dict(),
    PathPattern=dict(
        source=1,
        path="0,0,0; 40,0,0",
        count=3,
        spacing=0.0,
        orient=("fixed", "follow"),
        skipped="",
    ),
)
ICONS.update(
    Shell="extrude",
    Draft="chamfer",
    Rib="addBox",
    Countersink="addCounterboreHole",
    VariableFillet="fillet",
    PathPattern="patternLinear",
    Defeature="booleanSubtract",
    MergeEdges="scale",
)
#: What the kernel can do per tool and how accurate it is.
CAPABILITY = {
    "Shell": "One planar face is opened; the thickness must be smaller than the "
    "smallest fillet radius and half the narrowest wall (kernel tolerance 1e-4).",
    "Draft": "Planar and cylindrical faces only; the neutral plane is Z = neutral_z.",
    "Rib": "A prismatic wall from (x, y) to (x2, y2) rising from z, fused to the body.",
    "Countersink": "Through hole along Z with a conical entry from the top face.",
    "VariableFillet": "A linear radius along one edge; both radii must fit the faces.",
    "PathPattern": "Repeats one primitive or hole feature along a polyline.",
    "Defeature": "Removes faces and closes the neighbours over them; refused when "
    "they cannot be healed.",
    "MergeEdges": "Merges faces on one surface and edges on one curve.",
}
_FREE_KEYS = (
    "x y z x2 y2 angle face top distance pitch_y to_face offset neutral_z spacing edge "
    "source"
).split()
MODES = ("New", "Union", "Subtract", "Intersect")
EXTENSIONS = (".step", ".stp", ".brep", ".mppcad")


def kernel():
    try:
        import cadquery as cq
    except ImportError as exc:
        raise RuntimeError(
            "Install the CAD tools with pip install 'meshioplusplus-gui[cad]' and restart."
        ) from exc
    return cq


def model(mesh):
    return getattr(mesh, "_solid_model", None)


@dataclass
class Model:
    features: list
    base: str
    shape: object
    edges: object
    summary: str
    #: The history marker: only ``features[:marker]`` are built (all if None).
    marker: object = None
    #: Feature that created the surface of each face (-1: imported base).
    owners: tuple = ()
    #: ``reads[i]``: features whose geometry feature ``i`` changed or refers to.
    reads: tuple = ()
    #: Where the face and edge references of each feature were last found.
    anchors: tuple = ()


def graph(part):
    """``[{index, tool, parents, children, faces}]`` of the built history."""
    out = [
        dict(
            index=i,
            tool=f["tool"],
            parents=sorted(part.reads[i]) if i < len(part.reads) else [],
            children=[],
            faces=[k for k, o in enumerate(part.owners) if o == i],
        )
        for i, f in enumerate(part.features)
    ]
    for node in out:
        for p in node["parents"]:
            out[p]["children"].append(node["index"])
    return out


def dependents(part, index):
    """Every feature that directly or indirectly reads ``index``."""
    found = {index}
    for i in range(index + 1, len(part.features)):
        if i < len(part.reads) and found & set(part.reads[i]):
            found.add(i)
    return sorted(found - {index})


def can_move(part, index, new):
    """``(ok, why)`` for moving feature ``index`` to position ``new``."""
    order = [i for i in range(len(part.features)) if i != index]
    order.insert(max(0, min(len(order), new)), index)
    place = {f: k for k, f in enumerate(order)}
    for f in order:
        for parent in part.reads[f] if f < len(part.reads) else ():
            if place[parent] > place[f]:
                names = part.features
                return False, (
                    f"feature {f + 1} ({names[f]['tool']}) reads feature "
                    f"{parent + 1} ({names[parent]['tool']}), which would come after "
                    "it: a cycle"
                )
    return True, "ok"


def parameters(tool, values):
    defaults = PATTERNS[tool] if tool in PATTERNS else TOOLS[tool]
    if set(values) - defaults.keys():
        raise ValueError(f"Unknown parameters for {tool}")
    p = {}
    for key, default in defaults.items():
        value = values.get(key, default[0] if isinstance(default, tuple) else default)
        if isinstance(default, tuple):
            if value not in default:
                raise ValueError(f"Invalid {key}")
        elif isinstance(default, str):
            value = str(value)
        else:
            value = float(value)
            if not np.isfinite(value) or abs(value) > 1e8:
                raise ValueError(f"Invalid {key}")
            if isinstance(default, int):
                if not value.is_integer():
                    raise ValueError(f"Expected an integer for {key}")
                value = int(value)
            if key not in _FREE_KEYS and value <= 0:
                raise ValueError(f"{key} must be positive")
        p[key] = value
    return p


def profile_points(text):
    points = [
        tuple(map(float, pair.split(","))) for pair in text.split(";") if pair.strip()
    ]
    if points and points[0] == points[-1]:
        points.pop()
    if not 3 <= len(points) <= 512 or any(
        len(pt) != 2 or not np.isfinite(pt).all() for pt in points
    ):
        raise ValueError("Enter 3 to 512 coordinate pairs separated by semicolons")
    return points


def _primitive(cq, tool, p, pos, axis):
    s = cq.Solid
    if tool == "Box":
        return (
            cq.Workplane("XY", origin=pos)
            .box(p["length"], p["width"], p["height"], centered=(True, True, False))
            .val()
        )
    if tool == "Sphere":
        return s.makeSphere(p["radius"], pos, angleDegrees1=-90)
    if tool == "Cylinder":
        return s.makeCylinder(p["radius"], p["height"], pos, axis)
    if tool == "Cone":
        if p["top"] < 0 or p["top"] == p["radius"]:
            raise ValueError(
                "Top radius must be nonnegative and different from the base"
            )
        return s.makeCone(p["radius"], p["top"], p["height"], pos, axis)
    if tool == "Torus":
        if p["tube"] >= p["radius"]:
            raise ValueError("Tube radius must be smaller than ring radius")
        return s.makeTorus(p["radius"], p["tube"], pos, axis)
    wp = cq.Workplane("XZ" if tool == "Revolve" else "XY", origin=pos)
    if tool == "Slot":
        if p["length"] <= p["width"]:
            raise ValueError("Slot length must exceed its width")
        wp = wp.slot2D(p["length"], p["width"], p["angle"])
    elif tool == "Prism":
        if not 3 <= p["sides"] <= 256:
            raise ValueError("Use 3 to 256 sides")
        wp = wp.polygon(p["sides"], p["diameter"])
    else:
        points = profile_points(p["profile"])
        wp = wp.polyline(points).close()
        if tool == "Revolve":
            if not 0 < p["angle"] <= 360 or min(pt[0] for pt in points) < 0:
                raise ValueError("Use positive radii and a sweep up to 360 degrees")
            return wp.revolve(p["angle"], (0, 0), (0, 1)).val()
    return wp.extrude(p["height"]).val()


def _face(shape, index, planar=False):
    faces = shape.Faces()
    if not 0 <= index < len(faces):
        raise ValueError(f"face {index} no longer exists")
    if planar and faces[index].geomType() != "PLANE":
        raise ValueError("Select a planar face")
    return faces[index]


def _termination(cq, shape, p):
    """The profile face, the signed travel along its normal and, for a
    symmetric end, the opposite travel."""
    face = _face(shape, p["face"], planar=True)
    end, distance = p["end"], p["distance"]
    if end in ("blind", "symmetric", "through all") and not distance:
        raise ValueError("Choose a face and a nonzero distance")
    if end == "blind":
        return face, distance, 0.0
    if end == "symmetric":
        return face, distance / 2, -distance / 2
    if end == "through all":
        span = shape.BoundingBox().DiagonalLength * 2
        return face, float(np.sign(distance)) * span, 0.0
    target = _face(shape, p["to_face"])
    normal = face.normalAt()
    travel = (target.Center() - face.Center()).dot(normal)
    if end == "offset from face":
        travel += p["offset"]
    if abs(travel) < 1e-9:
        raise ValueError("The target face is in the plane of the profile")
    return face, travel, 0.0


def extrude_preview(shape, params):
    """The direction and length an Extrude would travel, and which side it
    keeps, without building it."""
    face, travel, back = _termination(kernel(), shape, parameters("Extrude", params))
    normal = face.normalAt()
    return dict(
        origin=list(face.Center().toTuple()),
        normal=list(normal.toTuple()),
        travel=travel,
        backward=back,
        adds=(
            params.get("distance", 5.0) if params.get("end") == "symmetric" else travel
        )
        > 0,
    )


def _draft(cq, shape, p):
    from OCP.BRepOffsetAPI import BRepOffsetAPI_DraftAngle
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt

    maker = BRepOffsetAPI_DraftAngle(shape.wrapped)
    neutral = gp_Pln(gp_Pnt(0, 0, p["neutral_z"]), gp_Dir(0, 0, 1))
    ids = sorted({int(i) for i in p["faces"].split(",") if i.strip()})
    if not ids:
        raise ValueError("Name the faces to draft")
    for i in ids:
        maker.Add(
            _face(shape, i).wrapped, gp_Dir(0, 0, 1), np.radians(p["angle"]), neutral
        )
        if not maker.AddDone():
            raise ValueError(f"face {i} cannot be drafted")
    maker.Build()
    return cq.Shape.cast(maker.Shape())


def path_stations(path: str, count: int, spacing: float):
    """``(position, heading)`` of each instance along a polyline; heading is
    the angle of travel in the XY plane."""
    points = [tuple(map(float, t.split(","))) for t in path.split(";") if t.strip()]
    pts = np.asarray(points, float)
    if pts.ndim != 2 or pts.shape[1] != 3 or len(pts) < 2:
        raise ValueError("Enter at least two x,y,z points separated by semicolons")
    seg = np.diff(pts, axis=0)
    length = np.linalg.norm(seg, axis=1)
    if not np.all(length > 0):
        raise ValueError("Path points must differ")
    total = float(length.sum())
    step = spacing if spacing > 0 else total / max(count - 1, 1)
    if step * (count - 1) > total * (1 + 1e-9):
        raise ValueError("The instances run past the end of the path")
    cumulative = np.concatenate([[0.0], np.cumsum(length)])
    out = []
    for k in range(count):
        s = min(k * step, total)
        i = min(int(np.searchsorted(cumulative, s, side="right")) - 1, len(seg) - 1)
        position = pts[i] + seg[i] * (s - cumulative[i]) / length[i]
        out.append((position, float(np.degrees(np.arctan2(seg[i][1], seg[i][0])))))
    return out


def _path_pattern(cq, shape, p, history):
    index = p["source"]
    if not 0 <= index < len(history):
        raise ValueError("The source feature comes earlier in the history")
    source = history[index]
    tool = source["tool"]
    if tool not in PROFILES and tool not in ("Hole", "Countersink", "Counterbore"):
        raise ValueError("Pattern a primitive or a hole feature")
    if not 2 <= p["count"] <= 200:
        raise ValueError("Use 2 to 200 instances")
    skipped = {int(i) for i in p["skipped"].split(",") if i.strip()}
    stations = path_stations(p["path"], p["count"], p["spacing"])
    origin, heading0 = stations[0]
    q = parameters(tool, source["parameters"])
    for k in range(1, p["count"]):
        if k in skipped:
            continue
        position, heading = stations[k]
        move = position - origin
        if tool in PROFILES:
            pos = tuple(q.get(c, 0.0) for c in "xyz")
            axis = tuple(int(c == q.get("axis", "Z")) for c in "XYZ")
            body = _primitive(cq, tool, q, pos, axis).translate(tuple(move))
            if p["orient"] == "follow":
                centre = np.asarray(pos) + move
                body = body.rotate(
                    tuple(centre), tuple(centre + (0, 0, 1)), heading - heading0
                )
            op = {"Subtract": shape.cut, "Intersect": shape.intersect}.get(
                source["mode"], shape.fuse
            )
            shape = op(body).clean()
        else:
            moved = dict(source["parameters"])
            for c, key in enumerate("xyz"):
                if key in TOOLS[tool]:
                    moved[key] = q[key] + float(move[c])
            shape = _feature(cq, shape, dict(source, parameters=moved), history)
    return shape


def signature(face):
    """A surface identity that survives trimming: the plane or cylinder it
    lies on, else its type and centre."""
    kind = face.geomType()
    if kind == "PLANE":
        n = np.array(face.normalAt().toTuple())
        d = float(n @ np.array(face.Center().toTuple()))
        key = (*np.round(n, 5), round(d, 5))
    elif kind == "CYLINDER":
        surface = face._geomAdaptor()
        if not hasattr(surface, "Cylinder"):
            surface = surface.BasisSurface()
        c = surface.Cylinder()
        axis = c.Axis().Direction()
        place = c.Location()
        d = np.array([axis.X(), axis.Y(), axis.Z()])
        if d[np.argmax(np.abs(d))] < 0:
            d = -d
        x = np.array([place.X(), place.Y(), place.Z()])
        x -= (x @ d) * d
        key = (*np.round(d, 5), *np.round(x, 4), round(float(c.Radius()), 4))
    else:
        key = tuple(np.round(face.Center().toTuple(), 4))
    return (kind,) + tuple(float(v) for v in key)


def _areas(shape):
    out = {}
    for face in shape.Faces() if shape is not None else []:
        key = signature(face)
        out[key] = out.get(key, 0.0) + face.Area()
    return out


def anchor_keys(feature):
    """The face and edge references of a feature as ``[(kind, index)]``."""
    p = feature["parameters"]
    tool = feature["tool"]
    out = []
    if tool in ("Extrude", "Shell"):
        out.append(("face", int(p.get("face", 0))))
    if tool in ("Extrude", "Hole") and p.get("end", "").endswith("face"):
        out.append(("face", int(p.get("to_face", 0))))
    if tool in ("Draft", "Defeature"):
        out += [("face", int(i)) for i in str(p.get("faces", "")).split(",") if i]
    if tool == "VariableFillet":
        out.append(("edge", int(p.get("edge", 0))))
    if tool in ("Fillet", "Chamfer") and p.get("edges", "all") != "all":
        out += [("edge", int(i)) for i in str(p["edges"]).split(",") if i.strip()]
    return out


def candidates(shape, anchor, kind):
    """The faces or edges of ``shape`` nearest a lost reference."""
    items = shape.Faces() if kind == "face" else shape.Edges()
    wanted = anchor.get("type")
    ranked = [
        (
            float(
                np.linalg.norm(np.subtract(item.Center().toTuple(), anchor["centre"]))
            ),
            i,
        )
        for i, item in enumerate(items)
        if wanted is None or item.geomType() == wanted
    ]
    return [i for _, i in sorted(ranked)]


def _feature(cq, shape, feature, history=()):
    tool = feature["tool"]
    p = parameters(tool, feature["parameters"])
    pos = tuple(p.get(k, 0.0) for k in "xyz")
    axis = tuple(int(k == p.get("axis", "Z")) for k in "XYZ")
    end = tuple(a + b for a, b in zip(pos, axis))
    if tool in PROFILES or tool == "Combine":
        body = (
            cq.Shape.importBrep(io.BytesIO(feature["operand"].encode()))
            if tool == "Combine"
            else _primitive(cq, tool, p, pos, axis)
        )
        mode = feature["mode"]
        if shape is None and mode == "New":
            return body
        if shape is None or mode not in MODES[1:]:
            raise ValueError("Start with a new solid, then choose a Boolean operation")
        return {
            "Union": shape.fuse,
            "Subtract": shape.cut,
            "Intersect": shape.intersect,
        }[mode](body).clean()
    if shape is None:
        raise ValueError("Create or import a solid first")
    if tool in PATTERNS:
        from .hole_patterns import rebuild

        return rebuild(cq, shape, tool, p, feature["pattern"])
    if tool == "Defeature":
        from . import simplification

        ids = [int(i) for i in p["faces"].split(",") if i.strip()]
        return simplification.remove_faces(shape, ids).clean()
    if tool == "MergeEdges":
        from . import simplification

        return simplification.merge_edges(shape)
    if tool == "PathPattern":
        return _path_pattern(cq, shape, p, history)
    if tool == "Shell":
        face = _face(shape, p["face"], planar=True)
        return shape.Solids()[0].hollow([face], -p["thickness"]).clean()
    if tool == "Draft":
        return _draft(cq, shape, p)
    if tool == "Rib":
        start = np.array([p["x"], p["y"]])
        span = np.array([p["x2"], p["y2"]]) - start
        length = float(np.linalg.norm(span))
        if length <= 0:
            raise ValueError("The rib needs two different end points")
        middle = start + span / 2
        body = (
            cq.Workplane("XY", origin=(middle[0], middle[1], p["z"]))
            .box(length, p["thickness"], p["height"], centered=(True, True, False))
            .val()
            .rotate(
                (middle[0], middle[1], 0),
                (middle[0], middle[1], 1),
                float(np.degrees(np.arctan2(span[1], span[0]))),
            )
        )
        return shape.fuse(body).clean()
    if tool == "Countersink":
        if not p["sink"] > p["diameter"] or not 0 < p["angle"] < 180:
            raise ValueError("The sink must be wider than the hole, angle below 180")
        box = shape.BoundingBox()
        start = (p["x"], p["y"], box.zmin - 1)
        ray = cq.Edge.makeLine(start, (p["x"], p["y"], box.zmax + 1))
        hits = shape.intersect(ray).Vertices()
        if not hits:
            raise ValueError("The drill axis misses the solid")
        entry = max(v.Z for v in hits)
        drop = (p["sink"] - p["diameter"]) / 2 / np.tan(np.radians(p["angle"]) / 2)
        cone = cq.Solid.makeCone(
            p["sink"] / 2 + np.tan(np.radians(p["angle"]) / 2),
            p["diameter"] / 2,
            drop + 1,
            (p["x"], p["y"], entry + 1),
            (0, 0, -1),
        )
        drill = cq.Solid.makeCylinder(
            p["diameter"] / 2, box.DiagonalLength + 2, start, (0, 0, 1)
        )
        return shape.cut(cone.fuse(drill)).clean()
    if tool == "VariableFillet":
        from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet

        edges = shape.Edges()
        if not 0 <= p["edge"] < len(edges):
            raise ValueError("Invalid edge selection")
        maker = BRepFilletAPI_MakeFillet(shape.wrapped)
        maker.Add(p["radius"], p["end_radius"], edges[p["edge"]].wrapped)
        return cq.Shape.cast(maker.Shape()).clean()
    if tool in ("Hole", "Counterbore"):
        box = shape.BoundingBox()
        start = list(pos)
        i = axis.index(1)
        start[i] = (box.xmin, box.ymin, box.zmin)[i] - 1
        length = box.DiagonalLength + 2
        direction = axis
        end = p.get("end", "through all")
        if end != "through all":  # entered from the far side, towards -axis
            top = (box.xmax, box.ymax, box.zmax)[i]
            far = list(start)
            far[i] = top + 1
            ray = cq.Edge.makeLine(start, far)
            hits = shape.intersect(ray).Vertices()
            if not hits:
                raise ValueError("The drill axis misses the solid")
            entry = max(v.toTuple()[i] for v in hits)
            start[i] = entry + 1
            direction = tuple(-a for a in axis)
            if end == "blind":
                length = p["depth"] + 1
            else:
                target = _face(shape, p["to_face"])
                length = entry - target.Center().toTuple()[i] + 1
                if length <= 1:
                    raise ValueError("The target face is not below the entry face")
        cutter = cq.Solid.makeCylinder(p["diameter"] / 2, length, start, direction)
        if tool == "Counterbore":
            if p["bore"] <= p["diameter"]:
                raise ValueError("Bore diameter must exceed the hole diameter")
            ray = cq.Edge.makeLine(start, (p["x"], p["y"], box.zmax + 1))
            hits = shape.intersect(ray).Vertices()
            if not hits:
                raise ValueError("The drill axis misses the solid")
            entry = max(v.Z for v in hits)
            cutter = cutter.fuse(
                cq.Solid.makeCylinder(
                    p["bore"] / 2,
                    p["depth"] + 1,
                    (p["x"], p["y"], entry + 1),
                    (0, 0, -1),
                )
            )
        return shape.cut(cutter).clean()
    if tool == "Extrude":
        face, travel, back = _termination(cq, shape, p)
        body = cq.Solid.extrudeLinear(
            face.outerWire(), face.innerWires(), face.normalAt() * travel
        )
        if back:
            body = body.fuse(
                cq.Solid.extrudeLinear(
                    face.outerWire(), face.innerWires(), face.normalAt() * back
                )
            )
        if p["end"] == "symmetric":
            return (shape.fuse(body) if p["distance"] > 0 else shape.cut(body)).clean()
        return (shape.fuse(body) if travel > 0 else shape.cut(body)).clean()
    if tool in ("Fillet", "Chamfer"):
        edges = shape.Edges()
        if p["edges"] != "all":
            ids = sorted(set(map(int, p["edges"].split(","))))
            if not ids or min(ids) < 0 or max(ids) >= len(edges):
                raise ValueError("Invalid edge selection")
            edges = [edges[i] for i in ids]
        if tool == "Fillet":
            return shape.fillet(p["radius"], edges)
        if p["distance"] <= 0:
            raise ValueError("Chamfer distance must be positive")
        return shape.chamfer(p["distance"], None, edges)
    if tool == "Move":
        return shape.translate(pos)
    if tool == "Rotate":
        return shape.rotate(pos, end, p["angle"])
    if tool == "Mirror":
        return shape.mirror(p["plane"], pos)
    if tool == "Scale":
        return shape.scale(p["factor"])
    n = p["count"]
    if not 2 <= n <= 100 or n * len(shape.Faces()) > 10000:
        raise ValueError("Use 2–100 instances and at most 10,000 patterned faces")
    return cq.Compound.makeCompound(
        [
            (
                shape.rotate(pos, end, 360 * i / n)
                if tool == "Circular"
                else shape.translate(tuple(i * v for v in pos))
            )
            for i in range(n)
        ]
    )


def _display(shape, features, base):
    """Keep triangle and curve IDs in the kernel's face and edge order."""
    faces, edges = shape.Faces(), shape.Edges()
    box = shape.BoundingBox()
    tol = box.DiagonalLength / 1000
    shape.mesh(tol, 0.12)
    points, triangles, ids = [], [], []
    for i, face in enumerate(faces):
        vertices, cells = face.tessellate(tol, 0.12)
        triangles.extend(np.asarray(cells, dtype=int).reshape(-1, 3) + len(points))
        points.extend(v.toTuple() for v in vertices)
        ids.extend([i] * len(cells))
    if not triangles:
        raise ValueError("Empty CAD surface")
    # Weld the shared vertices of the independently triangulated faces.
    _, first, reverse = np.unique(
        np.round(np.asarray(points) / tol, 9),
        axis=0,
        return_index=True,
        return_inverse=True,
    )
    mesh = mio.Mesh(
        np.asarray(points)[first],
        [("triangle", reverse.ravel()[triangles])],
        cell_data={"cad:face": [np.asarray(ids)]},
    )
    points, lines, ids = [], [], []
    for i, edge in enumerate(edges):
        if edge.Length() <= 1e-10:
            continue
        coords = [
            v.toTuple() for v in edge.sample(2 if edge.geomType() == "LINE" else 64)[0]
        ]
        if edge.IsClosed():
            coords.append(coords[0])
        start = len(points)
        points.extend(coords)
        lines.extend((j, j + 1) for j in range(start, len(points) - 1))
        ids.extend([i] * (len(coords) - 1))
    overlay = (
        mio.Mesh(
            np.asarray(points),
            [("line", np.asarray(lines))],
            cell_data={"cad:edge": [np.asarray(ids)]},
        )
        if lines
        else None
    )
    count = len(shape.Solids())
    summary = f"{count} {'solid' if count == 1 else 'solids'} · {len(faces)} faces · {len(edges)} edges\nVolume {shape.Volume():.6g} mm³ · Area {shape.Area():.6g} mm²"
    mesh._solid_model = Model(features, base, shape, overlay, summary)
    return mesh


def build(features, base="", cancelled=lambda: False, upto=None):
    cq = kernel()
    shape = cq.Shape.importBrep(io.BytesIO(base.encode())) if base else None
    features = [dict(f) for f in features]
    surfaces = {key: -1 for key in _areas(shape)}
    reads, anchors = [], []
    body = None
    for i, feature in enumerate(features[:upto], 0):
        if cancelled():
            raise mio.CancelledError("CAD rebuild cancelled")
        if feature.get("tool") not in (*TOOLS, *PATTERNS) or feature.get(
            "mode"
        ) not in (
            *MODES,
            "Edit",
        ):
            raise ValueError(f"Unknown CAD feature {i + 1}")
        reads.append(set())
        anchors.append({})
        if feature.get("suppressed"):
            continue
        try:
            previous = shape
            for kind, k in anchor_keys(feature):
                items = previous.Faces() if kind == "face" else previous.Edges()
                if 0 <= k < len(items):
                    anchors[i][(kind, k)] = dict(
                        centre=list(items[k].Center().toTuple()),
                        type=items[k].geomType(),
                    )
                    if kind == "face" and surfaces.get(signature(items[k]), -1) >= 0:
                        reads[i].add(surfaces[signature(items[k])])
            shape = _feature(cq, shape, feature, features[:i])
            if not shape.Solids() or not shape.isValid():
                raise ValueError("No valid solid remains")
            if (
                feature["tool"] in ("Hole", "Counterbore", "Countersink")
                or feature.get("mode") == "Subtract"
            ):
                if shape.Volume() >= previous.Volume() - 1e-10:
                    raise ValueError("The cutter misses the solid")
        except Exception as exc:
            raise ValueError(f"Feature {i + 1} ({feature['tool']}): {exc}") from exc
        before, after = _areas(previous), _areas(shape)
        for key, area in before.items():
            if abs(after.get(key, 0.0) - area) > 1e-6 * max(area, 1.0):
                if surfaces.get(key, -1) >= 0:
                    reads[i].add(surfaces[key])
        for key in after:
            surfaces.setdefault(key, i)
        if body is None:
            body = i
        else:
            reads[i].add(body)
        if feature["tool"] == "PathPattern":
            reads[i].add(int(feature["parameters"].get("source", 0)))
        reads[i].discard(i)
    if shape is None or not shape.Solids() or not shape.isValid():
        raise ValueError("Expected a valid solid")
    result = _display(shape, features, base)
    part = result._solid_model
    part.marker = upto
    part.owners = tuple(surfaces.get(signature(f), -1) for f in shape.Faces())
    part.reads = tuple(frozenset(r) for r in reads)
    part.anchors = tuple(anchors)
    if cancelled():
        raise mio.CancelledError("CAD rebuild cancelled")
    return result


def read_asset(path):
    if Path(path).suffix.lower() == ".mppcad":
        return read(path)
    return mio.read(str(path))


def write_asset(path, mesh):
    if model(mesh):
        path = path.with_suffix(".mppcad")
        write(path, mesh)
    else:
        mio.write(path, mesh)
    return path


def read(path):
    path = Path(path)
    if path.suffix.lower() == ".mppcad":
        recipe = json.loads(path.read_text(encoding="utf-8"))
        if recipe["version"] != 1:
            raise ValueError("Unsupported CAD model version")
        return build(recipe["features"], recipe["base"])
    cq = kernel()
    if path.suffix.lower() == ".brep":
        shape = cq.Shape.importBrep(str(path))
    else:
        shape = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    return build([], snapshot(shape))


def snapshot(shape):
    """Embed the exact operand so further edits don't require the original file."""
    stream = io.BytesIO()
    if not shape.exportBrep(stream):
        raise ValueError("Could not serialize CAD solid")
    return stream.getvalue().decode()


def write(path, mesh):
    from .project import atomic_write_text

    path = Path(path)
    part = model(mesh)
    ext = path.suffix.lower()
    if ext == ".mppcad":
        atomic_write_text(
            path,
            json.dumps(
                dict(version=1, features=part.features, base=part.base), allow_nan=False
            ),
        )
    elif ext in (".step", ".stp"):
        status = part.shape.exportStep(str(path))
        if status.name != "IFSelect_RetDone":
            raise IOError("STEP export failed")
    elif ext != ".brep" or not part.shape.exportBrep(str(path)):
        raise ValueError("Choose .mppcad, .step, .stp or .brep")
