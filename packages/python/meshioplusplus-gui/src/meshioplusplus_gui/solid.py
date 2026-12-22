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
    "Hole": dict(diameter=6.0, axis=AXES, **ORIGIN),
    "Counterbore": dict(diameter=6.0, bore=10.0, depth=3.0, x=0.0, y=0.0),
    "Extrude": dict(distance=5.0, face=0),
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
            if (
                key
                not in ("x", "y", "z", "angle", "face", "top", "distance", "pitch_y")
                and value <= 0
            ):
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


def _feature(cq, shape, feature):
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
    if tool in ("Hole", "Counterbore"):
        box = shape.BoundingBox()
        start = list(pos)
        i = axis.index(1)
        start[i] = (box.xmin, box.ymin, box.zmin)[i] - 1
        cutter = cq.Solid.makeCylinder(
            p["diameter"] / 2, box.DiagonalLength + 2, start, axis
        )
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
        if not 0 <= p["face"] < len(shape.Faces()) or not p["distance"]:
            raise ValueError("Choose a face and a nonzero distance")
        face = shape.Faces()[p["face"]]
        if face.geomType() != "PLANE":
            raise ValueError("Select a planar face")
        body = cq.Solid.extrudeLinear(
            face.outerWire(), face.innerWires(), face.normalAt() * p["distance"]
        )
        return (shape.fuse(body) if p["distance"] > 0 else shape.cut(body)).clean()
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


def build(features, base="", cancelled=lambda: False):
    cq = kernel()
    shape = cq.Shape.importBrep(io.BytesIO(base.encode())) if base else None
    for i, feature in enumerate(features, 1):
        if cancelled():
            raise mio.CancelledError("CAD rebuild cancelled")
        if feature.get("tool") not in (*TOOLS, *PATTERNS) or feature.get(
            "mode"
        ) not in (
            *MODES,
            "Edit",
        ):
            raise ValueError(f"Unknown CAD feature {i}")
        if feature.get("suppressed"):
            continue
        try:
            previous = shape
            shape = _feature(cq, shape, feature)
            if not shape.Solids() or not shape.isValid():
                raise ValueError("No valid solid remains")
            if (
                feature["tool"] in ("Hole", "Counterbore")
                or feature.get("mode") == "Subtract"
            ):
                if shape.Volume() >= previous.Volume() - 1e-10:
                    raise ValueError("The cutter misses the solid")
        except Exception as exc:
            raise ValueError(f"Feature {i} ({feature['tool']}): {exc}") from exc
    if shape is None or not shape.Solids() or not shape.isValid():
        raise ValueError("Expected a valid solid")
    result = _display(shape, features, base)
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
