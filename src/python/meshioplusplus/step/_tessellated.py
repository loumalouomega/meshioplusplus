"""Tessellated STEP geometry (AP242), read and written without a CAD kernel: the
twin of ``detail/step_ap242.cpp`` and ``detail/step_tessellated.cpp``.

What the twin leaves to the core: a cavity inside a body, which it turns outward
as any other shell, and the outside of an open one.
"""

from __future__ import annotations

import math

import numpy as np

from .._common import warn
from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh
from .._read_limits import check_expansion
from ._part21 import PREFIX, Ref, StepFile, at, refs

#: Keyword -> (it names a B-rep face, it holds strips and fans).
FACES = {
    "TRIANGULATED_FACE": (True, False),
    "COMPLEX_TRIANGULATED_FACE": (True, True),
    "TRIANGULATED_SURFACE_SET": (False, False),
    "COMPLEX_TRIANGULATED_SURFACE_SET": (False, True),
}
_BREP = frozenset(
    (
        "ADVANCED_FACE",
        "FACE_SURFACE",
        "FACETED_BREP",
        "GEOMETRIC_CURVE_SET",
        "GEOMETRIC_SET",
        "EDGE_BASED_WIREFRAME_MODEL",
        "SHELL_BASED_WIREFRAME_MODEL",
    )
)
_SETS = frozenset(
    ("TESSELLATED_GEOMETRIC_SET", "TESSELLATED_SOLID", "TESSELLATED_SHELL")
)
#: The SI prefixes of the metre, in millimetres.
_PREFIXES = {
    None: 1000.0,
    "KILO": 1e6,
    "HECTO": 1e5,
    "DECA": 1e4,
    "DECI": 100.0,
    "CENTI": 10.0,
    "MILLI": 1.0,
    "MICRO": 1e-3,
    "NANO": 1e-6,
    "PICO": 1e-9,
}
_DEPTH = 256


def content(file: StepFile):
    """``(tessellated, brep)``: the kinds of geometry a file holds."""
    kinds = {file.simple(i) for i in file}
    return not kinds.isdisjoint(FACES), not kinds.isdisjoint(_BREP)


def unit_factor(file: StepFile, unit, depth=0) -> float:
    """A unit in millimetres (a length) or radians (an angle), 0.0 for neither."""
    si = file.args(unit, "SI_UNIT")
    if si is not None:
        prefix, name = at(si, 0), at(si, 1)
        if name == "RADIAN" and prefix is None:
            return 1.0
        return _PREFIXES.get(prefix, 0.0) if name == "METRE" else 0.0
    measure = at(file.args(unit, "CONVERSION_BASED_UNIT"), 1, Ref)
    if depth < _DEPTH:
        for keyword in (
            "LENGTH_MEASURE_WITH_UNIT",
            "PLANE_ANGLE_MEASURE_WITH_UNIT",
            "MEASURE_WITH_UNIT",
        ):
            args = file.args(measure, keyword)
            value, base = at(args, 0, (int, float)), at(args, 1, Ref)
            if value is not None and base is not None:
                return value * unit_factor(file, base, depth + 1)
    return 0.0


def linked_face(file: StepFile, ident) -> int:
    """The B-rep face a tessellated face lies on, or the face itself."""
    keyword = file.simple(ident)
    if FACES.get(keyword, (False,))[0]:
        link = at(file.args(ident, keyword), 4, Ref)
        if link is not None:
            return int(link)
    return int(ident)


class _Reader:
    def __init__(self, file: StepFile):
        self.file = file
        self.skipped: set = set()
        self.bodies: dict = {}
        self.emitted: set = set()
        self.active: set = set()
        self.names: list = []
        self.xyz: list = []
        self.triangles: list = []
        self.face_of: list = []
        self.step_face: list = []
        self.body_of: list = []
        self.num_points = self.num_faces = self.visits = 0

    def skip(self, what):
        if what not in self.skipped:
            self.skipped.add(what)
            warn(f"step: {what}")

    # --- the product structure ------------------------------------------------

    def collect(self):
        file = self.file
        self.reps: dict = {}  # id -> (items, millimetres per unit)
        relations, product, component = [], {}, {}
        for ident in file:
            for keyword in file.parts(ident):
                if (
                    "SHAPE_REPRESENTATION" in keyword
                    and "RELATIONSHIP" not in keyword
                    and keyword != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
                ):
                    parts = file.parts(ident)
                    args = parts.get("REPRESENTATION") if len(parts) > 1 else None
                    args = args or parts[keyword]
                    if len(args) < 2:
                        continue
                    self.reps[ident] = (refs(args[1]), self.scale(at(args, 2, Ref)))
                    break
        self.group = {i: i for i in self.reps}
        for ident in file:
            parts = file.parts(ident)
            args = parts.get("SHAPE_DEFINITION_REPRESENTATION")
            if args is not None:
                if at(args, 1) in self.reps:
                    product[at(args, 1)] = self.definition(at(args, 0, Ref))
                continue
            args = parts.get("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
            if args is not None:
                usage = file.args(
                    self.definition(at(args, 1, Ref)), "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                )
                child = at(usage, 4, Ref)
                if child is not None:
                    component[at(args, 0)] = child
                continue
            args = parts.get(
                "REPRESENTATION_RELATIONSHIP"
                if len(parts) > 1
                else "SHAPE_REPRESENTATION_RELATIONSHIP"
            )
            first, second = at(args, 2), at(args, 3)
            if first not in self.reps or second not in self.reps:
                continue
            if "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" in parts:
                relations.append((ident, first, second))
            else:  # two representations of one shape
                a, b = self.find(first), self.find(second)
                order = list(self.reps)
                low, high = sorted((a, b), key=order.index)
                self.group[high] = low
        self.members: dict = {}
        self.product: dict = {}
        for ident in self.reps:
            root = self.find(ident)
            self.members.setdefault(root, []).append(ident)
            if product.get(ident):
                self.product.setdefault(root, product[ident])
        self.children: dict = {}
        self.placed: set = set()
        for ident, first, second in relations:
            self.place(ident, first, second, component.get(ident))

    def find(self, ident):
        while self.group[ident] != ident:
            ident = self.group[ident]
        return ident

    def scale(self, context) -> float:
        factor = 1.0
        for unit in refs(
            at(self.file.args(context, "GLOBAL_UNIT_ASSIGNED_CONTEXT"), 0)
        ):
            if "LENGTH_UNIT" in self.file.parts(unit):
                factor = unit_factor(self.file, unit) or factor
        return factor

    def definition(self, shape):
        return at(self.file.args(shape, "PRODUCT_DEFINITION_SHAPE"), 2, Ref)

    def product_name(self, definition) -> str:
        file = self.file
        args = file.args(definition, "PRODUCT_DEFINITION") or file.args(
            definition, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"
        )
        formation = at(args, 2, Ref)
        product = at(file.args(formation, file.simple(formation)), 2, Ref)
        args = file.args(product, "PRODUCT")
        return at(args, 1, str) or at(args, 0, str) or ""

    def direction(self, ident):
        values = at(self.file.args(ident, "DIRECTION"), 1, list)
        if values is None or len(values) < 3:
            return None
        return np.array(values[:3], dtype=np.float64)

    def placement(self, ident, scale):
        """``(R, t)`` of an AXIS2_PLACEMENT_3D, or ``None``."""
        args = self.file.args(ident, "AXIS2_PLACEMENT_3D")
        point = at(self.file.args(at(args, 1, Ref), "CARTESIAN_POINT"), 1, list)
        if point is None or len(point) < 3:
            return None
        z, x = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])
        if at(args, 2, Ref) is not None:
            z = self.direction(args[2])
        if at(args, 3, Ref) is not None:
            x = self.direction(args[3])
        if z is None or x is None or not math.sqrt(_dot(z, z)) > 0.0:
            return None
        z = z / math.sqrt(_dot(z, z))
        for _ in range(2):
            p = x - _dot(x, z) * z
            size = math.sqrt(_dot(p, p))
            if size > 1e-9 * math.sqrt(_dot(x, x)):
                x = p / size
                break
            along_x = abs(z[0]) > 0.9
            x = np.array([0.0, 1.0, 0.0] if along_x else [1.0, 0.0, 0.0])
        y = np.array(
            [
                z[1] * x[2] - z[2] * x[1],
                z[2] * x[0] - z[0] * x[2],
                z[0] * x[1] - z[1] * x[0],
            ]
        )
        return np.column_stack([x, y, z]), np.array(point[:3], dtype=float) * scale

    def place(self, ident, first, second, component):
        file = self.file
        transform = at(
            file.args(ident, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"), 0, Ref
        )
        items = file.args(transform, "ITEM_DEFINED_TRANSFORMATION")
        one = self.placement(at(items, 2, Ref), self.reps[first][1])
        two = self.placement(at(items, 3, Ref), self.reps[second][1])
        child, parent = self.find(first), self.find(second)
        # The first is the component, unless the occurrence names the second's.
        if (
            component
            and self.product.get(parent) == component
            and self.product.get(child) != component
        ):
            child, parent, one, two = parent, child, two, one
        self.placed.add(child)
        if one is None or two is None:
            self.skip(
                "a component is left out: its placement is not a pair of "
                "AXIS2_PLACEMENT_3D"
            )
            return
        self.children.setdefault(parent, []).append((child, _after(two, _inverse(one))))

    # --- the triangles --------------------------------------------------------

    def face(self, ident, keyword, scale, body):
        link, strips = FACES[keyword]
        what = f"{PREFIX}{keyword} #{ident}"
        args = self.file.args(ident, keyword)
        if len(args) != 6 + link + strips:
            raise ReadError(f"{what} ends before its triangles")
        xyz = self.coordinates(at(args, 1, Ref), what)
        index = args[4 + link] or []
        body["faces"].append(linked_face(self.file, ident))
        rows = []
        for k, lists in enumerate(args[5 + link :]):
            for row in lists or []:
                if not isinstance(row, list) or len(row) < 3:
                    raise ReadError(f"{what} has a triangle without three corners")
                if not strips and len(row) != 3:
                    raise ReadError(f"{what} has a triangle without three corners")
                for j in range(2, len(row)):
                    if k == 1:
                        rows.append((row[0], row[j - 1], row[j]))
                    elif j % 2 == 0:
                        rows.append((row[j - 2], row[j - 1], row[j]))
                    else:
                        rows.append((row[j - 1], row[j - 2], row[j]))
        try:
            corners = np.array(rows, dtype=np.int64).reshape(-1, 3)
            if index:
                index = np.array(index, dtype=np.int64)
                if corners.size and (corners.min() < 1 or corners.max() > len(index)):
                    raise ReadError(f"{what} has a corner outside its point index")
                corners = index[corners - 1]
        except (TypeError, ValueError):
            raise ReadError(f"{what} holds a corner that is no integer") from None
        if corners.size and (corners.min() < 1 or corners.max() > len(xyz)):
            raise ReadError(f"{what} has a corner outside its coordinates")
        corners = _proper(corners)[0] - 1
        body["corners"].append(xyz[corners].reshape(-1, 3) * scale)
        body["face_of"].append(np.full(len(corners), len(body["faces"]) - 1))

    def coordinates(self, ident, what):
        points = at(self.file.args(ident, "COORDINATES_LIST"), 2, list)
        if points is None:
            raise ReadError(f"{what} names no coordinates")
        try:
            xyz = np.array(points, dtype=np.float64).reshape(len(points), 3)
        except (TypeError, ValueError):
            xyz = np.array([[math.nan] * 3])
        if not np.all(np.isfinite(xyz)):
            raise ReadError(
                f"{PREFIX}#{ident} has a point without three finite coordinates"
            )
        return xyz

    def faces(self, item, scale, body, depth=0):
        keyword = self.file.simple(item)
        if item not in self.file._text or depth > _DEPTH:
            return
        self.visits += 1
        check_expansion(self.visits * 64, self.file.size, "a STEP tessellation")
        if keyword in FACES:
            self.face(item, keyword, scale, body)
        elif keyword in _SETS:
            for ident in refs(at(self.file.args(item, keyword), 1)):
                self.faces(ident, scale, body, depth + 1)
        elif keyword:
            self.skip(f"{keyword} is not read")
        else:
            self.skip("a complex tessellated item is not read")

    def body(self, item, scale):
        body: dict = {"faces": [], "corners": [], "face_of": []}
        self.faces(item, scale, body)
        name = at(self.file.args(item, self.file.simple(item)), 0, str) or ""
        corners = np.concatenate(body["corners"] or [np.zeros((0, 3))])
        face_of = np.concatenate(body["face_of"] or [np.zeros(0, dtype=np.int64)])
        # One point per place, in order of first use; -0.0 is 0.0.
        seen: dict = {}
        ids = np.array(
            [
                seen.setdefault(p, len(seen))
                for p in map(tuple, (corners + 0.0).tolist())
            ],
            dtype=np.int64,
        ).reshape(-1, 3)
        first = np.zeros(len(seen), dtype=np.int64)
        first[ids.reshape(-1)[::-1]] = np.arange(len(corners))[::-1]
        ids, keep = _proper(ids)
        return name, corners[first], _orient(corners[first], ids), face_of[keep], body

    # --- the assembly ---------------------------------------------------------

    def item(self, item, scale, frame, product, only_new, depth):
        file, keyword = self.file, self.file.simple(item)
        if item not in file._text or depth > _DEPTH:
            return
        if keyword == "MAPPED_ITEM":
            args = file.args(item, keyword)
            source = file.args(at(args, 1, Ref), "REPRESENTATION_MAP")
            mapped = at(source, 1)
            if mapped not in self.reps:
                return
            to = self.placement(at(args, 2, Ref), scale)
            origin = self.placement(at(source, 0, Ref), self.reps[mapped][1])
            if to is None or origin is None:
                self.skip(
                    "a mapped item is left out: its placement is not a pair of "
                    "AXIS2_PLACEMENT_3D"
                )
                return
            inner = _after(frame, _after(to, _inverse(origin)))
            self.emit(self.find(mapped), inner, only_new, depth + 1)
            return
        if not keyword.startswith("TESSELLATED_") and keyword not in FACES:
            if not keyword and "TESSELLATED_ITEM" in file.parts(item):
                self.skip("a repositioned tessellated item is not read")
            return
        if only_new and item in self.emitted:
            return
        self.emitted.add(item)
        if (item, scale) not in self.bodies:
            self.bodies[item, scale] = self.body(item, scale)
        name, xyz, triangles, face_of, body = self.bodies[item, scale]
        if len(triangles) == 0:
            return
        turn, shift = frame
        self.xyz.append(
            np.column_stack(
                [
                    row[0] * xyz[:, 0] + row[1] * xyz[:, 1] + row[2] * xyz[:, 2] + t
                    for row, t in zip(turn, shift)
                ]
            )
        )
        self.triangles.append(triangles + self.num_points)
        self.face_of.append(face_of + self.num_faces)
        self.step_face.append(np.array(body["faces"], dtype=np.int64)[face_of])
        self.body_of.append(np.full(len(triangles), len(self.names)))
        self.num_points += len(xyz)
        self.num_faces += len(body["faces"])
        check_expansion(
            sum(a.nbytes for a in (self.xyz[-1], self.triangles[-1]))
            * len(self.triangles),
            self.file.size,
            "a STEP assembly",
        )
        base = unique = name or product or "body"
        k = 2
        while unique in self.names:
            unique, k = f"{base}_{k}", k + 1
        self.names.append(unique)

    def emit(self, group, frame, only_new, depth):
        self.visits += 1
        check_expansion(self.visits * 64, self.file.size, "a STEP assembly")
        if group in self.active or depth > _DEPTH:
            self.skip("an assembly contains itself; the inner one is left out")
            return
        self.active.add(group)
        product = self.product_name(self.product.get(group))
        seen = set()  # an item may be listed in two representations
        for rep in self.members[group]:
            items, scale = self.reps[rep]
            for item in items:
                if item not in seen:
                    seen.add(item)
                    self.item(item, scale, frame, product, only_new, depth)
        for child, inner in self.children.get(group, ()):
            self.emit(child, _after(frame, inner), only_new, depth + 1)
        self.active.discard(group)

    def read(self) -> Mesh:
        self.collect()
        identity = (np.eye(3), np.zeros(3))
        # The products nothing contains, then what no product reached.
        for with_product in (True, False):
            for group in self.members:
                if group not in self.placed and with_product == (group in self.product):
                    self.emit(group, identity, not with_product, 0)
        if not self.triangles:
            raise ReadError(
                f"{PREFIX}the file holds no triangulated face a shape representation "
                "reaches"
            )
        face_of = np.concatenate(self.face_of)
        body_of = np.concatenate(self.body_of)
        mesh = Mesh(
            np.concatenate(self.xyz),
            [CellBlock("triangle", np.concatenate(self.triangles))],
            cell_data={
                "cad:id": [face_of + 1],
                "cad:index": [face_of],
                "cad:kind": [np.zeros(len(face_of), dtype=np.int64)],
                "step:body": [body_of],
                "step:face": [np.concatenate(self.step_face)],
            },
            field_data={"meshio:length_unit": np.array([1e-3])},
        )
        for k, name in enumerate(self.names):
            add_region(mesh, name, np.flatnonzero(body_of == k), k)
        return mesh


def add_region(mesh, name, cells, tag):
    """A cell region of the one triangle block, as the core reads it."""
    from .._regions import Region

    mesh.regions.append(
        Region(name=name, kind="cell", dim=2, tag=int(tag), entries=cells)
    )


def _dot(a, b) -> float:
    return float(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])


def _after(outer, inner):
    (r, t), (s, u) = outer, inner
    turn = np.array([[_dot(r[i], s[:, j]) for j in range(3)] for i in range(3)])
    return turn, np.array([_dot(r[i], u) + t[i] for i in range(3)])


def _inverse(frame):
    r, t = frame
    return r.T.copy(), np.array([-_dot(r[:, i], t) for i in range(3)])


def _proper(rows):
    """The rows of three different points, and which they were."""
    keep = (
        (rows[:, 0] != rows[:, 1])
        & (rows[:, 1] != rows[:, 2])
        & (rows[:, 0] != rows[:, 2])
    )
    return rows[keep], keep


def _orient(xyz, triangles):
    """The triangles turned to agree with their neighbours: fewest first, and a
    closed component outward."""
    uses: dict = {}
    rows = triangles.tolist()
    for t, row in enumerate(rows):
        for k in range(3):
            u, v = row[k], row[(k + 1) % 3]
            uses.setdefault((min(u, v), max(u, v)), []).append((t, u < v))
    near: list = [[] for _ in rows]
    closed = [True] * len(rows)
    for pair in uses.values():
        if len(pair) == 2:
            (a, forward), (b, other) = pair
            near[a].append((b, forward == other))
            near[b].append((a, forward == other))
        else:
            for t, _ in pair:
                closed[t] = False
    turn: list = [None] * len(rows)
    for start in range(len(rows)):
        if turn[start] is not None:
            continue
        turn[start] = False
        part = [start]
        for t in part:  # grows while it is walked
            for other, flip in near[t]:
                if turn[other] is None:
                    turn[other] = turn[t] ^ flip
                    part.append(other)
        if any(turn[o] != (turn[t] ^ flip) for t in part for o, flip in near[t]):
            for t in part:  # one-sided: left as it is
                turn[t] = False
            continue
        if all(closed[t] for t in part):
            p = xyz[triangles[part]]
            volume = np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2]))
            inward = volume[~np.array([turn[t] for t in part])].sum()
            inward -= volume[np.array([turn[t] for t in part])].sum()
            swap = inward < 0.0
        else:
            swap = 2 * sum(turn[t] for t in part) > len(part)
        if swap:
            for t in part:
                turn[t] = not turn[t]
    out = triangles.copy()
    flipped = np.array(turn, dtype=bool)
    out[flipped] = out[flipped][:, [0, 2, 1]]
    return out


def read(filename) -> Mesh:
    """The triangles a STEP file stores, with its callouts."""
    from ._pmi import attach

    try:
        file = StepFile(filename)
        tessellated, brep = content(file)
        if tessellated:
            mesh = _Reader(file).read()
            attach(mesh, file)
            return mesh
    except (ValueError, TypeError, OverflowError, IndexError) as exc:
        # A value of another type than its place in the file asks for.
        raise ReadError(f"{PREFIX}{str(filename)!r} is malformed: {exc}") from exc
    if brep:
        raise NotImplementedError
    raise ReadError(f"{PREFIX}{str(filename)!r} stores no triangles")


def _face_keys(surface, cell_of):
    """Per triangle, the face it goes to: its ``cad:index``, else its
    ``segment:patch``."""
    for name in ("cad:index", "segment:patch"):
        if name in surface.cell_data:
            values = np.concatenate(
                [np.asarray(b).reshape(-1) for b in surface.cell_data[name]]
            )
            if len(values) == sum(len(b.data) for b in surface.cells):
                return values.astype(np.int64)[cell_of]
            break
    return np.zeros(len(cell_of), dtype=np.int64)


def write(filename, mesh):
    """Write a surface (or a volume mesh's skin) as AP242 triangles."""
    from .. import _provenance
    from .._feature_edges import _coords3
    from .._segment import surface_rings
    from .._skin import _has_skinnable_cells, extract_skin
    from .._units import length_unit
    from ._step import _pieces, _save

    surface = extract_skin(mesh, linearize=True) if _has_skinnable_cells(mesh) else mesh
    total = sum(len(b.data) for b in surface.cells)
    try:
        start, nodes, cells = surface_rings(
            surface, np.ones(total, dtype=bool), prefix=PREFIX
        )
    except ValueError as exc:
        raise WriteError(str(exc)) from None
    if len(cells) < total:
        warn(
            f"step: {total - len(cells)} cell(s) that are not surface facets "
            "(lines, vertices) are dropped"
        )
        _provenance.note("cells-dropped", "cells that are not surface facets")
    triangles, cell_of = [], []
    for f, cell in enumerate(cells):
        ring = nodes[start[f] : start[f + 1]].tolist()
        for k in range(1, len(ring) - 1):
            row = (ring[0], ring[k], ring[k + 1])
            if len(set(row)) == 3:
                triangles.append(row)
                cell_of.append(cell)
    if not triangles:
        raise WriteError(f"{PREFIX}no surface facets to write")
    xyz = _coords3(surface)
    if not np.all(np.isfinite(xyz[np.unique(triangles)])):
        raise WriteError(f"{PREFIX}a coordinate is not finite")
    piece_of, npieces = _pieces(triangles)
    closed = [True] * npieces
    uses: dict = {}
    for t, row in enumerate(triangles):
        for k in range(3):
            u, v = row[k], row[(k + 1) % 3]
            uses.setdefault((min(u, v), max(u, v)), []).append((t, u < v))
    for pair in uses.values():
        if len(pair) != 2 or pair[0][1] == pair[1][1]:
            closed[piece_of[pair[0][0]]] = False
    volume = [0.0] * npieces
    points = xyz.tolist()
    for t, row in enumerate(triangles):
        a, b, c = (points[i] for i in row)
        volume[piece_of[t]] += (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        ) / 6.0
    flipped = sum(1 for p in range(npieces) if closed[p] and volume[p] < 0.0)
    if flipped:
        warn(
            f"step: {flipped} piece(s) of the surface are wound inwards; written reversed"
        )
    keys = _face_keys(surface, np.array(cell_of, dtype=np.int64)).tolist()
    pieces: list = [{} for _ in range(npieces)]
    for t, row in enumerate(triangles):
        pieces[piece_of[t]].setdefault(keys[t], []).append(row)
    reverse = [closed[p] and volume[p] < 0.0 for p in range(npieces)]
    _save(
        filename,
        lambda name: _render(name, points, pieces, closed, reverse, length_unit(mesh)),
    )


def _render(name, points, pieces, closed, reverse, unit):
    from ._step import _Entities, _frame, _triple

    ent = _Entities()
    head, shape, context, origin = _frame(
        ent, name, "meshio++ tessellation", unit, ap242=True
    )
    items = []
    count = {True: 0, False: 0}
    for p, faces in enumerate(pieces):
        used = sorted({v for rows in faces.values() for row in rows for v in row})
        text = ",".join(_triple(points[v]) for v in used)
        coordinates = ent(f"COORDINATES_LIST('',{len(used)},({text}))")
        listed = {v: k + 1 for k, v in enumerate(used)}
        ids = []
        for key in sorted(faces):
            own = sorted({v for row in faces[key] for v in row})
            place = {v: k + 1 for k, v in enumerate(own)}
            index = ",".join(str(listed[v]) for v in own)
            corners = ",".join(
                "(%d,%d,%d)"
                % tuple(place[v] for v in (row[::-1] if reverse[p] else row))
                for row in faces[key]
            )
            ids.append(
                ent(
                    f"TRIANGULATED_FACE('',#{coordinates},{len(own)},(),$,({index}),"
                    f"({corners}))"
                )
            )
        count[closed[p]] += 1
        what, label = ("SOLID", "solid") if closed[p] else ("SHELL", "shell")
        listing = ",".join(f"#{i}" for i in ids)
        items.append(
            ent(f"TESSELLATED_{what}('{label}{count[closed[p]]}',({listing}),$)")
        )
    main = ent(f"SHAPE_REPRESENTATION('',(#{origin}),#{context})")
    ent(f"SHAPE_DEFINITION_REPRESENTATION(#{shape},#{main})")
    listing = ",".join(f"#{i}" for i in items)
    rep = ent(f"TESSELLATED_SHAPE_REPRESENTATION('',({listing}),#{context})")
    ent(f"SHAPE_REPRESENTATION_RELATIONSHIP('','',#{rep},#{main})")
    return head + "".join(ent) + "ENDSEC;\nEND-ISO-10303-21;\n"
