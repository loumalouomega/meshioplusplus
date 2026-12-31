"""ManimCommunity bridge (roadmap 13): a mesh as one flat polygon per face.

ManimCommunity's Cairo renderer draws vector paths and sorts them by depth, so a
mesh becomes one ``Polygon`` per face with one colour: a quad stays a quad, its
outline is its stroke, and a curved cell keeps a curved outline. The payload
(:func:`_to_manim_payload`) imports nothing and is what the tests look at;
:func:`to_manim` turns it into a ``VGroup``. See ``doc/manim.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from ._interop import _emit, _importable, _require

EDGES = ("cell", "feature", "triangle", "none")

#: Point data that carries input indices through the operations composed below.
_INDEX = "meshioplusplus:manim_index"
_PARENT = "meshioplusplus:manim_parent"


class Fit(NamedTuple):
    """The similarity that brings a mesh into scene units."""

    center: np.ndarray
    scale: float

    def apply(self, points) -> np.ndarray:
        """Scene coordinates of points given in the mesh's own."""
        return (np.asarray(points, dtype=np.float64) - self.center) * self.scale

    def undo(self, points) -> np.ndarray:
        """The mesh's own coordinates of points given in scene units."""
        return np.asarray(points, dtype=np.float64) / self.scale + self.center


@dataclass(frozen=True)
class ManimPayload:
    """What a renderer that fills one flat polygon at a time needs from a mesh."""

    #: ``(V, 3)`` float64, in scene units.
    vertices: np.ndarray
    #: ``(V, K)`` int64 and float64: every vertex as a weighted sum of input
    #: points (padding ``-1`` and ``0``), see :meth:`gather`.
    vertex_stencil: np.ndarray
    vertex_weights: np.ndarray
    #: Ragged faces: face ``f`` is ``face_nodes[face_start[f]:face_start[f + 1]]``.
    face_start: np.ndarray
    face_nodes: np.ndarray
    #: ``(F, 4)`` float64 in ``[0, 1]``.
    face_rgba: np.ndarray
    #: ``(F,)`` int64, the global (block-major) index of the input cell.
    face_cell: np.ndarray
    #: ``(F,)`` int32, that cell's block.
    face_block: np.ndarray
    #: Ragged polylines: line cells, and the feature edges of ``edges="feature"``.
    line_start: np.ndarray
    line_nodes: np.ndarray
    line_rgba: np.ndarray
    #: ``(L,)`` int64: the input cell of a line cell, ``-1`` for a feature edge.
    line_cell: np.ndarray
    #: ``(L,)`` int64: the face a feature edge outlines, ``-1`` for a line cell.
    #: An edge between two faces is there twice, once for each.
    line_face: np.ndarray
    #: ``(N,)`` vertices drawn as points: those of a mesh without other cells.
    point_nodes: np.ndarray
    point_rgba: np.ndarray
    #: How a face is outlined, one of :data:`EDGES`.
    edges: str = "cell"
    #: The colouring: ``(vmin, vmax)`` and the names a colour bar needs, or None.
    scalar_range: tuple | None = None
    scalar_name: str | None = None
    cmap: str = "viridis"
    steps: int = 0
    fit: Fit = Fit(np.zeros(3), 1.0)
    #: Operations composed to get here, in order.
    ops: list = field(default_factory=list)
    notes: list = field(default_factory=list)

    @property
    def num_faces(self) -> int:
        return len(self.face_cell)

    def face(self, index: int) -> np.ndarray:
        """The corners of one face, in scene units."""
        start, stop = self.face_start[index : index + 2]
        return self.vertices[self.face_nodes[start:stop]]

    def line(self, index: int) -> np.ndarray:
        """The points of one polyline, in scene units."""
        start, stop = self.line_start[index : index + 2]
        return self.vertices[self.line_nodes[start:stop]]

    def gather(self, values) -> np.ndarray:
        """An array given per input point, on the payload's vertices."""
        values = np.asarray(values, dtype=np.float64)
        weights = self.vertex_weights.reshape(
            self.vertex_weights.shape + (1,) * (values.ndim - 1)
        )
        return (values[np.maximum(self.vertex_stencil, 0)] * weights).sum(axis=1)


# --------------------------------------------------------------------------- #
# faces of the input, as node lists over its own points                       #
# --------------------------------------------------------------------------- #
class _Part(NamedTuple):
    """Faces of one type: a rectangular array, or a list of rows for polygons."""

    type: str
    nodes: object
    cells: np.ndarray


def _linear_base(cell_type):
    """``"hexahedron"`` for ``"hexahedron64"`` or ``"VTK_LAGRANGE_HEXAHEDRON"``,
    None for a type that is not a higher order of a linear one."""
    from ._convert_cells import _NUM_CORNERS

    name = cell_type.removeprefix("VTK_LAGRANGE_").lower()
    if name == cell_type:
        name = cell_type.rstrip("0123456789")
    name = {"curve": "line", "quadrilateral": "quad", "tetrahedron": "tetra"}.get(
        name, name
    )
    return name if name in _NUM_CORNERS else None


def _is_polygon(cell_type):
    return cell_type.startswith("polygon")


def _surface_parts(mesh):
    """The 2-D cells themselves."""
    from ._regions import block_bases

    parts = []
    for base, block in zip(block_bases(mesh.cells), mesh.cells):
        if block.dim == 2 and len(block):
            cells = np.arange(base, base + len(block), dtype=np.int64)
            parts.append(_Part(block.type, block.data, cells))
    return parts


def _with_indices(mesh):
    """The points and cells alone, each point carrying its index."""
    from ._mesh import Mesh

    index = np.arange(len(mesh.points), dtype=np.int64)
    return Mesh(mesh.points, mesh.cells, point_data={_INDEX: index})


def _renumbered(cell_type, nodes, index):
    if _is_polygon(cell_type):
        return [index[np.asarray(row, dtype=np.int64)] for row in nodes]
    return index[np.asarray(nodes, dtype=np.int64)]


def _known_solids(mesh, ops, notes):
    """The mesh with its solid cells in types whose faces are known: the linear and
    quadratic ones. Of a higher order the corners are."""
    from ._convert_cells import _NUM_CORNERS
    from ._skin import _CELL_FACES

    out, straight = _with_indices(mesh), set()
    for block in out.cells:
        base = _linear_base(block.type)
        if block.dim == 3 and block.type not in _CELL_FACES and base:
            straight.add(block.type)
            block.data = block.data[:, : _NUM_CORNERS[base]]
            block.type = base
    if straight:
        notes.append(f"cells of type {sorted(straight)} are drawn by their corners")
        ops.append("linearize")
    return out


def _skin_parts(mesh):
    """The boundary faces of the volume cells."""
    from ._surface import extract_surface

    skin = extract_surface(mesh, record_parent_ids=True)
    index = np.asarray(skin.point_data[_INDEX], dtype=np.int64)
    return [
        _Part(
            block.type,
            _renumbered(block.type, block.data, index),
            np.asarray(cells, dtype=np.int64).reshape(-1),
        )
        for block, cells in zip(skin.cells, skin.cell_data["surface:parent_cell"])
        if len(block)
    ]


def _cell_parts(mesh, notes):
    """Every face of every volume cell, for cells drawn apart (``shrink``)."""
    from ._regions import block_bases
    from ._skin import _CELL_FACES

    parts, skipped = [], set()
    for base, block in zip(block_bases(mesh.cells), mesh.cells):
        if block.dim != 3 or not len(block):
            continue
        cells = np.arange(base, base + len(block), dtype=np.int64)
        if block.type.startswith("polyhedron"):
            rows = [
                (np.asarray(face, dtype=np.int64), cell)
                for cell, faces in zip(cells, block.data)
                for face in faces
            ]
            parts.append(
                _Part("polygon", [r for r, _ in rows], np.array([c for _, c in rows]))
            )
        elif block.type in _CELL_FACES:
            data = np.asarray(block.data, dtype=np.int64)
            for face_type, _, local in _CELL_FACES[block.type]:
                parts.append(_Part(face_type, data[:, list(local)], cells))
        else:
            skipped.add(block.type)
    if skipped:
        notes.append(f"cells without a face table were dropped: {sorted(skipped)}")
    return parts


def _triangulated(mesh, parts, ops):
    """The same faces split into triangles, by the existing operations."""
    from ._convert_cells import _NUM_CORNERS, convert_cells
    from ._mesh import Mesh

    cells, curved = [], False
    for part in parts:
        base = _linear_base(part.type)
        if base and base != part.type:
            curved = True
            cells.append((base, np.asarray(part.nodes)[:, : _NUM_CORNERS[base]]))
        else:
            cells.append((part.type, part.nodes))
    if curved:
        ops.append("linearize")
    out = Mesh(
        mesh.points,
        cells,
        point_data={_INDEX: np.arange(len(mesh.points), dtype=np.int64)},
        cell_data={_PARENT: [part.cells for part in parts]},
    )
    if any(block.type != "triangle" for block in out.cells):
        out = convert_cells(out, "simplexify")
        ops.append("simplexify")
    index = np.asarray(out.point_data[_INDEX], dtype=np.int64)
    return [
        _Part(
            block.type,
            _renumbered(block.type, block.data, index),
            np.asarray(cells, dtype=np.int64).reshape(-1),
        )
        for block, cells in zip(out.cells, out.cell_data[_PARENT])
    ]


# --------------------------------------------------------------------------- #
# outlines                                                                    #
# --------------------------------------------------------------------------- #
def _ring_edges(cell_type, num_nodes):
    """The edges of a 2-D type in ring order, each ``(first, last, inner...)``.

    None for a type whose node layout is not known here.
    """
    from ._convert_cells import _NUM_CORNERS
    from ._surface import _CELL_EDGES

    if cell_type in _CELL_EDGES:
        return [list(nodes) for _, _, nodes in _CELL_EDGES[cell_type]]
    base = _linear_base(cell_type)
    if base == "triangle":
        order = int((np.sqrt(8 * num_nodes + 1) - 3) / 2 + 0.5)
        full = (order + 1) * (order + 2) // 2 == num_nodes
    elif base == "quad":
        order = int(np.sqrt(num_nodes) - 0.5)
        full = (order + 1) ** 2 == num_nodes
    else:
        return None
    if not full:
        return None
    corners, inner = _NUM_CORNERS[base], order - 1
    edges = [
        [k, (k + 1) % corners] + [corners + inner * k + i for i in range(inner)]
        for k in range(corners)
    ]
    if cell_type == "VTK_LAGRANGE_QUADRILATERAL":
        # VTK runs along the last two edges with the axes, not with the ring.
        for edge in edges[2:]:
            edge[2:] = edge[:1:-1]
    return edges


def _edge_weights(num_nodes, samples):
    """Lagrange weights ``(samples - 1, num_nodes)`` of the points inside an edge
    whose nodes are its two ends, then equally spaced ones from first to last."""
    order = num_nodes - 1
    at = np.array([0, order, *range(1, order)], dtype=np.float64) / order
    t = np.arange(1, samples) / samples
    out = np.ones((len(t), num_nodes))
    for i, ti in enumerate(at):
        for j, tj in enumerate(at):
            if i != j:
                out[:, i] *= (t - tj) / (ti - tj)
    return out


class _Vertices:
    """Vertices as they are met: the input's points, then sampled ones."""

    def __init__(self, num_points):
        self.count = num_points
        self.stencils = []
        self.weights = []

    def sampled(self, nodes, weights):
        """New vertices, one per row of ``weights`` for each row of ``nodes``."""
        n, m = len(nodes), len(weights)
        ids = np.arange(self.count, self.count + n * m).reshape(n, m)
        self.count += n * m
        self.stencils.append(np.repeat(nodes, m, axis=0))
        self.weights.append(np.tile(weights, (n, 1)))
        return ids

    def arrays(self, num_points):
        width = max([1] + [s.shape[1] for s in self.stencils])
        stencil = np.full((self.count, width), -1, dtype=np.int64)
        weights = np.zeros((self.count, width))
        stencil[:num_points, 0] = np.arange(num_points)
        weights[:num_points, 0] = 1.0
        at = num_points
        for s, w in zip(self.stencils, self.weights):
            stencil[at : at + len(s), : s.shape[1]] = s
            weights[at : at + len(s), : s.shape[1]] = w
            at += len(s)
        return stencil, weights


def _polyline(data, edge, samples, vertices):
    """``(n, k)`` vertices along one edge of every row, its last end left out."""
    if len(edge) == 2 or samples < 2:
        return data[:, edge[:1]]
    inner = vertices.sampled(data[:, edge], _edge_weights(len(edge), samples))
    return np.concatenate([data[:, edge[:1]], inner], axis=1)


def _face_rings(parts, samples, vertices, notes):
    """``(rings, strides, cells)``: one node list per face, a corner every stride."""
    from ._convert_cells import _NUM_CORNERS

    rings, strides, cells = [], [], []
    for part in parts:
        if _is_polygon(part.type):
            rings += [np.asarray(row, dtype=np.int64) for row in part.nodes]
            strides.append(np.ones(len(part.cells), dtype=np.int64))
            cells.append(part.cells)
            continue
        data = np.asarray(part.nodes, dtype=np.int64)
        edges = _ring_edges(part.type, data.shape[1])
        if edges is None:
            corners = _NUM_CORNERS.get(_linear_base(part.type), 0)
            if not corners:
                notes.append(f"cells of type {part.type} were dropped: no outline")
                continue
            notes.append(f"cells of type {part.type} are drawn with straight edges")
            edges = [[k, (k + 1) % corners] for k in range(corners)]
        pieces = [_polyline(data, edge, samples, vertices) for edge in edges]
        rings += list(np.concatenate(pieces, axis=1))
        strides.append(np.full(len(data), pieces[0].shape[1], dtype=np.int64))
        cells.append(part.cells)
    if not rings:
        return [], np.empty(0, np.int64), np.empty(0, np.int64)
    return rings, np.concatenate(strides), np.concatenate(cells)


def _line_cells(mesh, samples, vertices):
    """``(polylines, cells)`` of the 1-D cells."""
    from ._regions import block_bases

    lines, cells = [], []
    for base, block in zip(block_bases(mesh.cells), mesh.cells):
        if block.dim != 1 or not len(block):
            continue
        data = np.asarray(block.data, dtype=np.int64)
        edge = list(range(data.shape[1]))
        rows = _polyline(data, edge, samples, vertices)
        lines += list(np.concatenate([rows, data[:, 1:2]], axis=1))
        cells += range(base, base + len(block))
    return lines, cells


def _ragged(rows):
    start = np.zeros(len(rows) + 1, dtype=np.int64)
    if not rows:
        return start, np.empty(0, dtype=np.int64)
    np.cumsum([len(row) for row in rows], out=start[1:])
    return start, np.concatenate(rows).astype(np.int64)


def _pulled_apart(rings, cells, points, stencil, weights, factor):
    """Give every cell its own vertices, shrunk about the cell's centroid."""
    start, nodes = _ragged(rings)
    owner = np.repeat(cells, np.diff(start))
    keys = np.stack([owner, nodes], axis=1)
    unique, index = np.unique(keys, axis=0, return_inverse=True)
    index = index.reshape(-1)
    _, group = np.unique(unique[:, 0], return_inverse=True)
    count = np.bincount(group)
    own = points[unique[:, 1]]
    center = np.stack(
        [np.bincount(group, own[:, k]) / count for k in range(3)], axis=1
    )[group]
    split = np.split(index, start[1:-1])
    moved = center + float(factor) * (own - center)
    return split, moved, stencil[unique[:, 1]], weights[unique[:, 1]]


def _feature_lines(rings, strides, points, angle):
    """``(polylines, faces)``: the creases and open edges, once per face they bound."""
    from ._feature_edges import crease_edges, ring_unit_normals

    corners = [ring[::stride] for ring, stride in zip(rings, strides)]
    start, nodes = _ragged(corners)
    edges = crease_edges(start, nodes, ring_unit_normals(points, start, nodes), angle)
    keep = edges["sharp"] | (edges["uses"] != 2) | edges["inconsistent"]
    wanted = set(zip(edges["lo"][keep].tolist(), edges["hi"][keep].tolist()))
    lines, faces = [], []
    for f, (ring, stride, corner) in enumerate(zip(rings, strides, corners)):
        ids = corner.tolist()
        closed = np.append(ring, ring[0])
        for k, a in enumerate(ids):
            b = ids[(k + 1) % len(ids)]
            if (min(a, b), max(a, b)) in wanted:
                lines.append(closed[k * stride : (k + 1) * stride + 1])
                faces.append(f)
    return lines, faces


# --------------------------------------------------------------------------- #
# colours                                                                     #
# --------------------------------------------------------------------------- #
def _hex_rgb(color):
    text = str(color).lstrip("#")
    if len(text) != 6:
        raise ValueError(f"meshio++: to_manim: a colour is '#rrggbb', not {color!r}")
    return np.array([int(text[k : k + 2], 16) for k in (0, 2, 4)]) / 255.0


def _field_colors(mesh, color_by, **options):
    """``(location, rgb in [0, 1], (vmin, vmax))`` of a field, by ``colorize``."""
    from ._colorize import colorize

    colored, report = colorize(mesh, color_by, return_report=True, **options)
    data = colored.point_data
    if report["location"] == "cell":
        data = {
            name: np.concatenate([np.asarray(v) for v in colored.cell_data[name]])
            for name in ("red", "green", "blue")
        }
    channels = [np.asarray(data[name]).ravel() for name in ("red", "green", "blue")]
    rgb = np.stack(channels, axis=1).astype(np.float64) / 255.0
    return report["location"], rgb, (report["vmin"], report["vmax"])


def _ragged_mean(values, start, nodes):
    if len(start) < 2:
        return np.empty((0, values.shape[1]))
    sums = np.add.reduceat(values[nodes], start[:-1], axis=0)
    return sums / np.diff(start)[:, None]


def _payload_rgb(payload, location, rgb):
    """``(face, line, point)`` colours of a payload from per-point or per-cell ones.

    A face takes its cell's colour, or the mean of its vertices' colours: a Cairo
    path has one fill.
    """
    if location == "cell":
        # A feature edge (cell -1) and a point keep the colour they have.
        lines = payload.line_rgba[:, :3].copy()
        own = payload.line_cell >= 0
        lines[own] = rgb[payload.line_cell[own]]
        return rgb[payload.face_cell], lines, payload.point_rgba[:, :3]
    vertex = payload.gather(rgb)
    lines = _ragged_mean(vertex, payload.line_start, payload.line_nodes)
    feature = payload.line_cell < 0
    lines[feature] = payload.line_rgba[feature, :3]
    faces = _ragged_mean(vertex, payload.face_start, payload.face_nodes)
    return faces, lines, vertex[payload.point_nodes]


# --------------------------------------------------------------------------- #
# the payload                                                                 #
# --------------------------------------------------------------------------- #
def _fit(points, height, notes):
    """The similarity taking the longest side of the bounding box to ``height``."""
    if not len(points):
        return Fit(np.zeros(3), 1.0)
    low, high = points.min(axis=0), points.max(axis=0)
    side = float((high - low).max())
    if not side > 0:
        notes.append("the mesh has no extent; it was centred and not scaled")
        return Fit((low + high) / 2, 1.0)
    return Fit(low + (high - low) / 2, float(height) / side)


def _checked_options(edges, shrink, samples):
    if edges not in EDGES:
        raise ValueError(
            f"meshio++: to_manim: unknown edges '{edges}' (expected one of "
            f"{', '.join(EDGES)})"
        )
    if shrink is not None and not 0 < shrink <= 1:
        raise ValueError("meshio++: to_manim: shrink must lie in (0, 1]")
    if samples < 1:
        raise ValueError("meshio++: to_manim: edge_samples must be at least 1")


def _face_parts(mesh, shrink, triangulate, max_faces, ops, notes):
    top = max((block.dim for block in mesh.cells if len(block)), default=0)
    if top == 3:
        solids = _known_solids(mesh, ops, notes)
        if shrink is None:
            parts = _skin_parts(solids)
            ops.append("extract_surface")
        else:
            parts = _cell_parts(solids, notes)
        if any(block.dim == 2 and len(block) for block in mesh.cells):
            notes.append("surface cells beside volume cells were dropped")
    else:
        parts = _surface_parts(mesh)
    if triangulate and parts:
        parts = _triangulated(mesh, parts, ops)
    count = sum(len(part.cells) for part in parts)
    if max_faces is not None and count > max_faces:
        raise ValueError(
            f"meshio++: to_manim: {count} faces are more than max_faces={max_faces}: "
            "each one is a path drawn on every frame. Reduce the mesh with decimate() "
            "or draw it as pictures with render_image() (doc/manim.md), or raise max_faces"
        )
    return parts


def _to_manim_payload(
    mesh,
    *,
    color_by=None,
    cmap="viridis",
    vmin=None,
    vmax=None,
    symmetric=False,
    steps=0,
    component=None,
    color="#808080",
    opacity=1.0,
    edges="cell",
    edge_color="#000000",
    feature_angle=30.0,
    edge_samples=8,
    fit_height=6.0,
    fit=None,
    max_faces=5000,
    shrink=None,
    triangulate=False,
) -> ManimPayload:
    """Map a mesh onto flat polygons, polylines and points.

    Pure: it imports no third-party library and does not modify ``mesh``. The
    parameters are :func:`to_manim`'s.
    """
    from ._feature_edges import _coords3

    _checked_options(edges, shrink, edge_samples)
    notes, ops = [], []
    points = _coords3(mesh)

    location = rgb = scalar_range = None
    if color_by is not None:
        # On the input, so the range is the field's and not the skin's.
        location, rgb, scalar_range = _field_colors(
            mesh,
            color_by,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            symmetric=symmetric,
            steps=steps,
            component=component,
        )
        ops.append("colorize")

    parts = _face_parts(
        mesh, shrink, triangulate or edges == "triangle", max_faces, ops, notes
    )
    vertices = _Vertices(len(points))
    rings, strides, face_cell = _face_rings(parts, edge_samples, vertices, notes)
    lines, line_cell = _line_cells(mesh, edge_samples, vertices)
    stencil, weights = vertices.arrays(len(points))
    placed = (points[np.maximum(stencil, 0)] * weights[:, :, None]).sum(axis=1)
    if fit is None:
        used = [np.empty(0, dtype=np.int64), *rings, *lines]
        shown = placed[np.concatenate(used)] if rings or lines else points
        fit = _fit(shown, fit_height, notes)
    else:
        fit = Fit(np.asarray(fit[0], dtype=np.float64), float(fit[1]))

    if shrink is not None and rings:
        rings, moved, own_stencil, own_weights = _pulled_apart(
            rings, face_cell, placed, stencil, weights, shrink
        )
        lines = [line + len(moved) for line in lines]
        placed = np.concatenate([moved, placed])
        stencil = np.concatenate([own_stencil, stencil])
        weights = np.concatenate([own_weights, weights])

    line_face = [-1] * len(lines)
    if edges == "feature" and rings:
        creases, faces = _feature_lines(rings, strides, placed, float(feature_angle))
        lines += creases
        line_cell += [-1] * len(creases)
        line_face += faces

    face_start, face_nodes = _ragged(rings)
    line_start, line_nodes = _ragged(lines)
    point_nodes = np.empty(0, dtype=np.int64)
    if not rings and not lines:
        point_nodes = np.arange(len(points), dtype=np.int64)

    # Only the vertices something is drawn with.
    kept, index = np.unique(
        np.concatenate([face_nodes, line_nodes, point_nodes]), return_inverse=True
    )
    index = index.reshape(-1).astype(np.int64)
    ends = np.cumsum([len(face_nodes), len(line_nodes)])
    face_nodes, line_nodes, point_nodes = np.split(index, ends)

    block_of = np.repeat(
        np.arange(len(mesh.cells), dtype=np.int32), [len(b) for b in mesh.cells]
    )
    plain = np.append(_hex_rgb(color), float(opacity))
    line_cell = np.asarray(line_cell, dtype=np.int64)
    line_rgba = np.tile(plain, (len(lines), 1))
    line_rgba[line_cell < 0] = np.append(_hex_rgb(edge_color), 1.0)
    payload = ManimPayload(
        vertices=fit.apply(placed[kept]).reshape(-1, 3),
        vertex_stencil=stencil[kept],
        vertex_weights=weights[kept],
        face_start=face_start,
        face_nodes=face_nodes,
        face_rgba=np.tile(plain, (len(rings), 1)),
        face_cell=face_cell,
        face_block=block_of[face_cell],
        line_start=line_start,
        line_nodes=line_nodes,
        line_rgba=line_rgba,
        line_cell=line_cell,
        line_face=np.asarray(line_face, dtype=np.int64),
        point_nodes=point_nodes,
        point_rgba=np.tile(plain, (len(point_nodes), 1)),
        edges=edges,
        scalar_range=scalar_range,
        scalar_name=color_by,
        cmap=cmap,
        steps=steps,
        fit=fit,
        ops=ops,
        notes=notes,
    )
    if rgb is not None:
        faces, line_colors, point_colors = _payload_rgb(payload, location, rgb)
        payload.face_rgba[:, :3] = faces
        payload.line_rgba[:, :3] = line_colors
        payload.point_rgba[:, :3] = point_colors
    return payload


# --------------------------------------------------------------------------- #
# the VGroup                                                                  #
# --------------------------------------------------------------------------- #
def has_manim() -> bool:
    """Whether ManimCommunity is installed (``pip install meshioplusplus[manim]``)."""
    if not _importable("manim"):
        return False
    try:
        import manim
    except Exception:  # its native libraries (Cairo, Pango) may be missing
        return False
    # ManimGL installs under another name, but forks of it do not.
    return all(hasattr(manim, name) for name in ("Polygon", "VGroup", "ThreeDScene"))


def to_manim(mesh, *, stroke_width: float = 1.0, point_radius: float = 0.04, **options):
    """Convert a mesh to a ManimCommunity ``VGroup``, one ``Polygon`` per face.

    Parameters
    ----------
    mesh :
        the mesh to convert (unmodified). A volume mesh shows its skin; line cells
        become polylines, and a mesh without either becomes dots.
    stroke_width :
        the width of the outlines and the lines, in manim's units.
    point_radius :
        the radius of a dot, in scene units.
    color_by, cmap, vmin, vmax, symmetric, steps, component :
        colour by a point or cell array, as :func:`~meshioplusplus.colorize`
        does. A face has one colour: its cell's, or the mean of its corners'.
    color, opacity :
        the ``#rrggbb`` colour without ``color_by``, and the opacity of a fill.
    edges, edge_color, feature_angle :
        ``"cell"`` outlines every cell's face, ``"feature"`` only the creases
        sharper than ``feature_angle`` degrees and the open edges, ``"triangle"``
        splits the faces into triangles and outlines those, ``"none"`` nothing.
    edge_samples :
        the straight pieces a curved edge is drawn with; 1 draws it straight.
    fit_height, fit :
        the length the longest side of the bounding box takes in the scene
        (a frame is 8 units high), or the ``fit`` of another payload, for two
        meshes on one scale.
    max_faces :
        the most faces to accept (``None`` for any number): each is a path that is
        sorted and drawn on every frame.
    shrink :
        a factor in ``(0, 1]``: draw every cell of a volume mesh, shrunk about its
        centroid, instead of the skin.
    triangulate :
        split every face into triangles first.

    Returns
    -------
    manim.VGroup
        whose first submobjects are the faces, in the order of
        ``group.meshio_payload``: that payload holds the input cell of each face,
        the colours, the range and the fit.

    Raises
    ------
    ImportError
        when ManimCommunity is not installed.
    ValueError
        for more faces than ``max_faces``, or a bad option.
    NotImplementedError
        for ``color_by`` without the compiled core, as ``colorize``.
    """
    manim = _require("manim", "manim", "to_manim")
    payload = _to_manim_payload(mesh, **options)
    _emit("to_manim", payload.notes)

    def color(rgba):
        return manim.ManimColor.from_rgb(tuple(float(c) for c in rgba[:3]))

    edge = manim.ManimColor(options.get("edge_color", "#000000"))
    outlined = payload.edges in ("cell", "triangle")
    group = manim.VGroup()
    faces = []
    for f, rgba in enumerate(payload.face_rgba):
        fill = color(rgba)
        face = manim.Polygon(
            *payload.face(f), joint_type=manim.LineJointType.ROUND, shade_in_3d=True
        )
        face.set_fill(fill, opacity=float(rgba[3]))
        # Without outlines, a hairline of the fill closes the seams that
        # antialiasing leaves between two paths.
        width = stroke_width if outlined else min(stroke_width, 0.5)
        face.set_stroke(edge if outlined else fill, width, float(rgba[3]))
        faces.append(face)
    group.add(*faces)
    lines = []
    for k, rgba in enumerate(payload.line_rgba):
        line = manim.VMobject(joint_type=manim.LineJointType.ROUND, shade_in_3d=True)
        line.set_points_as_corners(payload.line(k))
        line.set_stroke(color(rgba), 2 * stroke_width, float(rgba[3]))
        owner = int(payload.line_face[k])
        if owner >= 0:
            # Sorted with the face it outlines, and drawn right after it.
            line.z_index_group = faces[owner]
        lines.append(line)
    group.add(*lines)
    for node, rgba in zip(payload.point_nodes, payload.point_rgba):
        dot = manim.Dot(payload.vertices[node], radius=point_radius, color=color(rgba))
        dot.set_opacity(float(rgba[3])).set_shade_in_3d(True)
        group.add(dot)
    group.meshio_payload = payload
    return group
