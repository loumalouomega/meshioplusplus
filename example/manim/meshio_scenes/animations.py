"""Animations of a ``to_manim`` group, face by face.

The Cairo renderer has no clip plane and one colour per path, so every move here
sets the colour, the opacity or the corners of each face. What decides the colour
or the place of a face is a plain function of arrays, tested without a renderer.
"""

import manim as m
import numpy as np

from .mesh import faces_of, field_rgba, get_rgba, in_cells, set_field


# --------------------------------------------------------------------------- #
# the arithmetic                                                              #
# --------------------------------------------------------------------------- #
def step_at(times, time):
    """The last step at or before ``time``, and how far the next one is, in [0, 1)."""
    times = np.asarray(times, dtype=np.float64)
    step = int(
        np.clip(np.searchsorted(times, time, side="right") - 1, 0, len(times) - 1)
    )
    if step == len(times) - 1:
        return step, 0.0
    return step, float((time - times[step]) / (times[step + 1] - times[step]))


def ramp(order, alpha, overlap=4.0):
    """How visible each item of a sequence is at ``alpha``: ``order`` lies in [0, 1],
    and ``overlap`` percent of the items change at the same time."""
    width = max(overlap / 100.0, 1e-9)
    return np.clip((alpha * (1 + width) - np.asarray(order)) / width, 0.0, 1.0)


def passed(centers, direction, alpha):
    """Which centres a plane moving along ``direction`` has passed at ``alpha``."""
    along = np.asarray(centers) @ (np.asarray(direction, dtype=float))
    low, high = along.min(), along.max()
    return (
        along <= low + alpha * (high - low)
        if 0 < alpha < 1
        else (np.full(len(along), alpha >= 1))
    )


def away_from_center(centers, labels, factor):
    """The shift of every face when each label's faces move from the common centre."""
    centers, labels = np.asarray(centers, dtype=float), np.asarray(labels)
    middle = centers.mean(axis=0)
    shifts = np.zeros_like(centers)
    for label in np.unique(labels):
        own = labels == label
        shifts[own] = factor * (centers[own].mean(axis=0) - middle)
    return shifts


# --------------------------------------------------------------------------- #
# the animations                                                              #
# --------------------------------------------------------------------------- #
class FaceAnimation(m.Animation):
    """Base: remembers the faces of a group; a subclass sets them at ``alpha``."""

    def __init__(self, group, **kwargs):
        self.payload = group.meshio_payload
        kwargs.setdefault("rate_func", m.smooth)
        super().__init__(group, **kwargs)

    def create_starting_mobject(self):
        return m.Mobject()  # the default copies every face

    def get_all_families_zipped(self):
        return []

    def begin(self):
        self.start_rgba = get_rgba(self.mobject)
        super().begin()

    def interpolate_mobject(self, alpha):
        self.at(self.rate_func(alpha))

    def at(self, alpha):
        raise NotImplementedError

    def centers(self):
        return np.array([face.get_center() for face in faces_of(self.mobject)])


class Recolor(FaceAnimation):
    """Fade every face to a new colour and opacity, ``(F, 4)``."""

    def __init__(self, group, rgba, **kwargs):
        self.target_rgba = np.asarray(rgba, dtype=np.float64)
        super().__init__(group, **kwargs)

    def at(self, alpha):
        set_field(
            self.mobject, (1 - alpha) * self.start_rgba + alpha * self.target_rgba
        )


def highlight_cells(group, cells, color=m.YELLOW, **kwargs):
    """Fade the faces of some cells to a colour."""
    rgba = get_rgba(group)
    rgba[in_cells(group.meshio_payload, cells), :3] = m.ManimColor(color).to_rgb()
    return Recolor(group, rgba, **kwargs)


def fade_cells(group, cells, opacity=0.1, **kwargs):
    """Fade the faces of some cells to an opacity."""
    rgba = get_rgba(group)
    rgba[in_cells(group.meshio_payload, cells), 3] = opacity
    return Recolor(group, rgba, **kwargs)


class FieldPlayback(FaceAnimation):
    """Play a field of a ``meshioplusplus.TimeSeries`` on a group.

    The range is fixed over all steps before the first frame, or the colours would
    flicker. ``blend`` mixes the
    colours of the two steps around a frame; without it a step holds until the next.
    """

    def __init__(self, group, series, field, *, blend=False, **options):
        self.series, self.field, self.blend = series, field, blend
        kwargs = {k: options.pop(k) for k in ("run_time", "rate_func") if k in options}
        kwargs.setdefault("rate_func", m.linear)
        self.options = options
        self.times = np.asarray(series.times, dtype=np.float64)
        if options.get("vmin") is None:
            options["vmin"], options["vmax"] = self.span()
        self.frames = {}
        super().__init__(group, **kwargs)

    def span(self):
        low, high = np.inf, -np.inf
        for _, mesh in self.series:
            data = mesh.point_data.get(self.field)
            if data is None:
                data = np.concatenate(mesh.cell_data[self.field])
            data = np.asarray(data, dtype=np.float64)
            if data.ndim > 1:
                data = np.linalg.norm(data, axis=1)
            low, high = min(low, data.min()), max(high, data.max())
        return float(low), float(high)

    def colors(self, step):
        if step not in self.frames:
            if len(self.frames) > 32:  # a long series is played, not held
                self.frames.pop(next(iter(self.frames)))
            self.frames[step] = field_rgba(
                self.series[step][1], self.payload, self.field, **self.options
            )
        return self.frames[step]

    def at(self, alpha):
        first, last = self.times[0], self.times[-1]
        step, rest = step_at(self.times, first + alpha * (last - first))
        rgba = self.colors(step)
        if self.blend and rest:
            rgba = (1 - rest) * rgba + rest * self.colors(step + 1)
        set_field(self.mobject, rgba)


class MoveVertices(FaceAnimation):
    """Base: moves the payload's vertices; the faces and lines follow."""

    def place(self, vertices):
        payload = self.payload
        parts = [(payload.face_start, payload.face_nodes, True)]
        parts.append((payload.line_start, payload.line_nodes, False))
        at = 0
        for start, nodes, closed in parts:
            for k in range(len(start) - 1):
                corners = vertices[nodes[start[k] : start[k + 1]]]
                if closed:
                    corners = np.concatenate([corners, corners[:1]])
                self.mobject.submobjects[at].set_points_as_corners(corners)
                at += 1


class WarpByVector(MoveVertices):
    """Move the points by ``factor`` times a displacement given per input point.

    ``factor`` is a number or a function of the animation's progress, such as
    ``lambda t: 0.2 * np.sin(4 * np.pi * t)`` for a vibration.
    """

    def __init__(self, group, displacement, factor=1.0, **kwargs):
        payload = group.meshio_payload
        displacement = np.asarray(displacement, dtype=np.float64)
        wide = np.zeros((len(displacement), 3))
        wide[:, : displacement.shape[1]] = displacement[:, :3]
        self.moves = payload.gather(wide) * payload.fit.scale
        self.factor = factor if callable(factor) else lambda t: t * factor
        if callable(factor):
            kwargs.setdefault("rate_func", m.linear)
        super().__init__(group, **kwargs)

    def at(self, alpha):
        self.place(self.payload.vertices + self.factor(alpha) * self.moves)


class RefineMorph(MoveVertices):
    """Show a refined mesh growing out of the mesh it came from.

    ``group`` holds the finer mesh. ``start`` is the finer mesh before its new points
    were moved, with the same cells: ``refine(coarse)`` for ``subdivide(coarse)``.
    With None only the new edges appear, which is all that refining a flat face does.
    """

    def __init__(self, group, start=None, **kwargs):
        payload = group.meshio_payload
        self.source = payload.vertices
        if start is not None:
            points = np.zeros((len(start.points), 3))
            points[:, : start.points.shape[1]] = start.points
            self.source = payload.fit.apply(payload.gather(points))
        super().__init__(group, **kwargs)
        self.widths = [face.get_stroke_width() for face in faces_of(group)]

    def at(self, alpha):
        self.place((1 - alpha) * self.source + alpha * self.payload.vertices)
        for face, width in zip(faces_of(self.mobject), self.widths):
            face.set_stroke(width=float(width) * min(1.0, 2 * alpha))


class OperationWipe(m.Animation):
    """Replace a group by another behind a plane that crosses them.

    The plane decides face by face, on their centres: the renderer cannot cut one.
    """

    def __init__(self, before, after, direction=(0, 1, 0), **kwargs):
        self.before, self.after = before, after
        self.direction = direction
        kwargs.setdefault("rate_func", m.linear)
        super().__init__(m.Group(before, after), **kwargs)

    def create_starting_mobject(self):
        return m.Mobject()

    def get_all_families_zipped(self):
        return []

    def begin(self):
        self.parts = []
        for group in (self.before, self.after):
            faces = list(group.submobjects)
            centers = np.array([face.get_center() for face in faces])
            opacity = [
                (float(f.get_fill_opacity()), float(f.get_stroke_opacity()))
                for f in faces
            ]
            self.parts.append((faces, centers, opacity))
        super().begin()

    def interpolate_mobject(self, alpha):
        alpha = self.rate_func(alpha)
        # One plane for both, so the pictures meet.
        centers = np.concatenate([part[1] for part in self.parts])
        gone = passed(centers, self.direction, alpha)
        split = len(self.parts[0][0])
        for visible, (faces, _, opacity) in zip(
            (~gone[:split], gone[split:]), self.parts
        ):
            for face, shown, (fill, stroke) in zip(faces, visible, opacity):
                face.set_fill(opacity=fill * bool(shown))
                face.set_stroke(opacity=stroke * bool(shown))

    def clean_up_from_scene(self, scene):
        super().clean_up_from_scene(scene)
        scene.remove(self.before)


class GrowCells(FaceAnimation):
    """Show the cells one after the other.

    ``order`` is a number per input cell (its index by default): the cells appear
    from the lowest to the highest. ``reverse`` takes them away.
    """

    def __init__(self, group, order=None, *, reverse=False, **kwargs):
        cells = group.meshio_payload.face_cell
        order = cells if order is None else np.asarray(order, dtype=np.float64)[cells]
        span = float(order.max() - order.min()) or 1.0
        self.order = (order - order.min()) / span
        self.reverse = reverse
        kwargs.setdefault("rate_func", m.linear)
        super().__init__(group, **kwargs)

    def begin(self):
        self.full = self.payload.face_rgba[:, 3]
        super().begin()

    def at(self, alpha):
        rgba = self.start_rgba.copy()
        shown = ramp(self.order, 1 - alpha if self.reverse else alpha)
        rgba[:, 3] = self.full * shown
        set_field(self.mobject, rgba)


class Explode(FaceAnimation):
    """Move the parts of a mesh away from its centre.

    ``labels`` is a number per input cell: a part, a block or a region.
    """

    def __init__(self, group, labels, factor=0.5, **kwargs):
        labels = np.asarray(labels)[group.meshio_payload.face_cell]
        super().__init__(group, **kwargs)
        self.shifts = away_from_center(self.centers(), labels, factor)

    def begin(self):
        lines = self.payload.line_face
        faces = self.payload.num_faces
        self.moved = list(zip(faces_of(self.mobject), self.shifts))
        self.moved += [
            (line, self.shifts[face])
            for line, face in zip(self.mobject.submobjects[faces:], lines)
            if face >= 0
        ]
        self.rest = [mobject.points.copy() for mobject, _ in self.moved]
        super().begin()

    def at(self, alpha):
        for (mobject, shift), points in zip(self.moved, self.rest):
            mobject.points = points + alpha * shift
