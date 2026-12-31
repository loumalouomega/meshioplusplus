"""Functions of a ``to_manim`` group: its faces, by the input's cells."""

import manim as m
import numpy as np

from meshioplusplus._manim import _field_colors, _payload_rgb


def faces_of(group):
    """The faces of a group, in the order of its payload."""
    return group.submobjects[: group.meshio_payload.num_faces]


def in_cells(payload, cells):
    """Which faces belong to the given input cells, as a mask."""
    return np.isin(payload.face_cell, np.asarray(cells, dtype=np.int64).reshape(-1))


def get_rgba(group):
    """The fill of every face now, ``(F, 4)``."""
    faces = faces_of(group)
    if not faces:
        return np.empty((0, 4))
    return np.array([face.get_fill_rgbas()[0] for face in faces])


def set_field(group, rgba):
    """Give every face a colour (``(F, 3)``) or a colour and opacity (``(F, 4)``)."""
    rgba = np.asarray(rgba, dtype=np.float64)
    for face, color in zip(faces_of(group), rgba):
        opacity = float(color[3]) if len(color) == 4 else None
        face.set_fill(m.ManimColor.from_rgb(tuple(color[:3])), opacity=opacity)
        if opacity is not None:
            face.set_stroke(opacity=opacity)
    return group


def field_rgba(mesh, payload, color_by, **options):
    """The colours ``to_manim(mesh, color_by=...)`` would give the payload's faces,
    without building them again. ``mesh`` has the cells the payload came from.
    """
    options.setdefault("cmap", payload.cmap)
    location, rgb, _ = _field_colors(mesh, color_by, **options)
    faces = _payload_rgb(payload, location, rgb)[0]
    return np.concatenate([faces, payload.face_rgba[:, 3:]], axis=1)


def cell_submobject(group, cells):
    """Copies of the faces of the given cells, as a group of their own."""
    mask = in_cells(group.meshio_payload, cells)
    return m.VGroup(*(f.copy() for f, own in zip(faces_of(group), mask) if own))


def cell_center(group, cell):
    """The middle of a cell's faces where they are now, for a label."""
    mask = in_cells(group.meshio_payload, cell)
    corners = [f.get_vertices() for f, own in zip(faces_of(group), mask) if own]
    if not corners:
        raise ValueError(f"cell {cell} has no face in this group")
    return np.concatenate(corners).mean(axis=0)
