"""Dragging a point handle in the viewport (VTK renderer maths, no Qt).

A dock that shows draggable points (size-field sources, streamline seed
ends) offers ``(key, position)`` handles; the main window grabs the nearest
one to the cursor and moves it in the plane of the view through its current
position, so the point keeps its depth.
"""

from __future__ import annotations

import numpy as np

#: Distance in pixels within which a press grabs a handle.
GRAB_RADIUS = 12.0


def to_display(renderer, point):
    """Display ``(x, y, depth)`` of a world point."""
    renderer.SetWorldPoint(float(point[0]), float(point[1]), float(point[2]), 1.0)
    renderer.WorldToDisplay()
    return renderer.GetDisplayPoint()


def nearest_handle(renderer, handles, x, y, radius=GRAB_RADIUS):
    """The key of the handle whose display position is nearest ``(x, y)``
    within ``radius`` pixels, or ``None``. ``handles`` is a list of
    ``(key, world position)``; the later one wins a tie."""
    best, best_d = None, float(radius)
    for key, position in handles:
        px, py, _ = to_display(renderer, position)
        dist = ((px - x) ** 2 + (py - y) ** 2) ** 0.5
        if dist <= best_d:
            best, best_d = key, dist
    return best


def move_in_view_plane(renderer, position, x, y):
    """World position under display ``(x, y)`` at the depth of ``position``."""
    _, _, depth = to_display(renderer, position)
    renderer.SetDisplayPoint(float(x), float(y), depth)
    renderer.DisplayToWorld()
    w = renderer.GetWorldPoint()
    return np.array(w[:3], float) / (w[3] or 1.0)
