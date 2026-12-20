"""Position presentation labels in pane pixels, leaving the colour legend clear."""

from __future__ import annotations

from . import results_display as rd
from .viewport_drag import to_display


def _position(x, y, width, height, right, top, bottom, occupied):
    """Try rows alternately above and below the requested anchor."""
    left = max(4, min(x, right - width))
    for row in range(1 + top // (height + 4)):
        for direction in (1, -1):
            base = y + direction * row * (height + 4)
            if left + width > right or base < bottom or base + height > top:
                continue
            if all(
                left + width + 3 < a
                or left > b + 3
                or base + height + 3 < c
                or base > d + 3
                for a, b, c, d in occupied
            ):
                occupied.append((left, left + width, base, base + height))
                return left, base
    raise ValueError("No space for a callout. Reduce the labels or enlarge the frame.")


def add_labels(scene, entry):
    from vtkmodules.vtkRenderingAnnotation import vtkLeaderActor2D
    from vtkmodules.vtkRenderingCore import vtkTextActor

    renderer = scene.renderer
    settings = entry["settings"]
    doc = scene.session.document()
    labels = []
    if "physical_time" in settings["source"]:
        labels.append(
            (f"Physical time = {settings['source']['physical_time']:.8g}", None)
        )
    if settings.get("annotations", 1) >= 0.5:
        for start, end, *details in settings.get("callouts", ()):
            if start <= entry["time"] <= end:
                labels.append((details[0], details[1:] or None))
    occupied = []
    w, h = renderer.GetSize()
    right = int(w * (1 - scene.bar_reserve)) - 5
    bottom = 40 if settings.get("scale_bar") else 4
    points = None
    for text, anchor in labels:
        actor = vtkTextActor()
        actor.SetInput(text)
        prop = actor.GetTextProperty()
        prop.SetFontSize(18)
        prop.SetColor(0.1, 0.1, 0.1)
        prop.SetBackgroundColor(1, 1, 1)
        prop.SetBackgroundOpacity(0.8)
        x, y = 10, h - 30
        if anchor:
            kind, item, dx, dy = anchor
            try:
                index = rd.index_of_id(doc.mesh, kind, item)
            except KeyError as exc:
                raise ValueError(f"Cannot attach {text!r}: {exc}") from exc
            if doc.view.warp_field and points is None:
                points = rd.warped_points(
                    doc.mesh, doc.view.warp_field, doc.view.warp_scale
                )
            point = rd.entity_location(doc.mesh, kind, index, points)
            px, py, depth = to_display(renderer, point)
            hidden = depth > renderer.GetZ(round(px), round(py)) + 0.002
            ox, oy = renderer.GetOrigin()
            px, py = px - ox, py - oy
            if not (0 <= px < w and 0 <= py < h and 0 <= depth <= 1):
                continue
            x, y = round(px) + dx, round(py) + dy
            if hidden:
                prop.SetOpacity(0.55)
        box = [0] * 4
        actor.GetBoundingBox(renderer, box)
        width, height = int(box[1] - box[0]) + 2, int(box[3] - box[2]) + 2
        # A tiny thumbnail may only fit a scaled-down caption.
        if width > right - 10 or height > h - bottom - 6:
            prop.SetFontSize(
                max(1, int(18 * min((right - 10) / width, (h - bottom - 6) / height)))
            )
            actor.GetBoundingBox(renderer, box)
            width, height = int(box[1] - box[0]) + 2, int(box[3] - box[2]) + 2
        y = max(bottom, min(y, h - height - 4))
        x, y = _position(x, y, width, height, right, h - 4, bottom, occupied)
        if anchor:
            leader = vtkLeaderActor2D()
            leader.SetArrowPlacementToPoint1()
            leader.GetProperty().SetColor(0.22, 0.32, 0.5)
            if hidden:
                leader.GetProperty().SetOpacity(0.4)
                leader.SetArrowStyleToHollow()
            for coord, a, b in (
                (leader.GetPositionCoordinate(), px, py),
                (leader.GetPosition2Coordinate(), x + width / 2, y + height / 2),
            ):
                coord.SetReferenceCoordinate(None)
                coord.SetCoordinateSystemToViewport()
                coord.SetValue(a, b)
            renderer.AddViewProp(leader)
        actor.SetPosition(x, y)
        renderer.AddViewProp(actor)
