"""The navigation cube: a clickable orientation cube in a corner of a viewport.

It is a small renderer on a layer above the scene in the same VTK window, so
no transparent Qt widget has to sit over the GL canvas. Its shapes and hit
testing are in :mod:`..views`. Mouse events over it are handled before the
canvas's interactor style and the window's pick modes, and stopped there.
"""

from __future__ import annotations

from typing import Callable, Optional

import numpy as np
from PySide6.QtCore import QElapsedTimer, QObject, QTimer, Signal
from PySide6.QtGui import QCursor
from PySide6.QtWidgets import QMenu
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkFiltersCore import vtkTriangleFilter
from vtkmodules.vtkRenderingCore import (
    vtkActor,
    vtkActor2D,
    vtkCoordinate,
    vtkPolyDataMapper,
    vtkPolyDataMapper2D,
    vtkRenderer,
    vtkTextActor,
)
from vtkmodules.vtkRenderingFreeType import vtkVectorText

from ..views import (
    BUTTONS,
    HOME,
    SPAN,
    VIEWS,
    between,
    cube_parts,
    frame,
    part_name,
    pick,
    rotate,
    view_up,
)

__all__ = ["NavCube"]

SIZE = 148  # side of the cube's square, in logical pixels
MARGIN = 8
STEP = 45.0  # degrees per click on an arrow
TURN_MS = 250  # length of an animated turn
DRAG = 4  # logical pixels before a press on the cube becomes a drag

#: The colours of the X, Y and Z axes, in that order.
_AXES = ((0.93, 0.25, 0.27), (0.12, 0.72, 0.36), (0.30, 0.42, 0.95))
_AXIS_START, _AXIS_LENGTH = -1.2, 1.75

_TIPS = {
    "home": "Home view: fit everything, from the front, right and above",
    "up": "Turn up 45°",
    "down": "Turn down 45°",
    "left": "Turn left 45°",
    "right": "Turn right 45°",
    "roll left": "Roll anticlockwise 45°",
    "roll right": "Roll clockwise 45°",
    "opposite": "View from the opposite side",
    "menu": "View options",
}

# (cube, outline, label, hover, button)
_LIGHT = ((0.97, 0.97, 0.97), (0.2, 0.2, 0.2), (0.33, 0.33, 0.33), (0.55, 0.78, 1.0))
_DARK = ((0.86, 0.89, 0.93), (0.12, 0.14, 0.18), (0.2, 0.24, 0.3), (0.44, 0.74, 1.0))
_CONTRAST = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0), (1.0, 1.0, 1.0), (0.75, 0.62, 0.0))


def _polydata(polygons, close=False) -> vtkPolyData:
    """Polygons (or, with ``close``, their outlines) as VTK poly data."""
    points, cells = vtkPoints(), vtkCellArray()
    for polygon in polygons:
        ids = [points.InsertNextPoint(*p, *(0.0,) * (3 - len(p))) for p in polygon]
        if close:
            ids.append(ids[0])
        cells.InsertNextCell(len(ids))
        for i in ids:
            cells.InsertCellPoint(i)
    data = vtkPolyData()
    data.SetPoints(points)
    (data.SetLines if close else data.SetPolys)(cells)
    return data


class NavCube(QObject):
    """The cube of one viewport: ``scene`` drawn by the VTK widget ``canvas``."""

    projection_changed = Signal(bool)
    hide_requested = Signal()

    def __init__(self, scene, canvas, *, reduce_motion: Optional[Callable] = None):
        super().__init__(canvas)
        self.scene, self.canvas = scene, canvas
        self.reduce_motion = reduce_motion or (lambda: False)
        self.enabled = True
        self.hovered = None
        self._press = None
        self._dragging = False
        self._tip = None
        self._colors = _LIGHT
        self._turn = None
        self._clock = QElapsedTimer()
        self._timer = QTimer(self)
        self._timer.setInterval(15)
        self._timer.timeout.connect(self._advance)

        self.renderer = vtkRenderer()
        #: Read by ``render.capture_png``, which leaves such renderers out.
        self.renderer.overlay_control = True
        self.renderer.overlay_captured = False
        self.renderer.SetLayer(1)
        self.renderer.InteractiveOff()
        self.renderer.GetActiveCamera().ParallelProjectionOn()
        self.renderer.GetActiveCamera().SetParallelScale(SPAN)
        self._build()
        self.window = canvas.GetRenderWindow()
        self.window.SetNumberOfLayers(max(2, self.window.GetNumberOfLayers()))
        self.window.AddRenderer(self.renderer)
        self._scene_tag = scene.renderer.AddObserver("StartEvent", self._follow)
        self._interactor = self.window.GetInteractor()
        self._tags = [
            self._interactor.AddObserver(event, slot, 10.0)
            for event, slot in (
                ("LeftButtonPressEvent", self._on_press),
                ("MouseMoveEvent", self._on_move),
                ("LeftButtonReleaseEvent", self._on_release),
                ("LeaveEvent", self._on_leave),
            )
        ]

    # -- drawing --------------------------------------------------------------------
    def _build(self) -> None:
        self._parts, self._labels, self._buttons, self._lines = {}, [], {}, []
        for direction, polygon in cube_parts().items():
            mapper = vtkPolyDataMapper()
            mapper.SetInputData(_polydata([polygon]))
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.GetProperty().LightingOff()
            actor.GetProperty().EdgeVisibilityOn()
            self.renderer.AddActor(actor)
            self._parts[direction] = actor
        for name, (direction, up) in VIEWS.items():
            text = vtkVectorText()
            text.SetText(name.upper())
            text.Update()
            x0, x1, y0, y1 = text.GetOutput().GetBounds()[:4]
            scale = min(0.42 / (y1 - y0), 1.3 / (x1 - x0))
            right, over, towards = frame(direction, up)
            place = vtkTransform()
            matrix = [0.0] * 16
            for row in range(3):
                matrix[4 * row : 4 * row + 4] = [
                    right[row],
                    over[row],
                    towards[row],
                    1.01 * towards[row],
                ]
            matrix[15] = 1.0
            place.SetMatrix(matrix)
            place.Scale(scale, scale, scale)
            place.Translate(-(x0 + x1) / 2, -(y0 + y1) / 2, 0)
            mapper = vtkPolyDataMapper()
            mapper.SetInputConnection(text.GetOutputPort())
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.SetUserTransform(place)
            actor.GetProperty().LightingOff()
            self.renderer.AddActor(actor)
            self._labels.append(actor)
        self._axis_names = []
        origin = np.full(3, _AXIS_START)
        for i, color in enumerate(_AXES):
            tip = origin.copy()
            tip[i] += _AXIS_LENGTH
            mapper = vtkPolyDataMapper()
            mapper.SetInputData(_polydata([(tuple(origin), tuple(tip))], close=True))
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.GetProperty().LightingOff()
            actor.GetProperty().SetColor(*color)
            actor.GetProperty().SetLineWidth(2)
            self.renderer.AddActor(actor)
            tip[i] += 0.17
            name = vtkTextActor()
            name.SetInput("XYZ"[i])
            name.GetTextProperty().SetColor(*color)
            name.GetTextProperty().BoldOn()
            name.GetTextProperty().SetJustificationToCentered()
            name.GetTextProperty().SetVerticalJustificationToCentered()
            self.renderer.AddViewProp(name)
            self._axis_names.append((name, tip))
        for name, polygons in BUTTONS.items():
            fill = vtkTriangleFilter()
            fill.SetInputData(_polydata(polygons))
            fill.Update()
            for data, store in (
                (fill.GetOutput(), self._buttons),
                (_polydata(polygons, close=True), None),
            ):
                where = vtkCoordinate()
                where.SetCoordinateSystemToNormalizedViewport()
                mapper = vtkPolyDataMapper2D()
                mapper.SetInputData(data)
                mapper.SetTransformCoordinate(where)
                actor = vtkActor2D()
                actor.SetMapper(mapper)
                self.renderer.AddViewProp(actor)
                if store is None:
                    self._lines.append(actor)
                else:
                    store[name] = actor
        self._paint()

    def set_background(self, rgb) -> None:
        """Pick the colours that read on a viewport of colour ``rgb``."""
        light = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
        self._colors = _LIGHT if light > 0.5 else _DARK if light > 0.02 else _CONTRAST
        self._paint()

    def _paint(self) -> None:
        cube, outline, label, hover = self._colors
        for direction, actor in self._parts.items():
            prop = actor.GetProperty()
            prop.SetColor(*(hover if direction == self.hovered else cube))
            prop.SetEdgeColor(*outline)
        for actor in self._labels:
            actor.GetProperty().SetColor(*label)
        for name, actor in self._buttons.items():
            actor.GetProperty().SetColor(*(hover if name == self.hovered else cube))
            actor.GetProperty().SetOpacity(0.9)
        for actor in self._lines:
            actor.GetProperty().SetColor(*outline)

    def _scale(self) -> float:
        return float(self.canvas.devicePixelRatioF())

    def rectangle(self) -> Optional[tuple]:
        """The cube's ``(x, y, side)`` in the canvas's device pixels, y up, or
        ``None`` while it is hidden or the view is too small for it."""
        width, height = self.scene.renderer.GetSize()
        side, margin = SIZE * self._scale(), MARGIN * self._scale()
        if not self.enabled or width < 1.8 * side or height < 1.4 * side:
            return None
        right = width
        if self.scene.scalar_bar.GetVisibility() and (
            self.scene.scalar_bar.GetOrientation() == 1
        ):
            right = width * (1.0 - self.scene.bar_reserve)
        return right - side - margin, height - side - margin, side

    def _follow(self, *_args) -> None:
        """Before each render: place the cube and turn it like the scene."""
        if self.renderer.overlay_captured:
            return
        box = self.rectangle()
        self.renderer.SetDraw(box is not None)
        if box is None:
            return
        x, y, side = box
        width, height = self.scene.renderer.GetSize()
        self.renderer.SetViewport(
            x / width, y / height, (x + side) / width, (y + side) / height
        )
        view = self.view()
        camera = self.renderer.GetActiveCamera()
        camera.SetFocalPoint(0, 0, 0)
        camera.SetPosition(*(10 * view[2]))
        camera.SetViewUp(*view[1])
        camera.SetClippingRange(1, 20)
        for name, at in self._axis_names:
            u, v = (0.5 + at @ view[i] / (2 * SPAN) for i in (0, 1))
            # Text is drawn over everything: leave out a name behind the cube,
            # and one whose axis points along the line of sight.
            behind = at @ view[2] < 0 and isinstance(pick(view, u, v), tuple)
            along = np.linalg.norm(view[:2] @ (at - _AXIS_START)) < 0.4
            name.SetVisibility(not behind and not along)
            name.GetTextProperty().SetFontSize(round(11 * self._scale()))
            name.SetPosition(side * u, side * v)

    def render(self) -> None:
        if self.canvas.isVisible():
            self.window.Render()

    # -- the camera -----------------------------------------------------------------
    def view(self) -> np.ndarray:
        camera = self.scene.renderer.GetActiveCamera()
        towards = -np.array(camera.GetDirectionOfProjection())
        up = np.array(camera.GetViewUp())
        if np.linalg.norm(np.cross(up, towards)) < 1e-6:
            up = np.array(view_up(np.round(towards)))
        return frame(towards, up)

    def _look(self, view: np.ndarray) -> None:
        """Turn the scene's camera about its focal point to ``view``."""
        state = self.scene.camera_state()
        focal = np.array(state["focal_point"])
        distance = np.linalg.norm(np.array(state["position"]) - focal)
        self.scene.apply_camera_state(
            {"position": focal + distance * view[2], "view_up": view[1]}
        )

    def turn_to(self, view: np.ndarray, then: Optional[Callable] = None) -> None:
        """Turn to ``view``, animated unless motion is reduced or the canvas
        is not shown; ``then`` runs at the end."""
        self.finish()
        if self.reduce_motion() or not self.canvas.isVisible():
            self._look(view)
            if then is not None:
                then()
            self.render()
            return
        self._turn = (self.view(), view, then)
        self._clock.start()
        self._timer.start()

    def _advance(self) -> None:
        if self._turn is None:
            self._timer.stop()
            return
        t = self._clock.elapsed() / TURN_MS
        if t >= 1.0:
            self.finish()
            return
        start, end, _ = self._turn
        self._look(between(start, end, t * t * (3 - 2 * t)))
        self.render()

    def finish(self) -> None:
        """Jump to the end of a running turn."""
        self._timer.stop()
        if self._turn is None:
            return
        _, end, then = self._turn
        self._turn = None
        self._look(end)
        if then is not None:
            then()
        self.render()

    def activate(self, target) -> None:
        """Do what a click on ``target`` (from :func:`..views.pick`) does."""
        if isinstance(target, tuple):
            self.turn_to(frame(target, view_up(target)))
            return
        if target == "home":
            self.home()
            return
        if target == "menu":
            self.menu().popup(QCursor.pos())
            return
        self.finish()  # a second click adds to the first
        view = self.view()
        if target == "opposite":
            turned = rotate(view, "right", 180.0)
        elif target.startswith("roll"):
            turned = rotate(view, "roll", STEP if target == "roll left" else -STEP)
        else:
            axis = "right" if target in ("left", "right") else "up"
            sign = 1.0 if target in ("right", "up") else -1.0
            turned = rotate(view, axis, sign * STEP)
        self.turn_to(turned)

    def home(self) -> None:
        self.turn_to(
            frame(*(VIEWS["top"] if self.scene.is_flat() else HOME)),
            then=self.scene.reset_camera,
        )

    def fit(self) -> None:
        self.finish()
        self.scene.fit_camera()
        self.render()

    def set_projection(self, parallel: bool) -> None:
        self.finish()
        self.scene.renderer.GetActiveCamera().SetParallelProjection(parallel)
        self.scene.fit_camera()
        self.projection_changed.emit(parallel)
        self.render()

    def menu(self) -> QMenu:
        menu = QMenu(self.canvas)
        menu.aboutToHide.connect(menu.deleteLater)
        menu.addAction("Home view", self.home)
        menu.addAction("Fit in view", self.fit)
        menu.addSeparator()
        camera = self.scene.renderer.GetActiveCamera()
        for text, parallel in (("Orthographic", True), ("Perspective", False)):
            action = menu.addAction(text, lambda p=parallel: self.set_projection(p))
            action.setCheckable(True)
            action.setChecked(bool(camera.GetParallelProjection()) == parallel)
        menu.addSeparator()
        menu.addAction("Hide navigation cube", self.hide_requested.emit)
        return menu

    # -- the mouse ------------------------------------------------------------------
    def target_at(self, x: float, y: float) -> tuple:
        """``(over the cube's square, target)`` at canvas pixel ``(x, y)``."""
        box = self.rectangle()
        if box is None:
            return False, None
        u, v = (x - box[0]) / box[2], (y - box[1]) / box[2]
        if not (0 <= u <= 1 and 0 <= v <= 1):
            return False, None
        target = pick(self.view(), u, v)
        return target is not None, target

    def _stop(self, index: int) -> None:
        self._interactor.GetCommand(self._tags[index]).SetAbortFlag(1)

    def _hover(self, target) -> None:
        if target == self.hovered:
            return
        if self.hovered is None:
            self._tip = self.canvas.toolTip()
        self.hovered = target
        if target is None:
            self.canvas.setToolTip(self._tip or "")
        elif isinstance(target, tuple):
            self.canvas.setToolTip(part_name(target).capitalize() + " view")
        else:
            self.canvas.setToolTip(_TIPS[target])
        self._paint()
        self.render()

    def _on_press(self, *_args) -> None:
        x, y = self._interactor.GetEventPosition()
        over, target = self.target_at(x, y)
        if not over:
            return
        self._stop(0)
        self.finish()
        self._press = (x, y, target)
        self._dragging = False

    def _on_move(self, *_args) -> None:
        x, y = self._interactor.GetEventPosition()
        if self._press is None:
            over, target = self.target_at(x, y)
            self._hover(target)
            if over:
                self._stop(1)
            return
        self._stop(1)
        x0, y0, target = self._press
        reach = DRAG * self._scale()
        if not self._dragging and max(abs(x - x0), abs(y - y0)) < reach:
            return
        if not isinstance(target, tuple):
            return  # only the cube itself is dragged
        self._dragging = True
        per_pixel = 180.0 / (SIZE * self._scale())
        view = rotate(self.view(), "right", -(x - x0) * per_pixel)
        self._look(rotate(view, "up", -(y - y0) * per_pixel))
        self._press = (x, y, target)
        self.render()

    def _on_release(self, *_args) -> None:
        if self._press is None:
            return
        self._stop(2)
        _, _, target = self._press
        dragged, self._press, self._dragging = self._dragging, None, False
        if dragged:
            return
        if self.target_at(*self._interactor.GetEventPosition())[1] == target:
            self.activate(target)

    def _on_leave(self, *_args) -> None:
        if self._press is None:
            self._hover(None)

    # -- lifetime -------------------------------------------------------------------
    def set_enabled(self, on: bool) -> None:
        self.enabled = bool(on)
        if not on:
            self._hover(None)
        self.render()

    def shutdown(self) -> None:
        """Take the cube off its window (a pane rebuild, or closing)."""
        self._timer.stop()
        if self._turn is not None:
            _, end, _ = self._turn
            self._turn = None
            self._look(end)
        for tag in self._tags:
            self._interactor.RemoveObserver(tag)
        self._tags = []
        self.scene.renderer.RemoveObserver(self._scene_tag)
        self.window.RemoveRenderer(self.renderer)
