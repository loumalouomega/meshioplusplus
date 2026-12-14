"""VTK scene for a :class:`~meshioplusplus_gui.session.Session`. No Qt.

:class:`Scene` keeps one actor per document and rebuilds it from the session's
events: a mesh change rebuilds the grid (:func:`~.vtk_adapter.mesh_to_vtk`),
a view change only rewires the mapper. The colour maps are meshio++'s own
tables (the ones the terminal renderer and the SVG writer use), so a field
looks the same in every viewer.
"""

from __future__ import annotations

from typing import Optional

import vtkmodules.vtkInteractionStyle  # noqa: F401
import vtkmodules.vtkRenderingOpenGL2  # noqa: F401  (registers the OpenGL backend)
from vtkmodules.vtkCommonCore import vtkLookupTable
from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
from vtkmodules.vtkRenderingCore import (
    vtkActor,
    vtkDataSetMapper,
    vtkRenderer,
    vtkRenderWindow,
    vtkWindowToImageFilter,
)

from meshioplusplus._colormap import COLORMAP_SIZE, colormap_table

from .session import Document, Session
from .vtk_adapter import mesh_to_vtk


def lookup_table(name: str) -> vtkLookupTable:
    """A VTK lookup table from meshio++'s named colour map."""
    table = colormap_table(name)
    lut = vtkLookupTable()
    lut.SetNumberOfTableValues(COLORMAP_SIZE)
    for i in range(COLORMAP_SIZE):
        r, g, b = table[3 * i : 3 * i + 3]
        lut.SetTableValue(i, r / 255.0, g / 255.0, b / 255.0, 1.0)
    lut.Build()
    return lut


class _Entry:
    def __init__(self):
        self.actor = vtkActor()
        self.mapper = vtkDataSetMapper()
        self.actor.SetMapper(self.mapper)
        self.grid = None
        self.kind: Optional[str] = None


class Scene:
    """Actors for every document of ``session``, drawn by ``renderer``."""

    def __init__(self, session: Session, renderer: Optional[vtkRenderer] = None):
        self.session = session
        self.renderer = renderer or vtkRenderer()
        self.renderer.SetBackground(0.12, 0.13, 0.15)
        self.renderer.SetBackground2(0.32, 0.34, 0.38)
        self.renderer.GradientBackgroundOn()
        self.scalar_bar = vtkScalarBarActor()
        self.scalar_bar.SetNumberOfLabels(5)
        self.scalar_bar.SetMaximumWidthInPixels(90)
        self.scalar_bar.UnconstrainedFontSizeOn()
        for text in (
            self.scalar_bar.GetTitleTextProperty(),
            self.scalar_bar.GetLabelTextProperty(),
        ):
            text.SetFontSize(14)
            text.BoldOff()
            text.ItalicOff()
            text.ShadowOff()
        self.scalar_bar.VisibilityOff()
        self.renderer.AddViewProp(self.scalar_bar)
        self._entries: dict[str, _Entry] = {}
        self.sync()

    # -- updates --------------------------------------------------------------
    def sync(self) -> None:
        """Bring every actor in line with the session; returns nothing."""
        for name in list(self._entries):
            if name not in self.session.documents:
                self.renderer.RemoveActor(self._entries.pop(name).actor)
        for name, doc in self.session.documents.items():
            entry = self._entries.get(name)
            if entry is None:
                entry = self._entries[name] = _Entry()
                self.renderer.AddActor(entry.actor)
            self._update(
                entry, doc, rebuild=entry.grid is None or entry.kind != doc.view.kind
            )
        self._update_scalar_bar()

    def on_event(self, event: str, name: Optional[str]) -> None:
        """Session listener; call it on the rendering thread."""
        if event == "changed" and name in self._entries:
            self._entries[name].grid = None
        first = not self._entries
        self.sync()
        if first and self._entries:
            self.reset_camera()

    def reset_camera(self) -> None:
        """Fit everything in view from an isometric direction."""
        camera = self.renderer.GetActiveCamera()
        camera.SetPosition(0.0, 0.0, 1.0)
        camera.SetFocalPoint(0.0, 0.0, 0.0)
        camera.SetViewUp(0.0, 1.0, 0.0)
        camera.Azimuth(35.0)
        camera.Elevation(25.0)
        camera.OrthogonalizeViewUp()
        self.renderer.ResetCamera()

    def _update(self, entry: _Entry, doc: Document, rebuild: bool) -> None:
        if rebuild:
            entry.grid = mesh_to_vtk(doc.mesh, kind=doc.view.kind)
            entry.kind = doc.view.kind
            entry.mapper.SetInputData(entry.grid)
        view = doc.view
        prop = entry.actor.GetProperty()
        prop.SetEdgeVisibility(view.show_edges)
        prop.SetEdgeColor(0.1, 0.1, 0.1)
        prop.SetColor(0.85, 0.85, 0.82)
        entry.actor.SetVisibility(view.visible)
        mapper = entry.mapper
        if view.color_by:
            where, field = view.color_by.split(":", 1)
            data = (
                entry.grid.GetPointData()
                if where == "point"
                else entry.grid.GetCellData()
            )
            array = data.GetArray(field)
        else:
            array = None
        if array is None:
            mapper.ScalarVisibilityOff()
            return
        if where == "point":
            mapper.SetScalarModeToUsePointFieldData()
        else:
            mapper.SetScalarModeToUseCellFieldData()
        mapper.SelectColorArray(field)
        lut = lookup_table(view.cmap)
        if array.GetNumberOfComponents() > 1:
            lut.SetVectorModeToMagnitude()
            rng = array.GetRange(-1)
        else:
            rng = array.GetRange(0)
        mapper.SetLookupTable(lut)
        mapper.SetScalarRange(rng)
        mapper.ScalarVisibilityOn()

    def _update_scalar_bar(self) -> None:
        doc = self.session.document()
        entry = self._entries.get(doc.name) if doc is not None else None
        if (
            entry is None
            or not doc.view.color_by
            or not entry.mapper.GetScalarVisibility()
        ):
            self.scalar_bar.VisibilityOff()
            return
        self.scalar_bar.SetLookupTable(entry.mapper.GetLookupTable())
        self.scalar_bar.SetTitle(doc.view.color_by.split(":", 1)[1])
        self.scalar_bar.VisibilityOn()

    def grid(self, name: Optional[str] = None):
        """The ``vtkUnstructuredGrid`` currently drawn for a document."""
        doc = self.session.document(name)
        return self._entries[doc.name].grid


def screenshot(session: Session, path: str, size=(1200, 900)) -> None:
    """Render the session off screen to a PNG, without Qt or a display
    (VTK's offscreen OpenGL, or OSMesa/EGL builds)."""
    from vtkmodules.vtkIOImage import vtkPNGWriter

    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(*size)
    scene.reset_camera()
    window.Render()
    grab = vtkWindowToImageFilter()
    grab.SetInput(window)
    grab.Update()
    writer = vtkPNGWriter()
    writer.SetFileName(str(path))
    writer.SetInputConnection(grab.GetOutputPort())
    writer.Write()
    window.Finalize()
