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
from vtkmodules.vtkCommonCore import vtkIdList, vtkLookupTable
from vtkmodules.vtkFiltersCore import vtkExtractCells
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
from vtkmodules.vtkRenderingCore import (
    vtkActor,
    vtkCellPicker,
    vtkDataSetMapper,
    vtkPolyDataMapper,
    vtkRenderer,
    vtkRenderWindow,
    vtkWindowToImageFilter,
)

from meshioplusplus._colormap import COLORMAP_SIZE, colormap_table

from . import cad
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


#: Selected CAD entities are drawn in this colour, on top of the mesh.
HIGHLIGHT = (1.0, 0.55, 0.1)


def _actor():
    actor, mapper = vtkActor(), vtkDataSetMapper()
    actor.SetMapper(mapper)
    return actor, mapper


class _Entry:
    """The actors of one document: the mesh, its B-rep edges (a STEP read has
    none of its own) and the highlighted selection."""

    def __init__(self):
        self.actor, self.mapper = _actor()
        self.grid = None
        self.kind: Optional[str] = None
        self.mesh = None  # the mesh ``grid`` was built from
        self.edges_actor, edges_mapper = _actor()
        self.edges_actor.GetProperty().SetColor(0.08, 0.08, 0.1)
        self.edges_actor.GetProperty().SetLineWidth(2.0)
        edges_mapper.ScalarVisibilityOff()
        self.edges_mesh = None
        self.edges_grid = None
        # Selected cells of the mesh, and selected edges of the overlay.
        self.highlight = self._highlight_actor()
        self.highlight_edges = self._highlight_actor()

    @staticmethod
    def _highlight_actor():
        # A poly-data mapper of its own: the coincident-topology offset that
        # draws the highlight over the face it covers does not reach the
        # internal mapper of a vtkDataSetMapper.
        actor, mapper = vtkActor(), vtkPolyDataMapper()
        actor.SetMapper(mapper)
        actor.PickableOff()
        actor.VisibilityOff()
        mapper.ScalarVisibilityOff()
        mapper.SetResolveCoincidentTopologyToPolygonOffset()
        mapper.SetRelativeCoincidentTopologyPolygonOffsetParameters(-2, -2)
        mapper.SetRelativeCoincidentTopologyLineOffsetParameters(-2, -2)
        prop = actor.GetProperty()
        prop.SetColor(*HIGHLIGHT)
        prop.SetLineWidth(4.0)
        prop.SetEdgeVisibility(False)
        return actor

    def actors(self):
        return (self.actor, self.edges_actor, self.highlight, self.highlight_edges)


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
                for actor in self._entries.pop(name).actors():
                    self.renderer.RemoveActor(actor)
        for name, doc in self.session.documents.items():
            entry = self._entries.get(name)
            if entry is None:
                entry = self._entries[name] = _Entry()
                for actor in entry.actors():
                    self.renderer.AddActor(actor)
            self._update(
                entry, doc, rebuild=entry.grid is None or entry.kind != doc.view.kind
            )
        self._update_scalar_bar()

    def on_event(self, event: str, name: Optional[str]) -> None:
        """Session listener; call it on the rendering thread."""
        if event in ("progress", "result", "probe"):
            return  # nothing drawn changes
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
            entry.mesh = doc.mesh
            entry.mapper.SetInputData(entry.grid)
            entry.edges_mesh = cad.edge_overlay(doc.mesh)
            entry.edges_grid = (
                None if entry.edges_mesh is None else mesh_to_vtk(entry.edges_mesh)
            )
            if entry.edges_grid is not None:
                entry.edges_actor.GetMapper().SetInputData(entry.edges_grid)
        view = doc.view
        prop = entry.actor.GetProperty()
        prop.SetEdgeVisibility(view.show_edges)
        prop.SetEdgeColor(0.1, 0.1, 0.1)
        prop.SetColor(0.28, 0.61, 0.95)
        prop.SetOpacity(view.opacity)
        prop.SetPointSize(4)
        if view.representation == "wireframe":
            prop.SetRepresentationToWireframe()
        elif view.representation == "points":
            prop.SetRepresentationToPoints()
        else:
            prop.SetRepresentationToSurface()
        prop.SetLineWidth(2.0)
        entry.actor.SetVisibility(view.visible)
        entry.edges_actor.SetVisibility(view.visible and entry.edges_grid is not None)
        self._update_highlight(entry, doc)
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
        mapper.SetScalarRange(view.range if view.range is not None else rng)
        mapper.ScalarVisibilityOn()

    def _update_highlight(self, entry: _Entry, doc: Document) -> None:
        faces, edges = doc.selection["faces"], doc.selection["edges"]
        # Cell order matches the mesh only when the grid is the mesh itself
        # (not the boundary drawn for a volume mesh).
        same = entry.grid is not None and entry.grid.GetNumberOfCells() == sum(
            len(b) for b in doc.mesh.cells
        )
        targets = (
            (entry.highlight, entry.grid, doc.mesh, faces, edges, same),
            (
                entry.highlight_edges,
                entry.edges_grid,
                entry.edges_mesh,
                (),
                edges,
                True,
            ),
        )
        for actor, grid, mesh, f, e, usable in targets:
            cells = cad.cells_of(mesh, f, e) if usable and mesh is not None else []
            if len(cells) == 0 or not doc.view.visible:
                actor.VisibilityOff()
                continue
            surface = vtkDataSetSurfaceFilter()
            surface.SetInputData(self._extract_into(grid, cells))
            surface.SetNonlinearSubdivisionLevel(2)
            surface.Update()
            actor.GetMapper().SetInputData(surface.GetOutput())
            actor.VisibilityOn()

    @staticmethod
    def _extract_into(grid, cells):
        id_list = vtkIdList()
        for c in cells:
            id_list.InsertNextId(int(c))
        extract = vtkExtractCells()
        extract.SetInputData(grid)
        extract.SetCellList(id_list)
        extract.Update()
        return extract.GetOutput()

    def pick(self, x: float, y: float):
        """The CAD entity under display position ``(x, y)`` (pixels from the
        bottom left), as ``(document, "face"|"edge", index)``, or ``None``."""
        picker = vtkCellPicker()
        picker.SetTolerance(0.005)
        if not picker.Pick(x, y, 0.0, self.renderer):
            return None
        actor, cell = picker.GetActor(), picker.GetCellId()
        #: World position of the last successful pick.
        self.last_pick_position = picker.GetPickPosition()
        for name, entry in self._entries.items():
            if actor is entry.actor and entry.mesh is not None:
                if entry.grid.GetNumberOfCells() != sum(
                    len(b) for b in entry.mesh.cells
                ):
                    return None
                hit = cad.entity_of(entry.mesh, cell)
            elif actor is entry.edges_actor and entry.edges_mesh is not None:
                hit = cad.entity_of(entry.edges_mesh, cell)
            else:
                continue
            return None if hit is None else (name, hit[0], hit[1])
        return None

    def _update_scalar_bar(self) -> None:
        doc = self.session.document()
        entry = self._entries.get(doc.name) if doc is not None else None
        if (
            entry is None
            or not doc.view.visible
            or not doc.view.color_by
            or not entry.mapper.GetScalarVisibility()
        ):
            self.scalar_bar.VisibilityOff()
            return
        self.scalar_bar.SetLookupTable(entry.mapper.GetLookupTable())
        self.scalar_bar.SetTitle(doc.view.color_by.split(":", 1)[1])
        self.scalar_bar.VisibilityOn()

    def pick_elements(
        self, x: float, y: float, *, through: bool = False
    ) -> list[tuple[str, int]]:
        """Pick ``(document, cell_index)`` at display ``(x, y)``.

        When ``through=False`` (visible-only), returns at most the front-most hit.
        When ``through=True``, temporarily hides each hit actor in turn to collect
        every visible document intersected along the ray (18.1.3).
        """
        hits: list[tuple[str, int]] = []
        hidden: list = []
        try:
            while True:
                picker = vtkCellPicker()
                picker.SetTolerance(0.005)
                if not picker.Pick(x, y, 0.0, self.renderer):
                    break
                actor, cell = picker.GetActor(), int(picker.GetCellId())
                self.last_pick_position = picker.GetPickPosition()
                matched = None
                for name, entry in self._entries.items():
                    if actor is entry.actor and entry.mesh is not None:
                        matched = (name, cell)
                        break
                if matched is None:
                    break
                hits.append(matched)
                if not through:
                    break
                actor.PickableOff()
                hidden.append(actor)
        finally:
            for actor in hidden:
                actor.PickableOn()
        return hits

    def camera_state(self) -> dict:
        """Serializable snapshot of the active camera (position, focal, up, projection)."""
        cam = self.renderer.GetActiveCamera()
        return {
            "position": list(cam.GetPosition()),
            "focal_point": list(cam.GetFocalPoint()),
            "view_up": list(cam.GetViewUp()),
            "parallel_projection": bool(cam.GetParallelProjection()),
            "parallel_scale": float(cam.GetParallelScale()),
            "view_angle": float(cam.GetViewAngle()),
        }

    def apply_camera_state(self, state: dict) -> None:
        cam = self.renderer.GetActiveCamera()
        if "position" in state:
            cam.SetPosition(*state["position"])
        if "focal_point" in state:
            cam.SetFocalPoint(*state["focal_point"])
        if "view_up" in state:
            cam.SetViewUp(*state["view_up"])
        if "parallel_projection" in state:
            cam.SetParallelProjection(bool(state["parallel_projection"]))
        if "parallel_scale" in state:
            cam.SetParallelScale(float(state["parallel_scale"]))
        if "view_angle" in state:
            cam.SetViewAngle(float(state["view_angle"]))
        self.renderer.ResetCameraClippingRange()

    def fit_visible(self) -> None:
        """Frame all currently visible actors without changing view direction."""
        self.renderer.ResetCamera()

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
