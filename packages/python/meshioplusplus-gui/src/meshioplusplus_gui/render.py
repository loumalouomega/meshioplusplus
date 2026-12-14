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
        self._hover_actor = _Entry._highlight_actor()
        self._hover_actor.GetProperty().SetColor(0.2, 0.9, 1.0)
        self.renderer.AddActor(self._hover_actor)
        self._grid_actor: Optional[vtkActor] = None
        self._bc_actors: list[vtkActor] = []
        self._bc_glyphs_visible: bool = True
        self._clip_state: Optional[dict] = None
        self._clip_plane_actor: Optional[vtkActor] = None
        self._clip_widget = None
        self._measurement_actors: list = []
        self._cell_highlight_actor = _Entry._highlight_actor()
        self._cell_highlight_actor.GetProperty().SetColor(1.0, 0.25, 0.2)
        self.renderer.AddActor(self._cell_highlight_actor)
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

    def fit_selection(self, name: Optional[str] = None) -> bool:
        """Frame the selected CAD entities or active document bounds."""
        doc = self.session.document(name)
        if doc is None:
            return False
        entry = self._entries.get(doc.name)
        if entry is None:
            return False
        if entry.highlight.GetVisibility():
            bounds = entry.highlight.GetBounds()
            self.renderer.ResetCamera(bounds)
            return True
        if entry.actor.GetVisibility():
            self.renderer.ResetCamera(entry.actor.GetBounds())
            return True
        return False

    def set_hover_cell(self, name: Optional[str], cell_id: Optional[int]) -> None:
        """Highlight a single hovered cell without modifying any selection."""
        if name is None or cell_id is None or name not in self._entries:
            self._hover_actor.VisibilityOff()
            return
        entry = self._entries[name]
        if entry.grid is None or not (
            0 <= int(cell_id) < entry.grid.GetNumberOfCells()
        ):
            self._hover_actor.VisibilityOff()
            return
        surface = vtkDataSetSurfaceFilter()
        surface.SetInputData(self._extract_into(entry.grid, [int(cell_id)]))
        surface.Update()
        self._hover_actor.GetMapper().SetInputData(surface.GetOutput())
        self._hover_actor.VisibilityOn()

    def pick_box(
        self, x0: float, y0: float, x1: float, y1: float, *, through: bool = False
    ) -> list[tuple[str, int]]:
        """Rectangle marquee pick in display coordinates."""
        lo_x, hi_x = min(x0, x1), max(x0, x1)
        lo_y, hi_y = min(y0, y1), max(y0, y1)
        poly = [(lo_x, lo_y), (hi_x, lo_y), (hi_x, hi_y), (lo_x, hi_y)]
        return self.pick_lasso(poly, through=through)

    def pick_lasso(
        self, polygon_xy: list[tuple[float, float]], *, through: bool = False
    ) -> list[tuple[str, int]]:
        """Polygon lasso pick in display coordinates (visible-only or through-selection)."""
        import numpy as np
        from matplotlib.path import Path as MplPath

        if len(polygon_xy) < 3:
            return []
        path = MplPath(np.asarray(polygon_xy, dtype=float))
        cam_pos = np.asarray(self.renderer.GetActiveCamera().GetPosition(), dtype=float)
        candidates: list[tuple[float, str, int]] = []
        for name, entry in self._entries.items():
            if not entry.actor.GetVisibility() or entry.mesh is None:
                continue
            pts = np.asarray(entry.mesh.points, dtype=float)
            if pts.shape[1] < 3:
                pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
            offset = 0
            for block in entry.mesh.cells:
                data = np.asarray(block.data)
                if data.ndim != 2 or len(data) == 0:
                    offset += len(block)
                    continue
                centers = pts[data].mean(axis=1)
                disp = np.empty((len(centers), 2), dtype=float)
                for i, c in enumerate(centers):
                    self.renderer.SetWorldPoint(
                        float(c[0]), float(c[1]), float(c[2]), 1.0
                    )
                    self.renderer.WorldToDisplay()
                    dp = self.renderer.GetDisplayPoint()
                    disp[i, 0], disp[i, 1] = dp[0], dp[1]
                inside = path.contains_points(disp)
                for local_i in np.flatnonzero(inside):
                    dist = float(np.linalg.norm(centers[local_i] - cam_pos))
                    candidates.append((dist, name, int(offset + local_i)))
                offset += len(block)
        if not candidates:
            return []
        if through:
            return [(name, cid) for _, name, cid in candidates]
        # Visible-only: keep only hits on the front-most document(s) along the view ray
        candidates.sort(key=lambda t: t[0])
        front_doc = candidates[0][1]
        return [(name, cid) for _, name, cid in candidates if name == front_doc]

    def set_grid(
        self, visible: bool, *, spacing: float = 1.0, extent: float = 5.0
    ) -> None:
        """Toggle a reference XY grid in the viewport (18.1.5)."""
        from vtkmodules.vtkCommonCore import vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkLine, vtkPolyData

        if self._grid_actor is not None:
            self.renderer.RemoveActor(self._grid_actor)
            self._grid_actor = None
        if not visible:
            return
        pts = vtkPoints()
        lines = vtkCellArray()
        n = max(1, int(round(extent / max(spacing, 1e-6))))
        pid = 0
        for i in range(-n, n + 1):
            coord = i * spacing
            # Line parallel to X
            pts.InsertNextPoint(-n * spacing, coord, 0.0)
            pts.InsertNextPoint(n * spacing, coord, 0.0)
            l1 = vtkLine()
            l1.GetPointIds().SetId(0, pid)
            l1.GetPointIds().SetId(1, pid + 1)
            lines.InsertNextCell(l1)
            pid += 2
            # Line parallel to Y
            pts.InsertNextPoint(coord, -n * spacing, 0.0)
            pts.InsertNextPoint(coord, n * spacing, 0.0)
            l2 = vtkLine()
            l2.GetPointIds().SetId(0, pid)
            l2.GetPointIds().SetId(1, pid + 1)
            lines.InsertNextCell(l2)
            pid += 2
        poly = vtkPolyData()
        poly.SetPoints(pts)
        poly.SetLines(lines)
        mapper = vtkPolyDataMapper()
        mapper.SetInputData(poly)
        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        actor.GetProperty().SetColor(0.35, 0.38, 0.42)
        actor.GetProperty().SetOpacity(0.45)
        self.renderer.AddActor(actor)
        self._grid_actor = actor

    def sync_bc_glyphs(self, problem, document: Optional[str] = None) -> int:
        """Render oriented load/constraint glyphs for ``problem`` without mutating mesh data (18.4.3.2)."""
        import numpy as np
        from vtkmodules.vtkCommonCore import vtkFloatArray, vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkPolyData
        from vtkmodules.vtkFiltersCore import vtkGlyph3D
        from vtkmodules.vtkFiltersSources import vtkArrowSource

        from .layers import _region_cell_indices

        for actor in self._bc_actors:
            self.renderer.RemoveActor(actor)
        self._bc_actors.clear()

        doc = self.session.document(document)
        if problem is None or doc is None:
            return 0
        mesh = doc.mesh
        pts = np.asarray(mesh.points, dtype=float)
        if pts.shape[1] < 3:
            pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
        diag = float(np.linalg.norm(pts.max(0) - pts.min(0))) if len(pts) else 1.0
        scale = max(diag * 0.12, 1e-3)

        for bc in problem.conditions:
            cells = _region_cell_indices(mesh, bc.region)
            if len(cells) == 0:
                continue
            centers = []
            offset = 0
            cset = set(int(c) for c in cells)
            for b in mesh.cells:
                data = np.asarray(b.data)
                for li, row in enumerate(data):
                    if (offset + li) in cset:
                        centers.append(
                            pts[np.asarray(row, dtype=np.int64)].mean(axis=0)
                        )
                offset += len(b)
            if not centers:
                continue
            vec = (
                np.asarray(bc.value, dtype=float).reshape(-1)
                if isinstance(bc.value, (list, tuple))
                else np.array([0.0, 0.0, float(bc.value or 1.0)])
            )
            if len(vec) < 3 or np.linalg.norm(vec) == 0.0:
                vec = np.array([0.0, 0.0, 1.0])
            else:
                vec = vec[:3] / np.linalg.norm(vec[:3])

            vtk_pts = vtkPoints()
            vtk_vecs = vtkFloatArray()
            vtk_vecs.SetNumberOfComponents(3)
            for c in centers[:200]:
                vtk_pts.InsertNextPoint(float(c[0]), float(c[1]), float(c[2]))
                vtk_vecs.InsertNextTuple3(float(vec[0]), float(vec[1]), float(vec[2]))
            poly = vtkPolyData()
            poly.SetPoints(vtk_pts)
            poly.GetPointData().SetVectors(vtk_vecs)
            arrow = vtkArrowSource()
            glyph = vtkGlyph3D()
            glyph.SetSourceConnection(arrow.GetOutputPort())
            glyph.SetInputData(poly)
            glyph.SetVectorModeToUseVector()
            glyph.SetScaleFactor(scale)
            glyph.Update()
            mapper = vtkPolyDataMapper()
            mapper.SetInputConnection(glyph.GetOutputPort())
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.PickableOff()
            color = (
                (0.95, 0.3, 0.25)
                if bc.kind in ("force", "pressure")
                else (0.2, 0.85, 0.4)
            )
            actor.GetProperty().SetColor(*color)
            actor.SetVisibility(self._bc_glyphs_visible)
            self.renderer.AddActor(actor)
            self._bc_actors.append(actor)
        return len(self._bc_actors)

    def set_bc_glyphs_visible(self, visible: bool) -> None:
        self._bc_glyphs_visible = bool(visible)
        for actor in self._bc_actors:
            actor.SetVisibility(self._bc_glyphs_visible)

    # -- interactive clip/slice plane gizmo (19.1.1) --------------------------
    def clip_plane_state(self) -> Optional[dict]:
        """Return the current display-only clip plane state, or ``None``."""
        return None if self._clip_state is None else dict(self._clip_state)

    def set_clip_plane(
        self,
        origin: tuple[float, float, float],
        normal: tuple[float, float, float],
        *,
        invert: bool = False,
        crinkle: bool = False,
        show_plane: bool = True,
        document: Optional[str] = None,
    ) -> dict:
        """Apply a non-mutating display clip plane to the scene or one document."""
        import numpy as np
        from vtkmodules.vtkCommonDataModel import vtkPlane
        from vtkmodules.vtkFiltersExtraction import vtkExtractGeometry
        from vtkmodules.vtkFiltersSources import vtkPlaneSource

        orig = tuple(float(v) for v in origin)
        nvec = np.asarray(normal, dtype=float)
        nlen = float(np.linalg.norm(nvec))
        if nlen <= 0.0:
            nvec = np.array([1.0, 0.0, 0.0])
        else:
            nvec = nvec / nlen
        eff_normal = tuple(float(v) for v in (-nvec if invert else nvec))

        plane = vtkPlane()
        plane.SetOrigin(*orig)
        plane.SetNormal(*eff_normal)

        targets = (
            [self._entries[document]]
            if document is not None and document in self._entries
            else list(self._entries.values())
        )
        for entry in targets:
            if entry.grid is None:
                continue
            entry.mapper.RemoveAllClippingPlanes()
            if crinkle:
                ext = vtkExtractGeometry()
                ext.SetInputData(entry.grid)
                ext.SetImplicitFunction(plane)
                ext.ExtractInsideOn()
                ext.ExtractBoundaryCellsOn()
                ext.Update()
                entry.mapper.SetInputData(ext.GetOutput())
            else:
                entry.mapper.SetInputData(entry.grid)
                entry.mapper.AddClippingPlane(plane)

        if self._clip_plane_actor is not None:
            self.renderer.RemoveActor(self._clip_plane_actor)
            self._clip_plane_actor = None

        if show_plane:
            bounds = self.renderer.ComputeVisiblePropBounds()
            if bounds[0] <= bounds[1]:
                diag = float(
                    np.linalg.norm(
                        [
                            bounds[1] - bounds[0],
                            bounds[3] - bounds[2],
                            bounds[5] - bounds[4],
                        ]
                    )
                )
            else:
                diag = 1.0
            half = max(diag * 0.6, 0.25)
            # Construct two orthogonal axes in the plane
            ref = (
                np.array([0.0, 0.0, 1.0])
                if abs(nvec[2]) < 0.9
                else np.array([1.0, 0.0, 0.0])
            )
            u = np.cross(nvec, ref)
            u /= max(float(np.linalg.norm(u)), 1e-12)
            v = np.cross(nvec, u)
            o_arr = np.asarray(orig, dtype=float)
            ps = vtkPlaneSource()
            ps.SetOrigin(*(o_arr - half * u - half * v))
            ps.SetPoint1(*(o_arr + half * u - half * v))
            ps.SetPoint2(*(o_arr - half * u + half * v))
            ps.Update()
            mapper = vtkPolyDataMapper()
            mapper.SetInputConnection(ps.GetOutputPort())
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.PickableOff()
            prop = actor.GetProperty()
            prop.SetColor(0.25, 0.72, 1.0)
            prop.SetOpacity(0.18)
            prop.SetEdgeVisibility(True)
            prop.SetEdgeColor(0.25, 0.72, 1.0)
            self.renderer.AddActor(actor)
            self._clip_plane_actor = actor

        self._clip_state = {
            "origin": orig,
            "normal": tuple(float(v) for v in nvec),
            "invert": bool(invert),
            "crinkle": bool(crinkle),
            "show_plane": bool(show_plane),
            "document": document,
        }
        return dict(self._clip_state)

    def clear_clip_plane(self, document: Optional[str] = None) -> None:
        """Remove any display clip plane and restore unclipped geometry."""
        targets = (
            [self._entries[document]]
            if document is not None and document in self._entries
            else list(self._entries.values())
        )
        for entry in targets:
            entry.mapper.RemoveAllClippingPlanes()
            if entry.grid is not None:
                entry.mapper.SetInputData(entry.grid)
        if self._clip_plane_actor is not None:
            self.renderer.RemoveActor(self._clip_plane_actor)
            self._clip_plane_actor = None
        if self._clip_widget is not None:
            try:
                self._clip_widget.Off()
            except Exception:
                pass
        self._clip_state = None

    def attach_clip_widget(self, interactor, on_change=None):
        """Attach an interactive ``vtkImplicitPlaneWidget2`` when an interactor is live."""
        from vtkmodules.vtkInteractionWidgets import (
            vtkImplicitPlaneRepresentation,
            vtkImplicitPlaneWidget2,
        )

        if interactor is None:
            return None
        rep = vtkImplicitPlaneRepresentation()
        rep.SetPlaceFactor(1.15)
        bounds = self.renderer.ComputeVisiblePropBounds()
        if bounds[0] <= bounds[1]:
            rep.PlaceWidget(bounds)
        else:
            rep.PlaceWidget(-1.0, 1.0, -1.0, 1.0, -1.0, 1.0)
        if self._clip_state is not None:
            rep.SetOrigin(*self._clip_state["origin"])
            rep.SetNormal(*self._clip_state["normal"])
        widget = vtkImplicitPlaneWidget2()
        widget.SetInteractor(interactor)
        widget.SetRepresentation(rep)

        def _on_interact(_obj, _evt):
            orig = tuple(float(v) for v in rep.GetOrigin())
            norm = tuple(float(v) for v in rep.GetNormal())
            inv = (
                bool(self._clip_state.get("invert", False))
                if self._clip_state
                else False
            )
            crk = (
                bool(self._clip_state.get("crinkle", False))
                if self._clip_state
                else False
            )
            state = self.set_clip_plane(
                orig, norm, invert=inv, crinkle=crk, show_plane=False
            )
            if on_change is not None:
                on_change(state)

        widget.AddObserver("InteractionEvent", _on_interact)
        widget.On()
        self._clip_widget = widget
        return widget

    # -- cell highlight & focus (19.1.2 / 19.1.6) -----------------------------
    def highlight_cells(
        self,
        cell_indices,
        *,
        color: tuple[float, float, float] = (1.0, 0.25, 0.2),
        document: Optional[str] = None,
    ) -> int:
        """Highlight arbitrary global cell IDs without mutating the document mesh."""
        doc = self.session.document(document)
        if doc is None or doc.name not in self._entries:
            self._cell_highlight_actor.VisibilityOff()
            return 0
        entry = self._entries[doc.name]
        ids = [int(i) for i in cell_indices if int(i) >= 0]
        if entry.grid is None or not ids:
            self._cell_highlight_actor.VisibilityOff()
            return 0
        max_cells = entry.grid.GetNumberOfCells()
        valid = [i for i in ids if i < max_cells]
        if not valid:
            self._cell_highlight_actor.VisibilityOff()
            return 0
        id_list = vtkIdList()
        for cid in valid:
            id_list.InsertNextId(cid)
        extract = vtkExtractCells()
        extract.SetInputData(entry.grid)
        extract.SetCellList(id_list)
        surface = vtkDataSetSurfaceFilter()
        surface.SetInputConnection(extract.GetOutputPort())
        surface.Update()
        self._cell_highlight_actor.GetMapper().SetInputData(surface.GetOutput())
        self._cell_highlight_actor.GetProperty().SetColor(*color)
        self._cell_highlight_actor.VisibilityOn()
        return len(valid)

    def clear_cell_highlight(self) -> None:
        self._cell_highlight_actor.VisibilityOff()

    def focus_cells(self, cell_indices, document: Optional[str] = None) -> bool:
        """Frame the camera around the bounding box of ``cell_indices``."""
        import numpy as np

        doc = self.session.document(document)
        if doc is None:
            return False
        wanted = set(int(i) for i in cell_indices)
        if not wanted:
            return False
        pts = np.asarray(doc.mesh.points, dtype=float)
        if pts.shape[1] < 3:
            pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
        picked_pts = []
        offset = 0
        for b in doc.mesh.cells:
            data = np.asarray(b.data)
            for li, row in enumerate(data):
                if (offset + li) in wanted:
                    picked_pts.append(pts[np.asarray(row, dtype=np.int64)])
            offset += len(b)
        if not picked_pts:
            return False
        arr = np.vstack(picked_pts)
        lo, hi = arr.min(axis=0), arr.max(axis=0)
        pad = max(float(np.linalg.norm(hi - lo)) * 0.25, 1e-3)
        self.renderer.ResetCamera(
            float(lo[0] - pad),
            float(hi[0] + pad),
            float(lo[1] - pad),
            float(hi[1] + pad),
            float(lo[2] - pad),
            float(hi[2] + pad),
        )
        return True

    # -- measurement leader-line overlays (19.1.3) ----------------------------
    def clear_measurements(self) -> None:
        for actor in self._measurement_actors:
            self.renderer.RemoveViewProp(actor)
        self._measurement_actors.clear()

    def sync_measurements(self, measurements) -> int:
        """Render leader lines and caption labels for ``measurements``."""
        from vtkmodules.vtkFiltersSources import vtkLineSource
        from vtkmodules.vtkRenderingAnnotation import vtkCaptionActor2D

        self.clear_measurements()
        for m in measurements:
            pts = getattr(m, "points", None) or []
            if len(pts) < 2:
                continue
            p0 = tuple(float(v) for v in pts[0][:3])
            p1 = tuple(float(v) for v in pts[-1][:3])
            line = vtkLineSource()
            line.SetPoint1(*p0)
            line.SetPoint2(*p1)
            line.Update()
            mapper = vtkPolyDataMapper()
            mapper.SetInputConnection(line.GetOutputPort())
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.PickableOff()
            actor.GetProperty().SetColor(1.0, 0.85, 0.2)
            actor.GetProperty().SetLineWidth(2.5)
            self.renderer.AddActor(actor)
            self._measurement_actors.append(actor)

            mid = tuple(0.5 * (a + b) for a, b in zip(p0, p1))
            caption = vtkCaptionActor2D()
            unit = getattr(m, "unit", "")
            val = getattr(m, "value", 0.0)
            label = getattr(m, "label", "") or getattr(m, "kind", "dist")
            text = f"{label}: {val:.4g}{(' ' + unit) if unit else ''}"
            caption.SetCaption(text)
            caption.SetAttachmentPoint(*mid)
            caption.BorderOff()
            caption.LeaderOn()
            caption.GetCaptionTextProperty().SetFontSize(13)
            caption.GetCaptionTextProperty().SetColor(1.0, 0.92, 0.4)
            self.renderer.AddViewProp(caption)
            self._measurement_actors.append(caption)
        return len(self._measurement_actors)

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
