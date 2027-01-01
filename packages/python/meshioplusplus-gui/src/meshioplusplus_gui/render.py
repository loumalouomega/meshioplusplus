"""VTK scene for a :class:`~meshioplusplus_gui.session.Session`. No Qt.

:class:`Scene` keeps one actor per document and rebuilds it from the session's
events: a mesh change rebuilds the grid (:func:`~.vtk_adapter.mesh_to_vtk`),
a view change only rewires the mapper. The colour maps are meshio++'s own
tables (the ones the terminal renderer and the SVG writer use), so a field
looks the same in every viewer.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import vtkmodules.vtkInteractionStyle  # noqa: F401
import vtkmodules.vtkRenderingOpenGL2  # noqa: F401  (registers the OpenGL backend)
from vtkmodules.vtkCommonCore import vtkIdList, vtkLookupTable, vtkPoints, vtkVariant
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
from vtkmodules.vtkFiltersCore import vtkExtractCells, vtkFeatureEdges
from vtkmodules.vtkFiltersGeneral import vtkShrinkFilter
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
from vtkmodules.vtkRenderingCore import (
    vtkActor,
    vtkActor2D,
    vtkCellPicker,
    vtkCoordinate,
    vtkDataSetMapper,
    vtkPolyDataMapper,
    vtkPolyDataMapper2D,
    vtkRenderer,
    vtkRenderWindow,
    vtkSelectVisiblePoints,
    vtkTextActor,
    vtkWindowToImageFilter,
)
from vtkmodules.vtkRenderingLabel import vtkLabeledDataMapper

from meshioplusplus._colormap import COLORMAP_SIZE, NAMES, colormap_table

from . import cad
from . import results_display as rd
from .session import Document, Session
from .views import HOME, VIEWS, is_flat
from .vtk_adapter import mesh_to_vtk

#: The GUI's own colour map: the classic blue, cyan, green, yellow, red
#: rainbow (hue 240 to 0 degrees), the default of a document's view.
RAINBOW = "rainbow"

#: Every colour map a view can use: the rainbow and meshio++'s named maps.
COLORMAPS = (RAINBOW, f"{RAINBOW}_r", *NAMES)

#: Viewport background, and the colour of text and edges drawn over it.
BACKGROUND = (1.0, 1.0, 1.0)
EDGE_COLOR = (0.0, 0.0, 0.0)
#: The undeformed outline drawn under a deformed shape.
GHOST_COLOR = (0.55, 0.55, 0.55)
#: Min / max markers: blue and red, the ends of the rainbow map.
EXTREMA_COLORS = {"min": (0.0, 0.25, 1.0), "max": (0.9, 0.0, 0.0)}
#: Mesh-check overlays (free or non-manifold edges).
CHECK_COLOR = (0.9, 0.0, 0.0)
#: The marker of an entity found by ID.
FIND_COLOR = (0.55, 0.0, 0.75)


def _marker_pair(color):
    """A point marker and a framed label, 2D overlays anchored at a world
    position: drawn over the model, so a point inside a solid still shows."""
    anchor = vtkCoordinate()
    anchor.SetCoordinateSystemToWorld()
    marker_mapper = vtkPolyDataMapper2D()
    marker_mapper.SetTransformCoordinate(anchor)
    marker = vtkActor2D()
    marker.SetMapper(marker_mapper)
    marker.PickableOff()
    marker.VisibilityOff()
    mprop = marker.GetProperty()
    mprop.SetColor(*color)
    mprop.SetPointSize(11)
    return marker, _world_label(color)


def _world_label(color):
    """Fixed-size text anchored to a world coordinate."""
    label = vtkTextActor()
    label.PickableOff()
    label.VisibilityOff()
    label.GetPositionCoordinate().SetCoordinateSystemToWorld()
    text = label.GetTextProperty()
    text.SetFontSize(15)
    text.SetBold(True)
    text.SetColor(*color)
    text.SetBackgroundColor(1.0, 1.0, 1.0)
    text.SetBackgroundOpacity(0.85)
    text.SetFrame(True)
    text.SetFrameColor(*color)
    text.SetVerticalJustificationToCentered()
    return label


def _place_marker(pair, location, text: str) -> None:
    marker, label = pair
    points = vtkPoints()
    points.InsertNextPoint(*location)
    verts = vtkCellArray()
    verts.InsertNextCell(1)
    verts.InsertCellPoint(0)
    poly = vtkPolyData()
    poly.SetPoints(points)
    poly.SetVerts(verts)
    marker.GetMapper().SetInputData(poly)
    label.GetPositionCoordinate().SetValue(*location)
    label.SetInput("  " + text)


def _points_poly(coords, ids) -> vtkPolyData:
    """Vertices at ``coords`` carrying integer ``ids`` (for labels)."""
    from vtkmodules.util.numpy_support import numpy_to_vtk

    coords = np.ascontiguousarray(coords, dtype=float).reshape(-1, 3)
    points = vtkPoints()
    points.SetData(numpy_to_vtk(coords, deep=True))
    poly = vtkPolyData()
    poly.SetPoints(points)
    array = numpy_to_vtk(np.ascontiguousarray(ids, dtype=np.int64), deep=True)
    array.SetName("ids")
    poly.GetPointData().AddArray(array)
    return poly


#: Room the colour bar takes at the side (vertical) or bottom (horizontal) of
#: a view, in pixels; the scene is framed in the rest.
_BAR_WIDTH = 90
_BAR_HEIGHT = 82
_BAR_MARGIN = 12


def _rainbow_table() -> bytes:
    import colorsys

    out = bytearray()
    for i in range(COLORMAP_SIZE):
        hue = (2.0 / 3.0) * (1.0 - i / (COLORMAP_SIZE - 1))
        out += bytes(round(255 * c) for c in colorsys.hsv_to_rgb(hue, 1.0, 1.0))
    return bytes(out)


def _colormap_table(name: str) -> bytes:
    if name in (RAINBOW, f"{RAINBOW}_r"):
        table = _rainbow_table()
        if name.endswith("_r"):
            rows = [table[3 * i : 3 * i + 3] for i in range(COLORMAP_SIZE)]
            table = b"".join(reversed(rows))
        return table
    return colormap_table(name)


def text_color_for(background) -> tuple[float, float, float]:
    """Black on a light background, white on a dark one."""
    r, g, b = background[:3]
    return (
        (0.0, 0.0, 0.0) if 0.299 * r + 0.587 * g + 0.114 * b > 0.5 else (1.0, 1.0, 1.0)
    )


def lookup_table(
    name: str,
    *,
    n_bands: int = 0,
    log_scale: bool = False,
    below_color: Optional[tuple[float, float, float]] = None,
    above_color: Optional[tuple[float, float, float]] = None,
) -> vtkLookupTable:
    """A VTK lookup table from a named colour map (:data:`COLORMAPS`)."""
    table = _colormap_table(name)
    lut = vtkLookupTable()
    count = int(n_bands) if int(n_bands) >= 2 else COLORMAP_SIZE
    lut.SetNumberOfTableValues(count)
    for i in range(count):
        src = (
            i
            if count == COLORMAP_SIZE
            else int(round(i * (COLORMAP_SIZE - 1) / max(count - 1, 1)))
        )
        r, g, b = table[3 * src : 3 * src + 3]
        lut.SetTableValue(i, r / 255.0, g / 255.0, b / 255.0, 1.0)
    if log_scale:
        lut.SetScaleToLog10()
    if below_color is not None:
        lut.UseBelowRangeColorOn()
        lut.SetBelowRangeColor(
            float(below_color[0]),
            float(below_color[1]),
            float(below_color[2]),
            1.0,
        )
    if above_color is not None:
        lut.UseAboveRangeColorOn()
        lut.SetAboveRangeColor(
            float(above_color[0]),
            float(above_color[1]),
            float(above_color[2]),
            1.0,
        )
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
        self.filtered, _ = _actor()
        self.filtered.PickableOff()
        self.filtered.VisibilityOff()
        self.filter_key = None
        self.grid = None
        self.kind: Optional[str] = None
        self.mesh = None  # the mesh ``grid`` was built from
        self.edges_actor, edges_mapper = _actor()
        self.edges_actor.GetProperty().SetColor(*EDGE_COLOR)
        self.edges_actor.GetProperty().SetLineWidth(2.0)
        edges_mapper.ScalarVisibilityOff()
        self.edges_mesh = None
        self.edges_grid = None
        # Selected cells of the mesh, and selected edges of the overlay.
        self.highlight = self._highlight_actor()
        self.highlight_edges = self._highlight_actor()
        #: What ``grid`` was built for (see ``Scene._display_key``).
        self.display_key = None
        #: The derived array coloured instead of the field (a component).
        self.derived: Optional[str] = None
        # Undeformed outline under a deformed shape.
        self.ghost, ghost_mapper = _actor()
        ghost_mapper.ScalarVisibilityOff()
        self.ghost.PickableOff()
        self.ghost.VisibilityOff()
        gprop = self.ghost.GetProperty()
        gprop.SetColor(*GHOST_COLOR)
        gprop.SetLineWidth(1.5)
        self.ghost_key = None
        # Min / max markers and their labels.
        self.extrema = {
            kind: _marker_pair(EXTREMA_COLORS[kind]) for kind in EXTREMA_COLORS
        }
        self.extrema_key = None
        #: Names of the parts a ``part:*`` colouring draws (legend order).
        self.part_names: list[str] = []
        # Node / cell ID labels.
        self.labels_mapper = vtkLabeledDataMapper()
        self.labels_mapper.SetLabelModeToLabelFieldData()
        self.labels_mapper.SetFieldDataName("ids")
        self.labels_mapper.SetLabelFormat("%d")
        ltext = self.labels_mapper.GetLabelTextProperty()
        ltext.SetFontSize(12)
        ltext.SetColor(0.0, 0.0, 0.0)
        ltext.SetBackgroundColor(1.0, 1.0, 1.0)
        ltext.SetBackgroundOpacity(0.7)
        ltext.SetJustificationToCentered()
        ltext.SetVerticalJustificationToCentered()
        ltext.ShadowOff()
        ltext.BoldOff()
        ltext.ItalicOff()
        self.labels = vtkActor2D()
        self.labels.SetMapper(self.labels_mapper)
        self.labels.PickableOff()
        self.labels.VisibilityOff()
        self.labels_key = None
        #: How many labels were drawn, or why none (``labels_note``).
        self.labels_count = 0
        self.labels_note = ""
        # Mesh-check overlay.
        self.check, check_mapper = _actor()
        check_mapper.ScalarVisibilityOff()
        self.check.PickableOff()
        self.check.VisibilityOff()
        cprop = self.check.GetProperty()
        cprop.SetColor(*CHECK_COLOR)
        cprop.SetLineWidth(4.0)
        cprop.SetPointSize(6)
        self.check_key = None
        self.check_count = 0
        #: The last :meth:`Session.extrema` result drawn (``None``: none).
        self.extrema_info: Optional[dict] = None
        # Slice plane mode: the cut of the display grid, coloured like it.
        self.slice, self.slice_mapper = _actor()
        self.slice.PickableOff()
        self.slice.VisibilityOff()
        self.slice.GetProperty().SetEdgeVisibility(False)
        self.slice_cells = 0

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
        return (
            self.actor,
            self.filtered,
            self.edges_actor,
            self.highlight,
            self.highlight_edges,
            self.ghost,
            self.check,
            self.slice,
            self.labels,
            *(a for pair in self.extrema.values() for a in pair),
        )


class Scene:
    """Actors for every document of ``session``, drawn by ``renderer``."""

    def __init__(self, session: Session, renderer: Optional[vtkRenderer] = None):
        self.session = session
        #: Draw only this document (a split-view pane), or every visible one.
        self.document_filter: Optional[str] = None
        self.isolated_cells = ()
        self._isolated_doc = None
        self._isolated_mesh = None
        self.renderer = renderer or vtkRenderer()
        self.scalar_bar = vtkScalarBarActor()
        self.scalar_bar.SetNumberOfLabels(5)
        self.scalar_bar.SetMaximumWidthInPixels(90)
        # Room between the title and the bar, whose end labels stand half a
        # line above it: without it the title runs into the top label.
        self.scalar_bar.SetVerticalTitleSeparation(10)
        self.scalar_bar.UnconstrainedFontSizeOn()
        for text in (
            self.scalar_bar.GetTitleTextProperty(),
            self.scalar_bar.GetLabelTextProperty(),
            self.scalar_bar.GetAnnotationTextProperty(),
        ):
            text.SetFontSize(14)
            text.BoldOff()
            text.ItalicOff()
            text.ShadowOff()
        self.scalar_bar.VisibilityOff()
        self.renderer.AddViewProp(self.scalar_bar)
        self.set_background(BACKGROUND)
        #: Fraction of the view's width (vertical bar) or height (horizontal
        #: bar) the colour bar takes; the scene is framed in the rest.
        self.bar_reserve = 0.0
        self._fitted_camera = None
        self.renderer.AddObserver("StartEvent", self._prepare_view)
        self._entries: dict[str, _Entry] = {}
        self._hover_actor = _Entry._highlight_actor()
        self._hover_actor.GetProperty().SetColor(0.2, 0.9, 1.0)
        self.renderer.AddActor(self._hover_actor)
        self._grid_actor: Optional[vtkActor] = None
        self._bc_actors: list[vtkActor] = []
        self._vector_actors: list[vtkActor] = []
        self.overlay_changed = None
        self._overlay_actors: list[vtkActor] = []
        self.overlay_handles = None
        self._tube_actors: list[vtkActor] = []
        self._bc_glyphs_visible: bool = True
        self._clip_state: Optional[dict] = None
        #: Colour ranges shared between panes (split view's *Link range*):
        #: ``{(color_by, component): (lo, hi)}``, used where a document has
        #: no fixed range of its own.
        self.shared_ranges: dict = {}
        self.shared_conversions: dict = {}
        self._clip_plane_actor: Optional[vtkActor] = None
        self._clip_widget = None
        self._measurement_actors: list = []
        self._cell_highlight_actor = _Entry._highlight_actor()
        self._cell_highlight_actor.GetProperty().SetColor(1.0, 0.25, 0.2)
        self.renderer.AddActor(self._cell_highlight_actor)
        #: Highlighted cells per document (:meth:`highlight_cells`).
        self._highlighted: dict[str, tuple] = {}
        #: The entity found by :meth:`Session.find`.
        self._found = _marker_pair(FIND_COLOR)
        self._probe_path = vtkActor2D()
        mapper = vtkPolyDataMapper2D()
        coordinate = vtkCoordinate()
        coordinate.SetCoordinateSystemToWorld()
        mapper.SetTransformCoordinate(coordinate)
        self._probe_path.SetMapper(mapper)
        self._probe_path.GetProperty().SetLineWidth(3)
        self._probe_path.GetProperty().SetColor(0.12, 0.88, 0.76)
        self._probe_path.PickableOff()
        self._probe_path.VisibilityOff()
        self.renderer.AddActor(self._probe_path)
        self._probe_marks = [
            _marker_pair(c)
            for c in ((0.02, 0.42, 0.38), (0.02, 0.42, 0.38), (0.69, 0.24, 0.05))
        ]
        for pair in self._probe_marks:
            for actor in pair:
                self.renderer.AddActor(actor)
        for actor in self._found:
            self.renderer.AddActor(actor)
        self._scalar_bar_cfg: dict = {
            "title": None,
            "unit": "",
            "log_scale": False,
            "n_bands": 0,
            "below_color": None,
            "above_color": None,
            "label_format": "%-#6.3g",
            "n_labels": 5,
            "orientation": "vertical",
            "visible": None,
        }
        self._ssao_enabled: bool = False
        self._shading_preset: str = "default"
        self._subdivision_level: int = 0
        self._vector_actor: Optional[vtkActor] = None
        self._tensor_actors: list[vtkActor] = []
        self._streamline_actor: Optional[vtkActor] = None
        self.sync()

    # -- updates --------------------------------------------------------------
    def isolate_selection(self, enabled=True):
        """Freeze the active working set in this pane until explicitly restored."""
        doc = self.session.document()
        cells = ()
        if enabled:
            if doc is None or not self.shows(doc):
                raise ValueError("Show the active mesh in this view first")
            cells = tuple(self.session.working_selection())
            if not cells:
                raise ValueError("Select cells first")
            if cells[-1] >= sum(len(block) for block in doc.mesh.cells):
                raise ValueError("Select cells on the current mesh first")
        self._set_isolation(doc if enabled else None, cells)
        try:
            self.sync()
        except Exception:
            self._set_isolation(None, ())
            self.sync()
            raise

    def _set_isolation(self, doc, cells):
        self._isolated_doc = doc
        self._isolated_mesh = doc.mesh if doc else None
        self.isolated_cells = cells
        self.clear_cell_highlight()
        self.set_hover_cell(None, None)
        self.mark_found(None)

    def sync(self) -> None:
        """Bring every actor in line with the session; returns nothing."""
        active = self.session.document()
        if self.isolated_cells and (
            active is not self._isolated_doc
            or active.mesh is not self._isolated_mesh
            or not self.shows(active)
        ):
            self._set_isolation(None, ())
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
                entry,
                doc,
                rebuild=entry.grid is None
                or entry.kind != doc.view.kind
                or entry.display_key != (self._display_key(doc), self._part_key(doc)),
            )
            self._update_field_filter(entry, doc)
        self._update_scalar_bar()
        self._update_slices()

    def on_event(self, event: str, name: Optional[str]) -> None:
        """Session listener; call it on the rendering thread."""
        if event in ("progress", "result", "probe", "find"):
            return  # nothing drawn changes
        if event == "changed" and name in self._entries:
            if self._isolated_doc and self._isolated_doc.name == name:
                self._set_isolation(None, ())
            self._entries[name].grid = None
        first = not self._entries
        self.sync()
        if first and self._entries:
            self.reset_camera()

    def shows(self, doc: Document) -> bool:
        """Whether ``doc`` is drawn: visible, and the pane's document if set."""
        return (
            doc.view.visible
            and self.document_filter in (None, doc.name)
            and (self._isolated_doc is None or doc is self._isolated_doc)
        )

    def set_document_filter(self, name: Optional[str]) -> None:
        """Draw only document ``name`` (``None`` draws every visible one)."""
        self.document_filter = name
        self.sync()

    def set_background(self, rgb) -> None:
        """Draw on plain ``rgb``, with the colour bar's text in a colour that
        reads on it."""
        self.renderer.GradientBackgroundOff()
        self.renderer.SetBackground(*rgb[:3])
        ink = text_color_for(rgb)
        for text in (
            self.scalar_bar.GetTitleTextProperty(),
            self.scalar_bar.GetLabelTextProperty(),
            self.scalar_bar.GetAnnotationTextProperty(),
        ):
            text.SetColor(*ink)

    def _view_geometry(self):
        bar = self.scalar_bar
        return self.renderer.GetSize(), (
            bar.GetOrientation() if bar.GetVisibility() else None
        )

    def _prepare_view(self, *_args):
        # Dock changes can shrink the space beside the legend. Follow a full
        # fit only until the user moves the camera or recalls a saved view.
        window = self.renderer.GetRenderWindow()
        if window is not None and tuple(window.GetTileScale()) != (1, 1):
            return
        if (
            self._fitted_camera is not None
            and self._fit_geometry != self._view_geometry()
        ):
            if self.camera_state() == self._fitted_camera:
                self.fit_camera()
                return
            self._fitted_camera = None
        self._layout_scalar_bar()

    def _layout_scalar_bar(self) -> None:
        """Keep the colour bar in a strip of fixed pixel size at the edge of the
        view and centre the scene in the rest (camera window centre), so the
        bar never covers the model however narrow the view is."""
        width, height = self.renderer.GetSize()
        if width <= 0 or height <= 0:
            return
        bar = self.scalar_bar
        shift = (0.0, 0.0)
        reserve = 0.0
        if bar.GetVisibility():
            if bar.GetOrientation() == 1:  # vertical, at the right
                reserve = min(0.45, (_BAR_WIDTH + _BAR_MARGIN) / width)
                bar.SetMaximumWidthInPixels(_BAR_WIDTH)
                bar.SetMaximumHeightInPixels(100000)
                bar.SetPosition(1.0 - reserve, 0.1)
                bar.SetPosition2(_BAR_WIDTH / width, 0.8)
                shift = (reserve, 0.0)
            else:  # horizontal, at the bottom
                reserve = min(0.45, (_BAR_HEIGHT + _BAR_MARGIN) / height)
                bar.SetMaximumWidthInPixels(100000)
                bar.SetMaximumHeightInPixels(_BAR_HEIGHT)
                bar.SetPosition(0.18, _BAR_MARGIN / 2 / height)
                bar.SetPosition2(0.72, _BAR_HEIGHT / height)
                shift = (0.0, -reserve)
        self.bar_reserve = reserve
        camera = self.renderer.GetActiveCamera()
        current = camera.GetWindowCenter()
        if abs(current[0] - shift[0]) > 1e-6 or abs(current[1] - shift[1]) > 1e-6:
            camera.SetWindowCenter(*shift)

    def fit_camera(self, *bounds) -> None:
        """``ResetCamera`` (to ``bounds``, or everything visible), keeping the
        view direction, then step back just enough that the scene fits beside
        the colour bar."""
        self.renderer.ResetCamera(*bounds)
        self._layout_scalar_bar()
        self._fit_beside_bar()
        self._fitted_camera = None if bounds else self.camera_state()
        self._fit_geometry = self._view_geometry()

    def _fit_beside_bar(self):
        reserve = self.bar_reserve
        width, height = self.renderer.GetSize()
        if reserve <= 0.0 or width <= 0 or height <= 0:
            return
        # The fitted scene spans the whole height, or the whole width of a
        # view narrower than tall; it must now fit the part the bar leaves.
        if self.scalar_bar.GetOrientation() == 1:
            span = min(1.0, height / width)
        else:
            span = min(1.0, width / height)
        factor = span / (1.0 - reserve)
        if factor <= 1.0:
            return
        camera = self.renderer.GetActiveCamera()
        if camera.GetParallelProjection():
            camera.SetParallelScale(camera.GetParallelScale() * factor)
        else:
            camera.Dolly(1.0 / factor)
        self.renderer.ResetCameraClippingRange()

    def reset_camera(self) -> None:
        """Fit everything in view from the home direction: the front, right and
        above with Z up, or from the top for a model flat in the XY plane."""
        direction, up = VIEWS["top"] if self.is_flat() else HOME
        self.look_from(direction, up)

    def is_flat(self) -> bool:
        """Whether everything drawn is a sheet in the XY plane."""
        bounds = self.renderer.ComputeVisiblePropBounds()
        return bounds[0] <= bounds[1] and is_flat(bounds)

    def look_from(self, direction, up) -> None:
        """Fit everything in view, seen from ``direction`` with ``up`` upwards."""
        camera = self.renderer.GetActiveCamera()
        camera.SetFocalPoint(0.0, 0.0, 0.0)
        camera.SetPosition(*(float(x) for x in direction))
        camera.SetViewUp(*(float(x) for x in up))
        camera.OrthogonalizeViewUp()
        self.fit_camera()

    def _display_key(self, doc: Document):
        """What the drawn grid depends on besides the mesh's kind: the mesh,
        the deformation, and a derived component array."""
        view = doc.view
        warp = (view.warp_field, view.warp_scale) if view.warp_field else None
        derived = (
            (view.color_by, view.component)
            if view.color_by and view.component not in (None, "magnitude")
            else None
        )
        return (
            id(doc.mesh),
            self.shared_conversions.get(doc.name),
            warp,
            derived,
            view.shrink,
            self.isolated_cells if doc is self._isolated_doc else (),
        )

    def _part_key(self, doc: Document):
        if not rd.is_part(doc.view.color_by):
            return None
        sections = (
            tuple(self.session._sections())
            if doc.view.color_by == "part:material"
            else ()
        )
        return (doc.view.color_by, sections)

    def _update(self, entry: _Entry, doc: Document, rebuild: bool) -> None:
        if rebuild:
            part = None
            if rd.is_part(doc.view.color_by):
                part = self.session.part_values(
                    doc.view.color_by.split(":", 1)[1], doc.name
                )
            entry.part_names = part[1] if part else []
            conversion = self.shared_conversions.get(doc.name)
            shown_mesh, entry.derived = rd.display_mesh(
                doc.mesh, doc.view, part, conversion=conversion
            )
            if doc is self._isolated_doc:
                from .vtk_adapter import isolated_mesh

                shown_mesh = isolated_mesh(shown_mesh, self.isolated_cells)
            entry.grid = mesh_to_vtk(shown_mesh, kind=doc.view.kind)
            entry.kind = doc.view.kind
            entry.mesh = doc.mesh
            entry.shrink = doc.view.shrink
            entry.display_key = (self._display_key(doc), self._part_key(doc))
            self._bind_entry_grid(entry)
            entry.edges_mesh = (
                None if doc is self._isolated_doc else cad.edge_overlay(shown_mesh)
            )
            entry.edges_grid = (
                None if entry.edges_mesh is None else mesh_to_vtk(entry.edges_mesh)
            )
            if entry.edges_grid is not None:
                entry.edges_actor.GetMapper().SetInputData(entry.edges_grid)
        view = doc.view
        prop = entry.actor.GetProperty()
        prop.SetEdgeVisibility(view.show_edges)
        prop.SetEdgeColor(*(view.edge_color or EDGE_COLOR))
        prop.SetColor(*(view.color or (0.28, 0.61, 0.95)))
        prop.SetOpacity(view.opacity)
        prop.SetPointSize(4)
        self._apply_shading_to_property(prop)
        if view.representation == "wireframe":
            prop.SetRepresentationToWireframe()
        elif view.representation == "points":
            prop.SetRepresentationToPoints()
        else:
            prop.SetRepresentationToSurface()
        prop.SetLineWidth(2.0)
        shown = self.shows(doc)
        entry.actor.SetVisibility(shown)
        entry.edges_actor.GetProperty().SetColor(*(view.edge_color or EDGE_COLOR))
        entry.edges_actor.SetVisibility(shown and entry.edges_grid is not None)
        self._update_highlight(entry, doc)
        self._update_ghost(entry, doc, shown and not self.isolated_cells)
        self._update_extrema(entry, doc, shown and not self.isolated_cells)
        self._update_labels(entry, doc, shown)
        self._update_check(entry, doc, shown)
        mapper = entry.mapper
        if rd.is_part(view.color_by) and entry.derived:
            self._color_parts(entry)
            return
        if view.color_by:
            where, field = view.color_by.split(":", 1)
            if entry.derived:
                field = entry.derived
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
        cfg = self._scalar_bar_cfg
        rng_raw = (
            array.GetRange(-1)
            if array.GetNumberOfComponents() > 1
            else array.GetRange(0)
        )
        shared = self.shared_ranges.get((view.color_by, view.component))
        rng = view.range or shared or rng_raw
        use_log = bool(cfg["log_scale"]) and rng[0] > 0.0 and rng[1] > 0.0
        lut = lookup_table(
            view.cmap,
            n_bands=int(cfg["n_bands"]),
            log_scale=use_log,
            below_color=cfg["below_color"],
            above_color=cfg["above_color"],
        )
        if array.GetNumberOfComponents() > 1:
            lut.SetVectorModeToMagnitude()
        mapper.SetLookupTable(lut)
        mapper.SetScalarRange(rng)
        mapper.ScalarVisibilityOn()

    def filtered_cell_count(self, name):
        """Number of output cells in the visible filter preview."""
        entry = self._entries.get(name)
        if entry is None or not entry.filtered.GetVisibility():
            return 0
        return entry.filtered.GetMapper().GetInput().GetNumberOfCells()

    def _update_field_filter(self, entry, doc):
        """Draw a separate, non-pickable result over the faint original mesh."""
        view = doc.view
        spec = view.field_filter
        actor = entry.filtered
        actor.VisibilityOff()
        if not spec or not self.shows(doc) or not entry.mapper.GetScalarVisibility():
            if entry.filter_key is not None:
                entry.filter_key = None
                actor.GetMapper().RemoveAllInputs()
            return
        mode, *values = spec
        point = view.color_by.startswith("point:")
        mapper = actor.GetMapper()
        key = (entry.grid, spec, view.color_by, view.component)
        if key != entry.filter_key:
            from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
            from vtkmodules.vtkFiltersCore import vtkContourFilter, vtkThreshold

            # Work on the displayed grid so a deformed shape, a surface view
            # and computed tensor components use the same coordinates and IDs.
            grid = entry.grid.NewInstance()
            grid.ShallowCopy(entry.grid)
            data = grid.GetPointData() if point else grid.GetCellData()
            array = data.GetArray(entry.mapper.GetArrayName())
            if array is None:
                return
            raw = vtk_to_numpy(array)
            scalars = rd.component_values(raw, None)
            if mode == "iso" and not np.isfinite(scalars).all():
                return
            field = numpy_to_vtk(np.ascontiguousarray(scalars), deep=True)
            field.SetName("__desktop_filter")
            data.SetScalars(field)
            if mode == "iso":
                algorithm = vtkContourFilter()
                for i, level in enumerate(values):
                    algorithm.SetValue(i, level)
            else:
                algorithm = vtkThreshold()
                algorithm.SetLowerThreshold(values[0])
                algorithm.SetUpperThreshold(values[1])
                algorithm.SetThresholdFunction(vtkThreshold.THRESHOLD_BETWEEN)
                algorithm.SetAllScalars(mode == "all")
            algorithm.SetInputData(grid)
            algorithm.SetInputArrayToProcess(
                0, 0, 0, 0 if point else 1, field.GetName()
            )
            algorithm.Update()
            mapper.SetInputData(algorithm.GetOutput())
            entry.filter_key = key
        mapper.SetLookupTable(entry.mapper.GetLookupTable())
        mapper.SetScalarRange(entry.mapper.GetScalarRange())
        mapper.SetScalarMode(entry.mapper.GetScalarMode())
        mapper.SelectColorArray("__desktop_filter")
        actor.GetProperty().SetLineWidth(3)
        actor.GetProperty().SetEdgeVisibility(mode != "iso" and view.show_edges)
        actor.GetProperty().SetEdgeColor(*(view.edge_color or EDGE_COLOR))
        actor.SetVisibility(mapper.GetInput().GetNumberOfCells() > 0)
        entry.actor.GetProperty().SetOpacity(min(view.opacity, 0.08))
        entry.actor.GetProperty().EdgeVisibilityOff()
        entry.edges_actor.VisibilityOff()

    def _update_ghost(self, entry: _Entry, doc: Document, shown: bool) -> None:
        """The undeformed outline: boundary and feature edges of the mesh as
        read, under its deformed shape."""
        view = doc.view
        wanted = shown and bool(view.warp_field) and view.show_undeformed
        if wanted and entry.ghost_key != id(doc.mesh):
            surface = vtkDataSetSurfaceFilter()
            surface.SetInputData(mesh_to_vtk(doc.mesh, kind="surface"))
            edges = vtkFeatureEdges()
            edges.SetInputConnection(surface.GetOutputPort())
            edges.BoundaryEdgesOn()
            edges.FeatureEdgesOn()
            edges.SetFeatureAngle(30.0)
            edges.NonManifoldEdgesOn()
            edges.ManifoldEdgesOff()
            edges.ColoringOff()
            edges.Update()
            entry.ghost.GetMapper().SetInputData(edges.GetOutput())
            entry.ghost_key = id(doc.mesh)
        entry.ghost.SetVisibility(wanted)

    def _color_parts(self, entry: _Entry) -> None:
        """Colour cells by part: an indexed lookup table whose annotations
        turn the colour bar into a legend."""
        mapper = entry.mapper
        names = entry.part_names
        lut = vtkLookupTable()
        lut.SetNumberOfTableValues(max(1, len(names)))
        for i, colour in enumerate(rd.part_colors(names)):
            lut.SetTableValue(i, *colour, 1.0)
            lut.SetAnnotation(vtkVariant(i), names[i])
        lut.IndexedLookupOn()
        mapper.SetScalarModeToUseCellFieldData()
        mapper.SelectColorArray(rd.PART_ARRAY)
        mapper.SetLookupTable(lut)
        mapper.SetScalarRange(0, max(1, len(names) - 1))
        mapper.ScalarVisibilityOn()

    def _update_labels(self, entry: _Entry, doc: Document, shown: bool) -> None:
        """Node or cell ID labels on the visible surface. Past
        :data:`results_display.LABEL_LIMIT` entities only the highlighted
        cells (and their nodes) are labelled."""
        view = doc.view
        wanted = shown and view.labels is not None and entry.grid is not None
        highlighted = self._highlighted.get(doc.name)
        key = (entry.display_key, view.labels, highlighted) if wanted else None
        if wanted and key != entry.labels_key:
            entry.labels_key = key
            entity = "node" if view.labels == "nodes" else "cell"
            count = (
                len(doc.mesh.points)
                if entity == "node"
                else sum(len(b) for b in doc.mesh.cells)
            )
            subset = None
            entry.labels_note = ""
            if count > rd.LABEL_LIMIT:
                if highlighted is None:
                    entry.labels_note = (
                        f"{count:,} {view.labels}: too many to label; highlight "
                        "cells (a selection set) to label them"
                    )
                    subset = np.zeros(0, dtype=np.int64)
                else:
                    subset = np.asarray(highlighted, dtype=np.int64)
            if doc is self._isolated_doc:
                subset = (
                    np.asarray(self.isolated_cells)
                    if subset is None
                    else np.intersect1d(subset, self.isolated_cells)
                )
            poly = self._label_anchors(entry, doc, entity, subset)
            entry.labels_count = poly.GetNumberOfPoints()
            visible = vtkSelectVisiblePoints()
            visible.SetInputData(poly)
            visible.SetRenderer(self.renderer)
            visible.SetTolerance(1e-3)
            entry.labels_mapper.SetInputConnection(visible.GetOutputPort())
        entry.labels.SetVisibility(wanted and entry.labels_count > 0)

    def _label_anchors(self, entry, doc, entity: str, cells=None) -> vtkPolyData:
        """Where ID labels go: nodes at their (drawn) position; cells at the
        centre of each face of theirs on the drawn surface. ``cells``: only
        these cells (and, for nodes, their nodes)."""
        from vtkmodules.util.numpy_support import vtk_to_numpy
        from vtkmodules.vtkFiltersCore import vtkCellCenters

        from .vtk_adapter import PARENT_CELL

        ids = rd.entity_ids(doc.mesh, entity)
        if entity == "node":
            points = (
                rd.warped_points(doc.mesh, doc.view.warp_field, doc.view.warp_scale)
                if doc.view.warp_field
                else np.asarray(doc.mesh.points, dtype=float)
            )
            if points.shape[1] < 3:
                points = np.hstack(
                    [points, np.zeros((len(points), 3 - points.shape[1]))]
                )
            index = np.arange(len(points))
            if cells is not None:
                index = (
                    np.unique(
                        np.concatenate([rd.cell_nodes(doc.mesh, c) for c in cells])
                    )
                    if len(cells)
                    else np.zeros(0, dtype=np.int64)
                )
            return _points_poly(points[index], ids[index])
        surface = vtkDataSetSurfaceFilter()
        surface.SetInputData(entry.grid)
        surface.PassThroughCellIdsOn()
        centers = vtkCellCenters()
        centers.SetInputConnection(surface.GetOutputPort())
        centers.Update()
        out = centers.GetOutput()
        if out.GetNumberOfPoints() == 0:
            return _points_poly(np.zeros((0, 3)), np.zeros(0))
        coords = vtk_to_numpy(out.GetPoints().GetData())
        data = out.GetPointData()
        parent = data.GetArray(PARENT_CELL)
        if parent is None:
            parent = data.GetArray(surface.GetOriginalCellIdsName())
        owner = vtk_to_numpy(parent).astype(np.int64)
        keep = np.ones(len(owner), dtype=bool)
        if cells is not None:
            keep = np.isin(owner, np.asarray(cells, dtype=np.int64))
        return _points_poly(coords[keep], ids[owner[keep]])

    def _update_check(self, entry: _Entry, doc: Document, shown: bool) -> None:
        """Free or non-manifold edges of the drawn surface, in red."""
        mode = doc.view.mesh_check
        wanted = shown and mode is not None and entry.grid is not None
        key = (entry.display_key, mode) if wanted else None
        if wanted and key != entry.check_key:
            entry.check_key = key
            surface = vtkDataSetSurfaceFilter()
            surface.SetInputData(entry.grid)
            edges = vtkFeatureEdges()
            edges.SetInputConnection(surface.GetOutputPort())
            edges.FeatureEdgesOff()
            edges.ManifoldEdgesOff()
            edges.SetBoundaryEdges(mode == "free_edges")
            edges.SetNonManifoldEdges(mode == "non_manifold")
            edges.ColoringOff()
            edges.Update()
            entry.check_count = edges.GetOutput().GetNumberOfCells()
            entry.check.GetMapper().SetInputData(edges.GetOutput())
        if not wanted:
            entry.check_count = 0
        entry.check.SetVisibility(wanted and entry.check_count > 0)

    def _update_extrema(self, entry: _Entry, doc: Document, shown: bool) -> None:
        """Markers and labels where the coloured value is smallest and largest."""
        view = doc.view
        wanted = (
            shown
            and view.show_extrema
            and bool(view.color_by)
            and not rd.is_part(view.color_by)
        )
        key = (entry.display_key, view.color_by, view.component) if wanted else None
        if wanted and key != entry.extrema_key:
            try:
                entry.extrema_info = self.session.extrema(
                    doc.name, conversion=self.shared_conversions.get(doc.name)
                )
            except (KeyError, ValueError):
                entry.extrema_info = None
            entry.extrema_key = key
            for kind, pair in entry.extrema.items():
                info = (entry.extrema_info or {}).get(kind)
                if info is not None:
                    _place_marker(pair, info["location"], rd.extremum_label(kind, info))
        visible = wanted and entry.extrema_info is not None
        for marker, label in entry.extrema.values():
            marker.SetVisibility(visible)
            label.SetVisibility(visible)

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
            if len(cells) == 0 or not self.shows(doc):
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

    def pick(self, x: float, y: float, kind=None):
        """The CAD entity under display position ``(x, y)`` (pixels from the
        bottom left), as ``(document, "face"|"edge", index)``, or ``None``."""
        picker = vtkCellPicker()
        if kind is not None:
            # For an editable solid the edge overlay and the face triangulation
            # coincide. Restrict picking to the requested geometry.
            picker.PickFromListOn()
            for entry in self._entries.values():
                if kind == "edge" and entry.edges_mesh is not None:
                    picker.AddPickList(entry.edges_actor)
                else:
                    picker.AddPickList(entry.actor)
        picker.SetTolerance(0.005)
        if not picker.Pick(x, y, 0.0, self.renderer):
            return None
        actor, cell = picker.GetActor(), picker.GetCellId()
        #: World position of the last successful pick.
        self.last_pick_position = picker.GetPickPosition()
        for name, entry in self._entries.items():
            if actor is entry.actor and entry.mesh is not None:
                if self.isolated_cells and self._isolated_doc.name == name:
                    from .vtk_adapter import PARENT_CELL

                    cell = int(
                        entry.grid.GetCellData().GetArray(PARENT_CELL).GetTuple1(cell)
                    )
                elif entry.grid.GetNumberOfCells() != sum(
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

    def show_probe(self, start=None, end=None, sample=None, sample_label="Sample"):
        """Draw a world-anchored overlay, even through the interior of a solid."""
        self._probe_path.SetVisibility(end is not None)
        if end is not None:
            points = vtkPoints()
            points.InsertNextPoint(*start)
            points.InsertNextPoint(*end)
            lines = vtkCellArray()
            lines.InsertNextCell(2, (0, 1))
            poly = vtkPolyData()
            poly.SetPoints(points)
            poly.SetLines(lines)
            self._probe_path.GetMapper().SetInputData(poly)
        for pair, location, label in zip(
            self._probe_marks, (start, end, sample), ("A", "B", sample_label)
        ):
            if location is not None:
                _place_marker(pair, location, label)
            for actor in pair:
                actor.SetVisibility(location is not None)

    def query(self, x: float, y: float):
        """Describe the cell under display position ``(x, y)`` and its point
        nearest the hit (:class:`~.readout.EntityReadout`), or ``None``; the
        cell is outlined (:meth:`set_hover_cell`) until the next query.

        Works for any mesh, not only CAD models: a boundary drawn for a volume
        mesh reports the volume cell it came from.
        """
        from .readout import describe
        from .vtk_adapter import PARENT_CELL

        hits = self.pick_elements(x, y)
        self.set_hover_cell(*(hits[0] if hits else (None, None)))
        if not hits:
            return None
        name, cell = hits[0]
        entry = self._entries[name]
        doc = self.session.documents[name]
        n_cells = sum(len(b) for b in doc.mesh.cells)
        if doc is self._isolated_doc or entry.grid.GetNumberOfCells() != n_cells:
            parent = entry.grid.GetCellData().GetArray(PARENT_CELL)
            if parent is None:
                return None
            cell = int(parent.GetTuple1(cell))
        return describe(doc.mesh, name, cell, self.last_pick_position)

    def _update_scalar_bar(self) -> None:
        doc = self.session.document()
        if self.document_filter is not None:
            # A split-view pane labels the colours of the document it shows.
            doc = self.session.documents.get(self.document_filter)
        entry = self._entries.get(doc.name) if doc is not None else None
        cfg = self._scalar_bar_cfg
        if (
            entry is None
            or not doc.view.visible
            or not doc.view.color_by
            or not entry.mapper.GetScalarVisibility()
            or cfg["visible"] is False
        ):
            self.scalar_bar.VisibilityOff()
            return
        self.scalar_bar.SetLookupTable(entry.mapper.GetLookupTable())
        if rd.is_part(doc.view.color_by):
            default_title = rd.part_label(doc.view.color_by.split(":", 1)[1])
        else:
            default_title = rd.display_array_name(doc.view.color_by, doc.view.component)
        base_title = cfg["title"] if cfg["title"] is not None else default_title
        unit = (cfg["unit"] or "").strip()
        if not rd.is_part(doc.view.color_by):
            from .field_units import specification

            conversion = self.shared_conversions.get(doc.name)
            if conversion:
                unit = conversion[2]["unit"]
            elif not unit:
                unit = specification(doc, doc.view.color_by)["unit"]
        title = f"{base_title} [{unit}]" if unit else base_title
        if cfg["orientation"] != "horizontal" and len(title) > 15 and "_" in title:
            title = title.replace("_", "\n")
        self.scalar_bar.SetTitle(title)
        self.scalar_bar.SetNumberOfLabels(max(2, int(cfg["n_labels"])))
        self.scalar_bar.SetLabelFormat(str(cfg["label_format"]))
        if cfg["orientation"] == "horizontal":
            self.scalar_bar.SetOrientationToHorizontal()
            self.scalar_bar.SetTextPositionToPrecedeScalarBar()
        else:
            self.scalar_bar.SetOrientationToVertical()
            self.scalar_bar.SetTextPositionToSucceedScalarBar()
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
        self._fitted_camera = None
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
        self.fit_camera()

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
            self.fit_camera(bounds)
            return True
        if entry.actor.GetVisibility():
            self.fit_camera(entry.actor.GetBounds())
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

    def show_cell_vectors(self, name=None, document=None, limit=2000) -> int:
        """Draw the cell data ``name`` (one 3-vector per cell) as arrows at
        the cell centroids; ``name=None`` removes them. Returns the number of
        arrows drawn (at most ``limit``, evenly spread; zero vectors are
        skipped)."""
        import numpy as np
        from vtkmodules.vtkCommonCore import vtkFloatArray, vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkPolyData
        from vtkmodules.vtkFiltersCore import vtkGlyph3D
        from vtkmodules.vtkFiltersSources import vtkArrowSource

        for actor in self._vector_actors:
            self.renderer.RemoveActor(actor)
        self._vector_actors.clear()
        if name is None:
            return 0
        doc = self.session.document(document)
        if doc is None or name not in doc.mesh.cell_data:
            raise ValueError(f"no cell data {name!r}")
        pts = np.asarray(doc.mesh.points, float)
        centres, vecs = [], []
        for block, values in zip(doc.mesh.cells, doc.mesh.cell_data[name]):
            v = np.asarray(values, float)
            if v.ndim != 2 or v.shape[1] != 3:
                raise ValueError(f"{name!r} is not a vector field")
            data = np.asarray(block.data)
            keep = np.linalg.norm(v, axis=1) > 0
            centres.append(pts[data[keep]].mean(axis=1))
            vecs.append(v[keep] / np.linalg.norm(v[keep], axis=1)[:, None])
        centres = np.vstack(centres) if centres else np.zeros((0, 3))
        vecs = np.vstack(vecs) if vecs else np.zeros((0, 3))
        if len(centres) > limit:
            pick = np.linspace(0, len(centres) - 1, limit).astype(int)
            centres, vecs = centres[pick], vecs[pick]
        if not len(centres):
            return 0
        diag = float(np.linalg.norm(pts.max(0) - pts.min(0))) or 1.0
        vtk_pts, vtk_vecs = vtkPoints(), vtkFloatArray()
        vtk_vecs.SetNumberOfComponents(3)
        for c, v in zip(centres, vecs):
            vtk_pts.InsertNextPoint(*map(float, c))
            vtk_vecs.InsertNextTuple3(*map(float, v))
        poly = vtkPolyData()
        poly.SetPoints(vtk_pts)
        poly.GetPointData().SetVectors(vtk_vecs)
        glyph = vtkGlyph3D()
        arrow = vtkArrowSource()
        glyph.SetSourceConnection(arrow.GetOutputPort())
        glyph.SetInputData(poly)
        glyph.SetVectorModeToUseVector()
        glyph.SetScaleFactor(diag * 0.04)
        glyph.Update()
        mapper = vtkPolyDataMapper()
        mapper.SetInputConnection(glyph.GetOutputPort())
        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        actor.GetProperty().SetColor(0.95, 0.75, 0.1)
        self.renderer.AddActor(actor)
        self._vector_actors.append(actor)
        return len(centres)

    def show_tubes(self, points=None, cells=None, radius=0.02, scalar=None):
        """Draw line segments as tubes of ``radius``, coloured by ``scalar``
        (one value per point) with a blue-to-red ramp, without adding a
        document; ``points=None`` clears them. Returns the segment count."""
        import numpy as np
        from vtkmodules.util.numpy_support import numpy_to_vtk
        from vtkmodules.vtkFiltersCore import vtkTubeFilter

        for actor in self._tube_actors:
            self.renderer.RemoveActor(actor)
        self._tube_actors.clear()
        if points is None:
            return 0
        pts = np.asarray(points, float)
        segs = np.asarray(cells, int).reshape(-1, 2)
        if pts.ndim != 2 or pts.shape[1] != 3:
            raise ValueError("tube points must be 3-D")
        if not radius > 0:
            raise ValueError("the tube radius must be positive")
        if len(segs) and (segs.min() < 0 or segs.max() >= len(pts)):
            raise ValueError("a tube segment refers to a missing point")
        vtk_pts, lines = vtkPoints(), vtkCellArray()
        for q in pts:
            vtk_pts.InsertNextPoint(*map(float, q))
        for a, c in segs:
            lines.InsertNextCell(2)
            lines.InsertCellPoint(int(a))
            lines.InsertCellPoint(int(c))
        poly = vtkPolyData()
        poly.SetPoints(vtk_pts)
        poly.SetLines(lines)
        lo = hi = 0.0
        if scalar is not None:
            values = np.asarray(scalar, float)
            if values.shape != (len(pts),):
                raise ValueError("give one scalar per tube point")
            poly.GetPointData().SetScalars(numpy_to_vtk(values, deep=True))
            lo, hi = float(values.min()), float(values.max())
        tube = vtkTubeFilter()
        tube.SetInputData(poly)
        tube.SetRadius(float(radius))
        tube.SetNumberOfSides(8)
        tube.Update()
        mapper = vtkPolyDataMapper()
        mapper.SetInputConnection(tube.GetOutputPort())
        if scalar is not None:
            table = vtkLookupTable()
            table.SetHueRange(0.667, 0.0)
            table.SetRange(lo, hi if hi > lo else lo + 1.0)
            table.Build()
            mapper.SetLookupTable(table)
            mapper.SetScalarRange(lo, hi if hi > lo else lo + 1.0)
            mapper.ScalarVisibilityOn()
        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        self.renderer.AddActor(actor)
        self._tube_actors.append(actor)
        return len(segs)

    def show_result_layers(self, items=()) -> list:
        """Draw the derived layers of :meth:`Session.layer_meshes`, each with
        its own lookup table and legend; an empty list removes them.  Returns
        the legend titles drawn."""
        from vtkmodules.util.numpy_support import numpy_to_vtk
        from vtkmodules.vtkRenderingCore import vtkDataSetMapper

        for actor in getattr(self, "_layer_actors", ()):
            self.renderer.RemoveActor(actor)
        for bar in getattr(self, "_layer_bars", ()):
            self.renderer.RemoveViewProp(bar)
        self._layer_actors, self._layer_bars, titles = [], [], []
        for layer, mesh in items:
            grid = mesh_to_vtk(mesh, "volume")
            assoc, _, name = layer.color_field.partition(":")
            _, values = rd.field_values(mesh, layer.color_field, None)
            values = np.asarray(values, float)
            data = grid.GetPointData() if assoc == "point" else grid.GetCellData()
            array = numpy_to_vtk(np.ascontiguousarray(values), deep=True)
            array.SetName(name)
            data.AddArray(array)
            data.SetActiveScalars(name)
            lo, hi = layer.color_range or (
                float(np.nanmin(values)),
                float(np.nanmax(values)),
            )
            hi = hi if hi > lo else lo + 1.0
            table = lookup_table(layer.cmap)
            table.SetRange(lo, hi)
            mapper = vtkDataSetMapper()
            mapper.SetInputData(grid)
            mapper.SetLookupTable(table)
            mapper.SetScalarRange(lo, hi)
            mapper.SetScalarMode(1 if assoc == "point" else 2)
            mapper.ScalarVisibilityOn()
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.GetProperty().SetOpacity(layer.opacity)
            actor.GetProperty().SetLineWidth(2)
            self.renderer.AddActor(actor)
            self._layer_actors.append(actor)
            bar = vtkScalarBarActor()
            bar.SetLookupTable(table)
            bar.SetTitle(f"{layer.name}: {name}")
            bar.SetNumberOfLabels(3)
            bar.SetWidth(0.09)
            bar.SetHeight(0.28)
            k = len(self._layer_bars)
            bar.SetPosition(0.88 - 0.11 * (k // 3), 0.05 + 0.32 * (k % 3))
            self.renderer.AddViewProp(bar)
            self._layer_bars.append(bar)
            titles.append(bar.GetTitle())
        return titles

    def show_overlay_lines(
        self, points=None, cells=None, color=(0.1, 0.8, 0.9), *, handles=False
    ):
        """Draw line segments over the model (a sketch preview) without
        adding a document; ``points=None`` clears them. ``cells`` holds
        pairs of point indices. With ``handles``, mark the vertices and expose
        the displayed points for hit testing. Returns the number of segments drawn."""
        import numpy as np
        from vtkmodules.vtkCommonCore import vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData

        self.overlay_handles = None
        if points is None:
            self._replace_overlay(None)
            return 0
        pts = np.asarray(points, float)
        segs = np.asarray(cells, int).reshape(-1, 2)
        if pts.ndim != 2 or pts.shape[1] != 3:
            raise ValueError("overlay points must be 3-D")
        if len(segs) and (segs.min() < 0 or segs.max() >= len(pts)):
            raise ValueError("overlay segment refers to a missing point")
        vtk_pts, lines = vtkPoints(), vtkCellArray()
        for q in pts:
            vtk_pts.InsertNextPoint(*map(float, q))
        for a, c in segs:
            lines.InsertNextCell(2)
            lines.InsertCellPoint(int(a))
            lines.InsertCellPoint(int(c))
        poly = vtkPolyData()
        poly.SetPoints(vtk_pts)
        poly.SetLines(lines)
        mapper = vtkPolyDataMapper()
        mapper.SetInputData(poly)
        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        actor.GetProperty().SetColor(*color)
        if handles:
            vertices = vtkCellArray()
            for i in range(len(pts)):
                vertices.InsertNextCell(1)
                vertices.InsertCellPoint(i)
            poly.SetVerts(vertices)
            actor.GetProperty().SetPointSize(9)
            self.overlay_handles = points
        actor.GetProperty().SetLineWidth(3)
        self._replace_overlay(actor)
        return len(segs)

    def _replace_overlay(self, actor):
        """Schedule one redraw after replacing or clearing a preview."""
        for old in self._overlay_actors:
            self.renderer.RemoveActor(old)
        self._overlay_actors.clear()
        if actor is not None:
            self.renderer.AddActor(actor)
            self._overlay_actors.append(actor)
        if self.overlay_changed is not None:
            self.overlay_changed()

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
        mode: str = "clip",
        document: Optional[str] = None,
    ) -> dict:
        """Apply a non-mutating display clip plane to the scene or one document.

        ``mode="clip"`` cuts the model away on one side (``crinkle`` keeps
        whole cells); ``mode="slice"`` draws the section through the volume,
        coloured by the current field and component, with the model faint
        behind it."""
        if mode not in ("clip", "slice"):
            raise ValueError("mode must be 'clip' or 'slice'")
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
        for entry in self._entries.values():
            entry.slice.VisibilityOff()
        for entry in targets:
            if entry.grid is None:
                continue
            entry.mapper.RemoveAllClippingPlanes()
            entry.filtered.GetMapper().RemoveAllClippingPlanes()
            if mode == "slice":
                self._bind_entry_grid(entry)
            elif crinkle:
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
                entry.filtered.GetMapper().AddClippingPlane(plane)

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
            "mode": mode,
            "document": document,
        }
        self._plane = plane
        if mode == "slice":
            self._update_slices()
        return dict(self._clip_state)

    def _update_slices(self) -> None:
        """Cut each target's display grid with the slice plane and colour the
        cut like the document; the model itself is drawn faint."""
        from vtkmodules.vtkFiltersCore import vtkCutter

        state = self._clip_state
        if state is None or state.get("mode") != "slice":
            return
        document = state["document"]
        for name, entry in self._entries.items():
            doc = self.session.documents.get(name)
            target = document in (None, name)
            if not target or entry.grid is None or doc is None or not self.shows(doc):
                entry.slice.VisibilityOff()
                continue
            cutter = vtkCutter()
            cutter.SetCutFunction(self._plane)
            cutter.SetInputData(entry.grid)
            cutter.Update()
            cut = cutter.GetOutput()
            entry.slice_cells = cut.GetNumberOfCells()
            source, mapper = entry.mapper, entry.slice_mapper
            mapper.SetInputData(cut)
            mapper.SetLookupTable(source.GetLookupTable())
            mapper.SetScalarVisibility(source.GetScalarVisibility())
            mapper.SetScalarMode(source.GetScalarMode())
            mapper.SelectColorArray(source.GetArrayName())
            mapper.SetUseLookupTableScalarRange(source.GetUseLookupTableScalarRange())
            mapper.SetScalarRange(source.GetScalarRange())
            mapper.SetColorMode(source.GetColorMode())
            mapper.SetInterpolateScalarsBeforeMapping(
                source.GetInterpolateScalarsBeforeMapping()
            )
            entry.slice.GetProperty().SetColor(entry.actor.GetProperty().GetColor())
            entry.slice.SetVisibility(entry.slice_cells > 0)
            entry.actor.GetProperty().SetOpacity(0.12)
            entry.edges_actor.VisibilityOff()

    def clear_clip_plane(self, document: Optional[str] = None) -> None:
        """Remove any display clip plane and restore unclipped geometry."""
        targets = (
            [self._entries[document]]
            if document is not None and document in self._entries
            else list(self._entries.values())
        )
        for entry in targets:
            entry.mapper.RemoveAllClippingPlanes()
            entry.filtered.GetMapper().RemoveAllClippingPlanes()
            entry.slice.VisibilityOff()
            if entry.grid is not None:
                self._bind_entry_grid(entry)
        was_slice = (self._clip_state or {}).get("mode") == "slice"
        if self._clip_plane_actor is not None:
            self.renderer.RemoveActor(self._clip_plane_actor)
            self._clip_plane_actor = None
        if self._clip_widget is not None:
            try:
                self._clip_widget.Off()
            except Exception:
                pass
        self._clip_state = None
        if was_slice:
            self.sync()  # the faint model back to its own opacity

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
    def cell_screen_positions(self, document: Optional[str] = None, size=None):
        """Display pixel position of every cell centroid of a document under
        the current camera, as an (n, 2) array (``nan`` behind the eye)."""
        from .selection_ops import project
        from .selections import _cell_centroids

        doc = self.session.document(document)
        if doc is None:
            raise ValueError("No document")
        width, height = size or self.renderer.GetSize()
        if width <= 0 or height <= 0:
            raise ValueError("The view has no size yet")
        cam = self.renderer.GetActiveCamera()
        m = cam.GetCompositeProjectionTransformMatrix(width / height, -1, 1)
        matrix = [[m.GetElement(i, j) for j in range(4)] for i in range(4)]
        positions = project(_cell_centroids(doc.mesh), matrix, width, height)
        if doc is self._isolated_doc:
            hidden = np.ones(len(positions), dtype=bool)
            hidden[list(self.isolated_cells)] = False
            positions[hidden] = np.nan
        return positions

    def point_screen_positions(self, document: Optional[str] = None, size=None):
        """Display pixel position of every node, as an (n, 2) array."""
        from .selection_ops import project

        doc = self.session.document(document)
        if doc is None:
            raise ValueError("No document")
        width, height = size or self.renderer.GetSize()
        if width <= 0 or height <= 0:
            raise ValueError("The view has no size yet")
        cam = self.renderer.GetActiveCamera()
        m = cam.GetCompositeProjectionTransformMatrix(width / height, -1, 1)
        matrix = [[m.GetElement(i, j) for j in range(4)] for i in range(4)]
        return project(doc.mesh.points, matrix, width, height)

    def cell_screen_bounds(self, document: Optional[str] = None, size=None):
        """Screen bounding box ``(x0, y0, x1, y1)`` of every cell, from its
        nodes; ``nan`` rows for cells with a node behind the eye or ragged
        cells."""
        from .selection_ops import project

        doc = self.session.document(document)
        if doc is None:
            raise ValueError("No document")
        width, height = size or self.renderer.GetSize()
        if width <= 0 or height <= 0:
            raise ValueError("The view has no size yet")
        cam = self.renderer.GetActiveCamera()
        m = cam.GetCompositeProjectionTransformMatrix(width / height, -1, 1)
        matrix = [[m.GetElement(i, j) for j in range(4)] for i in range(4)]
        nodes = project(doc.mesh.points, matrix, width, height)
        out = []
        for block in doc.mesh.cells:
            data = np.asarray(block.data)
            if data.ndim != 2:
                out.append(np.full((len(block), 4), np.nan))
                continue
            xy = nodes[data]
            out.append(
                np.column_stack(
                    [
                        xy[..., 0].min(1),
                        xy[..., 1].min(1),
                        xy[..., 0].max(1),
                        xy[..., 1].max(1),
                    ]
                )
            )
        return np.vstack(out) if out else np.empty((0, 4))

    def _occluder(self):
        """A ray locator over the outer faces of every document drawn."""
        from vtkmodules.vtkCommonDataModel import vtkStaticCellLocator
        from vtkmodules.vtkFiltersCore import vtkAppendPolyData

        append = vtkAppendPolyData()
        count = 0
        for name, entry in self._entries.items():
            doc = self.session.documents.get(name)
            if doc is None or entry.grid is None or not self.shows(doc):
                continue
            surface = vtkDataSetSurfaceFilter()
            surface.SetInputData(entry.grid)
            surface.Update()
            append.AddInputData(surface.GetOutput())
            count += 1
        if not count:
            return None
        append.Update()
        locator = vtkStaticCellLocator()
        locator.SetDataSet(append.GetOutput())
        locator.BuildLocator()
        return locator

    def cell_visibility(self, cells, document: Optional[str] = None, any_part=False):
        """The ids of ``cells`` the camera can see: a ray from the eye to the
        cell's centroid (with ``any_part``, or to a point near any of its
        corners) is not blocked by the model."""
        from vtkmodules.vtkCommonCore import reference

        from .selections import _cell_centroids

        doc = self.session.document(document)
        if doc is None:
            raise ValueError("No document")
        locator = self._occluder()
        if locator is None:
            return set()
        centroids = _cell_centroids(doc.mesh)
        points = np.asarray(doc.mesh.points, float)
        if points.shape[1] < 3:
            points = np.pad(points, ((0, 0), (0, 3 - points.shape[1])))
        rows = []
        if any_part:
            for block in doc.mesh.cells:
                rows.extend(np.asarray(block.data))
        cam = self.renderer.GetActiveCamera()
        eye = np.array(cam.GetPosition())
        direction = np.array(cam.GetDirectionOfProjection())
        parallel = bool(cam.GetParallelProjection())
        span = float(np.linalg.norm(np.ptp(points, axis=0))) or 1.0
        t = reference(0.0)
        hit, pcoords = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        sub_id, cell_id = reference(0), reference(0)

        def seen(target):
            start = (
                target - direction * (np.linalg.norm(eye - target) + span)
                if parallel
                else eye
            )
            found = locator.IntersectWithLine(
                start, target, 1e-9 * span, t, hit, pcoords, sub_id, cell_id
            )
            return not found or np.linalg.norm(np.asarray(hit) - target) <= 1e-6 * span

        visible = set()
        for c in cells:
            targets = [centroids[c]]
            if any_part:
                corners = points[np.asarray(rows[c], dtype=np.int64)]
                targets += list(corners + 0.05 * (centroids[c] - corners))
            if any(seen(np.asarray(p, float)) for p in targets):
                visible.add(int(c))
        return visible

    def candidates_at(self, x: float, y: float) -> list:
        """Every cell under display ``(x, y)`` of every document, front to
        back, as :class:`~.selection_ops.PickCandidate` with its document,
        block and original id."""
        from vtkmodules.vtkCommonCore import vtkIdList
        from vtkmodules.vtkCommonDataModel import vtkCellTreeLocator

        from . import results_display as rd
        from .selection_ops import PickCandidate

        def world(z):
            self.renderer.SetDisplayPoint(float(x), float(y), z)
            self.renderer.DisplayToWorld()
            p = np.array(self.renderer.GetWorldPoint())
            return p[:3] / p[3]

        start, end = world(0.0), world(1.0)
        length = float(np.linalg.norm(end - start)) or 1.0
        out = []
        for name, entry in self._entries.items():
            doc = self.session.documents.get(name)
            if doc is None or entry.grid is None or not self.shows(doc):
                continue
            locator = vtkCellTreeLocator()
            locator.SetDataSet(entry.grid)
            locator.BuildLocator()
            points, ids = vtkPoints(), vtkIdList()
            locator.IntersectWithLine(start, end, 1e-9 * length, points, ids)
            n_cells = sum(len(b) for b in doc.mesh.cells)
            key = rd.id_source(doc.mesh, "cell")
            sizes = [len(b) for b in doc.mesh.cells]
            for i in range(ids.GetNumberOfIds()):
                cell = int(ids.GetId(i))
                if entry.grid.GetNumberOfCells() != n_cells:
                    from .vtk_adapter import PARENT_CELL

                    parent = entry.grid.GetCellData().GetArray(PARENT_CELL)
                    if parent is None:
                        continue
                    cell = int(parent.GetTuple1(cell))
                block = int(np.searchsorted(np.cumsum(sizes), cell, side="right"))
                local = cell - sum(sizes[:block])
                original = (
                    int(doc.mesh.cell_data[key][block][local]) if key else cell + 1
                )
                depth = float(np.linalg.norm(np.array(points.GetPoint(i)) - start))
                candidate = PickCandidate(name, block, original, depth / length)
                candidate.cell = cell
                out.append(candidate)
        return sorted(out, key=lambda c: (c.depth, c.document, c.block, c.original_id))

    def highlight_cells(
        self,
        cell_indices,
        *,
        color: tuple[float, float, float] = (1.0, 0.0, 1.0),
        document: Optional[str] = None,
    ) -> int:
        """Highlight arbitrary global cell IDs without mutating the document mesh."""
        doc = self.session.document(document)
        if doc is None or doc.name not in self._entries:
            self._cell_highlight_actor.VisibilityOff()
            return 0
        entry = self._entries[doc.name]
        ids = [int(i) for i in cell_indices if int(i) >= 0]
        self._highlighted = {doc.name: tuple(ids)} if ids else {}
        if entry.grid is None or not ids or not self.shows(doc):
            self._cell_highlight_actor.VisibilityOff()
            return 0
        max_cells = entry.grid.GetNumberOfCells()
        if doc is self._isolated_doc or max_cells != sum(
            len(b) for b in doc.mesh.cells
        ):
            # A boundary drawn for a volume mesh: outline the faces of the
            # wanted volume cells.
            from vtkmodules.util.numpy_support import vtk_to_numpy

            from .vtk_adapter import PARENT_CELL

            parent = entry.grid.GetCellData().GetArray(PARENT_CELL)
            if parent is None:
                self._cell_highlight_actor.VisibilityOff()
                return 0
            mask = np.isin(vtk_to_numpy(parent), np.asarray(ids, dtype=np.int64))
            ids = np.flatnonzero(mask).tolist()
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
        self._highlighted = {}

    def mark_found(self, result: Optional[dict]) -> None:
        """Mark an entity :meth:`Session.find` returned (``None`` clears)."""
        if not result:
            for actor in self._found:
                actor.VisibilityOff()
            return
        text = f"{result['entity']} {result['id']}"
        _place_marker(self._found, result["location"], text)
        for actor in self._found:
            actor.VisibilityOn()

    def focus_point(self, location, fraction: float = 0.15) -> None:
        """Zoom to a box ``fraction`` of the scene's size around ``location``,
        keeping the view direction."""
        bounds = self.renderer.ComputeVisiblePropBounds()
        size = max(bounds[1] - bounds[0], bounds[3] - bounds[2], bounds[5] - bounds[4])
        half = max(size * fraction, 1e-9) / 2
        x, y, z = (float(v) for v in location)
        self.fit_camera(x - half, x + half, y - half, y + half, z - half, z + half)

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
        self.fit_camera(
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

        self.clear_measurements()
        for m in measurements:
            pts = getattr(m, "points", None) or []
            if len(pts) < 2:
                continue
            p0 = tuple(float(v) for v in pts[0][:3])
            p1 = tuple(float(v) for v in pts[-1][:3])
            vertices = vtkPoints()
            lines = vtkCellArray()
            lines.InsertNextCell(len(pts))
            for point in pts:
                lines.InsertCellPoint(vertices.InsertNextPoint(*point[:3]))
            line = vtkPolyData()
            line.SetPoints(vertices)
            line.SetLines(lines)
            mapper = vtkPolyDataMapper()
            mapper.SetInputData(line)
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.PickableOff()
            actor.GetProperty().SetColor(0.95, 0.45, 0.0)
            actor.GetProperty().SetLineWidth(2.5)
            self.renderer.AddActor(actor)
            self._measurement_actors.append(actor)

            mid = tuple(0.5 * (a + b) for a, b in zip(p0, p1))
            caption = _world_label((0.72, 0.28, 0.02))
            caption.GetTextProperty().SetJustificationToCentered()
            caption.GetPositionCoordinate().SetValue(
                *(pts[1] if len(pts) == 3 else mid)
            )
            unit = m.unit
            caption.SetInput(f" {m.label or m.kind}  {m.value:.5g} {unit} ")
            caption.VisibilityOn()
            self.renderer.AddViewProp(caption)
            self._measurement_actors.append(caption)
        return len(self._measurement_actors)

    # -- scalar bar editor & rendering polish (19.2.1 / 19.2.4) ---------------
    def _bind_entry_grid(self, entry: _Entry) -> None:
        if entry.grid is None:
            return
        source = entry.grid
        shrink = getattr(entry, "shrink", 1.0)
        if shrink < 1.0:
            shrunk = vtkShrinkFilter()
            shrunk.SetInputData(entry.grid)
            shrunk.SetShrinkFactor(shrink)
            shrunk.Update()
            source = shrunk.GetOutput()
        if self._subdivision_level > 0:
            surf = vtkDataSetSurfaceFilter()
            surf.SetInputData(source)
            surf.SetNonlinearSubdivisionLevel(self._subdivision_level)
            surf.Update()
            entry.mapper.SetInputData(surf.GetOutput())
        else:
            entry.mapper.SetInputData(source)

    def _apply_shading_to_property(self, prop) -> None:
        preset = self._shading_preset
        if preset == "clay":
            prop.SetAmbient(0.25)
            prop.SetDiffuse(0.85)
            prop.SetSpecular(0.05)
            prop.SetSpecularPower(10.0)
            prop.SetColor(0.82, 0.72, 0.62)
        elif preset == "cad_crease":
            prop.SetAmbient(0.18)
            prop.SetDiffuse(0.75)
            prop.SetSpecular(0.28)
            prop.SetSpecularPower(35.0)
        elif preset == "metallic":
            prop.SetAmbient(0.12)
            prop.SetDiffuse(0.55)
            prop.SetSpecular(0.75)
            prop.SetSpecularPower(60.0)
        else:
            prop.SetAmbient(0.1)
            prop.SetDiffuse(0.8)
            prop.SetSpecular(0.15)
            prop.SetSpecularPower(20.0)

    def scalar_bar_config(self) -> dict:
        """Return a copy of the current scalar bar / legend configuration."""
        return dict(self._scalar_bar_cfg)

    def configure_scalar_bar(
        self,
        *,
        title: Optional[str] = None,
        unit: Optional[str] = None,
        log_scale: Optional[bool] = None,
        n_bands: Optional[int] = None,
        below_color: Optional[tuple[float, float, float]] = None,
        above_color: Optional[tuple[float, float, float]] = None,
        label_format: Optional[str] = None,
        n_labels: Optional[int] = None,
        orientation: Optional[str] = None,
        visible: Optional[bool] = None,
        clear_clamp_colors: bool = False,
    ) -> dict:
        """Update scalar bar title, units, log scale, discrete bands, and clamping (19.2.1)."""
        cfg = self._scalar_bar_cfg
        if title is not None:
            cfg["title"] = title if title != "" else None
        if unit is not None:
            cfg["unit"] = str(unit)
        if log_scale is not None:
            cfg["log_scale"] = bool(log_scale)
        if n_bands is not None:
            cfg["n_bands"] = max(0, int(n_bands))
        if clear_clamp_colors:
            cfg["below_color"] = None
            cfg["above_color"] = None
        if below_color is not None:
            cfg["below_color"] = tuple(float(v) for v in below_color[:3])
        if above_color is not None:
            cfg["above_color"] = tuple(float(v) for v in above_color[:3])
        if label_format is not None:
            cfg["label_format"] = str(label_format)
        if n_labels is not None:
            cfg["n_labels"] = max(2, int(n_labels))
        if orientation is not None:
            if orientation not in ("vertical", "horizontal"):
                raise ValueError("orientation must be 'vertical' or 'horizontal'")
            cfg["orientation"] = orientation
        if visible is not None:
            cfg["visible"] = bool(visible)
        self.sync()
        return dict(cfg)

    def set_ssao(
        self,
        enabled: bool,
        *,
        radius: float = 0.5,
        bias: float = 0.01,
        kernel_size: int = 64,
    ) -> bool:
        """Toggle screen-space ambient occlusion (``vtkSSAOPass``) on the renderer (19.2.4)."""
        self._ssao_enabled = bool(enabled)
        if not self._ssao_enabled:
            self.renderer.SetPass(None)
            return False
        try:
            from vtkmodules.vtkRenderingOpenGL2 import vtkRenderStepsPass, vtkSSAOPass

            basic = vtkRenderStepsPass()
            ssao = vtkSSAOPass()
            ssao.SetRadius(float(radius))
            ssao.SetBias(float(bias))
            ssao.SetKernelSize(max(8, int(kernel_size)))
            ssao.BlurOn()
            ssao.SetDelegatePass(basic)
            self.renderer.SetPass(ssao)
            return True
        except Exception:
            self._ssao_enabled = False
            self.renderer.SetPass(None)
            return False

    def set_shading_preset(self, preset: str) -> str:
        """Select a shading preset: ``default``, ``cad_crease``, ``clay``, or ``metallic`` (19.2.4)."""
        if preset not in ("default", "cad_crease", "clay", "metallic"):
            raise ValueError(
                "preset must be 'default', 'cad_crease', 'clay', or 'metallic'"
            )
        self._shading_preset = preset
        self.sync()
        return preset

    def set_nonlinear_subdivision(self, level: int) -> int:
        """Set high-order Lagrange subdivision level (0–4) for smooth curved rendering (19.2.4)."""
        self._subdivision_level = max(0, min(4, int(level)))
        for entry in self._entries.values():
            self._bind_entry_grid(entry)
        return self._subdivision_level

    # -- vector, tensor & streamline visualization actors (19.2.2) ------------
    def clear_vector_glyphs(self) -> None:
        if self._vector_actor is not None:
            self.renderer.RemoveActor(self._vector_actor)
            self._vector_actor = None

    def set_vector_glyphs(
        self,
        field_name: str,
        *,
        scale: float = 1.0,
        max_points: int = 500,
        color_by_magnitude: bool = True,
        document: Optional[str] = None,
    ) -> int:
        """Render 3D arrow glyphs for a point or cell vector field (19.2.2)."""
        import numpy as np
        from vtkmodules.vtkCommonCore import vtkFloatArray, vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkPolyData
        from vtkmodules.vtkFiltersCore import vtkGlyph3D
        from vtkmodules.vtkFiltersSources import vtkArrowSource

        self.clear_vector_glyphs()
        doc = self.session.document(document)
        if doc is None:
            return 0
        mesh = doc.mesh
        pts = np.asarray(mesh.points, dtype=float)
        if pts.shape[1] < 3:
            pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])

        if field_name in mesh.point_data:
            vecs = np.asarray(mesh.point_data[field_name], dtype=float)
            coords = pts
        elif field_name in mesh.cell_data:
            vecs = np.concatenate(
                [np.asarray(b, dtype=float) for b in mesh.cell_data[field_name]]
            )
            centers = []
            for blk in mesh.cells:
                data = np.asarray(blk.data, dtype=np.int64)
                centers.append(pts[data].mean(axis=1))
            coords = np.vstack(centers) if centers else np.zeros((0, 3))
        else:
            raise KeyError(f"vector field {field_name!r} not found")

        if vecs.ndim != 2 or vecs.shape[1] < 2:
            raise ValueError(f"field {field_name!r} is not a vector array")
        if vecs.shape[1] == 2:
            vecs = np.hstack([vecs, np.zeros((len(vecs), 1))])
        vecs = vecs[:, :3]

        n = len(coords)
        if n == 0:
            return 0
        stride = max(1, n // max(1, int(max_points)))
        idx = np.arange(0, n, stride)
        coords_s = coords[idx]
        vecs_s = vecs[idx]
        mags = np.linalg.norm(vecs_s, axis=1)
        max_mag = float(mags.max()) if len(mags) else 1.0
        diag = float(np.linalg.norm(pts.max(0) - pts.min(0))) if len(pts) else 1.0
        eff_scale = float(scale) * max(diag * 0.12, 1e-3) / max(max_mag, 1e-12)

        vtk_pts = vtkPoints()
        vtk_vecs = vtkFloatArray()
        vtk_vecs.SetNumberOfComponents(3)
        vtk_mags = vtkFloatArray()
        vtk_mags.SetName("magnitude")
        for c, v, m in zip(coords_s, vecs_s, mags):
            vtk_pts.InsertNextPoint(float(c[0]), float(c[1]), float(c[2]))
            vtk_vecs.InsertNextTuple3(float(v[0]), float(v[1]), float(v[2]))
            vtk_mags.InsertNextValue(float(m))

        poly = vtkPolyData()
        poly.SetPoints(vtk_pts)
        poly.GetPointData().SetVectors(vtk_vecs)
        poly.GetPointData().SetScalars(vtk_mags)

        arrow = vtkArrowSource()
        glyph = vtkGlyph3D()
        glyph.SetSourceConnection(arrow.GetOutputPort())
        glyph.SetInputData(poly)
        glyph.SetVectorModeToUseVector()
        glyph.SetScaleModeToScaleByVector()
        glyph.SetScaleFactor(eff_scale)
        glyph.Update()

        mapper = vtkPolyDataMapper()
        mapper.SetInputConnection(glyph.GetOutputPort())
        if color_by_magnitude:
            mapper.SetLookupTable(lookup_table(doc.view.cmap))
            mapper.SetScalarRange(float(mags.min()), max(float(mags.max()), 1e-12))
            mapper.ScalarVisibilityOn()
        else:
            mapper.ScalarVisibilityOff()

        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        self.renderer.AddActor(actor)
        self._vector_actor = actor
        return len(idx)

    def clear_tensor_glyphs(self) -> None:
        for actor in self._tensor_actors:
            self.renderer.RemoveActor(actor)
        self._tensor_actors.clear()

    def set_tensor_glyphs(
        self,
        field_name: str,
        *,
        scale: float = 1.0,
        max_points: int = 250,
        mode: str = "crosses",
        document: Optional[str] = None,
    ) -> int:
        """Render principal-stress crosses or scaled ellipsoids for a symmetric tensor field (19.2.2)."""
        import numpy as np
        from vtkmodules.vtkCommonCore import vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkLine, vtkPolyData

        if mode not in ("crosses", "ellipsoids"):
            raise ValueError("mode must be 'crosses' or 'ellipsoids'")
        self.clear_tensor_glyphs()
        doc = self.session.document(document)
        if doc is None:
            return 0
        mesh = doc.mesh
        pts = np.asarray(mesh.points, dtype=float)
        if pts.shape[1] < 3:
            pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])

        if field_name in mesh.point_data:
            raw = np.asarray(mesh.point_data[field_name], dtype=float)
            coords = pts
        elif field_name in mesh.cell_data:
            raw = np.concatenate(
                [np.asarray(b, dtype=float) for b in mesh.cell_data[field_name]]
            )
            centers = [
                pts[np.asarray(blk.data, dtype=np.int64)].mean(axis=1)
                for blk in mesh.cells
            ]
            coords = np.vstack(centers) if centers else np.zeros((0, 3))
        else:
            raise KeyError(f"tensor field {field_name!r} not found")

        n = len(coords)
        if n == 0:
            return 0
        from .calculator import expand_voigt_tensors

        try:
            mats = expand_voigt_tensors(raw, allow_plane_stress=False)
        except ValueError as exc:
            raise ValueError(
                f"tensor field {field_name!r} must have shape (N,6), (N,9), or (N,3,3)"
            ) from exc

        stride = max(1, n // max(1, int(max_points)))
        idx = np.arange(0, n, stride)
        diag = float(np.linalg.norm(pts.max(0) - pts.min(0))) if len(pts) else 1.0
        evals_all, evecs_all = np.linalg.eigh(
            0.5 * (mats[idx] + np.swapaxes(mats[idx], 1, 2))
        )
        max_ev = float(np.abs(evals_all).max()) if len(evals_all) else 1.0
        arm_scale = float(scale) * max(diag * 0.08, 1e-3) / max(max_ev, 1e-12)

        # Separate tension (>= 0, red) and compression (< 0, blue) principal arms.
        for sign, color in ((1, (0.95, 0.28, 0.22)), (-1, (0.22, 0.55, 0.98))):
            vpts = vtkPoints()
            lines = vtkCellArray()
            pid = 0
            for c, evs, vecs in zip(coords[idx], evals_all, evecs_all):
                for k in range(3):
                    ev = float(evs[k])
                    if (sign > 0 and ev < 0.0) or (sign < 0 and ev >= 0.0):
                        continue
                    half = abs(ev) * arm_scale
                    if half <= 1e-12:
                        continue
                    d = vecs[:, k] * half
                    vpts.InsertNextPoint(*(c - d))
                    vpts.InsertNextPoint(*(c + d))
                    ln = vtkLine()
                    ln.GetPointIds().SetId(0, pid)
                    ln.GetPointIds().SetId(1, pid + 1)
                    lines.InsertNextCell(ln)
                    pid += 2
            if pid == 0:
                continue
            poly = vtkPolyData()
            poly.SetPoints(vpts)
            poly.SetLines(lines)
            mapper = vtkPolyDataMapper()
            mapper.SetInputData(poly)
            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.PickableOff()
            actor.GetProperty().SetColor(*color)
            actor.GetProperty().SetLineWidth(2.5 if mode == "crosses" else 4.0)
            self.renderer.AddActor(actor)
            self._tensor_actors.append(actor)
        return len(idx)

    def clear_streamlines(self) -> None:
        if self._streamline_actor is not None:
            self.renderer.RemoveActor(self._streamline_actor)
            self._streamline_actor = None

    def set_streamlines(
        self,
        trajectories,
        *,
        radius: float = 0.0,
        color: tuple[float, float, float] = (0.15, 0.85, 0.95),
    ) -> int:
        """Render ``flow_vis.Trajectory`` polylines (or tubes when ``radius > 0``) (19.2.2)."""
        from vtkmodules.vtkCommonCore import vtkFloatArray, vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData, vtkPolyLine
        from vtkmodules.vtkFiltersCore import vtkTubeFilter

        self.clear_streamlines()
        vpts = vtkPoints()
        cells = vtkCellArray()
        t_arr = vtkFloatArray()
        t_arr.SetName("time")
        pid = 0
        count = 0
        for traj in trajectories:
            pts = getattr(traj, "points", None)
            if pts is None or len(pts) < 2:
                continue
            times = getattr(traj, "times", None)
            pl = vtkPolyLine()
            pl.GetPointIds().SetNumberOfIds(len(pts))
            for k, p in enumerate(pts):
                vpts.InsertNextPoint(
                    float(p[0]),
                    float(p[1]) if len(p) > 1 else 0.0,
                    float(p[2]) if len(p) > 2 else 0.0,
                )
                t_arr.InsertNextValue(
                    float(times[k])
                    if times is not None and k < len(times)
                    else float(k)
                )
                pl.GetPointIds().SetId(k, pid)
                pid += 1
            cells.InsertNextCell(pl)
            count += 1
        if count == 0:
            return 0
        poly = vtkPolyData()
        poly.SetPoints(vpts)
        poly.SetLines(cells)
        poly.GetPointData().SetScalars(t_arr)

        mapper = vtkPolyDataMapper()
        if float(radius) > 0.0:
            tube = vtkTubeFilter()
            tube.SetInputData(poly)
            tube.SetRadius(float(radius))
            tube.SetNumberOfSides(10)
            tube.Update()
            mapper.SetInputConnection(tube.GetOutputPort())
        else:
            mapper.SetInputData(poly)
        mapper.ScalarVisibilityOff()

        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        actor.GetProperty().SetColor(*color)
        actor.GetProperty().SetLineWidth(2.5)
        self.renderer.AddActor(actor)
        self._streamline_actor = actor
        return count

    def grid(self, name: Optional[str] = None):
        """The ``vtkUnstructuredGrid`` currently drawn for a document."""
        doc = self.session.document(name)
        return self._entries[doc.name].grid


def capture_png(
    window, renderer, path: str, *, scale: int = 1, transparent: bool = False
) -> None:
    """Write what ``window`` draws to a PNG.

    ``scale`` multiplies the resolution (the view is rendered in tiles, so a
    4x capture of a small window stays sharp); ``transparent`` writes an
    alpha channel with ``renderer``'s background left out. The renderer's
    background is restored afterwards.
    """
    from vtkmodules.vtkIOImage import vtkPNGWriter

    scale = int(scale)
    if not 1 <= scale <= 8:
        raise ValueError("scale must be between 1 and 8")
    saved = (renderer.GetGradientBackground(), renderer.GetBackgroundAlpha())
    alpha_planes = window.GetAlphaBitPlanes()
    # On-screen controls (the navigation cube) are not part of the picture.
    controls = [
        r
        for r in window.GetRenderers()
        if getattr(r, "overlay_control", False) and r.GetDraw()
    ]
    for control in controls:
        control.overlay_captured = True
        control.DrawOff()
    if transparent:
        window.SetAlphaBitPlanes(1)
        renderer.GradientBackgroundOff()
        renderer.SetBackgroundAlpha(0.0)
    try:
        window.Render()
        grab = vtkWindowToImageFilter()
        grab.SetInput(window)
        grab.SetScale(scale)
        if transparent:
            grab.SetInputBufferTypeToRGBA()
        grab.ReadFrontBufferOff()
        grab.Update()
        writer = vtkPNGWriter()
        writer.SetFileName(str(path))
        writer.SetInputConnection(grab.GetOutputPort())
        writer.Write()
    finally:
        renderer.SetGradientBackground(saved[0])
        renderer.SetBackgroundAlpha(saved[1])
        window.SetAlphaBitPlanes(alpha_planes)
        for control in controls:
            control.overlay_captured = False
            control.DrawOn()
        window.Render()


def screenshot(
    session: Session,
    path: str,
    size=(1200, 900),
    *,
    scale: int = 1,
    transparent: bool = False,
) -> None:
    """Render the session off screen to a PNG, without Qt or a display
    (VTK's offscreen OpenGL, or OSMesa/EGL builds)."""
    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(*size)
    scene.reset_camera()
    try:
        capture_png(window, scene.renderer, path, scale=scale, transparent=transparent)
    finally:
        window.Finalize()
