"""Multi-viewport linked canvas (19.1.5) and interactive clip-plane dock (19.1.1)."""

from __future__ import annotations

from typing import Callable, Optional

from PySide6.QtCore import QSignalBlocker, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from ..render import BACKGROUND, Scene
from ..session import Session
from ..viewports import ViewportLayout
from .nav_cube import NavCube

#: The pane's document box entry that draws every visible document.
ALL_DOCUMENTS = "(all visible)"

#: Background of the panes a split view adds, until the window sets its theme.
_PANE_BACKGROUND = BACKGROUND


def _vtk_canvas(parent: QWidget) -> QWidget:
    """A VTK render widget with the window's trackball rotation."""
    from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
    from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera

    canvas = QVTKRenderWindowInteractor(parent)
    canvas.SetInteractorStyle(vtkInteractorStyleTrackballCamera())
    canvas.setMinimumSize(160, 120)
    return canvas


class ViewportPaneWidget(QWidget):
    """One pane of :class:`ViewportGrid`: a header with a document box over a
    VTK canvas drawing its own :class:`Scene`.

    The first pane wraps the window's own canvas and scene; the others make
    theirs, so two or four documents (or one document from two directions)
    are drawn side by side. A pane's document box limits its scene to one
    document, without changing the document's own visibility.
    """

    camera_changed = Signal(str)

    def __init__(
        self,
        pane_id: str,
        session: Session,
        scene: Optional[Scene] = None,
        canvas: Optional[QWidget] = None,
        parent: Optional[QWidget] = None,
        *,
        document: Optional[str] = None,
        background: tuple = _PANE_BACKGROUND,
    ):
        super().__init__(parent)
        self.pane_id = pane_id
        self.session = session
        self.owns_canvas = canvas is None
        if self.owns_canvas:
            canvas = _vtk_canvas(self)
            scene = Scene(session)
            scene.set_background(background)
            canvas.GetRenderWindow().AddRenderer(scene.renderer)
            canvas.Initialize()
        self.scene = scene if scene is not None else Scene(session)
        self.canvas = canvas
        self._camera_tag = None
        self.nav_cube = NavCube(self.scene, canvas) if canvas is not None else None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)

        self.header = QWidget(self)
        header = QHBoxLayout(self.header)
        header.setContentsMargins(6, 2, 6, 2)
        self.title_label = QLabel(pane_id.replace("_", " ").title())
        self.title_label.setStyleSheet("font-weight: 600;")
        self.doc_combo = QComboBox()
        self.doc_combo.setMinimumWidth(110)
        self.doc_combo.setAccessibleName(f"Document shown in {self.title_label.text()}")
        self.doc_combo.currentTextChanged.connect(self._on_doc_changed)
        header.addWidget(self.title_label)
        header.addStretch(1)
        header.addWidget(QLabel("Show:"))
        header.addWidget(self.doc_combo)
        layout.addWidget(self.header)
        layout.addWidget(self.canvas, 1)

        self.refresh_documents(document)

    @property
    def document(self) -> Optional[str]:
        """The document this pane is limited to, or ``None`` for all."""
        return self.scene.document_filter

    def refresh_documents(self, preferred: Optional[str] = None) -> None:
        current = preferred or self.doc_combo.currentText() or ALL_DOCUMENTS
        names = [ALL_DOCUMENTS, *self.session.documents]
        self.doc_combo.blockSignals(True)
        self.doc_combo.clear()
        self.doc_combo.addItems(names)
        self.doc_combo.setCurrentText(current if current in names else ALL_DOCUMENTS)
        self.doc_combo.blockSignals(False)
        if self.doc_combo.currentText() != (self.document or ALL_DOCUMENTS):
            self._on_doc_changed(self.doc_combo.currentText())

    def show_document(self, name: Optional[str]) -> None:
        """Limit the pane to document ``name`` (``None``: every visible one)."""
        self.doc_combo.setCurrentText(name or ALL_DOCUMENTS)

    def _on_doc_changed(self, name: str) -> None:
        wanted = name if name in self.session.documents else None
        if wanted != self.scene.document_filter:
            self.scene.set_document_filter(wanted)
        self.render()

    def render(self) -> None:
        # A canvas that was never shown has no native window to draw into.
        if self.canvas is not None and self.canvas.isVisible():
            self.canvas.GetRenderWindow().Render()

    def shutdown(self) -> None:
        """Release the VTK window of a pane that made its own."""
        camera = self.scene.renderer.GetActiveCamera()
        if self._camera_tag is not None:
            camera.RemoveObserver(self._camera_tag)
            self._camera_tag = None
        if self.nav_cube is not None:
            self.nav_cube.shutdown()
            self.nav_cube = None
        if self.owns_canvas and self.canvas is not None:
            self.canvas.Finalize()


class ViewportGrid(QWidget):
    """1-, 2- or 4-pane linked viewport container backed by :class:`ViewportLayout`.

    With *Link cameras* on, turning, panning or zooming any pane moves the
    others to the same camera. With *Link time* on, the window steps the
    series shown in the other panes to the nearest physical time
    (:meth:`linked_steps`).
    """

    layout_changed = Signal(str)
    #: The orthographic/perspective choice, or *Hide*, in a cube's menu.
    projection_changed = Signal(bool)
    nav_cube_hidden = Signal()

    def __init__(
        self,
        session: Session,
        primary_scene: Scene,
        primary_canvas: Optional[QWidget] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__(parent)
        self.session = session
        self.primary_scene = primary_scene
        self.primary_canvas = primary_canvas
        self.layout_model = ViewportLayout("1_pane")
        self.panes: dict[str, ViewportPaneWidget] = {}
        self.background = _PANE_BACKGROUND
        self.nav_cube_enabled = True
        #: Whether a navigation cube jumps to a view instead of turning to it.
        self.reduce_motion = False
        self._syncing = False

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(2)

        self.bar = QWidget(self)
        bar = QHBoxLayout(self.bar)
        bar.setContentsMargins(6, 2, 6, 2)
        self.mode_combo = QComboBox()
        self.mode_combo.addItems(["1_pane", "2_pane", "4_pane"])
        self.mode_combo.currentTextChanged.connect(self.set_mode)
        self.link_cam_cb = QCheckBox("Link cameras")
        self.link_cam_cb.setChecked(True)
        self.link_cam_cb.toggled.connect(self.set_link_camera)
        self.link_time_cb = QCheckBox("Link time")
        self.link_time_cb.toggled.connect(self.set_link_time)
        self.link_range_cb = QCheckBox("Link range")
        self.link_range_cb.setToolTip(
            "Panes colouring by the same field share one colour range"
        )
        self.link_range_cb.toggled.connect(self.set_link_range)
        self.sync_btn = QPushButton("Sync now")
        self.sync_btn.clicked.connect(lambda: self.sync_cameras("pane_1", force=True))

        bar.addWidget(QLabel("Layout:"))
        bar.addWidget(self.mode_combo)
        bar.addWidget(self.link_cam_cb)
        bar.addWidget(self.link_time_cb)
        bar.addWidget(self.link_range_cb)
        bar.addWidget(self.sync_btn)
        bar.addStretch(1)
        root.addWidget(self.bar)

        self._body = QWidget(self)
        self._body_layout = QVBoxLayout(self._body)
        self._body_layout.setContentsMargins(0, 0, 0, 0)
        root.addWidget(self._body, 1)

        self.layout_model.link_camera = True
        self.set_mode("1_pane")

    def set_mode(self, mode: str) -> None:
        if mode not in ("1_pane", "2_pane", "4_pane"):
            raise ValueError("mode must be '1_pane', '2_pane' or '4_pane'")
        link_cam = self.layout_model.link_camera
        link_time = self.layout_model.link_time
        link_range = self.layout_model.link_range
        self.layout_model = ViewportLayout(mode)
        self.layout_model.link_camera = link_cam
        self.layout_model.link_time = link_time
        self.layout_model.link_range = link_range

        self.mode_combo.blockSignals(True)
        self.mode_combo.setCurrentText(mode)
        self.mode_combo.blockSignals(False)
        # The pane bar is only useful with more than one pane.
        self.bar.setVisible(mode != "1_pane")

        # Keep what each pane showed, so 2 -> 4 -> 2 panes keeps the choices.
        previous = {pid: pane.document for pid, pane in self.panes.items()}

        # Detach primary canvas safely before rebuilding layout containers.
        if self.primary_canvas is not None:
            self.primary_canvas.setParent(self)
        for pane in self.panes.values():
            pane.shutdown()
        self.primary_scene.set_document_filter(None)

        while self._body_layout.count():
            item = self._body_layout.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.setParent(None)
                widget.deleteLater()
        self.panes.clear()

        names = list(self.session.documents)

        def _make_pane(pid: str) -> ViewportPaneWidget:
            index = int(pid.split("_")[1]) - 1
            if previous.get(pid) is not None:
                document = previous[pid]
            elif mode != "1_pane" and index < len(names):
                # A new pane starts on its own document, to compare them.
                document = names[index]
            else:
                document = None
            if pid == "pane_1":
                pane = ViewportPaneWidget(
                    pid,
                    self.session,
                    scene=self.primary_scene,
                    canvas=self.primary_canvas,
                    document=document if mode != "1_pane" else None,
                )
            else:
                pane = ViewportPaneWidget(
                    pid, self.session, document=document, background=self.background
                )
            pane._camera_tag = pane.scene.renderer.GetActiveCamera().AddObserver(
                "ModifiedEvent",
                lambda _obj, _evt, p=pid: self._on_camera_modified(p),
            )
            cube = pane.nav_cube
            if cube is not None:
                cube.enabled = self.nav_cube_enabled
                cube.reduce_motion = lambda: self.reduce_motion
                cube.set_background(self.background)
                cube.projection_changed.connect(self.projection_changed)
                cube.hide_requested.connect(self.nav_cube_hidden)
            # One pane needs no header: the Documents panel says what it shows.
            pane.header.setVisible(mode != "1_pane")
            self.panes[pid] = pane
            return pane

        if mode == "1_pane":
            self._body_layout.addWidget(_make_pane("pane_1"))
        elif mode == "2_pane":
            split = QSplitter(Qt.Horizontal)
            split.addWidget(_make_pane("pane_1"))
            split.addWidget(_make_pane("pane_2"))
            self._body_layout.addWidget(split)
        else:
            outer = QSplitter(Qt.Vertical)
            top = QSplitter(Qt.Horizontal)
            bot = QSplitter(Qt.Horizontal)
            top.addWidget(_make_pane("pane_1"))
            top.addWidget(_make_pane("pane_2"))
            bot.addWidget(_make_pane("pane_3"))
            bot.addWidget(_make_pane("pane_4"))
            outer.addWidget(top)
            outer.addWidget(bot)
            self._body_layout.addWidget(outer)

        for pid, pane in self.panes.items():
            if pid != "pane_1" and not self.layout_model.link_camera:
                pane.scene.reset_camera()
        self.sync_cameras("pane_1")
        self.update_linked_ranges()
        # Pane 1 kept the camera framed for its old size; refit it (same
        # viewing direction) once the panes have their new sizes.
        QTimer.singleShot(0, self.refit_primary)
        self.layout_changed.emit(mode)

    def splitter_ratios(self) -> list:
        """Each splitter's pane sizes as fractions that sum to 1, outer
        splitter first."""
        out = []
        for sp in self._body.findChildren(QSplitter):
            sizes = sp.sizes()
            total = sum(sizes)
            out.append([x / total for x in sizes] if total > 0 else [])
        return out

    def set_splitter_ratios(self, ratios) -> None:
        """Apply stored ratios to the current splitters (extra or missing
        entries are ignored, so a stale layout never fails)."""
        for sp, frac in zip(self._body.findChildren(QSplitter), ratios):
            if len(frac) == sp.count() and sum(frac) > 0:
                extent = sum(sp.sizes()) or 1000
                sp.setSizes([max(1, int(f * extent)) for f in frac])

    def refit_primary(self) -> None:
        """Fit pane 1's documents in its viewport, keeping the view direction,
        and pass the camera on to linked panes."""
        pane = self.panes.get("pane_1")
        if pane is None:
            return
        pane.scene.fit_camera()
        pane.render()
        self.sync_cameras("pane_1")

    def set_background(self, rgb: tuple) -> None:
        """Use ``rgb`` behind the panes the split view adds (the theme's colour)."""
        self.background = tuple(rgb)
        for pid, pane in self.panes.items():
            if pane.nav_cube is not None:
                pane.nav_cube.set_background(self.background)
            if pid != "pane_1":
                pane.scene.set_background(self.background)
                pane.render()

    def show_nav_cube(self, on: bool) -> None:
        """Show or hide the navigation cube of every pane."""
        self.nav_cube_enabled = bool(on)
        for pane in self.panes.values():
            if pane.nav_cube is not None:
                pane.nav_cube.set_enabled(on)

    def set_link_camera(self, enabled: bool) -> None:
        self.layout_model.link_camera = bool(enabled)
        self.link_cam_cb.blockSignals(True)
        self.link_cam_cb.setChecked(bool(enabled))
        self.link_cam_cb.blockSignals(False)
        if enabled:
            self.sync_cameras("pane_1")

    def set_link_time(self, enabled: bool) -> None:
        self.layout_model.link_time = bool(enabled)
        self.link_time_cb.blockSignals(True)
        self.link_time_cb.setChecked(bool(enabled))
        self.link_time_cb.blockSignals(False)

    def set_link_range(self, enabled: bool) -> None:
        self.layout_model.link_range = bool(enabled)
        self.link_range_cb.blockSignals(True)
        self.link_range_cb.setChecked(bool(enabled))
        self.link_range_cb.blockSignals(False)
        self.update_linked_ranges()

    def linked_ranges(self) -> dict:
        """``{(color_by, component): (lo, hi)}``: the union of the ranges of
        every document shown in a pane that colours by that field without a
        fixed range of its own (empty with *Link range* off or one pane)."""
        from .. import results_display as rd
        from ..field_units import convert, log_conversion, specification

        self._conversions = {}
        targets = {}
        blocked = set()
        if not self.layout_model.link_range or len(self.panes) < 2:
            return {}
        names = set()
        for pane in self.panes.values():
            if pane.document is None:
                names.update(
                    n for n, d in self.session.documents.items() if d.view.visible
                )
            else:
                names.add(pane.document)
        ranges: dict = {}
        for name in sorted(names):
            doc = self.session.documents.get(name)
            if doc is None or doc.view.range is not None:
                continue
            color_by = doc.view.color_by
            if not color_by or rd.is_part(color_by):
                continue
            key = (color_by, doc.view.component)
            try:
                source = specification(doc, color_by)
                target = targets.setdefault(key, source)
                if source == target:
                    lo, hi = rd.field_range(doc.mesh, color_by, doc.view.component)
                else:
                    import numpy as np

                    _, raw = rd.field_array(doc.mesh, color_by)
                    values = rd.component_values(
                        convert(raw, source, target), doc.view.component
                    )
                    finite = values[np.isfinite(values)]
                    lo, hi = float(finite.min()), float(finite.max())
                    self._conversions[name] = (key, source, target)
            except (KeyError, ValueError):
                blocked.add(key)
                continue
            if key in ranges:
                lo, hi = min(lo, ranges[key][0]), max(hi, ranges[key][1])
            ranges[key] = (lo, hi)
        for key in blocked:
            ranges.pop(key, None)
        self._conversions = {
            n: c for n, c in self._conversions.items() if c[0] in ranges
        }
        if self._conversions != getattr(self, "_previous_conversions", {}):
            for (field, _), source, target in self._conversions.values():
                log_conversion(self.session, field, source, target)
        self._previous_conversions = self._conversions
        return ranges

    def update_linked_ranges(self) -> None:
        """Give every pane the shared ranges and redraw the panes."""
        ranges = self.linked_ranges()
        for pane in self.panes.values():
            if (
                pane.scene.shared_ranges != ranges
                or pane.scene.shared_conversions != self._conversions
            ):
                pane.scene.shared_conversions = dict(self._conversions)
                pane.scene.shared_ranges = dict(ranges)
                pane.scene.sync()
                pane.render()

    def _on_camera_modified(self, pane_id: str) -> None:
        if not self._syncing and self.layout_model.link_camera:
            self.sync_cameras(pane_id)

    def sync_cameras(self, source_pane_id: str = "pane_1", force: bool = False) -> None:
        """Copy the camera of ``source_pane_id`` to the other panes when the
        cameras are linked (or ``force``)."""
        if source_pane_id not in self.panes or self._syncing:
            return
        state = self.panes[source_pane_id].scene.camera_state()
        self.layout_model.set_camera(source_pane_id, state)
        if not (self.layout_model.link_camera or force):
            return
        self._syncing = True
        try:
            for pid, pane in self.panes.items():
                if pid != source_pane_id:
                    pane.scene.apply_camera_state(state)
                    pane.render()
        finally:
            self._syncing = False

    def linked_steps(self, document: str) -> list[tuple[str, int]]:
        """The ``(document, step)`` pairs that follow ``document``'s time.

        With *Link time* on, every other pane showing a series is moved to
        the step nearest in physical time to ``document``'s current step.
        """
        if not self.layout_model.link_time or document not in self.session.documents:
            return []
        source = self.session.documents[document]
        if source.series is None:
            return []
        shown = {
            pid: pane.document
            for pid, pane in self.panes.items()
            if pane.document not in (None, document)
            and self.session.documents.get(pane.document) is not None
            and self.session.documents[pane.document].series is not None
        }
        times = {
            pid: [float(t) for t in self.session.documents[name].series.times]
            for pid, name in shown.items()
        }
        alignment = self.layout_model.align_time(float(source.time), times)
        steps = []
        for pid, name in shown.items():
            step = times[pid].index(alignment[pid]["time"])
            if (name, step) not in steps and self.session.documents[name].step != step:
                steps.append((name, step))
        return steps

    def refresh(self) -> None:
        for pid, pane in self.panes.items():
            pane.refresh_documents()
            if pid != "pane_1":
                pane.scene.sync()
                pane.render()
        self.update_linked_ranges()

    def shutdown(self) -> None:
        """Release the VTK windows of the added panes (the window is closing)."""
        for pane in self.panes.values():
            pane.shutdown()


class ClipPlaneDock(QDockWidget):
    """Interactive non-mutating clip/slice plane controller (19.1.1)."""

    def __init__(
        self,
        session: Session,
        scene: Scene,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Clip Plane", parent)
        self.setObjectName("clipPlaneDock")
        self.session = session
        self.scene = scene
        self._on_render = on_render

        body = QWidget(self)
        root = QVBoxLayout(body)
        form = QFormLayout()

        self.ox = self._spin(0.0)
        self.oy = self._spin(0.0)
        self.oz = self._spin(0.0)
        orig_row = QHBoxLayout()
        orig_row.addWidget(self.ox)
        orig_row.addWidget(self.oy)
        orig_row.addWidget(self.oz)
        form.addRow("Origin (X, Y, Z):", orig_row)

        self.nx = self._spin(1.0)
        self.ny = self._spin(0.0)
        self.nz = self._spin(0.0)
        norm_row = QHBoxLayout()
        norm_row.addWidget(self.nx)
        norm_row.addWidget(self.ny)
        norm_row.addWidget(self.nz)
        form.addRow("Normal (X, Y, Z):", norm_row)

        presets = QHBoxLayout()
        for label, vec in (("X", (1, 0, 0)), ("Y", (0, 1, 0)), ("Z", (0, 0, 1))):
            btn = QPushButton(f"{label}-Normal")
            btn.clicked.connect(lambda _=False, v=vec: self._set_normal(v))
            presets.addWidget(btn)
        form.addRow("Preset:", presets)

        self.mode_box = QComboBox()
        self.mode_box.addItem("Clip (cut away one side)", "clip")
        self.mode_box.addItem("Slice (section, coloured by the field)", "slice")
        self.mode_box.setAccessibleName("Clip or slice")
        self.mode_box.currentIndexChanged.connect(self._mode_changed)
        form.addRow("Mode:", self.mode_box)
        self.invert_cb = QCheckBox("Invert side")
        self.crinkle_cb = QCheckBox("Crinkle (whole cells)")
        self.show_plane_cb = QCheckBox("Show plane gizmo")
        self.show_plane_cb.setChecked(True)
        form.addRow("", self.invert_cb)
        form.addRow("", self.crinkle_cb)
        form.addRow("", self.show_plane_cb)

        root.addLayout(form)

        actions = QHBoxLayout()
        self.apply_btn = QPushButton("Apply Clip")
        self.apply_btn.clicked.connect(self.apply_clip)
        self.center_btn = QPushButton("Center")
        self.center_btn.clicked.connect(self.center_on_active)
        self.clear_btn = QPushButton("Clear")
        self.clear_btn.clicked.connect(self.clear_clip)
        actions.addWidget(self.apply_btn)
        actions.addWidget(self.center_btn)
        actions.addWidget(self.clear_btn)
        root.addLayout(actions)

        self.status_label = QLabel("Clip inactive (source mesh untouched).")
        self.status_label.setWordWrap(True)
        root.addWidget(self.status_label)
        root.addStretch(1)
        self.setWidget(body)

    @staticmethod
    def _spin(val: float) -> QDoubleSpinBox:
        sb = QDoubleSpinBox()
        sb.setRange(-1e9, 1e9)
        sb.setDecimals(4)
        sb.setSingleStep(0.1)
        sb.setValue(val)
        return sb

    def _set_normal(self, vec: tuple[int, int, int]) -> None:
        self.nx.setValue(float(vec[0]))
        self.ny.setValue(float(vec[1]))
        self.nz.setValue(float(vec[2]))
        self.apply_clip()

    def center_on_active(self) -> None:
        doc = self.session.document()
        if doc is None or len(doc.mesh.points) == 0:
            return
        pts = doc.mesh.points
        lo = pts.min(axis=0)
        hi = pts.max(axis=0)
        mid = 0.5 * (lo + hi)
        self.ox.setValue(float(mid[0]))
        self.oy.setValue(float(mid[1]) if len(mid) > 1 else 0.0)
        self.oz.setValue(float(mid[2]) if len(mid) > 2 else 0.0)

    def apply_clip(self) -> dict:
        state = self.scene.set_clip_plane(
            (self.ox.value(), self.oy.value(), self.oz.value()),
            (self.nx.value(), self.ny.value(), self.nz.value()),
            invert=self.invert_cb.isChecked(),
            crinkle=self.crinkle_cb.isChecked(),
            show_plane=self.show_plane_cb.isChecked(),
            mode=self.mode_box.currentData(),
        )
        self._show_state(state)
        return state

    def restore_clip(self, data):
        """Keep the editor and rendered plane aligned, including after a slice."""
        from ..scenes import clip_state

        state = clip_state(data)
        if self.scene.clip_plane_state() is not None:
            self.clear_clip()
        if state is None:
            return
        with QSignalBlocker(self.mode_box):
            self.mode_box.setCurrentIndex(self.mode_box.findData(state["mode"]))
        self._mode_changed()
        for control, value in zip(
            (self.ox, self.oy, self.oz, self.nx, self.ny, self.nz),
            state["origin"] + state["normal"],
        ):
            control.setValue(value)
        self.invert_cb.setChecked(state["invert"])
        self.crinkle_cb.setChecked(state["crinkle"])
        self.show_plane_cb.setChecked(state["show_plane"])
        self._show_state(self.scene.set_clip_plane(**state))

    def _show_state(self, state):
        if state["mode"] == "slice":
            mode = "slice"
        else:
            mode = "crinkle" if state["crinkle"] else "smooth"
        self.status_label.setText(
            f"Active ({mode}): origin={tuple(round(v, 3) for v in state['origin'])}, "
            f"normal={tuple(round(v, 3) for v in state['normal'])}"
        )
        if self._on_render is not None:
            self._on_render()

    def _mode_changed(self) -> None:
        slicing = self.mode_box.currentData() == "slice"
        self.invert_cb.setEnabled(not slicing)
        self.crinkle_cb.setEnabled(not slicing)
        self.apply_btn.setText("Apply Slice" if slicing else "Apply Clip")
        if self.scene.clip_plane_state() is not None:
            self.apply_clip()

    def clear_clip(self) -> None:
        self.scene.clear_clip_plane()
        self.status_label.setText("Clip inactive (source mesh untouched).")
        if self._on_render is not None:
            self._on_render()
