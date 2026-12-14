"""Multi-viewport linked canvas (19.1.5) and interactive clip-plane dock (19.1.1)."""

from __future__ import annotations

from typing import Callable, Optional

from PySide6.QtCore import Qt, Signal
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

from ..render import Scene
from ..session import Session
from ..viewports import ViewportLayout


class ViewportPaneWidget(QWidget):
    """One pane inside :class:`ViewportGrid`, holding a :class:`Scene` and header."""

    camera_changed = Signal(str)

    def __init__(
        self,
        pane_id: str,
        session: Session,
        scene: Optional[Scene] = None,
        canvas: Optional[QWidget] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__(parent)
        self.pane_id = pane_id
        self.session = session
        self.scene = scene or Scene(session)
        self.canvas = canvas

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)

        header = QHBoxLayout()
        header.setContentsMargins(6, 2, 6, 2)
        self.title_label = QLabel(pane_id.replace("_", " ").title())
        self.title_label.setStyleSheet("font-weight: 600;")
        self.doc_combo = QComboBox()
        self.doc_combo.setMinimumWidth(110)
        self.doc_combo.currentTextChanged.connect(self._on_doc_changed)
        header.addWidget(self.title_label)
        header.addStretch(1)
        header.addWidget(QLabel("Doc:"))
        header.addWidget(self.doc_combo)
        layout.addLayout(header)

        if self.canvas is not None:
            layout.addWidget(self.canvas, 1)
        else:
            self._placeholder = QLabel(f"{pane_id} (linked VTK scene)")
            self._placeholder.setAlignment(Qt.AlignCenter)
            self._placeholder.setMinimumSize(180, 140)
            self._placeholder.setStyleSheet(
                "background: #1e2128; color: #9aa4b2; border: 1px solid #303642;"
            )
            layout.addWidget(self._placeholder, 1)

        self.refresh_documents()

    def refresh_documents(self) -> None:
        current = self.doc_combo.currentText()
        self.doc_combo.blockSignals(True)
        self.doc_combo.clear()
        names = list(self.session.documents.keys())
        self.doc_combo.addItems(names)
        if current in names:
            self.doc_combo.setCurrentText(current)
        elif self.session.active and self.session.active in names:
            self.doc_combo.setCurrentText(self.session.active)
        self.doc_combo.blockSignals(False)

    def _on_doc_changed(self, name: str) -> None:
        if not name or name not in self.session.documents:
            return
        for doc_name, entry in self.scene._entries.items():
            vis = doc_name == name
            entry.actor.SetVisibility(vis)
            entry.edges_actor.SetVisibility(vis and entry.edges_grid is not None)
        self.render()

    def render(self) -> None:
        if (
            self.canvas is not None
            and self.canvas.isVisible()
            and hasattr(self.canvas, "GetRenderWindow")
        ):
            try:
                self.canvas.GetRenderWindow().Render()
            except Exception:
                pass


class ViewportGrid(QWidget):
    """1-, 2- or 4-pane linked viewport container backed by :class:`ViewportLayout`."""

    layout_changed = Signal(str)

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

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(2)

        bar = QHBoxLayout()
        bar.setContentsMargins(6, 2, 6, 2)
        self.mode_combo = QComboBox()
        self.mode_combo.addItems(["1_pane", "2_pane", "4_pane"])
        self.mode_combo.currentTextChanged.connect(self.set_mode)
        self.link_cam_cb = QCheckBox("Link cameras")
        self.link_cam_cb.setChecked(True)
        self.link_cam_cb.toggled.connect(self.set_link_camera)
        self.link_time_cb = QCheckBox("Link time")
        self.link_time_cb.toggled.connect(self.set_link_time)
        self.sync_btn = QPushButton("Sync now")
        self.sync_btn.clicked.connect(lambda: self.sync_cameras("pane_1"))

        bar.addWidget(QLabel("Layout:"))
        bar.addWidget(self.mode_combo)
        bar.addWidget(self.link_cam_cb)
        bar.addWidget(self.link_time_cb)
        bar.addWidget(self.sync_btn)
        bar.addStretch(1)
        root.addLayout(bar)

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
        self.layout_model = ViewportLayout(mode)
        self.layout_model.link_camera = link_cam
        self.layout_model.link_time = link_time

        self.mode_combo.blockSignals(True)
        self.mode_combo.setCurrentText(mode)
        self.mode_combo.blockSignals(False)

        # Detach primary canvas safely before rebuilding layout containers.
        if self.primary_canvas is not None:
            self.primary_canvas.setParent(self)

        while self._body_layout.count():
            item = self._body_layout.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.setParent(None)
                widget.deleteLater()
        self.panes.clear()

        def _make_pane(pid: str) -> ViewportPaneWidget:
            if pid == "pane_1":
                pane = ViewportPaneWidget(
                    pid,
                    self.session,
                    scene=self.primary_scene,
                    canvas=self.primary_canvas,
                )
            else:
                pane = ViewportPaneWidget(pid, self.session)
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

        if self.layout_model.link_camera:
            self.sync_cameras("pane_1")
        self.layout_changed.emit(mode)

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

    def sync_cameras(self, source_pane_id: str = "pane_1") -> None:
        if source_pane_id not in self.panes:
            return
        state = self.panes[source_pane_id].scene.camera_state()
        self.layout_model.set_camera(source_pane_id, state)
        if not self.layout_model.link_camera:
            return
        for pid, pane in self.panes.items():
            if pid != source_pane_id:
                pane.scene.apply_camera_state(state)
                pane.render()

    def refresh(self) -> None:
        for pid, pane in self.panes.items():
            if pid != "pane_1":
                pane.scene.sync()
                pane.render()
            pane.refresh_documents()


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
        )
        mode = "crinkle" if state["crinkle"] else "smooth"
        self.status_label.setText(
            f"Active ({mode}): origin={tuple(round(v, 3) for v in state['origin'])}, "
            f"normal={tuple(round(v, 3) for v in state['normal'])}"
        )
        if self._on_render is not None:
            self._on_render()
        return state

    def clear_clip(self) -> None:
        self.scene.clear_clip_plane()
        self.status_label.setText("Clip inactive (source mesh untouched).")
        if self._on_render is not None:
            self._on_render()
