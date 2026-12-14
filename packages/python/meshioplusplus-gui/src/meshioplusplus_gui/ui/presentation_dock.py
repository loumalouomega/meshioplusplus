"""Post-processing, legend editor, flow/glyphs, animation, and rendering dock (19.2)."""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Optional

import numpy as np
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..animation import (
    assemble_video,
    export_modal_frames,
    export_turntable_frames,
)
from ..flow_vis import integrate_streamlines, seed_line
from ..render import Scene
from ..session import Session


class PresentationDock(QDockWidget):
    """Unified dock for legend editing, vector/tensor/flow actors, animation, and rendering polish."""

    def __init__(
        self,
        session: Session,
        scene: Scene,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Presentation & Flow", parent)
        self.setObjectName("presentationDock")
        self.session = session
        self.scene = scene
        self._on_render = on_render

        tabs = QTabWidget(self)
        tabs.addTab(self._build_legend_tab(), "Legend")
        tabs.addTab(self._build_flow_tab(), "Vectors & Flow")
        tabs.addTab(self._build_animation_tab(), "Animation")
        tabs.addTab(self._build_rendering_tab(), "Rendering")
        self.setWidget(tabs)
        self.refresh_fields()

    # -- Legend tab (19.2.1) --------------------------------------------------
    def _build_legend_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.title_edit = QLineEdit()
        self.title_edit.setPlaceholderText("(auto from field name)")
        self.unit_edit = QLineEdit()
        self.unit_edit.setPlaceholderText("e.g. MPa, K, m/s")
        self.bands_spin = QSpinBox()
        self.bands_spin.setRange(0, 64)
        self.bands_spin.setToolTip("0 = continuous; >=2 = discrete contour bands")
        self.labels_spin = QSpinBox()
        self.labels_spin.setRange(2, 16)
        self.labels_spin.setValue(5)
        self.format_edit = QLineEdit("%-#6.3g")
        self.orient_combo = QComboBox()
        self.orient_combo.addItems(["vertical", "horizontal"])
        self.log_cb = QCheckBox("Logarithmic scale")
        self.clamp_cb = QCheckBox("Highlight out-of-range (blue/magenta)")

        form.addRow("Title:", self.title_edit)
        form.addRow("Units:", self.unit_edit)
        form.addRow("Discrete bands:", self.bands_spin)
        form.addRow("Tick labels:", self.labels_spin)
        form.addRow("Tick format:", self.format_edit)
        form.addRow("Orientation:", self.orient_combo)
        form.addRow("", self.log_cb)
        form.addRow("", self.clamp_cb)
        layout.addLayout(form)

        self.apply_legend_btn = QPushButton("Apply Legend")
        self.apply_legend_btn.clicked.connect(self.apply_legend)
        layout.addWidget(self.apply_legend_btn)
        layout.addStretch(1)
        return page

    def apply_legend(self) -> dict:
        clamp = self.clamp_cb.isChecked()
        cfg = self.scene.configure_scalar_bar(
            title=self.title_edit.text().strip(),
            unit=self.unit_edit.text().strip(),
            log_scale=self.log_cb.isChecked(),
            n_bands=self.bands_spin.value(),
            label_format=self.format_edit.text().strip() or "%-#6.3g",
            n_labels=self.labels_spin.value(),
            orientation=self.orient_combo.currentText(),
            below_color=(0.1, 0.2, 0.7) if clamp else None,
            above_color=(0.95, 0.1, 0.85) if clamp else None,
            clear_clamp_colors=not clamp,
        )
        self._redraw()
        return cfg

    # -- Vectors & Flow tab (19.2.2) ------------------------------------------
    def _build_flow_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.field_combo = QComboBox()
        self.scale_spin = QDoubleSpinBox()
        self.scale_spin.setRange(0.01, 1000.0)
        self.scale_spin.setValue(1.0)
        self.scale_spin.setSingleStep(0.25)
        self.seeds_spin = QSpinBox()
        self.seeds_spin.setRange(2, 64)
        self.seeds_spin.setValue(8)
        self.tube_spin = QDoubleSpinBox()
        self.tube_spin.setRange(0.0, 10.0)
        self.tube_spin.setDecimals(4)
        self.tube_spin.setSingleStep(0.005)
        self.tube_spin.setValue(0.0)

        form.addRow("Field:", self.field_combo)
        form.addRow("Glyph scale:", self.scale_spin)
        form.addRow("Rake seeds:", self.seeds_spin)
        form.addRow("Tube radius:", self.tube_spin)
        layout.addLayout(form)

        row1 = QHBoxLayout()
        self.vec_btn = QPushButton("Arrow Glyphs")
        self.vec_btn.clicked.connect(self.show_vector_glyphs)
        self.ten_btn = QPushButton("Tensor Crosses")
        self.ten_btn.clicked.connect(self.show_tensor_glyphs)
        row1.addWidget(self.vec_btn)
        row1.addWidget(self.ten_btn)
        layout.addLayout(row1)

        row2 = QHBoxLayout()
        self.stream_btn = QPushButton("Streamlines")
        self.stream_btn.clicked.connect(self.show_streamlines)
        self.clear_flow_btn = QPushButton("Clear Overlays")
        self.clear_flow_btn.clicked.connect(self.clear_flow_overlays)
        row2.addWidget(self.stream_btn)
        row2.addWidget(self.clear_flow_btn)
        layout.addLayout(row2)

        self.flow_status = QLabel("Select a vector or tensor field.")
        self.flow_status.setWordWrap(True)
        layout.addWidget(self.flow_status)
        layout.addStretch(1)
        return page

    def refresh_fields(self) -> None:
        doc = self.session.document()
        current = self.field_combo.currentText()
        self.field_combo.blockSignals(True)
        self.field_combo.clear()
        if doc is not None:
            names = sorted(
                set(doc.mesh.point_data.keys()) | set(doc.mesh.cell_data.keys())
            )
            self.field_combo.addItems(names)
            if current in names:
                self.field_combo.setCurrentText(current)
        self.field_combo.blockSignals(False)

    def show_vector_glyphs(self, field_name: Optional[str] = None) -> int:
        fname = field_name or self.field_combo.currentText()
        if not fname:
            self.flow_status.setText("No field selected.")
            return 0
        try:
            n = self.scene.set_vector_glyphs(fname, scale=self.scale_spin.value())
        except Exception as exc:
            self.flow_status.setText(f"Error: {exc}")
            return 0
        self.flow_status.setText(f"Showing {n} arrow glyphs for {fname!r}.")
        self._redraw()
        return n

    def show_tensor_glyphs(self, field_name: Optional[str] = None) -> int:
        fname = field_name or self.field_combo.currentText()
        if not fname:
            self.flow_status.setText("No field selected.")
            return 0
        try:
            n = self.scene.set_tensor_glyphs(fname, scale=self.scale_spin.value())
        except Exception as exc:
            self.flow_status.setText(f"Error: {exc}")
            return 0
        self.flow_status.setText(f"Showing {n} principal-stress crosses for {fname!r}.")
        self._redraw()
        return n

    def show_streamlines(self, field_name: Optional[str] = None) -> int:
        doc = self.session.document()
        fname = field_name or self.field_combo.currentText()
        if doc is None or not fname:
            self.flow_status.setText("Need an active document and velocity field.")
            return 0
        pts = np.asarray(doc.mesh.points, dtype=float)
        if pts.shape[1] < 3:
            pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        mid_x = float(lo[0] + 0.1 * (hi[0] - lo[0]))
        p0 = (mid_x, float(lo[1] + 0.1 * (hi[1] - lo[1])), float(0.5 * (lo[2] + hi[2])))
        p1 = (mid_x, float(hi[1] - 0.1 * (hi[1] - lo[1])), float(0.5 * (lo[2] + hi[2])))
        seeds = seed_line(p0, p1, n=self.seeds_spin.value())
        diag = float(np.linalg.norm(hi - lo))
        trajs = integrate_streamlines(
            doc.mesh,
            fname,
            seeds,
            step_size=max(diag * 0.05, 1e-3),
            max_steps=40,
        )
        n = self.scene.set_streamlines(trajs, radius=self.tube_spin.value())
        self.flow_status.setText(f"Rendered {n} streamline(s) from {len(seeds)} seeds.")
        self._redraw()
        return n

    def clear_flow_overlays(self) -> None:
        self.scene.clear_vector_glyphs()
        self.scene.clear_tensor_glyphs()
        self.scene.clear_streamlines()
        self.flow_status.setText("Cleared vector, tensor, and streamline overlays.")
        self._redraw()

    # -- Animation tab (19.2.3) -----------------------------------------------
    def _build_animation_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.anim_frames_spin = QSpinBox()
        self.anim_frames_spin.setRange(4, 240)
        self.anim_frames_spin.setValue(16)
        self.anim_amp_spin = QDoubleSpinBox()
        self.anim_amp_spin.setRange(0.01, 1000.0)
        self.anim_amp_spin.setValue(1.0)
        self.anim_fps_spin = QSpinBox()
        self.anim_fps_spin.setRange(1, 60)
        self.anim_fps_spin.setValue(16)

        form.addRow("Frames:", self.anim_frames_spin)
        form.addRow("Modal amplitude:", self.anim_amp_spin)
        form.addRow("FPS:", self.anim_fps_spin)
        layout.addLayout(form)

        self.turntable_btn = QPushButton("Export Turntable GIF…")
        self.turntable_btn.clicked.connect(self._export_turntable_dialog)
        self.modal_btn = QPushButton("Export Modal GIF…")
        self.modal_btn.clicked.connect(self._export_modal_dialog)
        layout.addWidget(self.turntable_btn)
        layout.addWidget(self.modal_btn)

        self.anim_status = QLabel("Export harmonic mode or 360° turntable animations.")
        self.anim_status.setWordWrap(True)
        layout.addWidget(self.anim_status)
        layout.addStretch(1)
        return page

    def export_turntable(self, output_path: str | Path) -> Path:
        out = Path(output_path)
        frame_dir = out.parent / f".{out.stem}_frames"
        frames = export_turntable_frames(
            self.session, frame_dir, n_frames=self.anim_frames_spin.value()
        )
        res = assemble_video(frames, out, fps=self.anim_fps_spin.value())
        self.anim_status.setText(f"Saved turntable animation to {res.name}.")
        return res

    def export_modal(
        self, output_path: str | Path, field_name: Optional[str] = None
    ) -> Optional[Path]:
        doc = self.session.document()
        fname = field_name or self.field_combo.currentText()
        if doc is None or not fname:
            self.anim_status.setText("Select a displacement/mode field first.")
            return None
        out = Path(output_path)
        frame_dir = out.parent / f".{out.stem}_frames"
        frames = export_modal_frames(
            doc.mesh,
            fname,
            frame_dir,
            n_frames=self.anim_frames_spin.value(),
            amplitude=self.anim_amp_spin.value(),
            color_by=doc.view.color_by,
            cmap=doc.view.cmap,
        )
        res = assemble_video(frames, out, fps=self.anim_fps_spin.value())
        self.anim_status.setText(f"Saved modal animation to {res.name}.")
        return res

    def _export_turntable_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export turntable animation",
            "turntable.gif",
            "GIF (*.gif);;MP4 (*.mp4)",
        )
        if path:
            self.export_turntable(path)

    def _export_modal_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export modal animation", "mode.gif", "GIF (*.gif);;MP4 (*.mp4)"
        )
        if path:
            self.export_modal(path)

    # -- Rendering polish tab (19.2.4) ----------------------------------------
    def _build_rendering_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.shading_combo = QComboBox()
        self.shading_combo.addItems(["default", "cad_crease", "clay", "metallic"])
        self.shading_combo.currentTextChanged.connect(self.set_shading)
        self.subdiv_spin = QSpinBox()
        self.subdiv_spin.setRange(0, 4)
        self.subdiv_spin.valueChanged.connect(self.set_subdivision)
        self.ssao_cb = QCheckBox("Ambient Occlusion (SSAO)")
        self.ssao_cb.toggled.connect(self.set_ssao)

        form.addRow("Shading preset:", self.shading_combo)
        form.addRow("High-order subdiv:", self.subdiv_spin)
        form.addRow("", self.ssao_cb)
        layout.addLayout(form)
        layout.addStretch(1)
        return page

    def set_shading(self, preset: str) -> str:
        res = self.scene.set_shading_preset(preset)
        self._redraw()
        return res

    def set_subdivision(self, level: int) -> int:
        res = self.scene.set_nonlinear_subdivision(level)
        self._redraw()
        return res

    def set_ssao(self, enabled: bool) -> bool:
        res = self.scene.set_ssao(enabled)
        self._redraw()
        return res

    def _redraw(self) -> None:
        if self._on_render is not None:
            self._on_render()
