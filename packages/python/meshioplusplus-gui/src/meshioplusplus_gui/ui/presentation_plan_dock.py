"""Keyframe tracks and a resumable frame plan."""

from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .. import presentation_text
from .. import presentation_tracks as pt
from ..presentation_render import parse_callouts
from .parameter_help import parameter


class PresentationPlanDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Presentation plan", window)
        self.setObjectName("presentationPlanDock")
        self.window = window
        self.manifest = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(
            QLabel("Tracks: 'name [hold|linear|ease]', then 'time value' lines")
        )
        self.tracks = QPlainTextEdit("zoom ease\n0 1\n2 3\n\nazimuth linear\n0 0\n2 90")
        self.tracks.setAccessibleName("Tracks")
        layout.addWidget(self.tracks)
        form = QFormLayout()
        layout.addLayout(form)
        layout.addWidget(QLabel("Callouts: start end text"))
        self.callouts = QPlainTextEdit()
        self.callouts.setMaximumHeight(60)
        self.callouts.setAccessibleName("Callouts")
        layout.addWidget(self.callouts)
        self.start = QDoubleSpinBox()
        self.start.setRange(-1e9, 1e9)
        self.end = QDoubleSpinBox()
        self.end.setRange(-1e9, 1e9)
        self.end.setValue(2.0)
        self.fps = QSpinBox()
        self.fps.setRange(1, 240)
        self.fps.setValue(10)
        self.fps.setAccessibleName("Frames per second")
        self.folder = QLineEdit()
        self.folder.setPlaceholderText("output folder")
        self.folder.setAccessibleName("Output folder")
        for label, w in (
            ("Start", self.start),
            ("End", self.end),
            ("Frames per second", self.fps),
            ("Folder", self.folder),
        ):
            parameter(form, label, w)
        self.plan_button = QPushButton("Plan frames")
        self.plan_button.clicked.connect(self.plan)
        self.save_button = QPushButton("Save plan to folder")
        self.save_button.clicked.connect(self.save)
        self.width_box = QSpinBox()
        self.width_box.setRange(16, 8192)
        self.width_box.setValue(640)
        self.width_box.setAccessibleName("Frame width")
        self.height_box = QSpinBox()
        self.height_box.setRange(16, 8192)
        self.height_box.setValue(480)
        self.height_box.setAccessibleName("Frame height")
        parameter(form, "Frame width", self.width_box)
        parameter(form, "Frame height", self.height_box)
        self.video = QLineEdit()
        self.video.setPlaceholderText("video.gif, .mp4 or .webm")
        self.video.setAccessibleName("Video file")
        parameter(form, "Video file", self.video)
        self.assemble_button = QPushButton("Assemble video from frames")
        self.assemble_button.clicked.connect(self.assemble)
        self.render_button = QPushButton("Render pending frames")
        self.render_button.clicked.connect(self.render)
        layout.addWidget(self.plan_button)
        layout.addWidget(self.save_button)
        layout.addWidget(self.render_button)
        layout.addWidget(self.assemble_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def plan(self):
        try:
            tracks = presentation_text.parse_tracks(self.tracks.toPlainText())
            times = presentation_text.output_times(
                self.start.value(), self.end.value(), self.fps.value()
            )
            base = {"callouts": parse_callouts(self.callouts.toPlainText())}
            self.manifest = pt.plan_frames(tracks, times, base)
        except ValueError as exc:
            self.manifest = None
            self.status.setText(f"Cannot plan: {exc}")
            return None
        text = f"{len(self.manifest)} frame(s) from {times[0]:g} to {times[-1]:g}"
        folder = self.folder.text().strip()
        if folder:
            todo = pt.pending_frames(self.manifest, folder)
            text += f"; {len(todo)} still to render in {folder}"
        self.status.setText(text)
        return self.manifest

    def save(self):
        if self.manifest is None:
            self.status.setText("Plan the frames first")
            return None
        folder = self.folder.text().strip()
        if not folder:
            self.status.setText("Enter an output folder")
            return None
        out = Path(folder)
        out.mkdir(parents=True, exist_ok=True)
        path = out / "plan.json"
        path.write_text(json.dumps(self.manifest, indent=1, sort_keys=True), "utf-8")
        self.status.setText(f"Wrote {path}")
        return path

    def render(self):
        """Render the frames the folder still lacks (zoom, azimuth, elevation)."""
        if self.manifest is None:
            self.status.setText("Plan the frames first")
            return None
        folder = self.folder.text().strip()
        if not folder:
            self.status.setText("Enter an output folder")
            return None
        if self.window.session.document() is None:
            self.status.setText("Open a document to render")
            return None
        from ..presentation_render import render_plan

        try:
            written = render_plan(
                self.window.session,
                self.manifest,
                folder,
                (self.width_box.value(), self.height_box.value()),
            )
        except (ValueError, OSError) as exc:
            self.status.setText(f"Cannot render: {exc}")
            return None
        self.status.setText(
            f"Rendered {len(written)} frame(s) into {folder}"
            if written
            else "Every frame is already rendered"
        )
        return written

    def assemble(self):
        """Join the rendered frames into the chosen video file."""
        if self.manifest is None:
            self.status.setText("Plan the frames first")
            return None
        folder, video = self.folder.text().strip(), self.video.text().strip()
        if not folder or not video:
            self.status.setText("Enter an output folder and a video file")
            return None
        from ..presentation_render import assemble

        path = Path(video)
        if not path.is_absolute():
            path = Path(folder) / path
        try:
            out = assemble(self.manifest, folder, path, self.fps.value())
        except (ValueError, RuntimeError, OSError) as exc:
            self.status.setText(f"Cannot assemble: {exc}")
            return None
        self.status.setText(f"Wrote {out}")
        return out
