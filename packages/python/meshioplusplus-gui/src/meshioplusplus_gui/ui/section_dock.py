"""Section drawing: cut the surface with a plane and export an SVG."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import section_drawing as sd
from .parameter_help import parameter
from .tool_panels import section


def _vec(text):
    parts = [float(p) for p in text.replace(",", " ").split()]
    if len(parts) != 3:
        raise ValueError("three numbers expected")
    return parts


class SectionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Section drawing", window)
        self.setObjectName("sectionDock")
        self.window = window
        self.segments = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.origin = QLineEdit("0 0 0")
        self.origin.setAccessibleName("Plane origin")
        self.normal = QLineEdit("0 0 1")
        self.normal.setAccessibleName("Plane normal")
        self.title = QLineEdit("Section")
        self.title.setAccessibleName("Title")
        self.revision = QLineEdit("A")
        self.revision.setAccessibleName("Revision")
        for label, w in (
            ("Origin", self.origin),
            ("Normal", self.normal),
            ("Title", self.title),
            ("Revision", self.revision),
        ):
            parameter(form, label, w)
        self.cut_button = QPushButton("Cut")
        self.cut_button.clicked.connect(self.cut)
        layout.addWidget(self.cut_button)
        self.path = QLineEdit()
        self.path.setPlaceholderText("section.svg")
        self.path.setAccessibleName("Output file")
        layout.addWidget(self.path)
        options0 = section(layout, "Dimensions and hatching")
        self.dimensions = QCheckBox("Add overall width and height dimensions")
        options0.addWidget(self.dimensions)
        self.hatch = QDoubleSpinBox()
        self.hatch.setRange(0.0, 1e9)
        self.hatch.setDecimals(6)
        self.hatch.setAccessibleName("Hatch spacing")
        options0.addWidget(QLabel("Hatch spacing in model units (0 = none)"))
        options0.addWidget(self.hatch)
        self.snap = QCheckBox("Snap dimension points to the nearest section corner")
        options0.addWidget(self.snap)
        options0.addWidget(QLabel("Feature dimensions: x1 y1 x2 y2 per line"))
        self.features = QPlainTextEdit()
        self.features.setMaximumHeight(60)
        self.features.setAccessibleName("Feature dimensions")
        options0.addWidget(self.features)
        self.pick_button = QPushButton("Add the last click as a dimension point")
        self.pick_button.clicked.connect(self.add_picked_point)
        options0.addWidget(self.pick_button)
        self.plane_button = QPushButton("Use the viewport clip plane")
        self.plane_button.clicked.connect(self.use_viewport_plane)
        layout.addWidget(self.plane_button)
        self.export_button = QPushButton("Export SVG")
        self.export_button.clicked.connect(self.export)
        layout.addWidget(self.export_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def use_viewport_plane(self):
        """Copy the viewport's clip plane (as moved with its handle) into the
        origin and normal fields."""
        scene = getattr(self.window, "scene", None)
        state = scene.clip_plane_state() if scene is not None else None
        if state is None:
            self.status.setText("Place a clip plane in the viewport first")
            return None
        self.origin.setText(" ".join(f"{v:.9g}" for v in state["origin"]))
        self.normal.setText(" ".join(f"{v:.9g}" for v in state["normal"]))
        self.status.setText("Plane copied from the viewport")
        return state

    def add_picked_point(self):
        """Add the last click in the viewport as a dimension point: its
        position in the section plane's coordinates (as the section lines
        are drawn) completes an open feature line or starts a new one, so two
        clicks make one dimension."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.status.setText("Click a point on the model first")
            return None
        try:
            origin = np.asarray(_vec(self.origin.text()), float)
            normal = _vec(self.normal.text())
            if not float(np.linalg.norm(normal)) > 0.0:
                raise ValueError("the plane normal must not be zero")
            u, v = sd.plane_basis(normal)
        except (ValueError, ZeroDivisionError) as exc:
            self.status.setText(f"Cannot use the plane: {exc}")
            return None
        d = np.asarray(pos, float) - origin
        xy = [float(d @ u), float(d @ v)]
        if self.snap.isChecked() and self.segments is not None and len(self.segments):
            xy = [float(c) for c in sd.snap_to_vertices(self.segments, xy)[0]]
        lines = [ln for ln in self.features.toPlainText().splitlines() if ln.strip()]
        text = f"{xy[0]:.9g} {xy[1]:.9g}"
        if lines and len(lines[-1].replace(",", " ").split()) == 2:
            lines[-1] += " " + text
        else:
            lines.append(text)
        self.features.setPlainText("\n".join(lines))
        self.status.setText(f"Added the dimension point {text}")
        return xy

    def cut(self):
        try:
            segs = self.window.session.section_view(
                _vec(self.origin.text()), _vec(self.normal.text())
            )
        except Exception as exc:
            self.segments = None
            self.status.setText(f"Cannot cut: {exc}")
            return None
        self.segments = segs
        self.status.setText(f"{len(segs)} segment(s) in the section")
        return segs

    def export(self):
        if self.segments is None or not len(self.segments):
            self.status.setText("Cut the mesh first; there is nothing to export")
            return None
        name = self.path.text().strip()
        if not name:
            self.status.setText("Enter an output file")
            return None
        try:
            features = []
            for n, line in enumerate(self.features.toPlainText().splitlines(), 1):
                nums = [float(w) for w in line.replace(",", " ").split()]
                if not nums:
                    continue
                if len(nums) != 4:
                    raise ValueError(f"line {n}: expected x1 y1 x2 y2")
                a, b = nums[:2], nums[2:]
                if self.snap.isChecked():
                    a = sd.snap_to_vertices(self.segments, a)[0].tolist()
                    b = sd.snap_to_vertices(self.segments, b)[0].tolist()
                features.append((a, b))
        except ValueError as exc:
            self.status.setText(f"Cannot read dimensions: {exc}")
            return None
        block = sd.title_block(
            self.title.text(), "fit", "model units", self.revision.text()
        )
        out = Path(name)
        out.write_text(
            sd.to_svg(
                self.segments,
                block,
                dimensions=self.dimensions.isChecked(),
                hatch_spacing=self.hatch.value(),
                features=features,
            ),
            encoding="utf-8",
        )
        self.status.setText(f"Wrote {out}")
        return out
