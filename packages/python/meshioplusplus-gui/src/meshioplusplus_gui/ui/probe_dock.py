"""Probe a point field along a polyline path."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .curve_dock import _Plot


class ProbeDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Path probe", window)
        self.setObjectName("probeDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("Path vertices, one 'x y z' per line"))
        self.vertices = QPlainTextEdit("0 0 0\n1 0 0")
        self.vertices.setMaximumHeight(80)
        self.vertices.setAccessibleName("Path vertices")
        layout.addWidget(self.vertices)
        self.field = QComboBox()
        self.field.setAccessibleName("Point field")
        layout.addWidget(self.field)
        self.samples = QSpinBox()
        self.samples.setRange(2, 100000)
        self.samples.setValue(50)
        self.samples.setAccessibleName("Samples")
        layout.addWidget(self.samples)
        self.refresh_button = QPushButton("Refresh fields")
        self.refresh_button.clicked.connect(self.refresh)
        self.probe_button = QPushButton("Probe")
        self.probe_button.clicked.connect(self.probe)
        self.pick_button = QPushButton("Append the last picked point")
        self.pick_button.clicked.connect(self.append_picked)
        self.show_button = QPushButton("Show path in viewport")
        self.show_button.clicked.connect(self.show_path)
        layout.addWidget(self.refresh_button)
        layout.addWidget(self.pick_button)
        layout.addWidget(self.show_button)
        layout.addWidget(self.probe_button)
        self.plot = _Plot()
        layout.addWidget(self.plot)
        self.path = QLineEdit()
        self.path.setPlaceholderText("probe.csv")
        self.path.setAccessibleName("Probe file")
        layout.addWidget(self.path)
        self.export_button = QPushButton("Export CSV")
        self.export_button.clicked.connect(self.export)
        layout.addWidget(self.export_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.refresh()

    def refresh(self):
        self.field.clear()
        doc = self.window.session.document()
        if doc is None:
            return []
        names = sorted(
            k for k, v in doc.mesh.point_data.items() if getattr(v, "ndim", 1) == 1
        )
        self.field.addItems(names)
        return names

    def _vertices(self):
        rows = []
        for n, line in enumerate(self.vertices.toPlainText().splitlines(), 1):
            parts = line.replace(",", " ").split()
            if not parts:
                continue
            if len(parts) not in (2, 3):
                raise ValueError(f"line {n}: expected x y [z]")
            vals = [float(p) for p in parts]
            rows.append(vals + [0.0] * (3 - len(vals)))
        return rows

    def append_picked(self):
        """Add the world position of the last click in the viewport as the
        next path vertex."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.status.setText("Click a point on the model first")
            return None
        row = " ".join(f"{float(c):.9g}" for c in pos)
        text = self.vertices.toPlainText().rstrip("\n")
        self.vertices.setPlainText(f"{text}\n{row}" if text else row)
        self.status.setText(f"Added vertex {row}")
        return list(pos)

    def show_path(self):
        """Draw the path over the model; an empty path clears it."""
        scene = getattr(self.window, "scene", None)
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        try:
            rows = self._vertices()
            if len(rows) < 2:
                scene.show_overlay_lines(None)
                self.status.setText("A path needs at least two vertices")
                return 0
            segs = [[i, i + 1] for i in range(len(rows) - 1)]
            return scene.show_overlay_lines(rows, segs, color=(1.0, 0.4, 0.8))
        except ValueError as exc:
            self.status.setText(f"Cannot show path: {exc}")
            return None

    def probe(self):
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar point field in the active document")
            return None
        try:
            res = self.window.session.probe_path(
                self._vertices(), name, self.samples.value()
            )
        except Exception as exc:
            self.result = None
            self.status.setText(f"Cannot probe: {exc}")
            return None
        self.result = res
        # shift the plotted values so the curve is positive for the shared plot
        lo = float(res["value"].min())
        self.plot.curves = [(res["s"], res["value"] - lo, Qt.blue)]
        self.plot.update()
        self.status.setText(
            f"{name}: {res['value'].min():.6g} to {res['value'].max():.6g} over "
            f"length {res['length']:.6g}; farthest sample {res['distance'].max():.3g} "
            "from a node"
        )
        return res

    def export(self):
        if self.result is None:
            self.status.setText("Probe a path first")
            return None
        name = self.path.text().strip()
        if not name:
            self.status.setText("Enter an output file")
            return None
        r = self.result
        rows = ["s,value,distance_to_node"] + [
            f"{s!r},{v!r},{d!r}"
            for s, v, d in zip(
                r["s"].tolist(), r["value"].tolist(), r["distance"].tolist()
            )
        ]
        out = Path(name)
        out.write_text("\n".join(rows) + "\n", encoding="utf-8")
        self.status.setText(f"Wrote {out}")
        return out
