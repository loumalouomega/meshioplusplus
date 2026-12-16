"""Size-field editor: point and line sources over the active document."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..size_field import LineSource, Source, source_segments


def _vec(text: str):
    parts = [float(p) for p in text.replace(",", " ").split()]
    if len(parts) == 2:
        parts.append(0.0)
    if len(parts) != 3:
        raise ValueError("a point needs 2 or 3 numbers")
    return parts


class SizeFieldDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Size field", window)
        self.setObjectName("sizeFieldDock")
        self.window = window
        self.sources: list[Source] = []
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.kind = QComboBox()
        self.kind.addItems(("point", "line"))
        self.a = QLineEdit("0 0 0")
        self.a.setAccessibleName("Point or line start")
        self.b = QLineEdit("1 0 0")
        self.b.setAccessibleName("Line end")
        self.size = QDoubleSpinBox()
        self.size.setDecimals(6)
        self.size.setRange(1e-9, 1e9)
        self.size.setValue(0.1)
        self.size.setAccessibleName("Source size")
        self.radius = QDoubleSpinBox()
        self.radius.setRange(0.0, 1e9)
        self.radius.setAccessibleName("Source radius")
        self.growth = QDoubleSpinBox()
        self.growth.setRange(0.0, 100.0)
        self.growth.setValue(0.3)
        self.growth.setAccessibleName("Growth")
        self.background = QDoubleSpinBox()
        self.background.setDecimals(6)
        self.background.setRange(1e-9, 1e9)
        self.background.setValue(1.0)
        self.background.setAccessibleName("Background size")
        for label, w in (
            ("Kind", self.kind),
            ("Point / start", self.a),
            ("Line end", self.b),
            ("Size", self.size),
            ("Radius", self.radius),
            ("Growth", self.growth),
            ("Background", self.background),
        ):
            form.addRow(label, w)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.add_button = QPushButton("Add source")
        self.add_button.clicked.connect(lambda: self.add_source())
        self.clear_button = QPushButton("Clear")
        self.clear_button.clicked.connect(self.clear)
        row.addWidget(self.add_button)
        row.addWidget(self.clear_button)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Kind", "Size", "Radius", "Growth"))
        self.table.setAccessibleName("Sources")
        layout.addWidget(self.table)
        self.attach = QCheckBox("Store as point data 'size_field'")
        layout.addWidget(self.attach)
        self.evaluate_button = QPushButton("Evaluate on mesh")
        self.evaluate_button.clicked.connect(self.evaluate)
        layout.addWidget(self.evaluate_button)
        self.refine_button = QPushButton("Refine cells longer than the field")
        self.refine_button.clicked.connect(self.refine)
        layout.addWidget(self.refine_button)
        self.coarsen_button = QPushButton("Coarsen cells shorter than the field")
        self.coarsen_button.clicked.connect(self.coarsen)
        layout.addWidget(self.coarsen_button)
        self.add_picked = QPushButton("Add a source at the last click")
        self.add_picked.clicked.connect(self.add_source_at_click)
        layout.addWidget(self.add_picked)
        self.pick_a = QPushButton("Point A = last picked point")
        self.pick_a.clicked.connect(lambda: self.use_picked(self.a))
        layout.addWidget(self.pick_a)
        self.pick_b = QPushButton("Point B = last picked point")
        self.pick_b.clicked.connect(lambda: self.use_picked(self.b))
        layout.addWidget(self.pick_b)
        self.remesh_button = QPushButton("Remesh to the field")
        self.remesh_button.clicked.connect(self.remesh)
        layout.addWidget(self.remesh_button)
        self.show_button = QPushButton("Show sources in viewport")
        self.show_button.clicked.connect(self.show_sources)
        layout.addWidget(self.show_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def add_source(self):
        try:
            a = _vec(self.a.text())
            args = (self.size.value(), self.radius.value(), self.growth.value())
            if self.kind.currentText() == "line":
                src = LineSource(a, _vec(self.b.text()), *args)
            else:
                src = Source(a, *args)
        except ValueError as exc:
            self.status.setText(f"Invalid source: {exc}")
            return None
        self.sources.append(src)
        self._fill()
        return src

    def show_sources(self):
        """Mark the sources over the model: crosses for points, segments for
        lines."""
        scene = getattr(self.window, "scene", None)
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        if not self.sources:
            scene.show_overlay_lines(None)
            self.status.setText("Add a source first")
            return 0
        pts, segs = source_segments(self.sources)
        n = scene.show_overlay_lines(pts, segs, color=(1.0, 0.7, 0.1))
        self.status.setText(f"Marked {len(self.sources)} source(s)")
        return n

    def clear(self):
        self.sources.clear()
        self._fill()

    def _fill(self):
        self.table.setRowCount(len(self.sources))
        for r, s in enumerate(self.sources):
            kind = "line" if isinstance(s, LineSource) else "point"
            for c, t in enumerate(
                (kind, f"{s.size:g}", f"{s.radius:g}", f"{s.growth:g}")
            ):
                self.table.setItem(r, c, QTableWidgetItem(t))

    def use_picked(self, edit):
        """Put the last click's world position into a source point field."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.status.setText("Click a point on the model first")
            return None
        edit.setText(" ".join(f"{float(c):.9g}" for c in pos))
        self.status.setText(f"Source point set to {edit.text()}")
        return list(pos)

    def add_source_at_click(self):
        """Add a point source of the size, radius and growth above at the last
        clicked point of the model, in one step. A line source needs both
        ends, so it still uses the point fields."""
        if self.kind.currentText() == "line":
            self.status.setText("A line source needs both ends: use Point A and B")
            return None
        if self.use_picked(self.a) is None:
            return None
        return self.add_source()

    # -- dragging the sources with the mouse ------------------------------
    def handles(self):
        """Every draggable end as ``(source index, "a" or "b", position)``:
        a point source has one, a line source two."""
        out = []
        for i, src in enumerate(self.sources):
            out.append((i, "a", src.point))
            if hasattr(src, "b"):
                out.append((i, "b", src.b))
        return out

    @staticmethod
    def _to_display(renderer, p):
        renderer.SetWorldPoint(float(p[0]), float(p[1]), float(p[2]), 1.0)
        renderer.WorldToDisplay()
        return renderer.GetDisplayPoint()

    def grab_source(self, x, y, radius=12.0):
        """The handle ``(index, end)`` of the source end nearest display
        ``(x, y)`` within ``radius`` pixels, or ``None``."""
        scene = getattr(self.window, "scene", None)
        if scene is None:
            return None
        best, best_d = None, float(radius)
        for i, end, pos in self.handles():
            px, py, _ = self._to_display(scene.renderer, pos)
            dist = ((px - x) ** 2 + (py - y) ** 2) ** 0.5
            if dist <= best_d:
                best, best_d = (i, end), dist
        return best

    def drag_source(self, handle, x, y):
        """Move one source end to display ``(x, y)`` in the plane of the
        view through its current position (its depth is kept), then redraw the
        markers. Returns the new world position."""
        import numpy as np

        scene = getattr(self.window, "scene", None)
        if scene is None or handle is None:
            return None
        i, end = handle
        src = self.sources[i]
        current = src.b if end == "b" else src.point
        _, _, depth = self._to_display(scene.renderer, current)
        scene.renderer.SetDisplayPoint(float(x), float(y), depth)
        scene.renderer.DisplayToWorld()
        w = scene.renderer.GetWorldPoint()
        new = np.array(w[:3], float) / (w[3] or 1.0)
        if end == "b":
            src.b = new
        else:
            src.point = new
        self._fill()
        self.show_sources()
        self.status.setText(
            f"Source {i + 1} end {end} moved to " + " ".join(f"{c:.4g}" for c in new)
        )
        return new

    def remesh(self):
        """Rebuild a triangle surface or tetrahedral volume at the field's
        size, finer or coarser."""
        try:
            rep = self.window.session.remesh_to_size_field(
                self.sources, self.background.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot remesh: {exc}")
            return None
        self.status.setText(
            f"Remeshed {rep['before']} -> {rep['after']} cell(s) "
            + f"(field asks for about {rep['target']})"
        )
        return rep

    def coarsen(self):
        """Decimate a triangle surface towards the size field."""
        try:
            rep = self.window.session.coarsen_to_size_field(
                self.sources, self.background.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot coarsen: {exc}")
            return None
        if rep["after"] >= rep["before"]:
            self.status.setText("The surface is already as coarse as the field")
        else:
            self.status.setText(
                f"Coarsened {rep['before']} -> {rep['after']} cell(s) "
                + f"(target {rep['target']})"
            )
        return rep

    def refine(self):
        """Refine the cells that are longer than the field asks for."""
        try:
            rep = self.window.session.refine_to_size_field(
                self.sources, self.background.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot refine: {exc}")
            return None
        if not rep["history"]:
            self.status.setText("Every cell already meets the size field")
        else:
            self.status.setText(
                f"Refined {rep['before']} -> {rep['after']} cell(s) in "
                + f"{len(rep['history'])} cycle(s)"
            )
        return rep

    def evaluate(self):
        try:
            rep = self.window.session.evaluate_size_field(
                self.sources, self.background.value(), attach=self.attach.isChecked()
            )
        except Exception as exc:  # no document
            self.status.setText(f"Cannot evaluate: {exc}")
            return None
        warn = " (abrupt: above 1.5)" if rep["gradation"] > 1.5 else ""
        self.status.setText(
            f"Sizes {rep['minimum']:.4g} to {rep['maximum']:.4g}; "
            f"gradation {rep['gradation']:.3g}{warn}; about {rep['cells']:.0f} cells"
        )
        return rep
