"""Size-field editor: point and line sources over the active document."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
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
from .parameter_help import group, parameter
from .tool_panels import section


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
        form = group(layout, "Source geometry", "points")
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
            if w is self.size:
                sizing = group(layout, "Target lengths", "wire")
            parameter(
                form if w in (self.kind, self.a, self.b) else sizing,
                label,
                w,
                {
                    "Kind": "Point sources refine around one location. Line sources refine along a segment.",
                    "Radius": "Distance from the source over which the target size stays constant.",
                }.get(label),
            )
        self.kind.currentTextChanged.connect(
            lambda kind: form.setRowVisible(self.b, kind == "line")
        )
        form.setRowVisible(self.b, False)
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
        options0 = section(layout, "Local refinement")
        options0.addWidget(self.attach)
        self.evaluate_button = QPushButton("Evaluate on mesh")
        self.evaluate_button.clicked.connect(self.evaluate)
        layout.addWidget(self.evaluate_button)
        self.refine_button = QPushButton("Refine cells longer than the field")
        self.refine_button.clicked.connect(self.refine)
        options0.addWidget(self.refine_button)
        self.coarsen_button = QPushButton("Coarsen cells shorter than the field")
        self.coarsen_button.clicked.connect(self.coarsen)
        options0.addWidget(self.coarsen_button)
        options1 = section(layout, "Pick from the viewport")
        self.add_picked = QPushButton("Add a source at the last click")
        self.add_picked.clicked.connect(self.add_source_at_click)
        options1.addWidget(self.add_picked)
        self.pick_a = QPushButton("Point A = last picked point")
        self.pick_a.clicked.connect(lambda: self.use_picked(self.a))
        options1.addWidget(self.pick_a)
        self.pick_b = QPushButton("Point B = last picked point")
        self.pick_b.clicked.connect(lambda: self.use_picked(self.b))
        options1.addWidget(self.pick_b)
        self.remesh_button = QPushButton("Remesh to the field")
        self.remesh_button.clicked.connect(self.remesh)
        options0.addWidget(self.remesh_button)
        options2 = section(layout, "Export size map")
        self.export_path = QLineEdit()
        self.export_path.setPlaceholderText("sizes.mesh (the sizes go to sizes.sol)")
        self.export_path.setAccessibleName("Size map file")
        options2.addWidget(self.export_path)
        self.export_button = QPushButton("Export the size map for a mesher")
        self.export_button.clicked.connect(self.export_map)
        options2.addWidget(self.export_button)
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

    def drag_handles(self):
        """The draggable ends as ``((source index, "a" or "b"), position)``."""
        return [((i, end), pos) for i, end, pos in self.handles()]

    def grab_source(self, x, y, radius=None):
        """The handle ``(index, end)`` of the source end nearest display
        ``(x, y)`` within ``radius`` pixels, or ``None``."""
        from .. import viewport_drag as vd

        scene = getattr(self.window, "scene", None)
        if scene is None:
            return None
        return vd.nearest_handle(
            scene.renderer, self.drag_handles(), x, y, radius or vd.GRAB_RADIUS
        )

    def drag_source(self, handle, x, y):
        """Move one source end to display ``(x, y)`` in the plane of the
        view through its current position (its depth is kept), then redraw the
        markers. Returns the new world position."""
        from .. import viewport_drag as vd

        scene = getattr(self.window, "scene", None)
        if scene is None or handle is None:
            return None
        i, end = handle
        src = self.sources[i]
        new = vd.move_in_view_plane(
            scene.renderer, src.b if end == "b" else src.point, x, y
        )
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

    def export_map(self):
        """Write the mesh and its size field as a Medit pair for an external
        mesher (MMG reads the ``.sol`` as a size map)."""
        name = self.export_path.text().strip()
        if not name:
            self.status.setText("Enter the .mesh file to write")
            return None
        try:
            rep = self.window.session.export_size_field(
                name, self.sources, self.background.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot export: {exc}")
            return None
        self.status.setText(
            f"Wrote {rep['mesh']} and {rep['sol']}; sizes "
            f"{rep['minimum']:.4g} to {rep['maximum']:.4g}"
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
