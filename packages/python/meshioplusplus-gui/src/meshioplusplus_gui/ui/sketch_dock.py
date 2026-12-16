"""Parametric sketch editor: parameters, points, constraints, solve."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import sketch_script
from ..sketch_planes import Plane


class SketchDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Sketch", window)
        self.setObjectName("sketchDock")
        self.window = window
        self.sketch = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.parameters = self._box(
            layout, "Parameters (name = expression)", "w = 4\nh = w / 2"
        )
        self.points = self._box(
            layout, "Points (x y per line)", "0 0\n3 0.2\n3.5 2\n0 2"
        )
        self.constraints = self._box(
            layout,
            "Constraints: distance i j value, horizontal i j, vertical i j, "
            "perpendicular a b c d, parallel a b c d, equal a b c d, coincident i j, "
            "radius a b c value (arc through three points), "
            "tangent a b c d e (line a-b touches the arc c d e), fix i",
            "fix 0\nhorizontal 0 1\nvertical 1 2\nhorizontal 2 3\ndistance 0 1 w\n"
            "distance 1 2 h",
        )
        self.arcs = self._box(
            layout, "Arcs: arc start middle end (point numbers from 0)", ""
        )
        self.normal = QLineEdit("0 0 1")
        self.normal.setAccessibleName("Sketch plane normal")
        layout.addWidget(self.normal)
        self.solve_button = QPushButton("Solve")
        self.solve_button.clicked.connect(self.solve)
        self.create_button = QPushButton("Create outline document")
        self.create_button.clicked.connect(self.create)
        self.preview_button = QPushButton("Preview in viewport")
        self.preview_button.clicked.connect(self.preview)
        self.clear_button = QPushButton("Clear preview")
        self.clear_button.clicked.connect(self.clear_preview)
        layout.addWidget(self.solve_button)
        layout.addWidget(self.preview_button)
        layout.addWidget(self.clear_button)
        layout.addWidget(self.create_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def _box(self, layout, label, text):
        layout.addWidget(QLabel(label))
        edit = QPlainTextEdit(text)
        edit.setMaximumHeight(80)
        edit.setAccessibleName(label.split(" (")[0].split(":")[0])
        layout.addWidget(edit)
        return edit

    def solve(self):
        try:
            sk = sketch_script.build(
                self.points.toPlainText(),
                self.constraints.toPlainText(),
                self.parameters.toPlainText(),
            )
        except (ValueError, KeyError) as exc:
            self.sketch = None
            self.status.setText(f"Invalid sketch: {exc}")
            return None
        report = sk.solve()
        self.sketch = sk
        bad = sk.conflicting()
        self.points.setPlainText("\n".join(f"{x:.9g} {y:.9g}" for x, y in sk.points))
        text = (
            "Solved" if report["converged"] else "Not converged"
        ) + f"; {report['dof']} degree(s) of freedom left"
        if bad:
            text += f"; conflicting constraint line(s): {[b + 1 for b in bad]}"
        self.status.setText(text)
        return report

    def _geometry(self):
        n = [float(p) for p in self.normal.text().replace(",", " ").split()]
        u = [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0]
        plane = Plane([0, 0, 0], u, n)
        arcs = sketch_script.parse_arcs(
            self.arcs.toPlainText(), len(self.sketch.points)
        )
        return sketch_script.to_geometry(self.sketch.points, arcs, plane)

    def preview(self):
        """Draw the solved outline over the model without creating a
        document."""
        scene = getattr(self.window, "scene", None)
        if self.sketch is None:
            self.status.setText("Solve a valid sketch first")
            return None
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        try:
            pts, cells = self._geometry()
            count = scene.show_overlay_lines(pts, cells)
        except (ValueError, IndexError) as exc:
            self.status.setText(f"Cannot preview: {exc}")
            return None
        self.status.setText(f"Previewing {count} segment(s)")
        return count

    def clear_preview(self):
        scene = getattr(self.window, "scene", None)
        if scene is not None:
            scene.show_overlay_lines(None)

    def create(self):
        if self.sketch is None:
            self.status.setText("Solve a valid sketch first")
            return None
        try:
            n = [float(p) for p in self.normal.text().replace(",", " ").split()]
            u = [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0]
            plane = Plane([0, 0, 0], u, n)
        except (ValueError, IndexError) as exc:
            self.status.setText(f"Invalid plane: {exc}")
            return None
        import meshioplusplus as mio

        try:
            arcs = sketch_script.parse_arcs(
                self.arcs.toPlainText(), len(self.sketch.points)
            )
            pts, cells = sketch_script.to_geometry(self.sketch.points, arcs, plane)
        except ValueError as exc:
            self.status.setText(f"Cannot create: {exc}")
            return None
        doc = self.window.session.add(mio.Mesh(pts, [("line", cells)]), "sketch")
        self.status.setText(f"Created {doc.name} with {len(cells)} line(s)")
        return doc
