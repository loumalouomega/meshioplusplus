"""Parametric sketch editor: parameters, points, constraints, solve."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import sketch_script
from ..sketch_planes import Plane
from .parameter_help import action_icon, group, parameter
from .tool_panels import section


class SketchDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Sketch", window)
        self.setObjectName("sketchDock")
        self.window = window
        self.sketch = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Sketch geometry", "frame")
        self.parameters = self._box(
            form, "Parameters (name = expression)", "w = 4\nh = w / 2"
        )
        self.points = self._box(form, "Points (x y per line)", "0 0\n3 0.2\n3.5 2\n0 2")
        self.constraints = self._box(
            form,
            "Constraints: distance i j value, horizontal i j, vertical i j, "
            "perpendicular a b c d, parallel a b c d, equal a b c d, coincident i j, "
            "radius a b c value (arc through three points), "
            "tangent a b c d e (line a-b touches the arc c d e), fix i",
            "fix 0\nhorizontal 0 1\nvertical 1 2\nhorizontal 2 3\ndistance 0 1 w\n"
            "distance 1 2 h",
        )
        advanced = section(layout, "Arcs and sketch plane")
        form = QFormLayout()
        advanced.addLayout(form)
        self.arcs = self._box(
            form, "Arcs: arc start middle end (point numbers from 0)", ""
        )
        self.normal = QLineEdit("0 0 1")
        self.normal.setAccessibleName("Sketch plane normal")
        parameter(
            form,
            "Plane normal",
            self.normal,
            "Enter three direction components. Use 0 0 1 for the XY plane.",
        )
        self.solve_button = QPushButton("Solve")
        self.solve_button.clicked.connect(self.solve)
        self.create_button = QPushButton("Create outline document")
        action_icon(self.create_button, "project")
        self.create_button.clicked.connect(self.create)
        self.preview_button = QPushButton("Preview in viewport")
        self.preview_button.clicked.connect(self.preview)
        self.pick_button = QPushButton("Add the last picked point")
        self.pick_button.clicked.connect(self.append_picked)
        self.clear_button = QPushButton("Clear preview")
        self.clear_button.clicked.connect(self.clear_preview)
        layout.addWidget(self.solve_button)
        layout.addWidget(self.preview_button)
        layout.addWidget(self.pick_button)
        layout.addWidget(self.clear_button)
        layout.addWidget(self.create_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        layout.addStretch(1)

    def _box(self, layout, label, text):
        edit = QPlainTextEdit(text)
        edit.setMaximumHeight(125 if label.startswith("Constraints") else 82)
        edit.setAccessibleName(label.split(" (")[0].split(":")[0])
        parameter(layout, edit.accessibleName(), edit, label)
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

    def _plane(self):
        n = [float(p) for p in self.normal.text().replace(",", " ").split()]
        if len(n) != 3 or not sum(c * c for c in n) > 0:
            raise ValueError("the plane normal needs three numbers, not all zero")
        u = [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0]
        return Plane([0, 0, 0], u, n)

    def append_picked(self):
        """Add the last click in the viewport as a sketch point, projected
        onto the sketch plane."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.status.setText("Click a point on the model first")
            return None
        try:
            plane = self._plane()
        except ValueError as exc:
            self.status.setText(f"Cannot use the plane: {exc}")
            return None
        d = np.asarray(pos, float) - plane.origin
        xy = (float(d @ plane.u), float(d @ plane.v))
        text = self.points.toPlainText().rstrip("\n")
        row = f"{xy[0]:.9g} {xy[1]:.9g}"
        self.points.setPlainText(f"{text}\n{row}" if text else row)
        self.status.setText(f"Added sketch point {row}")
        return xy

    def drag_handles(self):
        """The sketch points on the sketch plane in world space, keyed by
        their number; none while the plane or the point list is invalid."""
        try:
            plane = self._plane()
            rows = [
                [float(v) for v in line.replace(",", " ").split()]
                for line in self.points.toPlainText().splitlines()
                if line.strip()
            ]
            return [
                (i, plane.origin + x * plane.u + y * plane.v)
                for i, (x, y) in enumerate(rows)
            ]
        except ValueError:
            return []

    def grab_source(self, x, y, radius=None):
        """The number of the sketch point nearest display ``(x, y)``."""
        from .. import viewport_drag as vd

        scene = getattr(self.window, "scene", None)
        if scene is None:
            return None
        return vd.nearest_handle(
            scene.renderer, self.drag_handles(), x, y, radius or vd.GRAB_RADIUS
        )

    def drag_source(self, handle, x, y):
        """Move sketch point ``handle`` to display ``(x, y)``, project it onto
        the sketch plane, write it back and solve again, so the constraints
        move the rest of the outline with it. Returns the new plane
        coordinates."""
        from .. import viewport_drag as vd

        scene = getattr(self.window, "scene", None)
        current = dict(self.drag_handles()).get(handle)
        if scene is None or current is None:
            return None
        plane = self._plane()
        world = vd.move_in_view_plane(scene.renderer, current, x, y)
        d = world - plane.origin
        xy = (float(d @ plane.u), float(d @ plane.v))
        lines = [ln for ln in self.points.toPlainText().splitlines() if ln.strip()]
        lines[handle] = f"{xy[0]:.9g} {xy[1]:.9g}"
        self.points.setPlainText("\n".join(lines))
        if self.solve() is not None:
            self.preview()
        return xy

    def _geometry(self):
        plane = self._plane()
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
