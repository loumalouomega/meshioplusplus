"""Probe a point field along a polyline path."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSlider,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .curve_dock import _Plot
from .parameter_help import parameter
from .tool_panels import section


class ProbeDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Path probe", window)
        self.setObjectName("probeDock")
        self.window = window
        self.result = None
        self._shown_path = None
        self._path_plot = self.probe
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("Path vertices, one 'x y z' per line"))
        self.vertices = QPlainTextEdit("0 0 0\n1 0 0")
        self.vertices.textChanged.connect(self._invalidate_handles)
        self.vertices.setMaximumHeight(80)
        self.vertices.setAccessibleName("Path vertices")
        layout.addWidget(self.vertices)
        self.field = QComboBox()
        self.field.setAccessibleName("Point field")
        inputs = QFormLayout()
        layout.addLayout(inputs)
        parameter(inputs, "Point field", self.field)
        self.samples = QSpinBox()
        self.samples.setRange(2, 100000)
        self.samples.setValue(50)
        self.samples.setAccessibleName("Samples")
        parameter(inputs, "Samples", self.samples)
        options0 = section(layout, "Sampling options")
        self.mode = QComboBox()
        self.mode.addItems(("samples", "spacing", "segment", "angle"))
        self.mode.setAccessibleName("Sampling")
        options0.addWidget(self.mode)
        self.spacing = QDoubleSpinBox()
        self.spacing.setDecimals(6)
        self.spacing.setRange(1e-9, 1e9)
        self.spacing.setValue(0.1)
        self.spacing.setAccessibleName(
            "Spacing (length, or degrees for angle sampling)"
        )
        options0.addWidget(self.spacing)
        self.centre = QLineEdit()
        self.centre.setAccessibleName("Angle sampling centre")
        self.centre.setPlaceholderText(
            "angle centre: x y z (empty = mean of the vertices)"
        )
        options0.addWidget(self.centre)
        self.corners = QCheckBox("Sample every vertex exactly")
        options0.addWidget(self.corners)
        self.refresh_button = QPushButton("Refresh fields")
        self.refresh_button.clicked.connect(self.refresh)
        self.position = QSlider(Qt.Horizontal)
        self.position.setRange(0, 1000)
        self.position.setAccessibleName("Probe position along the path")
        self.position.valueChanged.connect(lambda v: self.move_probe(v / 1000.0))
        self.probe_button = QPushButton("Probe")
        self.probe_button.clicked.connect(self.probe)
        self.pick_button = QPushButton("Append the last picked point")
        self.pick_button.clicked.connect(self.append_picked)
        self.cut_origin = QLineEdit("0 0 0")
        self.cut_origin.setAccessibleName("Cut plane origin")
        self.cut_normal = QLineEdit("0 0 1")
        self.cut_normal.setAccessibleName("Cut plane normal")
        self.cut_button = QPushButton("Take the path from the plane cut of the surface")
        self.cut_button.clicked.connect(self.path_from_cut)
        self.feature_angle = QDoubleSpinBox()
        self.feature_angle.setRange(0.0, 180.0)
        self.feature_angle.setValue(30.0)
        self.feature_angle.setAccessibleName("Feature angle")
        self.feature_button = QPushButton("Take the path from the sharp edges")
        self.feature_button.clicked.connect(self.path_from_features)
        self.circle_button = QPushButton(
            "Replace the vertices by a circle through the first three"
        )
        self.circle_button.clicked.connect(self.fit_circle)
        self.circle_full = QCheckBox("Closed circle")
        self.show_button = QPushButton("Show path in viewport")
        self.show_button.setToolTip(
            "Choose Handles to drag the displayed vertices and update the plot."
        )
        self.show_button.clicked.connect(self.show_path)
        options0.addWidget(self.refresh_button)
        layout.addWidget(self.pick_button)
        options1 = section(layout, "Build from geometry")
        options1.addWidget(self.cut_origin)
        options1.addWidget(self.cut_normal)
        options1.addWidget(self.cut_button)
        options1.addWidget(self.feature_angle)
        options1.addWidget(self.feature_button)
        options1.addWidget(self.circle_full)
        options1.addWidget(self.circle_button)
        layout.addWidget(self.show_button)
        layout.addWidget(self.probe_button)
        layout.addWidget(QLabel("Move the probe along the path"))
        layout.addWidget(self.position)
        options2 = section(layout, "Gauge arrays and vectors")
        self.offsets = QLineEdit("0, 0.1, -0.1")
        self.offsets.setAccessibleName("Gauge offsets")
        options2.addWidget(self.offsets)
        self.gauge_button = QPushButton("Probe a gauge array at these offsets")
        self.gauge_button.clicked.connect(self.probe_gauges)
        options2.addWidget(self.gauge_button)
        self.vector_field = QComboBox()
        self.vector_field.setAccessibleName("Vector field")
        options2.addWidget(self.vector_field)
        self.component = QComboBox()
        self.component.addItems(("tangent", "normal", "magnitude"))
        self.component.setAccessibleName("Vector component")
        options2.addWidget(self.component)
        self.vector_button = QPushButton("Probe the vector component along the path")
        self.vector_button.clicked.connect(self.probe_vector)
        options2.addWidget(self.vector_button)
        options3 = section(layout, "Interval bounds")
        self.interval_from = QDoubleSpinBox()
        self.interval_from.setDecimals(6)
        self.interval_from.setRange(0.0, 1e9)
        self.interval_from.setAccessibleName("Interval start")
        self.interval_to = QDoubleSpinBox()
        self.interval_to.setDecimals(6)
        self.interval_to.setRange(0.0, 1e9)
        self.interval_to.setValue(1.0)
        self.interval_to.setAccessibleName("Interval end")
        options3.addWidget(self.interval_from)
        options3.addWidget(self.interval_to)
        self.interval_button = QPushButton("Highlight the chart interval on the path")
        self.interval_button.clicked.connect(self.highlight_interval)
        options3.addWidget(self.interval_button)
        options4 = section(layout, "Time history")
        self.history_point = QLineEdit("0 0 0")
        self.history_point.setAccessibleName("History point")
        options4.addWidget(self.history_point)
        self.history_mode = QComboBox()
        self.history_mode.addItems(("spatial", "material", "element"))
        self.history_mode.setAccessibleName("History probe kind")
        options4.addWidget(self.history_mode)
        self.history_button = QPushButton("Probe through the time steps")
        self.history_button.clicked.connect(self.probe_history)
        options4.addWidget(self.history_button)
        self.plot = _Plot()
        layout.insertWidget(layout.indexOf(self.probe_button) + 1, self.plot)
        options5 = section(layout, "Export samples")
        self.plot.range_selected.connect(self.select_interval)
        self.path = QLineEdit()
        self.csv_unit = QLineEdit()
        self.csv_unit.setPlaceholderText("CSV unit (blank keeps source)")
        self.csv_unit.setAccessibleName("CSV unit")
        options5.addWidget(self.csv_unit)
        self.path.setPlaceholderText("probe.csv")
        self.path.setAccessibleName("Probe file")
        options5.addWidget(self.path)
        self.export_button = QPushButton("Export CSV")
        self.export_button.clicked.connect(self.export)
        options5.addWidget(self.export_button)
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
        self.vector_field.clear()
        self.vector_field.addItems(
            sorted(
                k for k, v in doc.mesh.point_data.items() if getattr(v, "ndim", 1) == 2
            )
        )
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

    def path_from_cut(self, rank=0):
        """Load the vertices from the ``rank``-th longest line in which the
        plane cuts the active document's surface cells."""
        from ..paths import plane_cut_paths

        try:

            def vec(text):
                w = [float(x) for x in text.replace(",", " ").split()]
                if len(w) != 3:
                    raise ValueError("the plane needs three numbers per vector")
                return w

            mesh = self.window.session._require(None).mesh
            rings = [
                r for b in mesh.cells if b.dim == 2 for r in np.asarray(b.data).tolist()
            ]
            lines = plane_cut_paths(
                mesh.points,
                rings,
                vec(self.cut_origin.text()),
                vec(self.cut_normal.text()),
            )
        except Exception as exc:
            self.status.setText(f"Cannot cut: {exc}")
            return None
        if not lines or rank >= len(lines):
            self.status.setText("The plane does not cut the surface")
            return None
        line = lines[rank]
        self.vertices.setPlainText(
            "\n".join(" ".join(f"{float(c):.9g}" for c in p) for p in line)
        )
        closed = bool(np.allclose(line[0], line[-1]))
        self.status.setText(
            f"Path of {len(line)} vertices from the cut "
            f"({len(lines)} line(s) found, {'closed' if closed else 'open'})"
        )
        return line

    def path_from_features(self, rank=0):
        """Load the vertices from the ``rank``-th longest chain of sharp edges
        (faces meeting at more than the feature angle, or free edges)."""
        from ..paths import feature_edge_paths

        try:
            mesh = self.window.session._require(None).mesh
            rings = [
                r for b in mesh.cells if b.dim == 2 for r in np.asarray(b.data).tolist()
            ]
            lines = feature_edge_paths(mesh.points, rings, self.feature_angle.value())
        except Exception as exc:
            self.status.setText(f"Cannot follow the edges: {exc}")
            return None
        if not lines or rank >= len(lines):
            self.status.setText("The surface has no sharp edge at this angle")
            return None
        line = lines[rank]
        self.vertices.setPlainText(
            "\n".join(" ".join(f"{float(c):.9g}" for c in p) for p in line)
        )
        closed = bool(np.allclose(line[0], line[-1]))
        self.status.setText(
            f"Path of {len(line)} vertices along sharp edges "
            f"({len(lines)} chain(s) found, {'closed' if closed else 'open'})"
        )
        return line

    def fit_circle(self):
        """Replace the vertex list by points on the circle through its first
        three vertices (an arc through the middle one, or the closed circle)."""
        from ..paths import circle_through

        try:
            rows = self._vertices()
            if len(rows) < 3:
                raise ValueError("a circle needs three vertices")
            pts, centre, radius = circle_through(
                rows[0],
                rows[1],
                rows[2],
                self.samples.value(),
                self.circle_full.isChecked(),
            )
        except ValueError as exc:
            self.status.setText(f"Cannot fit a circle: {exc}")
            return None
        self.vertices.setPlainText(
            "\n".join(" ".join(f"{float(c):.9g}" for c in p) for p in pts)
        )
        self.status.setText(
            f"Circle of radius {radius:.6g} about "
            f"({centre[0]:.4g}, {centre[1]:.4g}, {centre[2]:.4g}); "
            f"{len(pts)} vertices"
        )
        return dict(points=pts, centre=centre, radius=radius)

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
            self._shown_path = rows
            return scene.show_overlay_lines(
                rows, segs, color=(1.0, 0.4, 0.8), handles=True
            )
        except ValueError as exc:
            self.status.setText(f"Cannot show path: {exc}")
            return None

    def _invalidate_handles(self):
        self._shown_path = None

    def _active_path(self):
        """Only grab the displayed path while it still matches the editor."""
        scene = getattr(self.window, "scene", None)
        if getattr(scene, "overlay_handles", None) is self._shown_path:
            return self._shown_path
        return None

    def grab_source(self, x, y):
        from .. import viewport_drag as vd

        rows = self._active_path()
        if rows is None:
            return None
        closed = len(rows) > 2 and rows[0] == rows[-1]
        index = vd.nearest_handle(
            self.window.scene.renderer, enumerate(rows[:-1] if closed else rows), x, y
        )
        if index is not None:
            return index, closed
        return None

    def drag_source(self, handle, x, y):
        """Keep depth and, for a closed path, move both copies of the seam."""
        from .. import viewport_drag as vd

        rows = self._active_path()
        if rows is None:
            return None
        index, closed = handle
        point = vd.move_in_view_plane(self.window.scene.renderer, rows[index], x, y)
        if not np.isfinite(point).all():
            return None
        lines = self.vertices.toPlainText().split("\n")
        indices = [i for i, line in enumerate(lines) if line.replace(",", " ").strip()]
        lines[indices[index]] = " ".join(str(float(c)) for c in point)
        if closed and index == 0:
            lines[indices[-1]] = lines[indices[0]]
        self.vertices.setPlainText("\n".join(lines))
        self.show_path()
        self.result = None
        if self._path_plot() is None:
            self.plot.curves = []
            self.plot.update()
        return point

    def select_interval(self, low, high):
        """A drag across the chart picks the arc-length interval: it fills the
        interval boxes and highlights it on the path."""
        self.interval_from.setValue(float(low))
        self.interval_to.setValue(float(high))
        return self.highlight_interval()

    def highlight_interval(self):
        """Draw the part of the path between two arc lengths in yellow and
        summarise the probed values inside it."""
        from ..paths import Path

        if self.result is None or "points" not in self.result:
            self.status.setText("Probe a path first")
            return None
        r = self.result
        lo, hi = sorted((self.interval_from.value(), self.interval_to.value()))
        hi = min(hi, float(r["s"][-1]))
        if not lo < hi:
            self.status.setText("The interval is empty or beyond the path")
            return None
        inside = (r["s"] >= lo - 1e-12) & (r["s"] <= hi + 1e-12)
        # The interval follows the polyline, so the vertices inside it are kept.
        path = Path(self._vertices())
        knots = np.unique(
            np.concatenate([[lo, hi], path.s[(path.s > lo) & (path.s < hi)]])
        )
        line = path.at(knots)
        scene = getattr(self.window, "scene", None)
        if scene is not None:
            scene.show_overlay_lines(
                line, [[i, i + 1] for i in range(len(line) - 1)], color=(1.0, 0.9, 0.1)
            )
        vals = r["value"][inside]
        self.interval = dict(
            start=lo,
            end=hi,
            samples=int(inside.sum()),
            points=line,
            minimum=float(vals.min()) if len(vals) else None,
            maximum=float(vals.max()) if len(vals) else None,
            mean=float(vals.mean()) if len(vals) else None,
        )
        iv = self.interval
        self.status.setText(
            f"s {lo:.6g} to {hi:.6g}: {iv['samples']} sample(s)"
            + (
                ""
                if iv["mean"] is None
                else f", value {iv['minimum']:.6g} to {iv['maximum']:.6g}, "
                f"mean {iv['mean']:.6g}"
            )
        )
        return self.interval

    def move_probe(self, fraction):
        """Place a moving probe at ``fraction`` (0..1) of the probed path:
        a cross is drawn there in the viewport and its value is reported."""
        res = self.result
        if res is None:
            self.status.setText("Probe a path first")
            return None
        i = int(round(min(max(fraction, 0.0), 1.0) * (len(res["s"]) - 1)))
        at = np.asarray(res["points"][i], float)
        scene = getattr(self.window, "scene", None)
        if scene is not None:
            path = np.asarray(res["points"], float)
            size = 0.02 * max(float(res["length"]), 1e-9)
            cross = np.array(
                [at + e * size for e in np.vstack([np.eye(3), -np.eye(3)])]
            )
            pts = np.vstack([path, cross])
            segs = [[k, k + 1] for k in range(len(path) - 1)]
            n = len(path)
            segs += [[n, n + 3], [n + 1, n + 4], [n + 2, n + 5]]
            scene.show_overlay_lines(pts, segs, color=(1.0, 0.4, 0.8))
        self.status.setText(
            f"s = {res['s'][i]:.6g}: {self.field.currentText()} = "
            f"{res['value'][i]:.6g} at ({at[0]:.4g}, {at[1]:.4g}, {at[2]:.4g})"
        )
        return dict(index=i, s=float(res["s"][i]), value=float(res["value"][i]))

    def _centre(self):
        words = self.centre.text().replace(",", " ").split()
        if not words:
            return None
        if len(words) not in (2, 3):
            raise ValueError("the angle centre needs 2 or 3 numbers")
        return [float(w) for w in words] + [0.0] * (3 - len(words))

    def probe(self):
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar point field in the active document")
            return None
        try:
            mode = self.mode.currentText()
            res = self.window.session.probe_path(
                self._vertices(),
                name,
                (
                    self.spacing.value()
                    if mode in ("spacing", "angle")
                    else self.samples.value()
                ),
                mode=mode,
                keep_corners=self.corners.isChecked(),
                centre=self._centre(),
            )
        except Exception as exc:
            self.result = None
            self.status.setText(f"Cannot probe: {exc}")
            return None
        self._path_plot = self.probe
        self.result = res
        # shift the plotted values so the curve is positive for the shared plot
        lo = float(res["value"].min())
        self.plot.curves = [(res["s"], res["value"] - lo, Qt.blue)]
        self.plot.update()
        self.status.setText(
            f"{name}: {res['value'].min():.6g} to {res['value'].max():.6g} over "
            f"length {res['length']:.6g}; {len(res['s'])} sample(s), "
            f"{int(res['corner'].sum())} on a vertex; farthest sample "
            f"{res['distance'].max():.3g} from a node"
        )
        return res

    def probe_gauges(self):
        """Probe the scalar field along the path shifted to each offset."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar point field in the active document")
            return None
        try:
            offsets = [float(w) for w in self.offsets.text().replace(",", " ").split()]
            res = self.window.session.probe_gauges(
                self._vertices(), name, offsets, samples=self.samples.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot probe the gauges: {exc}")
            return None
        lo = min(float(g["value"].min()) for g in res["gauges"])
        colours = (Qt.blue, Qt.red, Qt.darkGreen, Qt.magenta, Qt.darkCyan)
        self.plot.curves = [
            (g["s"], g["value"] - lo, colours[k % len(colours)])
            for k, g in enumerate(res["gauges"])
        ]
        self.plot.update()
        self._path_plot = self.probe_gauges
        self.gauges = res
        self.status.setText(
            f"{len(res['gauges'])} gauge(s) at offsets "
            + ", ".join(f"{o:g}" for o in res["offsets"])
        )
        return res

    def probe_vector(self):
        """Plot a vector field's tangential, normal or magnitude component."""
        name = self.vector_field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            res = self.window.session.probe_path_vector(
                self._vertices(),
                name,
                self.component.currentText(),
                samples=self.samples.value(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot probe the vector: {exc}")
            return None
        lo = float(res["value"].min())
        self.plot.curves = [(res["s"], res["value"] - lo, Qt.darkYellow)]
        self.plot.update()
        self._path_plot = self.probe_vector
        self.result = res
        self.status.setText(
            f"{name} {res['component']}: {res['value'].min():.6g} to "
            f"{res['value'].max():.6g} (positive along the path's direction of travel)"
        )
        return res

    def probe_history(self):
        """Follow one point (fixed or riding on its node) through a series."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar point field in the active document")
            return None
        try:
            words = self.history_point.text().replace(",", " ").split()
            point = [float(w) for w in words] + [0.0] * (3 - len(words))
            res = self.window.session.probe_over_time(
                point[:3], name, self.history_mode.currentText()
            )
        except Exception as exc:
            self.status.setText(f"Cannot probe over time: {exc}")
            return None
        self.history = res
        lo = float(res["value"].min())
        self.plot.curves = [(res["time"], res["value"] - lo, Qt.darkGreen)]
        self.plot.update()
        if res["node"] is None:
            where = ""
        elif isinstance(res["node"], tuple):
            where = f" in element {res['node'][0]}"
        else:
            where = f" at node {res['node']}"
        self.status.setText(
            f"{name}{where}: {res['value'][0]:.6g} at t={res['time'][0]:.6g} to "
            f"{res['value'][-1]:.6g} at t={res['time'][-1]:.6g}; "
            f"{len(res['time'])} step(s)"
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
        from ..field_units import convert, describe, log_conversion

        unit = self.csv_unit.text().strip()
        values = r["value"]
        if unit:
            try:
                source = r["units"]
                target = describe(None, r["field"], unit, basis=source["basis"])
                values = convert(values, source, target)
                log_conversion(self.window.session, r["field"], source, target)
            except (KeyError, ValueError) as exc:
                self.status.setText(str(exc))
                return None
        header = "s,x,y,z,value"
        if "distance" in r:
            header += ",distance_to_node,corner,reason,owner_nodes,weights"
        if unit:
            header += ",unit"
        rows = [header] + [
            ",".join(
                (
                    repr(float(r["s"][i])),
                    *(repr(float(c)) for c in r["points"][i]),
                    repr(float(values[i])),
                    *(
                        (
                            repr(float(r["distance"][i])),
                            str(bool(r["corner"][i])),
                            r["reason"][i],
                            " ".join(str(int(n)) for n in r["nodes"][i]),
                            " ".join(repr(float(w)) for w in r["weights"][i]),
                        )
                        if "distance" in r
                        else ()
                    ),
                    *((unit,) if unit else ()),
                )
            )
            for i in range(len(r["s"]))
        ]
        out = Path(name)
        out.write_text("\n".join(rows) + "\n", encoding="utf-8")
        self.status.setText(f"Wrote {out}")
        return out
