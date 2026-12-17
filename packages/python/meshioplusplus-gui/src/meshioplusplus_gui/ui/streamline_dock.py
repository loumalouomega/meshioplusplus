"""Trace streamlines through a vector point field from line seeds."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..streamlines import (
    arrow_marks,
    clip_seeds,
    clip_seeds_to_box,
    clip_seeds_to_region,
    exit_patches,
    group_trajectories,
    patch_centres,
    seeds_in_grid,
    seeds_on_line,
    seeds_on_patch,
    seeds_on_ring,
    trajectory_stats,
)
from .parameter_help import group, parameter
from .tool_panels import section


def _vec(text):
    parts = [float(p) for p in text.replace(",", " ").split()]
    if len(parts) == 2:
        parts.append(0.0)
    if len(parts) != 3:
        raise ValueError("a point needs 2 or 3 numbers")
    return parts


class StreamlineDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Streamlines", window)
        self.setObjectName("streamlineDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Seed placement", "flow")
        self.field = QComboBox()
        self.field.setAccessibleName("Vector field")
        self.start = QLineEdit("0 0 0")
        self.start.setAccessibleName("Seed line start")
        self.end = QLineEdit("0 1 0")
        self.end.setAccessibleName("Seed line end")
        self.count = QSpinBox()
        self.count.setRange(1, 500)
        self.count.setValue(5)
        self.count.setAccessibleName("Seed count")
        self.step = QDoubleSpinBox()
        self.step.setDecimals(6)
        self.step.setRange(1e-9, 1e9)
        self.step.setValue(0.05)
        self.step.setAccessibleName("Step length")
        self.max_steps = QSpinBox()
        self.max_steps.setRange(1, 100000)
        self.max_steps.setValue(500)
        self.max_steps.setAccessibleName("Maximum steps")
        for label, w in (
            ("Field", self.field),
            ("Seed start", self.start),
            ("Seed end", self.end),
            ("Seeds", self.count),
            ("Step", self.step),
            ("Max steps", self.max_steps),
        ):
            if w is self.step:
                form = group(layout, "Integration", "wave")
            parameter(form, label, w)
        options0 = section(layout, "Transient releases")
        form = QFormLayout()
        options0.addLayout(form)
        self.release = QLineEdit()
        self.release.setAccessibleName("Release time")
        self.release.setPlaceholderText("first (or last) recorded time")
        parameter(form, "Release time", self.release)
        self.backward = QCheckBox("Integrate backward in time")
        form.addRow("", self.backward)
        self.observe = QLineEdit()
        self.observe.setAccessibleName("Observation time")
        self.observe.setPlaceholderText("last recorded time")
        parameter(form, "Observe at", self.observe)
        self.releases = QSpinBox()
        self.releases.setRange(2, 1000)
        self.releases.setValue(20)
        self.releases.setAccessibleName("Particles released per seed")
        parameter(form, "Releases", self.releases)
        options1 = section(layout, "Seed shape and clipping")
        form = QFormLayout()
        options1.addLayout(form)
        self.streak_button = QPushButton("Trace streaklines (transient series)")
        self.streak_button.clicked.connect(self.trace_streaklines)
        self.pathline_button = QPushButton("Trace pathlines (transient series)")
        self.pathline_button.clicked.connect(self.trace_pathlines)
        self.shape = QComboBox()
        self.shape.addItems(("line", "ring", "patch", "grid"))
        self.shape.setAccessibleName("Seed shape")
        parameter(form, "Seed shape", self.shape)
        self.clip = QCheckBox("Keep only seeds near the mesh")
        form.addRow("", self.clip)
        self.clip_to = QLineEdit()
        self.clip_to.setAccessibleName("Clip seeds to")
        self.clip_to.setPlaceholderText("region name, or box x0 y0 z0 x1 y1 z1")
        parameter(form, "Clip seeds to", self.clip_to)
        self.ring_radius = QDoubleSpinBox()
        self.ring_radius.setRange(1e-9, 1e9)
        self.ring_radius.setDecimals(6)
        self.ring_radius.setValue(0.5)
        self.ring_radius.setAccessibleName("Ring radius")
        parameter(form, "Ring radius", self.ring_radius)
        self.shape.currentTextChanged.connect(
            lambda shape: form.setRowVisible(self.ring_radius, shape == "ring")
        )
        form.setRowVisible(self.ring_radius, False)
        self.pick_start = QPushButton("Seed start = last picked point")
        self.pick_start.clicked.connect(lambda: self.use_picked(self.start))
        self.pick_end = QPushButton("Seed end = last picked point")
        self.pick_end.clicked.connect(lambda: self.use_picked(self.end))
        self.tube_colour = QComboBox()
        self.tube_colour.addItems(("speed", "residence_time", "time"))
        self.tube_colour.setAccessibleName("Tube colour")
        self.tube_radius = QDoubleSpinBox()
        self.tube_radius.setDecimals(6)
        self.tube_radius.setRange(1e-9, 1e9)
        self.tube_radius.setValue(0.03)
        self.tube_radius.setAccessibleName("Tube radius")
        self.ribbon_button = QPushButton("Add the lines as flat ribbons")
        self.ribbon_button.clicked.connect(self.make_ribbons)
        self.tube_button = QPushButton("Show the lines as coloured tubes")
        self.tube_button.clicked.connect(self.show_tubes)
        self.vortex_method = QComboBox()
        self.vortex_method.addItems(("green-gauss", "least-squares"))
        self.vortex_method.setAccessibleName("Derivative method")
        self.vortex_button = QPushButton("Add vorticity, Q and lambda2 to the mesh")
        self.vortex_button.clicked.connect(self.add_vortex)
        self.arrow_spacing = QDoubleSpinBox()
        self.arrow_spacing.setDecimals(6)
        self.arrow_spacing.setRange(1e-9, 1e9)
        self.arrow_spacing.setValue(0.5)
        self.arrow_spacing.setAccessibleName("Arrow spacing")
        self.arrow_button = QPushButton(
            "Mark the direction with arrows at this spacing"
        )
        self.arrow_button.clicked.connect(self.show_arrows)
        self.exit_button = QPushButton("Group the lines by exit patch")
        self.exit_button.clicked.connect(self.group_by_exit_patch)
        self.preview_button = QPushButton("Preview the seeds in the viewport")
        self.preview_button.clicked.connect(self.preview_seeds)
        self.refresh_button = QPushButton("Refresh fields")
        self.refresh_button.clicked.connect(self.refresh)
        self.trace_button = QPushButton("Trace")
        self.trace_button.clicked.connect(self.trace)
        layout.addWidget(self.refresh_button)
        layout.addWidget(self.pick_start)
        layout.addWidget(self.pick_end)
        layout.addWidget(self.preview_button)
        options2 = section(layout, "Flow visualisation")
        options2.addWidget(self.exit_button)
        options2.addWidget(self.arrow_spacing)
        options2.addWidget(self.arrow_button)
        options2.addWidget(self.vortex_method)
        options2.addWidget(self.vortex_button)
        options2.addWidget(self.tube_colour)
        options2.addWidget(self.tube_radius)
        options2.addWidget(self.tube_button)
        options2.addWidget(self.ribbon_button)
        layout.addWidget(self.trace_button)
        options3 = section(layout, "Particle paths")
        options3.addWidget(self.pathline_button)
        options3.addWidget(self.streak_button)
        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(
            ("Line", "Points", "Length", "Duration", "Stopped")
        )
        self.table.setAccessibleName("Trajectories")
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.itemSelectionChanged.connect(
            lambda: self.highlight(self.table.currentRow())
        )
        layout.addWidget(self.table)
        self.rows = []
        self.lines_doc = None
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
            k for k, v in doc.mesh.point_data.items() if getattr(v, "ndim", 1) == 2
        )
        self.field.addItems(names)
        return names

    def inspect(self, doc, reasons=None):
        """List each traced line with its length, duration and stop reason."""
        mesh = doc.mesh
        times = mesh.point_data.get("time")
        self.lines_doc = doc.name
        self.rows = trajectory_stats(mesh.points, mesh.cells[0].data, reasons, times)
        self.table.setRowCount(len(self.rows))
        for r, row in enumerate(self.rows):
            dur = "" if row["duration"] is None else f"{row['duration']:.6g}"
            for c, text in enumerate(
                (
                    str(row["index"] + 1),
                    str(row["points"]),
                    f"{row['length']:.6g}",
                    dur,
                    row["reason"] or "",
                )
            ):
                self.table.setItem(r, c, QTableWidgetItem(text))
        return self.rows

    def groups(self):
        """The trajectories grouped by their stop reason."""
        return group_trajectories(self.rows)

    def group_by_exit_patch(self, source=None, within=None):
        """Group the listed lines by the named boundary patch of ``source``
        (the document traced in by default) nearest to where each ended;
        ends farther than ``within`` from every patch are ``none``. Returns
        ``{patch: [line indices]}`` and writes the patch into the table."""
        if not self.rows:
            return {}
        name = source or getattr(self, "traced_in", None)
        doc = self.window.session.documents.get(name) if name else None
        if doc is None:
            doc = self.window.session.document()
        patches = patch_centres(doc.mesh)
        if not patches:
            self.status.setText("The document has no named boundary patch")
            return {}
        result = exit_patches([r["end"] for r in self.rows], patches, within)
        groups = {}
        for row, (patch, dist) in zip(self.rows, result):
            row["patch"] = patch
            groups.setdefault(patch, []).append(row["index"])
        for r, row in enumerate(self.rows):
            self.table.setItem(
                r, 4, QTableWidgetItem(f"{row['reason'] or ''} -> {row['patch']}")
            )
        self.status.setText(
            "; ".join(f"{p}: {len(v)}" for p, v in sorted(groups.items()))
        )
        return groups

    def add_vortex(self):
        """Attach vorticity magnitude, Q and lambda2 of the chosen field."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            res = self.window.session.add_vortex_fields(
                name, method=self.vortex_method.currentText()
            )
        except Exception as exc:
            self.status.setText(f"Cannot add the vortex fields: {exc}")
            return None
        self.status.setText(
            f"Added {', '.join(res['arrays'])} from {res['field']} "
            f"({res['association']}, {res['method']}); "
            f"{res['skipped']} cell(s) skipped, {res['fallback']} fell back"
        )
        return res

    def show_arrows(self):
        """Draw an arrowhead every ``spacing`` length units along the last
        traced lines, pointing the way they were traced."""
        scene = getattr(self.window, "scene", None)
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        doc = self.window.session.documents.get(self.lines_doc)
        if doc is None:
            self.status.setText("Trace some lines first")
            return None
        verts, segs, tips = arrow_marks(
            doc.mesh.points, doc.mesh.cells[0].data, self.arrow_spacing.value()
        )
        if not len(tips):
            self.status.setText("The lines are shorter than the arrow spacing")
            scene.show_overlay_lines(None)
            return 0
        scene.show_overlay_lines(verts, segs, color=(1.0, 0.6, 0.1))
        self.status.setText(
            f"{len(tips)} arrow(s) every {self.arrow_spacing.value():g}"
        )
        return len(tips)

    def make_ribbons(self):
        """Add the last traced lines as a triangle-strip document of ribbons
        (as wide as the tube diameter) that carries the lines' point data."""
        import meshioplusplus as mio

        from ..streamlines import ribbon_mesh

        doc = self.window.session.documents.get(self.lines_doc)
        if doc is None:
            self.status.setText("Trace some lines first")
            return None
        try:
            verts, tris, src = ribbon_mesh(
                doc.mesh.points, doc.mesh.cells[0].data, 2 * self.tube_radius.value()
            )
        except ValueError as exc:
            self.status.setText(f"Cannot make ribbons: {exc}")
            return None
        if not len(tris):
            self.status.setText("No line is long enough for a ribbon")
            return None
        data = {k: np.asarray(v)[src] for k, v in doc.mesh.point_data.items()}
        added = self.window.session.add(
            mio.Mesh(verts, [("triangle", tris)], point_data=data), "ribbons"
        )
        self.status.setText(f"Added {len(tris)} ribbon triangle(s) as {added.name}")
        return len(tris)

    def show_tubes(self):
        """Draw the last traced lines as tubes coloured by speed, residence
        time or release time (whichever the lines carry)."""
        scene = getattr(self.window, "scene", None)
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        doc = self.window.session.documents.get(self.lines_doc)
        if doc is None:
            self.status.setText("Trace some lines first")
            return None
        name = self.tube_colour.currentText()
        data = doc.mesh.point_data.get(name)
        if data is None:
            self.status.setText(f"The lines carry no '{name}' to colour by")
            return None
        n = scene.show_tubes(
            doc.mesh.points,
            doc.mesh.cells[0].data,
            self.tube_radius.value(),
            data,
        )
        self.status.setText(f"{n} tube segment(s) coloured by {name}")
        return n

    def highlight(self, row):
        """Draw one listed line in red over the model."""
        scene = getattr(self.window, "scene", None)
        if scene is None or not 0 <= row < len(self.rows):
            return None
        doc = self.window.session.documents.get(self.lines_doc)
        if doc is None:
            return None
        from ..streamlines import split_lines

        line = split_lines(doc.mesh.cells[0].data)[row]
        scene.show_overlay_lines(
            np.asarray(doc.mesh.points, float)[line],
            [[i, i + 1] for i in range(len(line) - 1)],
            color=(1.0, 0.1, 0.1),
        )
        return line

    def seed_points(self):
        """The seeds of the chosen shape: a line from start to end, a ring
        about start whose axis points to end, or an n by n patch whose
        opposite corners are start and end (n is the Seeds count)."""
        a, b = _vec(self.start.text()), _vec(self.end.text())
        shape = self.shape.currentText()
        n = self.count.value()
        if shape == "ring":
            pts = seeds_on_ring(a, np.subtract(b, a), self.ring_radius.value(), n)
        elif shape == "patch":
            pts = seeds_on_patch(a, b, n)
        elif shape == "grid":
            pts = seeds_in_grid(a, b, n)
        else:
            pts = seeds_on_line(a, b, n)
        pts = np.asarray(pts, float).reshape(-1, 3)
        doc = self.window.session.document()
        if self.clip.isChecked() and doc is not None:
            pts, _ = clip_seeds(pts, doc.mesh.points)
        spec = self.clip_to.text().strip()
        if spec and doc is not None:
            words = spec.split()
            if words[0] == "box":
                if len(words) != 7:
                    raise ValueError("box needs six numbers: x0 y0 z0 x1 y1 z1")
                nums = [float(w) for w in words[1:]]
                pts, _ = clip_seeds_to_box(pts, nums[:3], nums[3:])
            else:
                pts, _ = clip_seeds_to_region(pts, doc.mesh, spec)
        if not len(pts):
            raise ValueError("every seed was clipped away")
        return pts

    def use_picked(self, edit):
        """Put the last click's world position into a seed field."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.status.setText("Click a point on the model first")
            return None
        edit.setText(" ".join(f"{float(c):.9g}" for c in pos))
        self.status.setText(f"Seed point set to {edit.text()}")
        return list(pos)

    def drag_handles(self):
        """The two draggable ends of the seed rake, ``"start"`` and ``"end"``."""
        try:
            return [("start", _vec(self.start.text())), ("end", _vec(self.end.text()))]
        except ValueError:
            return []

    def grab_source(self, x, y, radius=None):
        """The seed end (``"start"`` or ``"end"``) nearest display ``(x, y)``."""
        from .. import viewport_drag as vd

        scene = getattr(self.window, "scene", None)
        if scene is None:
            return None
        return vd.nearest_handle(
            scene.renderer, self.drag_handles(), x, y, radius or vd.GRAB_RADIUS
        )

    def drag_source(self, handle, x, y):
        """Move a seed end to display ``(x, y)`` in the plane of the view
        through it, write it back to its field and redraw the seed preview."""
        from .. import viewport_drag as vd

        scene = getattr(self.window, "scene", None)
        current = dict(self.drag_handles()).get(handle)
        if scene is None or current is None:
            return None
        new = vd.move_in_view_plane(scene.renderer, current, x, y)
        edit = self.start if handle == "start" else self.end
        edit.setText(" ".join(f"{float(c):.9g}" for c in new))
        self.preview_seeds()
        return new

    def preview_seeds(self):
        """Mark the seed rake with a line and a cross at every seed, so the
        release can be judged before any integration."""
        scene = getattr(self.window, "scene", None)
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        try:
            seeds = self.seed_points()
        except Exception as exc:
            self.status.setText(f"Cannot preview: {exc}")
            return None
        seeds = np.asarray(seeds, float).reshape(-1, 3)
        arm = 0.02 * max(float(np.ptp(seeds, axis=0).max()), 1.0)
        pts, cells = [], []
        for c in seeds:
            base = len(pts)
            pts.extend(c + e for e in np.vstack([np.eye(3), -np.eye(3)]) * arm)
            cells.extend([[base, base + 3], [base + 1, base + 4], [base + 2, base + 5]])
        scene.show_overlay_lines(np.array(pts), cells, color=(0.1, 0.5, 1.0))
        self.status.setText(f"Previewing {len(seeds)} seed(s)")
        return seeds

    def trace_streaklines(self):
        """Show where dye released from each seed would be at one time."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            seeds = self.seed_points()
            text = self.observe.text().strip()
            doc, dropped = self.window.session.trace_streaklines(
                name,
                seeds,
                self.step.value(),
                observe_time=float(text) if text else None,
                releases=self.releases.value(),
                max_steps=self.max_steps.value(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot trace streaklines: {exc}")
            return None
        self.status.setText(
            f"{len(dropped)} streakline(s) in {doc.name}; "
            + f"{sum(dropped)} particle(s) left the domain before the observation"
        )
        return doc

    def trace_pathlines(self):
        """Release particles at a time and follow them through the steps."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            seeds = self.seed_points()
            text = self.release.text().strip()
            self.traced_in = self.window.session.active
            doc, reasons = self.window.session.trace_pathlines(
                name,
                seeds,
                self.step.value(),
                release_time=float(text) if text else None,
                max_steps=self.max_steps.value(),
                backward=self.backward.isChecked(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot trace pathlines: {exc}")
            return None
        kinds = {r: reasons.count(r) for r in sorted(set(reasons))}
        self.status.setText(
            f"{len(reasons)} pathline(s) in {doc.name}: "
            + ", ".join(f"{n} {r}" for r, n in kinds.items())
        )
        self.inspect(doc, reasons)
        return doc

    def trace(self):
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            seeds = self.seed_points()
            self.traced_in = self.window.session.active
            self.traced_in = self.window.session.active
            doc, reasons = self.window.session.trace_streamlines(
                name, seeds, self.step.value(), self.max_steps.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot trace: {exc}")
            return None
        kinds = {r: reasons.count(r) for r in sorted(set(reasons))}
        self.status.setText(
            f"{len(reasons)} streamline(s) in {doc.name}: "
            + ", ".join(f"{n} {r}" for r, n in kinds.items())
        )
        self.inspect(doc, reasons)
        return doc
