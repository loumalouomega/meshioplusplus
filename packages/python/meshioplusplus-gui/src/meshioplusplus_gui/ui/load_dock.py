"""Time functions and load combinations over point fields."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSlider,
    QVBoxLayout,
    QWidget,
)

from .. import load_text
from .curve_dock import _Plot
from .parameter_help import parameter
from .tool_panels import section


class LoadDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Load functions", window)
        self.setObjectName("loadDock")
        self.window = window
        self.functions = {}
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.fname = QLineEdit()
        self.fname.setPlaceholderText("name")
        self.fname.setAccessibleName("Function name")
        self.kind = QComboBox()
        self.kind.addItems(("table", "ramp", "step", "sine"))
        self.kind.setAccessibleName("Function kind")
        self.params = QLineEdit("0:0 1:1 2:0.5")
        self.params.setAccessibleName("Function parameters")
        self.params.setToolTip(
            "table: time:value pairs; ramp: start= end= [value=]; step: at= [value=]; "
            "sine: frequency= [amplitude= phase=]"
        )
        self.t0 = QDoubleSpinBox()
        self.t0.setRange(-1e9, 1e9)
        self.t1 = QDoubleSpinBox()
        self.t1.setRange(-1e9, 1e9)
        self.t1.setValue(2.0)
        for label, w in (
            ("Name", self.fname),
            ("Kind", self.kind),
            ("Parameters", self.params),
            ("Preview from", self.t0),
            ("Preview to", self.t1),
        ):
            parameter(
                form,
                label,
                w,
                (
                    "Choose a table of samples, a ramp, a sudden step or a sinusoidal load."
                    if w is self.kind
                    else None
                ),
            )
        self.save_button = QPushButton("Save function")
        self.save_button.clicked.connect(self.save)
        layout.addWidget(self.save_button)
        self.plot = _Plot()
        layout.addWidget(self.plot)
        options0 = section(layout, "Combine fields")
        options0.addWidget(
            QLabel("Combination: point field, factor, optional function")
        )
        self.factors = QPlainTextEdit()
        self.factors.setMaximumHeight(70)
        self.factors.setAccessibleName("Combination")
        options0.addWidget(self.factors)
        form2 = QFormLayout()
        options0.addLayout(form2)
        self.result = QLineEdit("combined")
        self.result.setAccessibleName("Result field")
        self.time = QDoubleSpinBox()
        self.time.setRange(-1e9, 1e9)
        self.time.setAccessibleName("Evaluate at time")
        parameter(form2, "Result field", self.result)
        parameter(form2, "At time", self.time)
        self.apply_button = QPushButton("Combine into point data")
        self.apply_button.clicked.connect(self.combine)
        options0.addWidget(self.apply_button)
        options1 = section(layout, "Distribute a force")
        options1.addWidget(QLabel("Distribute a force over the edges of a region"))
        form3 = QFormLayout()
        options1.addLayout(form3)
        self.dist_region = QLineEdit()
        self.dist_region.setAccessibleName("Edge region")
        self.dist_force = QLineEdit("0 -100 0")
        self.dist_force.setAccessibleName("Resultant force")
        self.dist_profile = QComboBox()
        self.dist_profile.addItems(("uniform", "linear", "parabolic"))
        self.dist_profile.setAccessibleName("Load profile")
        form3.addRow("Region of line cells", self.dist_region)
        form3.addRow("Resultant (fx fy fz)", self.dist_force)
        form3.addRow("Profile", self.dist_profile)
        self.dist_button = QPushButton("Distribute into nodal loads")
        self.dist_button.clicked.connect(self.distribute)
        options1.addWidget(self.dist_button)
        options2 = section(layout, "Audit table")
        self.audit_times = QLineEdit("0, 1, 2")
        self.audit_times.setAccessibleName("Audit times")
        self.audit_path = QLineEdit()
        self.audit_path.setAccessibleName("Audit file")
        self.audit_path.setPlaceholderText("audit.csv")
        form4 = QFormLayout()
        form4.addRow("Audit at times", self.audit_times)
        form4.addRow("Audit file", self.audit_path)
        options2.addLayout(form4)
        self.audit_button = QPushButton("Write the time-sampled audit table")
        self.audit_button.clicked.connect(self.write_audit)
        options2.addWidget(self.audit_button)
        options3 = section(layout, "Stages and timeline")
        self.stage_text = QPlainTextEdit("ramp 0 1\nhold 1 2\nunload 2 3")
        self.stage_text.setMaximumHeight(60)
        self.stage_text.setAccessibleName("Stages")
        options3.addWidget(QLabel("Stages: name start end, one per line"))
        options3.addWidget(self.stage_text)
        options3.addWidget(
            QLabel("Imposed motions: name start end value, one per line")
        )
        self.motion_text = QPlainTextEdit("")
        self.motion_text.setMaximumHeight(50)
        self.motion_text.setAccessibleName("Imposed motions")
        options3.addWidget(self.motion_text)
        options3.addWidget(
            QLabel("Output intervals: name start end every, one per line")
        )
        self.output_text = QPlainTextEdit("")
        self.output_text.setMaximumHeight(50)
        self.output_text.setAccessibleName("Output intervals")
        options3.addWidget(self.output_text)
        options3.addWidget(QLabel("Scrub the case time over the stages"))
        self.scrub = QSlider(Qt.Horizontal)
        self.scrub.setRange(0, 1000)
        self.scrub.setAccessibleName("Scrub the case time")
        self.scrub.valueChanged.connect(self._scrubbed)
        options3.addWidget(self.scrub)
        row = QHBoxLayout()
        self.prev_stage = QPushButton("Previous boundary")
        self.prev_stage.clicked.connect(lambda: self.step_boundary(-1))
        self.next_stage = QPushButton("Next boundary")
        self.next_stage.clicked.connect(lambda: self.step_boundary(1))
        row.addWidget(self.prev_stage)
        row.addWidget(self.next_stage)
        options3.addLayout(row)
        self.scrub_label = QLabel("")
        self.scrub_label.setTextFormat(Qt.PlainText)
        options3.addWidget(self.scrub_label)
        self.timeline_button = QPushButton(
            "Check the stages and show the boundary values"
        )
        self.timeline_button.clicked.connect(self.check_timeline)
        options3.addWidget(self.timeline_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def distribute(self):
        """Spread the resultant over the region's edges as the point field
        ``distributed_load`` and report the recovered total."""
        try:
            force = [float(w) for w in self.dist_force.text().replace(",", " ").split()]
            if len(force) != 3:
                raise ValueError("the resultant needs three numbers")
            if not self.dist_region.text().strip():
                raise ValueError("name the region of line cells")
            rep = self.window.session.distribute_load(
                self.dist_region.text().strip(), force, self.dist_profile.currentText()
            )
        except (ValueError, KeyError) as exc:
            self.status.setText(f"Cannot distribute: {exc}")
            return None
        t = rep["total"]
        self.status.setText(
            f"{rep['nodes']} node(s) loaded in 'distributed_load'; recovered total "
            + f"({t[0]:.6g}, {t[1]:.6g}, {t[2]:.6g}), error {rep['error']:.2g}"
        )
        return rep

    def check_timeline(self):
        """Lay the stages on one time axis, report problems and the value of
        every saved function either side of each boundary."""
        from ..load_functions import boundary_values, case_timeline, motion_at

        try:
            stages = []
            for line in self.stage_text.toPlainText().splitlines():
                w = line.split()
                if not w:
                    continue
                if len(w) != 3:
                    raise ValueError(f"expected name start end, got {line!r}")
                stages.append((w[0], float(w[1]), float(w[2])))
            motions = []
            for line in self.motion_text.toPlainText().splitlines():
                w = line.split()
                if not w:
                    continue
                if len(w) != 4:
                    raise ValueError(f"expected name start end value, got {line!r}")
                motions.append((w[0], float(w[1]), float(w[2]), float(w[3])))
            outputs = []
            for line in self.output_text.toPlainText().splitlines():
                w = line.split()
                if not w:
                    continue
                if len(w) != 4:
                    raise ValueError(f"expected name start end every, got {line!r}")
                outputs.append((w[0], float(w[1]), float(w[2]), float(w[3])))
            tl = case_timeline(stages, outputs, motions)
        except ValueError as exc:
            self.status.setText(f"Cannot check the stages: {exc}")
            return None
        rows = boundary_values(self.functions, tl["bounds"])
        lines = [f"t={t:g} {n}: {b:.6g} -> {a:.6g}" for t, n, b, a in rows]
        lines += [
            f"output {n}: {len(ts)} time(s), {ts[0]:g} to {ts[-1]:g}"
            for n, ts in tl["outputs"].items()
            if ts
        ]
        for t in tl["bounds"]:
            lines += [
                f"t={t:g} motion {n}: {v:.6g}" for n, v in motion_at(motions, t).items()
            ]
        self.status.setText(
            (
                "Problems: " + "; ".join(tl["problems"])
                if tl["problems"]
                else "Stages fit"
            )
            + ("\n" + "\n".join(lines) if lines else "")
        )
        self._timeline = (tl, motions)
        self._scrubbed(self.scrub.value())
        return tl, rows

    def _scrub_time(self, value=None):
        tl = getattr(self, "_timeline", None)
        if not tl or not tl[0]["bounds"]:
            return None
        lo, hi = tl[0]["bounds"][0], tl[0]["bounds"][-1]
        v = self.scrub.value() if value is None else value
        snap = getattr(self, "_snap", None)
        if snap and snap[0] == v:  # the slider is too coarse to hit a boundary
            return snap[1]
        return lo + (hi - lo) * v / 1000.0

    def _scrubbed(self, value):
        """Show every function's factor and motion at the scrubbed time."""
        from ..load_functions import values_at

        t = self._scrub_time(value)
        if t is None:
            self.scrub_label.setText("")
            return None
        vals = values_at(self.functions, self._timeline[1], t)
        self.scrub_label.setText(
            f"t = {t:.6g}: " + ", ".join(f"{k} {v:.6g}" for k, v in vals.items())
        )
        return t

    def step_boundary(self, direction):
        """Move the scrubber to the next or previous stage boundary."""
        from ..load_functions import nearest_boundary

        t = self._scrub_time()
        if t is None:
            return None
        bounds = self._timeline[0]["bounds"]
        target = nearest_boundary(bounds, t, direction)
        lo, hi = bounds[0], bounds[-1]
        pos = round(1000 * (target - lo) / (hi - lo)) if hi > lo else 0
        self._snap = (pos, target)
        if self.scrub.value() == pos:
            self._scrubbed(pos)
        else:
            self.scrub.setValue(pos)
        return target

    def write_audit(self):
        """Write each saved function's effective factor at the typed times as
        a CSV for comparison with the generated deck."""
        from ..load_functions import audit_table

        try:
            times = [
                float(w) for w in self.audit_times.text().replace(",", " ").split()
            ]
            header, rows = audit_table(self.functions, times)
            path = self.audit_path.text().strip()
            if not path:
                raise ValueError("name the audit file")
            with open(path, "w", encoding="utf-8", newline="") as handle:
                handle.write(",".join(header) + "\n")
                for row in rows:
                    handle.write(",".join(f"{v:.9g}" for v in row) + "\n")
        except (ValueError, OSError) as exc:
            self.status.setText(f"Cannot write the audit: {exc}")
            return None
        self.status.setText(
            f"Wrote {len(rows)} row(s) for {len(header) - 1} function(s)"
        )
        return header, rows

    def save(self):
        name = self.fname.text().strip()
        if not name.isidentifier():
            self.status.setText("Give the function an identifier as a name")
            return None
        try:
            f = load_text.parse_function(self.kind.currentText(), self.params.text())
            t, y = load_text.preview(f, self.t0.value(), self.t1.value())
        except (ValueError, KeyError) as exc:
            self.status.setText(f"Invalid function: {exc}")
            return None
        self.functions[name] = f
        lo = float(y.min())
        self.plot.curves = [(t, y - lo, Qt.blue)]
        self.plot.update()
        self.status.setText(
            f"Saved {name}: {y.min():.6g} to {y.max():.6g} over {t[0]:g} to {t[-1]:g}"
        )
        return f

    def combine(self):
        try:
            factors, assigned = load_text.parse_factors(self.factors.toPlainText())
            unknown = sorted(set(assigned.values()) - set(self.functions))
            if unknown:
                raise ValueError(f"unknown function(s): {', '.join(unknown)}")
            rep = self.window.session.combine_point_loads(
                self.result.text().strip(),
                factors,
                {k: self.functions[v] for k, v in assigned.items()},
                self.time.value(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot combine: {exc}")
            return None
        self.status.setText(
            f"Stored {self.result.text().strip()}; largest magnitude {rep['maximum']:.6g}"
        )
        return rep
