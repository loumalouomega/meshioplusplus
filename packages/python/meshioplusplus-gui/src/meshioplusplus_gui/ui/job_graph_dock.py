"""Plan a dependency-ordered job graph under resource limits."""

from __future__ import annotations

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import job_graph
from .parameter_help import action_icon, parameter
from .tool_panels import section


class JobGraphDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Job graph", window)
        self.setObjectName("jobGraphDock")
        self.window = window
        self.rows = []
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("name: needs a b; cpu 2; mem 4; time 3"))
        self.text = QPlainTextEdit()
        self.text.setAccessibleName("Jobs")
        layout.addWidget(self.text)
        form = QFormLayout()
        section(layout, "Resource limits").addLayout(form)
        self.cpu = QDoubleSpinBox()
        self.cpu.setRange(0.0, 1e6)
        self.cpu.setAccessibleName("CPU limit")
        self.mem = QDoubleSpinBox()
        self.mem.setRange(0.0, 1e9)
        self.mem.setAccessibleName("Memory limit")
        self.scratch = QDoubleSpinBox()
        self.scratch.setRange(0.0, 1e9)
        self.scratch.setAccessibleName("Scratch limit")
        self.licence = QDoubleSpinBox()
        self.licence.setRange(0.0, 1e6)
        self.licence.setAccessibleName("Licence limit")
        parameter(
            form,
            "CPU limit (0 = none)",
            self.cpu,
            "Total CPU capacity shared by concurrent jobs. Zero leaves it unlimited.",
        )
        parameter(
            form,
            "Scratch space limit (0 = none)",
            self.scratch,
            "Available temporary storage across jobs, in the same units as the job requests.",
        )
        parameter(
            form,
            "Licence seats (0 = none)",
            self.licence,
            "Maximum simultaneous solver licences. Use zero to ignore licence requests.",
        )
        parameter(
            form,
            "Memory limit (0 = none)",
            self.mem,
            "Memory shared across running jobs. Use the same units as the mem entries.",
        )
        self.plan_button = QPushButton("Plan")
        self.plan_button.clicked.connect(self.plan)
        layout.addWidget(self.plan_button)
        self.launch_button = QPushButton("Launch the ready stages")
        action_icon(self.launch_button, "play")
        self.launch_button.clicked.connect(self.launch_ready)
        layout.addWidget(self.launch_button)
        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(
            ("Job", "Start", "End", "Held by", "State")
        )
        self.table.setAccessibleName("Schedule")
        layout.addWidget(self.table)
        self.timer = QTimer(self)
        self.timer.setInterval(1000)
        self.timer.timeout.connect(self.refresh_state)
        self.timer.start()
        self.state_label = QLabel()
        layout.addWidget(self.state_label)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def plan(self):
        limits = {
            k: w.value()
            for k, w in (
                ("cpu", self.cpu),
                ("mem", self.mem),
                ("scratch", self.scratch),
                ("licence", self.licence),
            )
            if w.value()
        }
        try:
            rows, waits = job_graph.schedule(
                job_graph.parse_jobs(self.text.toPlainText()), limits
            )
        except ValueError as exc:
            self.status.setText(f"Cannot plan: {exc}")
            return None
        self.rows = rows
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            cells = (
                row["name"],
                f"{row['start']:g}",
                f"{row['end']:g}",
                waits.get(row["name"], ""),
                "",
            )
            for c, text in enumerate(cells):
                self.table.setItem(r, c, QTableWidgetItem(text))
        self.refresh_state()
        self.status.setText(
            f"{len(rows)} job(s), finished at {max(r['end'] for r in rows):g}"
        )
        return rows

    def launch_ready(self):
        """Submit the ready jobs that carry a ``run <profile> <input>`` word
        to the run manager, each with its own name as the run id."""
        manager = getattr(
            getattr(self.window, "run_monitor_dock", None), "run_manager", None
        )
        if manager is None:
            self.status.setText("No run manager: open Window → Solver runs first")
            return None
        try:
            jobs = job_graph.parse_jobs(self.text.toPlainText())
            launched, failed = job_graph.launch_ready(
                jobs, self.run_statuses(), manager.submit
            )
        except ValueError as exc:
            self.status.setText(f"Cannot launch: {exc}")
            return None
        if not self.rows:
            self.plan()
        self.refresh_state()
        msg = f"Launched {len(launched)} stage(s)"
        if launched:
            msg += ": " + ", ".join(launched)
        if failed:
            msg += "; failed: " + "; ".join(f"{k} ({v})" for k, v in failed.items())
        self.status.setText(msg)
        return launched, failed

    def run_statuses(self):
        """Status of the run bound to each job: the run whose id equals the
        job's name, or that starts with it (a retry ``name_retry1`` counts,
        the newest wins)."""
        manager = getattr(
            getattr(self.window, "run_monitor_dock", None), "run_manager", None
        )
        if manager is None:
            return {}
        out = {}
        for rec in manager.runs.values():
            for row in self.rows:
                name = row["name"]
                if rec.run_id == name or rec.run_id.startswith(name + "_"):
                    out[name] = rec.status
        return out

    def refresh_state(self):
        """Fill the State column from the bound runs; runs on a timer."""
        if not self.rows:
            return None
        try:
            jobs = job_graph.parse_jobs(self.text.toPlainText())
            states = job_graph.live_status(jobs, self.run_statuses())
        except ValueError:
            return None
        for r, row in enumerate(self.rows):
            self.table.setItem(r, 4, QTableWidgetItem(states.get(row["name"], "")))
        done, counts = job_graph.progress(states)
        self.state_summary = (done, counts)
        self.state_label.setText(
            f"{done:.0%} complete: "
            + ", ".join(f"{n} {k}" for k, n in sorted(counts.items()))
        )
        return states
