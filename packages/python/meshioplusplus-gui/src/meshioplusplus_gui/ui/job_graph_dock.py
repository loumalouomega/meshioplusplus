"""Plan a dependency-ordered job graph under resource limits."""

from __future__ import annotations

from PySide6.QtCore import Qt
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
        layout.addLayout(form)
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
        form.addRow("CPU limit (0 = none)", self.cpu)
        form.addRow("Scratch space limit (0 = none)", self.scratch)
        form.addRow("Licence seats (0 = none)", self.licence)
        form.addRow("Memory limit (0 = none)", self.mem)
        self.plan_button = QPushButton("Plan")
        self.plan_button.clicked.connect(self.plan)
        layout.addWidget(self.plan_button)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Job", "Start", "End", "Held by"))
        self.table.setAccessibleName("Schedule")
        layout.addWidget(self.table)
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
            )
            for c, text in enumerate(cells):
                self.table.setItem(r, c, QTableWidgetItem(text))
        self.status.setText(
            f"{len(rows)} job(s), finished at {max(r['end'] for r in rows):g}"
        )
        return rows
