"""Parameter study: plan runs, then read the responses back."""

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
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import study_text
from .parameter_help import group, parameter


class StudyDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Study", window)
        self.setObjectName("studyDock")
        self.window = window
        self.names = []
        self.samples = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("Parameters: name low high"))
        self.parameters = QPlainTextEdit("thickness 1 3\nload 100 500")
        self.parameters.setMaximumHeight(70)
        self.parameters.setAccessibleName("Study parameters")
        layout.addWidget(self.parameters)
        form = group(layout, "Sampling plan", "table")
        self.kind = QComboBox()
        self.kind.addItems(("latin", "factorial"))
        self.runs = QSpinBox()
        self.runs.setRange(1, 10000)
        self.runs.setValue(8)
        self.runs.setAccessibleName("Latin runs")
        self.levels = QSpinBox()
        self.levels.setRange(2, 50)
        self.levels.setValue(3)
        self.levels.setAccessibleName("Factorial levels")
        self.seed = QSpinBox()
        self.seed.setRange(0, 1_000_000)
        self.seed.setAccessibleName("Seed")
        for label, w in (
            ("Plan", self.kind),
            ("Runs (latin)", self.runs),
            ("Levels (factorial)", self.levels),
            ("Seed", self.seed),
        ):
            parameter(form, label, w)

        def plan_changed(kind):
            form.setRowVisible(self.runs, kind == "latin")
            form.setRowVisible(self.seed, kind == "latin")
            form.setRowVisible(self.levels, kind == "factorial")

        self.kind.currentTextChanged.connect(plan_changed)
        plan_changed(self.kind.currentText())
        self.plan_button = QPushButton("Generate plan")
        self.plan_button.clicked.connect(self.generate)
        layout.addWidget(self.plan_button)
        self.table = QTableWidget(0, 0)
        self.table.setAccessibleName("Run plan")
        layout.addWidget(self.table)
        self.path = QLineEdit()
        self.path.setPlaceholderText("plan.csv")
        self.path.setAccessibleName("Plan file")
        layout.addWidget(self.path)
        self.export_button = QPushButton("Export plan CSV")
        self.export_button.clicked.connect(self.export)
        layout.addWidget(self.export_button)
        layout.addWidget(QLabel("Response per run, one per line (blank = failed)"))
        self.response = QPlainTextEdit()
        self.response.setAccessibleName("Responses")
        layout.addWidget(self.response)
        self.analyse_button = QPushButton("Analyse responses")
        self.analyse_button.clicked.connect(self.analyse)
        layout.addWidget(self.analyse_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def generate(self):
        try:
            bounds = study_text.parse_parameters(self.parameters.toPlainText())
            names, samples = study_text.plan(
                bounds,
                self.kind.currentText(),
                self.runs.value(),
                self.levels.value(),
                self.seed.value(),
            )
        except ValueError as exc:
            self.status.setText(f"Cannot plan: {exc}")
            return None
        self.names, self.samples = names, samples
        self.table.setColumnCount(len(names))
        self.table.setHorizontalHeaderLabels(names)
        self.table.setRowCount(len(samples))
        for r, row in enumerate(samples):
            for c, v in enumerate(row):
                self.table.setItem(r, c, QTableWidgetItem(f"{v:.6g}"))
        self.status.setText(f"{len(samples)} run(s) over {len(names)} parameter(s)")
        return samples

    def export(self):
        if self.samples is None:
            self.status.setText("Generate a plan first")
            return None
        name = self.path.text().strip()
        if not name:
            self.status.setText("Enter an output file")
            return None
        out = Path(name)
        out.write_text(study_text.to_csv(self.names, self.samples), encoding="utf-8")
        self.status.setText(f"Wrote {out}")
        return out

    def analyse(self):
        if self.samples is None:
            self.status.setText("Generate a plan first")
            return None
        try:
            resp = study_text.parse_response(
                self.response.toPlainText(), len(self.samples)
            )
            res = study_text.analyse(self.names, self.samples, resp)
        except ValueError as exc:
            self.status.setText(f"Cannot analyse: {exc}")
            return None
        s = res["summary"]
        ranked = sorted(res["sensitivity"].items(), key=lambda kv: -abs(kv[1]))
        self.status.setText(
            f"mean {s['mean']:.5g}, std {s['std']:.5g}, range {s['min']:.5g} to "
            f"{s['max']:.5g}; {res['failed']} failed; R² {res['r2']:.3f}; "
            "influence: " + ", ".join(f"{k} {v:+.2f}" for k, v in ranked)
        )
        return res
