"""Check a case setup against what a problem type and solver need."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import solver_capability as sc
from .parameter_help import group, parameter
from .tool_panels import section


class CapabilityDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Case readiness", window)
        self.setObjectName("capabilityDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.problem = QComboBox()
        self.problem.addItems(sorted(sc.PROBLEMS))
        self.problem.setAccessibleName("Problem type")
        self.problem.currentTextChanged.connect(lambda _t: self._fill())
        form = group(layout, "Analysis requirements", "problem")
        parameter(
            form,
            "Problem type",
            self.problem,
            "Choose the analysis to list the required model inputs. Tick each item already defined in your case.",
        )
        layout.addWidget(QLabel("What the case defines"))
        self.provided = QListWidget()
        self.provided.setAccessibleName("Defined items")
        layout.addWidget(self.provided)
        advanced = section(layout, "Solver features")
        self.features = QPlainTextEdit()
        self.features.setMaximumHeight(70)
        self.features.setAccessibleName("Solver features")
        self.features.setPlaceholderText("Enter one supported feature per line")
        advanced.addWidget(self.features)
        self.check_button = QPushButton("Check")
        self.check_button.clicked.connect(self.check)
        layout.addWidget(self.check_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self._fill()

    def _fill(self):
        self.provided.clear()
        for item in sorted(sc.PROBLEMS[self.problem.currentText()]["requires"]):
            it = QListWidgetItem(item)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Unchecked)
            self.provided.addItem(it)

    def define(self, *items):
        """Tick the named items (for scripts and tests)."""
        for i in range(self.provided.count()):
            it = self.provided.item(i)
            if it.text() in items:
                it.setCheckState(Qt.Checked)

    def check(self):
        problem = self.problem.currentText()
        provided = [
            self.provided.item(i).text()
            for i in range(self.provided.count())
            if self.provided.item(i).checkState() == Qt.Checked
        ]
        missing = sc.missing(problem, provided)
        features = {
            w.strip() for w in self.features.toPlainText().splitlines() if w.strip()
        }
        lacking = sc.unsupported(problem, features) if features else []
        parts = [
            (
                "Ready to run: every required item is defined"
                if not missing
                else "Still needed: " + ", ".join(missing)
            )
        ]
        if features:
            parts.append(
                "Solver handles everything required"
                if not lacking
                else "Solver does not declare: " + ", ".join(lacking)
            )
        parts.append("Produces: " + ", ".join(sc.outputs(problem)))
        self.status.setText("; ".join(parts))
        return dict(missing=missing, unsupported=lacking, outputs=sc.outputs(problem))
