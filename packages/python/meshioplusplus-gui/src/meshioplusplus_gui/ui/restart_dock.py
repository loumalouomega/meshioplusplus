"""Check whether a run can restart from a parent's checkpoint."""

from __future__ import annotations

import json

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import restart_check
from .parameter_help import group, parameter

HINT = '{"label": "run", "solver_version": "1.0", "model_checksum": "...", "controls": {"dt": 0.1}}'


class RestartDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Restart chooser", window)
        self.setObjectName("restartDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Compare run settings", "compare")
        for attr, title in (
            ("parent", "Parent run (JSON)"),
            ("current", "Current setup (JSON)"),
        ):
            box = QPlainTextEdit()
            box.setAccessibleName(title)
            setattr(self, attr, box)
            box.setPlaceholderText(HINT)
            parameter(
                form,
                title,
                box,
                f"Enter the solver version, model checksum and controls for this run. Example {HINT}",
            )
        self.files = QPlainTextEdit()
        self.files.setAccessibleName("Checkpoint files")
        self.files.setPlaceholderText("One file per line")
        parameter(
            form,
            "Checkpoints",
            self.files,
            "List available checkpoint files from the parent run, one per line.",
        )
        self.check_button = QPushButton("Check restart")
        self.check_button.clicked.connect(self.check)
        layout.addWidget(self.check_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def check(self):
        try:
            parent = json.loads(self.parent.toPlainText())
            current = json.loads(self.current.toPlainText())
            if not isinstance(parent, dict) or not isinstance(current, dict):
                raise ValueError("each setup must be a JSON object")
        except ValueError as exc:
            self.status.setText(f"Cannot read setup: {exc}")
            return None
        files = [f.strip() for f in self.files.toPlainText().splitlines() if f.strip()]
        result = restart_check.check_restart(parent, current, files)
        lines = [
            (
                f"Can restart as a new run: {result['fork_label']}"
                if result["can_restart"]
                else "Cannot restart:"
            )
        ]
        lines += [f"- {p}" for p in result["problems"]]
        lines += [f"changed {c}" for c in result["changes"]]
        self.status.setText("\n".join(lines))
        return result
