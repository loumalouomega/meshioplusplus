"""Solver log: diagnostics linked to model objects."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import solver_log


class SolverLogDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Solver log", window)
        self.setObjectName("solverLogDock")
        self.window = window
        self.diagnostics = []
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.path = QLineEdit()
        self.path.setPlaceholderText("log file (or paste below)")
        self.path.setAccessibleName("Log file")
        layout.addWidget(self.path)
        self.load_button = QPushButton("Load file")
        self.load_button.clicked.connect(self.load)
        layout.addWidget(self.load_button)
        self.text = QPlainTextEdit()
        self.text.setAccessibleName("Log text")
        layout.addWidget(self.text)
        self.level = QComboBox()
        self.level.addItems(("all",) + solver_log.LEVELS)
        self.level.setAccessibleName("Level filter")
        self.level.currentTextChanged.connect(lambda _t: self._fill())
        layout.addWidget(self.level)
        self.parse_button = QPushButton("Parse log")
        self.parse_button.clicked.connect(self.parse)
        layout.addWidget(self.parse_button)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Level", "Line", "Message", "Objects"))
        self.table.setAccessibleName("Diagnostics")
        layout.addWidget(self.table)
        self.one_based = QCheckBox("Element numbers start at 1")
        self.one_based.setChecked(True)
        layout.addWidget(self.one_based)
        self.select_button = QPushButton("Select mentioned elements")
        self.select_button.clicked.connect(self.select_elements)
        layout.addWidget(self.select_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def load(self):
        try:
            self.text.setPlainText(
                Path(self.path.text().strip()).read_text("utf-8", "replace")
            )
        except OSError as exc:
            self.status.setText(f"Cannot read: {exc}")
            return False
        return True

    def parse(self):
        self.diagnostics = solver_log.parse(self.text.toPlainText())
        self._fill()
        s = solver_log.summary(self.diagnostics)
        self.status.setText(
            f"{s['error']} error(s), {s['warning']} warning(s), {s['note']} note(s)"
        )
        return self.diagnostics

    def _shown(self):
        want = self.level.currentText()
        return [d for d in self.diagnostics if want in ("all", d["level"])]

    def _fill(self):
        rows = self._shown()
        self.table.setRowCount(len(rows))
        for r, d in enumerate(rows):
            objs = "; ".join(f"{k} {', '.join(v)}" for k, v in d["objects"].items())
            for c, t in enumerate((d["level"], str(d["line"]), d["text"], objs)):
                self.table.setItem(r, c, QTableWidgetItem(t))

    def select_elements(self):
        ids = sorted(
            {int(i) for d in self._shown() for i in d["objects"].get("element", ())}
        )
        shift = 1 if self.one_based.isChecked() else 0
        try:
            doc = self.window.session._require(None)
        except Exception as exc:
            self.status.setText(f"Cannot select: {exc}")
            return None
        total = sum(len(b.data) for b in doc.mesh.cells)
        cells = [i - shift for i in ids if 0 <= i - shift < total]
        missing = len(ids) - len(cells)
        if not cells:
            self.status.setText("No mentioned element exists in the active document")
            return []
        self.window.session.select_cells(cells)
        self.status.setText(
            f"Selected {len(cells)} element(s)"
            + (f"; {missing} number(s) out of range" if missing else "")
        )
        return cells
