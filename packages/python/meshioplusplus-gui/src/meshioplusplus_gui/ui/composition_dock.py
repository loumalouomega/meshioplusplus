"""Linked plot panels: one cursor read across every history field."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..plot_composition import Composition, Panel, grid_layout


class CompositionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Linked plots", window)
        self.setObjectName("compositionDock")
        self.window = window
        self.composition = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.cursor = QDoubleSpinBox()
        self.cursor.setDecimals(6)
        self.cursor.setRange(-1e12, 1e12)
        self.cursor.setAccessibleName("Shared cursor")
        self.columns = QSpinBox()
        self.columns.setRange(1, 6)
        self.columns.setValue(2)
        self.columns.setAccessibleName("Grid columns")
        form.addRow("Cursor (time)", self.cursor)
        form.addRow("Grid columns", self.columns)
        self.build_button = QPushButton("Build panels from histories")
        self.build_button.clicked.connect(self.build)
        self.read_button = QPushButton("Read at cursor")
        self.read_button.clicked.connect(self.read)
        layout.addWidget(self.build_button)
        layout.addWidget(self.read_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Panel", "Curve", "Value"))
        self.table.setAccessibleName("Values at cursor")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def build(self):
        doc = self.window.session.document()
        curves = [c for c in (doc.histories if doc else []) if len(c["times"]) > 1]
        if not curves:
            self.composition = None
            self.status.setText("Record a time history with two or more steps first")
            return None
        panels = {}
        for c in curves:
            panel = panels.setdefault(
                c["field"], Panel(str(c["field"]), "time", str(c["field"]))
            )
            panel.add(c["label"], c["times"], c["values"])
        self.composition = Composition(panels.values())
        lo, hi = self.composition.shared_range()
        self.cursor.setRange(lo, hi)
        self.cursor.setValue(lo)
        rows, cells = grid_layout(len(panels), self.columns.value())
        self.status.setText(
            f"{len(panels)} panel(s) on a {rows} x {self.columns.value()} grid; "
            f"shared time range {lo:.6g} to {hi:.6g}"
        )
        return self.composition

    def read(self):
        if self.composition is None:
            self.status.setText("Build the panels first")
            return None
        values = self.composition.set_cursor(self.cursor.value())
        rows = [(p, c, v) for p, curves in values.items() for c, v in curves.items()]
        self.table.setRowCount(len(rows))
        for r, (p, c, v) in enumerate(rows):
            for col, t in enumerate((p, c, f"{v:.6g}")):
                self.table.setItem(r, col, QTableWidgetItem(t))
        self.status.setText(f"Read {len(rows)} curve(s) at {self.cursor.value():.6g}")
        return values
