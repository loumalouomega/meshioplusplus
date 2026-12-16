"""Acceptance dashboard: criteria against per-cell quality metrics."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..acceptance import Criterion, trend
from .tool_panels import section


class AcceptanceDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Acceptance", window)
        self.setObjectName("acceptanceDock")
        self.window = window
        self.criteria: list[Criterion] = []
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.metric_box = QComboBox()
        self.metric_box.setEditable(True)
        self.metric_box.addItems(("scaled_jacobian", "aspect_ratio", "skewness"))
        self.metric_box.setAccessibleName("Metric")
        self.op = QComboBox()
        self.op.addItems((">=", "<=", ">", "<"))
        self.op.setAccessibleName("Comparison")
        self.limit = QDoubleSpinBox()
        self.limit.setDecimals(6)
        self.limit.setRange(-1e9, 1e9)
        self.limit.setAccessibleName("Limit")
        self.fraction = QDoubleSpinBox()
        self.fraction.setRange(0.0, 1.0)
        self.fraction.setDecimals(4)
        self.fraction.setSingleStep(0.01)
        self.fraction.setAccessibleName("Allowed fraction")
        for w in (self.metric_box, self.op, self.limit, self.fraction):
            row.addWidget(w)
        self.add_button = QPushButton("Add criterion")
        self.add_button.clicked.connect(lambda: self.add_criterion())
        layout.addWidget(self.add_button)
        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(
            ("Criterion", "Status", "Violating", "Fraction", "Allowed")
        )
        self.table.setAccessibleName("Criteria")
        layout.addWidget(self.table)
        options0 = section(layout, "Adaptation and remeshing")
        self.check_button = QPushButton("Check mesh")
        self.check_button.clicked.connect(self.check)
        self.runs = []
        self.trend_button = QPushButton("Trend over the checks so far")
        self.trend_button.clicked.connect(self.show_trend)
        options0.addWidget(self.trend_button)
        self.adapt_button = QPushButton("Refine the violating cells until accepted")
        self.adapt_button.clicked.connect(self.adapt)
        options0.addWidget(self.adapt_button)
        self.clusters = QSpinBox()
        self.clusters.setRange(4, 10_000_000)
        self.clusters.setValue(200)
        self.clusters.setAccessibleName("Remesh vertices")
        options0.addWidget(self.clusters)
        self.remesh_button = QPushButton("Remesh the surface to this many vertices")
        self.remesh_button.clicked.connect(self.remesh)
        options0.addWidget(self.remesh_button)
        self.gradation = QDoubleSpinBox()
        self.gradation.setRange(0.0, 10.0)
        self.gradation.setValue(0.0)
        self.gradation.setAccessibleName("Remesh gradation")
        options0.addWidget(self.gradation)
        self.cell_size = QDoubleSpinBox()
        self.cell_size.setDecimals(6)
        self.cell_size.setRange(1e-9, 1e9)
        self.cell_size.setValue(0.1)
        self.cell_size.setAccessibleName("Volume cell size")
        options0.addWidget(self.cell_size)
        self.volume_button = QPushButton("Remesh the volume at this cell size")
        self.volume_button.clicked.connect(self.remesh_volume)
        options0.addWidget(self.volume_button)
        self.select_button = QPushButton("Select violating cells")
        self.select_button.clicked.connect(self.select_violations)
        layout.addWidget(self.check_button)
        layout.addWidget(self.select_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.report: list[dict] = []

    def add_criterion(self, criterion: Criterion | None = None) -> Criterion:
        c = criterion or Criterion(
            self.metric_box.currentText().strip(),
            self.op.currentText(),
            self.limit.value(),
            self.fraction.value(),
        )
        self.criteria.append(c)
        self._fill()
        return c

    def _fill(self):
        self.table.setRowCount(len(self.criteria))
        for r, c in enumerate(self.criteria):
            res = self.report[r] if r < len(self.report) else None
            cells = (
                f"{c.metric} {c.op} {c.limit:g}",
                "" if res is None else ("pass" if res["passed"] else "FAIL"),
                "" if res is None else str(res["count"]),
                "" if res is None else f"{res['fraction']:.2%}",
                f"{c.max_fraction:.2%}",
            )
            for col, text in enumerate(cells):
                self.table.setItem(r, col, QTableWidgetItem(text))

    def check(self):
        if not self.criteria:
            self.status.setText("Add a criterion first")
            return None
        try:
            self.report, ok = self.window.session.check_acceptance(self.criteria)
        except Exception as exc:  # no document, unknown metric, ...
            self.report = []
            self.status.setText(f"Cannot check: {exc}")
            return None
        self._fill()
        name = self.window.session.active or "mesh"
        self.runs.append((f"{name} #{len(self.runs) + 1}", self.report))
        failed = sum(not r["passed"] for r in self.report)
        self.status.setText(
            "Mesh accepted" if ok else f"Not accepted: {failed} criterion(s) failed"
        )
        return ok

    def adapt(self, max_cycles=3):
        """Refine around violating cells in up to ``max_cycles`` cycles."""
        if not self.criteria:
            self.status.setText("Add a criterion first")
            return None
        try:
            result = self.window.session.adapt_to_criteria(
                self.criteria, max_cycles=max_cycles
            )
        except Exception as exc:
            self.status.setText(f"Cannot adapt: {exc}")
            return None
        h = result["history"]
        self.status.setText(
            ("Accepted" if result["accepted"] else "Not accepted")
            + f" after {len(h) - 1} refinement(s); violating cells "
            + " -> ".join(str(c["violating"]) for c in h)
        )
        self.check()
        return result

    def remesh(self):
        """Replace the surface by an ACVD remesh, then check the criteria."""
        try:
            rep = self.window.session.remesh_surface(
                self.clusters.value(), gradation=self.gradation.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot remesh: {exc}")
            return None
        self.status.setText(f"Remeshed: {rep['before']} -> {rep['after']} cell(s)")
        if self.criteria:
            text = self.status.text()
            self.check()
            self.status.setText(f"{text}. {self.status.text()}")
        return rep

    def remesh_volume(self):
        """Retetrahedralise the volume at the chosen cell size, then check."""
        try:
            rep = self.window.session.remesh_volume(self.cell_size.value())
        except Exception as exc:
            self.status.setText(f"Cannot remesh the volume: {exc}")
            return None
        self.status.setText(
            f"Volume remeshed: {rep['before']} -> {rep['after']} cell(s), "
            + f"{rep['cells_across']:.3g} cell(s) across the thinnest side"
        )
        if self.criteria:
            text = self.status.text()
            self.check()
            self.status.setText(f"{text}. {self.status.text()}")
        return rep

    def show_trend(self):
        """Compare the violating fractions of every check made so far."""
        try:
            result = trend(self.runs)
        except ValueError as exc:
            self.status.setText(f"No trend yet: {exc}")
            return None
        self.status.setText(
            "; ".join(
                f"{m}: {r['direction']} ({r['fractions'][0]:.3g} -> {r['fractions'][-1]:.3g})"
                for m, r in result.items()
            )
        )
        return result

    def select_violations(self):
        cells = sorted({i for r in self.report if not r["passed"] for i in r["cells"]})
        if not cells:
            self.status.setText("No violating cells to select")
            return []
        self.window.session.select_cells(cells)
        self.status.setText(f"Selected {len(cells)} violating cell(s)")
        return cells
