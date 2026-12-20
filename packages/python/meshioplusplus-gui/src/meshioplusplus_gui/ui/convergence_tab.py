"""Measure the same surface quantity on three open documents."""

from __future__ import annotations

from dataclasses import asdict

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QFormLayout,
    QGridLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import convergence


class ConvergenceTab(QWidget):
    def __init__(self, dock):
        super().__init__()
        self.dock = dock
        layout = QVBoxLayout(self)
        grid = QGridLayout()
        layout.addLayout(grid)
        for col, text in enumerate(("Document", "Size h", "Runtime (s)", "Peak MiB")):
            grid.addWidget(QLabel(text), 0, col)
        self.rows = []
        for i in range(3):
            row = [QComboBox(), QLineEdit(), QLineEdit(), QLineEdit()]
            for col, w in enumerate(row):
                w.setAccessibleName(
                    f"Grid {i + 1} {grid.itemAtPosition(0, col).widget().text()}"
                )
                grid.addWidget(w, i + 1, col)
            self.rows.append(row)
        form = QFormLayout()
        layout.addLayout(form)

        def field(name, text):
            w = QLineEdit(text)
            w.setAccessibleName(name)
            form.addRow(name, w)
            return w

        self.field = field("Nodal field", "point:T")
        self.component = field("Component", "")
        self.origin = field("Origin XYZ", "0 0 0")
        self.axis = field("Normal or axis XYZ", "1 0 0")
        self.radius = field("Radius (0 for plane)", "0")
        self.distance = field("Distance tolerance", "1e-8")
        self.area = field("Reference area", "")
        self.area.setPlaceholderText("Coarsest mesh by default")
        self.tolerance = field("Absolute solver tolerance", "0")
        button = QPushButton("Track supports and compute GCI")
        button.clicked.connect(self.compute)
        layout.addWidget(button)
        self.status = QLabel()
        self.status.setTextFormat(Qt.PlainText)
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        self.refresh()

    def showEvent(self, event):
        super().showEvent(event)
        self.refresh()

    def refresh(self):
        names = list(self.dock.session.documents)
        for i, (combo, *_) in enumerate(self.rows):
            current = combo.currentText()
            combo.clear()
            combo.addItems(names)
            combo.setCurrentIndex(names.index(current) if current in names else i)

    def compute(self):
        def number(w):
            return float(w.text()) if w.text().strip() else None

        try:
            cases = []
            for combo, size, elapsed, peak in self.rows:
                doc = self.dock.session.document(combo.currentText())
                cases.append((doc, float(size.text()), number(elapsed), number(peak)))
            support = convergence.Support(
                tuple(map(float, self.origin.text().split())),
                tuple(map(float, self.axis.text().split())),
                float(self.distance.text()),
                float(self.radius.text()),
            )
            field = self.field.text().strip()
            component = self.component.text().strip() or None
            rows = convergence.track(
                cases, support, field, component, number(self.area)
            )
            est, data = convergence.diagnose(
                [r["h"] for r in rows],
                [r["value"] for r in rows],
                float(self.tolerance.text()),
            )
        except (ValueError, TypeError, KeyError) as exc:
            self.status.setText(str(exc))
            return None
        data.update(
            quantity=field + (f" · {component}" if component else ""),
            support=asdict(support),
            reference_area=number(self.area) or rows[0]["area"],
        )
        if any(abs(row["coverage"] - 1) > 1e-6 for row in rows):
            data["coverage_warning"] = (
                "Surface area differs from the reference. Check coverage before interpreting convergence."
            )
        self.dock.report.tables["Support coverage"] = rows
        self.dock.set_convergence(data)
        self.status.setText(self.dock.study_status.text())
        self.dock.widget().setCurrentIndex(1)
        return est
