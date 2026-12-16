"""Trace streamlines through a vector point field from line seeds."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from ..streamlines import seeds_on_line


def _vec(text):
    parts = [float(p) for p in text.replace(",", " ").split()]
    if len(parts) == 2:
        parts.append(0.0)
    if len(parts) != 3:
        raise ValueError("a point needs 2 or 3 numbers")
    return parts


class StreamlineDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Streamlines", window)
        self.setObjectName("streamlineDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.field = QComboBox()
        self.field.setAccessibleName("Vector field")
        self.start = QLineEdit("0 0 0")
        self.start.setAccessibleName("Seed line start")
        self.end = QLineEdit("0 1 0")
        self.end.setAccessibleName("Seed line end")
        self.count = QSpinBox()
        self.count.setRange(1, 500)
        self.count.setValue(5)
        self.count.setAccessibleName("Seed count")
        self.step = QDoubleSpinBox()
        self.step.setDecimals(6)
        self.step.setRange(1e-9, 1e9)
        self.step.setValue(0.05)
        self.step.setAccessibleName("Step length")
        self.max_steps = QSpinBox()
        self.max_steps.setRange(1, 100000)
        self.max_steps.setValue(500)
        self.max_steps.setAccessibleName("Maximum steps")
        for label, w in (
            ("Field", self.field),
            ("Seed start", self.start),
            ("Seed end", self.end),
            ("Seeds", self.count),
            ("Step", self.step),
            ("Max steps", self.max_steps),
        ):
            form.addRow(label, w)
        self.release = QLineEdit()
        self.release.setAccessibleName("Release time")
        self.release.setPlaceholderText("first (or last) recorded time")
        form.addRow("Release time", self.release)
        self.backward = QCheckBox("Integrate backward in time")
        form.addRow("", self.backward)
        self.observe = QLineEdit()
        self.observe.setAccessibleName("Observation time")
        self.observe.setPlaceholderText("last recorded time")
        form.addRow("Observe at", self.observe)
        self.releases = QSpinBox()
        self.releases.setRange(2, 1000)
        self.releases.setValue(20)
        self.releases.setAccessibleName("Particles released per seed")
        form.addRow("Releases", self.releases)
        self.streak_button = QPushButton("Trace streaklines (transient series)")
        self.streak_button.clicked.connect(self.trace_streaklines)
        self.pathline_button = QPushButton("Trace pathlines (transient series)")
        self.pathline_button.clicked.connect(self.trace_pathlines)
        self.refresh_button = QPushButton("Refresh fields")
        self.refresh_button.clicked.connect(self.refresh)
        self.trace_button = QPushButton("Trace")
        self.trace_button.clicked.connect(self.trace)
        layout.addWidget(self.refresh_button)
        layout.addWidget(self.trace_button)
        layout.addWidget(self.pathline_button)
        layout.addWidget(self.streak_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.refresh()

    def refresh(self):
        self.field.clear()
        doc = self.window.session.document()
        if doc is None:
            return []
        names = sorted(
            k for k, v in doc.mesh.point_data.items() if getattr(v, "ndim", 1) == 2
        )
        self.field.addItems(names)
        return names

    def trace_streaklines(self):
        """Show where dye released from each seed would be at one time."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            seeds = seeds_on_line(
                _vec(self.start.text()), _vec(self.end.text()), self.count.value()
            )
            text = self.observe.text().strip()
            doc, dropped = self.window.session.trace_streaklines(
                name,
                seeds,
                self.step.value(),
                observe_time=float(text) if text else None,
                releases=self.releases.value(),
                max_steps=self.max_steps.value(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot trace streaklines: {exc}")
            return None
        self.status.setText(
            f"{len(dropped)} streakline(s) in {doc.name}; "
            + f"{sum(dropped)} particle(s) left the domain before the observation"
        )
        return doc

    def trace_pathlines(self):
        """Release particles at a time and follow them through the steps."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            seeds = seeds_on_line(
                _vec(self.start.text()), _vec(self.end.text()), self.count.value()
            )
            text = self.release.text().strip()
            doc, reasons = self.window.session.trace_pathlines(
                name,
                seeds,
                self.step.value(),
                release_time=float(text) if text else None,
                max_steps=self.max_steps.value(),
                backward=self.backward.isChecked(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot trace pathlines: {exc}")
            return None
        kinds = {r: reasons.count(r) for r in sorted(set(reasons))}
        self.status.setText(
            f"{len(reasons)} pathline(s) in {doc.name}: "
            + ", ".join(f"{n} {r}" for r, n in kinds.items())
        )
        return doc

    def trace(self):
        name = self.field.currentText()
        if not name:
            self.status.setText("No vector point field in the active document")
            return None
        try:
            seeds = seeds_on_line(
                _vec(self.start.text()), _vec(self.end.text()), self.count.value()
            )
            doc, reasons = self.window.session.trace_streamlines(
                name, seeds, self.step.value(), self.max_steps.value()
            )
        except Exception as exc:
            self.status.setText(f"Cannot trace: {exc}")
            return None
        kinds = {r: reasons.count(r) for r in sorted(set(reasons))}
        self.status.setText(
            f"{len(reasons)} streamline(s) in {doc.name}: "
            + ", ".join(f"{n} {r}" for r, n in kinds.items())
        )
        return doc
