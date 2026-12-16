"""Boundary-layer stack design from flow conditions."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import bl_design

FIELDS = (
    ("y_plus", "Target y+", 1.0),
    ("velocity", "Flow velocity (m/s)", 10.0),
    ("length", "Reference length (m)", 1.0),
    ("nu", "Kinematic viscosity (m²/s)", 1.5e-5),
    ("ratio", "Growth ratio", 1.2),
    ("thickness", "Stack thickness (m)", 0.02),
    ("core_size", "Core mesh size (m)", 0.01),
)


class BoundaryLayerDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Boundary layer", window)
        self.setObjectName("boundaryLayerDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.fields = {}
        for key, label, default in FIELDS:
            box = QDoubleSpinBox()
            box.setDecimals(8)
            box.setRange(0.0, 1e12)
            box.setValue(default)
            box.setAccessibleName(label)
            self.fields[key] = box
            form.addRow(label, box)
        self.button = QPushButton("Design stack")
        self.button.clicked.connect(self.design)
        layout.addWidget(self.button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Layer", "Height", "Distance from wall"))
        self.table.setAccessibleName("Layers")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def design(self):
        try:
            res = bl_design.plan(**{k: b.value() for k, b in self.fields.items()})
        except ValueError as exc:
            self.status.setText(f"Cannot design: {exc}")
            return None
        n = res["count"]
        self.table.setRowCount(n)
        for i in range(n):
            for c, t in enumerate(
                (str(i + 1), f"{res['heights'][i]:.5g}", f"{res['total'][i]:.5g}")
            ):
                self.table.setItem(i, c, QTableWidgetItem(t))
        jump = res["transition"]
        advice = (
            "smooth transition"
            if 0.5 <= jump <= 2.0
            else "abrupt transition to the core mesh: adjust the ratio or thickness"
        )
        self.status.setText(
            f"First layer {res['first']:.5g}; {n} layer(s) reach {res['total'][-1]:.5g}; "
            f"last layer {res['last']:.5g}; core/last {jump:.3g} ({advice})"
        )
        return res
