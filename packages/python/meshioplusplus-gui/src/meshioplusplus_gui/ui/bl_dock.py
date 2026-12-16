"""Boundary-layer stack design from flow conditions."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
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
        self.solve_for = QComboBox()
        self.solve_for.addItems(("first height", "ratio", "count", "thickness"))
        self.solve_for.setAccessibleName("Solve for")
        form.addRow("Solve the stack for", self.solve_for)
        self.count = QDoubleSpinBox()
        self.count.setDecimals(0)
        self.count.setRange(1, 10000)
        self.count.setValue(12)
        self.count.setAccessibleName("Layer count")
        form.addRow("Layer count", self.count)
        self.first_height = QDoubleSpinBox()
        self.first_height.setDecimals(10)
        self.first_height.setRange(0.0, 1e9)
        self.first_height.setValue(1e-4)
        self.first_height.setAccessibleName("First height")
        form.addRow("First height (m)", self.first_height)
        self.solve_button = QPushButton("Solve the stack")
        self.solve_button.clicked.connect(self.solve)
        self.button = QPushButton("Design stack")
        self.button.clicked.connect(self.design)
        layout.addWidget(self.button)
        layout.addWidget(self.solve_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Layer", "Height", "Distance from wall"))
        self.table.setAccessibleName("Layers")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def solve(self):
        """Solve first height, ratio, count or thickness from the other three
        (the thickness and ratio fields above, the count and first height
        here) and show the resulting layer table."""
        which = self.solve_for.currentText()
        given = dict(
            first=self.first_height.value(),
            ratio=self.fields["ratio"].value(),
            count=self.count.value(),
            thickness=self.fields["thickness"].value(),
        )
        key = "first" if which == "first height" else which
        given[key] = None
        try:
            res = bl_design.solve_stack(**given)
        except ValueError as exc:
            self.status.setText(f"Cannot solve: {exc}")
            return None
        if key == "first":
            self.first_height.setValue(res["first"])
        elif key == "ratio":
            self.fields["ratio"].setValue(res["ratio"])
        elif key == "count":
            self.count.setValue(res["count"])
        else:
            self.fields["thickness"].setValue(res["thickness"])
        heights, total = bl_design.layers(res["first"], res["ratio"], int(res["count"]))
        self.table.setRowCount(len(heights))
        for i in range(len(heights)):
            for c, t in enumerate((str(i + 1), f"{heights[i]:.5g}", f"{total[i]:.5g}")):
                self.table.setItem(i, c, QTableWidgetItem(t))
        self.status.setText(
            f"Solved {which}: {res[key]:.6g}; {int(res['count'])} layer(s) of "
            f"growth {res['ratio']:.6g} from {res['first']:.5g} reach "
            f"{res['achieved']:.6g}"
        )
        return res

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
        a = bl_design.assumptions(
            self.fields["y_plus"].value(),
            self.fields["velocity"].value(),
            self.fields["length"].value(),
            self.fields["nu"].value(),
        )
        self.assumptions = a
        self.status.setText(
            self.status.text()
            + f". Assumes {a['model']}: Re {a['reynolds']:.3g}, "
            + f"Cf {a['skin_friction']:.3g}, friction velocity "
            + f"{a['friction_velocity']:.3g} m/s"
        )
        return res
