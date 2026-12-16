"""Place documents rigidly and check bounding-box interference."""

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


class AssemblyDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Assembly", window)
        self.setObjectName("assemblyDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.part = QComboBox()
        self.part.setAccessibleName("Part")
        form.addRow("Part", self.part)
        self.shift = []
        for axis in "XYZ":
            w = QDoubleSpinBox()
            w.setRange(-1e9, 1e9)
            w.setDecimals(6)
            w.setAccessibleName(f"Move {axis}")
            form.addRow(f"Move {axis}", w)
            self.shift.append(w)
        self.axis = QComboBox()
        for label, vec in (("X", (1, 0, 0)), ("Y", (0, 1, 0)), ("Z", (0, 0, 1))):
            self.axis.addItem(label, vec)
        self.axis.setAccessibleName("Rotation axis")
        self.angle = QDoubleSpinBox()
        self.angle.setRange(-360, 360)
        self.angle.setAccessibleName("Rotation angle")
        form.addRow("Rotate about", self.axis)
        form.addRow("Angle (deg)", self.angle)
        self.tolerance = QDoubleSpinBox()
        self.tolerance.setDecimals(6)
        self.tolerance.setRange(0, 1e9)
        self.tolerance.setAccessibleName("Interference tolerance")
        form.addRow("Tolerance", self.tolerance)
        self.place_button = QPushButton("Place part")
        self.place_button.clicked.connect(self.place)
        self.check_button = QPushButton("Check interference")
        self.check_button.clicked.connect(self.check)
        layout.addWidget(self.place_button)
        layout.addWidget(self.check_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Part", "Part", "Overlap"))
        self.table.setAccessibleName("Interfering pairs")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def refresh(self, *_):
        current = self.part.currentText()
        self.part.clear()
        self.part.addItems(sorted(self.window.session.documents))
        if current:
            self.part.setCurrentText(current)

    def place(self):
        name = self.part.currentText()
        if not name:
            self.status.setText("Open a part first")
            return None
        rotation = (
            (self.axis.currentData(), self.angle.value())
            if self.angle.value()
            else None
        )
        try:
            box = self.window.session.place_document(
                name, [w.value() for w in self.shift], rotation
            )
        except (ValueError, RuntimeError, KeyError) as exc:
            self.status.setText(str(exc))
            return None
        self.status.setText(
            f"{name} now spans {[round(x, 4) for x in box['min']]} to "
            f"{[round(x, 4) for x in box['max']]}"
        )
        return box

    def check(self):
        found = self.window.session.interference(self.tolerance.value())
        self.table.setRowCount(len(found))
        for r, d in enumerate(found):
            for c, text in enumerate(
                (d["first"], d["second"], f"{d['penetration']:.4g}")
            ):
                self.table.setItem(r, c, QTableWidgetItem(text))
        self.status.setText(
            f"{len(found)} interfering pair(s) by bounding box"
            if found
            else "No interference by bounding box"
        )
        return found
