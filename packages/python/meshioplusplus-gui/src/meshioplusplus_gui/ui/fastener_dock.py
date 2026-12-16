"""Fastener pattern and load sharing."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import fastener_text
from .parameter_help import group, parameter


def _spin(lo=-1e12, hi=1e12, value=0.0, decimals=4, name=""):
    box = QDoubleSpinBox()
    box.setDecimals(decimals)
    box.setRange(lo, hi)
    box.setValue(value)
    box.setAccessibleName(name)
    return box


class FastenerDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Fasteners", window)
        self.setObjectName("fastenerDock")
        self.window = window
        self.points = None
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Fastener pattern", "pattern")
        self.kind = QComboBox()
        self.kind.addItems(("circular", "listed"))
        self.cx, self.cy = _spin(name="Centre x"), _spin(name="Centre y")
        self.radius = _spin(0.0, 1e12, 25.0, name="Pattern radius")
        self.count = QSpinBox()
        self.count.setRange(1, 1000)
        self.count.setValue(6)
        self.count.setAccessibleName("Fastener count")
        self.start = _spin(name="Start angle")
        self.listed = QPlainTextEdit()
        self.listed.setMaximumHeight(60)
        self.listed.setPlaceholderText("x y per line (listed pattern)")
        self.listed.setAccessibleName("Listed fasteners")
        for label, w in (
            ("Pattern", self.kind),
            ("Centre x", self.cx),
            ("Centre y", self.cy),
            ("Radius", self.radius),
            ("Count", self.count),
            ("Start angle (deg)", self.start),
        ):
            parameter(
                form,
                label,
                w,
                (
                    "Distance from the pattern centre to each bolt centre."
                    if w is self.radius
                    else None
                ),
            )
        layout.addWidget(self.listed)

        def pattern_changed(kind):
            circular = kind == "circular"
            for field in (self.cx, self.cy, self.radius, self.count, self.start):
                form.setRowVisible(field, circular)
            self.listed.setVisible(not circular)

        self.kind.currentTextChanged.connect(pattern_changed)
        pattern_changed(self.kind.currentText())
        form2 = group(layout, "Applied loads", "force")
        self.fx = _spin(name="Force x")
        self.fy = _spin(value=-1000.0, name="Force y")
        self.moment = _spin(name="Moment")
        self.diameter = _spin(0.0, 1e9, 8.0, name="Fastener diameter")
        self.thickness = _spin(0.0, 1e9, 4.0, name="Plate thickness")
        self.torque = _spin(0.0, 1e12, 0.0, name="Tightening torque")
        for label, w in (
            ("Force Fx", self.fx),
            ("Force Fy", self.fy),
            ("Moment about centroid", self.moment),
            ("Diameter", self.diameter),
            ("Plate thickness", self.thickness),
            ("Torque (optional)", self.torque),
        ):
            if w is self.diameter:
                form2 = group(layout, "Joint properties", "link")
            parameter(form2, label, w)
        self.analyse_button = QPushButton("Share the load")
        self.analyse_button.clicked.connect(self.analyse)
        self.add_button = QPushButton("Add fastener positions as points")
        self.add_button.clicked.connect(self.add_points)
        layout.addWidget(self.analyse_button)
        layout.addWidget(self.add_button)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Fastener", "Fx", "Fy", "Magnitude"))
        self.table.setAccessibleName("Fastener loads")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def pattern(self):
        if self.kind.currentText() == "listed":
            return fastener_text.parse_points(self.listed.toPlainText())
        return fastener_text.circular(
            (self.cx.value(), self.cy.value()),
            self.radius.value(),
            self.count.value(),
            self.start.value(),
        )

    def analyse(self):
        try:
            pts = self.pattern()
            res = fastener_text.analyse(
                pts,
                (self.fx.value(), self.fy.value()),
                self.moment.value(),
                self.diameter.value(),
                self.thickness.value(),
                self.torque.value(),
            )
        except ValueError as exc:
            self.result = None
            self.status.setText(f"Cannot analyse: {exc}")
            return None
        self.points, self.result = pts, res
        self.table.setRowCount(len(pts))
        for i, (s, m) in enumerate(zip(res["share"], res["magnitude"])):
            for c, t in enumerate(
                (str(i + 1), f"{s[0]:.5g}", f"{s[1]:.5g}", f"{m:.5g}")
            ):
                self.table.setItem(i, c, QTableWidgetItem(t))
        text = (
            f"Critical fastener {res['critical'] + 1}: {res['peak']:.5g}; "
            f"bearing stress {res['bearing']:.5g}"
        )
        if res["preload"] is not None:
            text += f"; preload {res['preload']:.5g}"
        self.status.setText(text)
        return res

    def add_points(self):
        try:
            pts = self.pattern()
        except ValueError as exc:
            self.status.setText(f"Cannot add: {exc}")
            return None
        import meshioplusplus as mio

        xyz = np.column_stack([pts, np.zeros(len(pts))])
        doc = self.window.session.add(
            mio.Mesh(xyz, [("vertex", np.arange(len(pts)).reshape(-1, 1))]),
            "fasteners",
        )
        self.status.setText(f"Added {doc.name} with {len(pts)} point(s)")
        return doc
