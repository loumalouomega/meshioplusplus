"""Material curve editor with a bilinear fit."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QPainter, QPen
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import curve_text


class _Plot(QWidget):
    def __init__(self):
        super().__init__()
        self.setMinimumHeight(140)
        self.curves = []  # (xs, ys, colour)
        self.setAccessibleName("Curve plot")

    def paintEvent(self, _event):
        p = QPainter(self)
        if not self.curves:
            return
        xs = [x for c in self.curves for x in c[0]]
        ys = [y for c in self.curves for y in c[1]]
        x0, x1, y1 = min(xs), max(xs), max(ys)
        w, h = self.width() - 8, self.height() - 8

        def pt(x, y):
            return QPointF(
                4 + (x - x0) / max(x1 - x0, 1e-30) * w,
                4 + h - y / max(y1, 1e-30) * h,
            )

        for xs_, ys_, colour in self.curves:
            p.setPen(QPen(colour, 2))
            for i in range(len(xs_) - 1):
                p.drawLine(pt(xs_[i], ys_[i]), pt(xs_[i + 1], ys_[i + 1]))


class CurveDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Material curve", window)
        self.setObjectName("curveDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("Strain and stress, one pair per line"))
        self.text = QPlainTextEdit()
        self.text.setAccessibleName("Curve table")
        layout.addWidget(self.text)
        self.path = QLineEdit()
        self.path.setPlaceholderText("or a CSV / text file")
        self.path.setAccessibleName("Curve file")
        layout.addWidget(self.path)
        self.load_button = QPushButton("Load file")
        self.load_button.clicked.connect(self.load)
        layout.addWidget(self.load_button)
        form = QFormLayout()
        layout.addLayout(form)
        self.offset = QDoubleSpinBox()
        self.offset.setDecimals(5)
        self.offset.setRange(1e-6, 0.5)
        self.offset.setValue(0.002)
        self.offset.setAccessibleName("Yield offset strain")
        form.addRow("Offset strain", self.offset)
        self.fit_button = QPushButton("Fit bilinear")
        self.fit_button.clicked.connect(self.fit)
        layout.addWidget(self.fit_button)
        self.material = QLineEdit("fitted_steel")
        self.material.setAccessibleName("Material name")
        self.poisson = QDoubleSpinBox()
        self.poisson.setRange(0.0, 0.499)
        self.poisson.setDecimals(3)
        self.poisson.setValue(0.3)
        self.poisson.setAccessibleName("Poisson ratio")
        form.addRow("Material name", self.material)
        form.addRow("Poisson ratio", self.poisson)
        layout.addWidget(
            QLabel("Temperature tables (optional): PROPERTY T:value T:value")
        )
        self.tables = QPlainTextEdit()
        self.tables.setMaximumHeight(60)
        self.tables.setAccessibleName("Temperature tables")
        layout.addWidget(self.tables)
        self.assign_button = QPushButton("Add to the problem as a material")
        self.assign_button.clicked.connect(self.assign)
        layout.addWidget(self.assign_button)
        self.plot = _Plot()
        layout.addWidget(self.plot)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def load(self):
        try:
            self.text.setPlainText(Path(self.path.text().strip()).read_text("utf-8"))
        except (OSError, ValueError) as exc:
            self.status.setText(f"Cannot read: {exc}")
            return False
        return True

    def fit(self):
        from PySide6.QtCore import Qt as _Qt

        try:
            res = curve_text.analyse(self.text.toPlainText(), self.offset.value())
        except ValueError as exc:
            self.result = None
            self.status.setText(f"Invalid table: {exc}")
            return None
        self.result = res
        if res["problems"]:
            self.status.setText("Unusable curve: " + "; ".join(res["problems"]))
            self.plot.curves = []
            if "strain" in res:
                self.plot.curves = [(res["strain"], res["stress"], _Qt.blue)]
            self.plot.update()
            return res
        self.plot.curves = [
            (res["strain"], res["stress"], _Qt.blue),
            (*res["bilinear"], _Qt.red),
        ]
        self.plot.update()
        self.status.setText(
            f"E = {res['modulus']:.6g}; yield = {res['yield_stress']:.6g}; "
            f"hardening slope = {res['hardening']:.6g}"
        )
        return res

    def assign(self):
        res = self.result
        if not res or res.get("problems") or "yield_stress" not in res:
            self.status.setText("Fit a usable curve first")
            return None
        try:
            mat = self.window.session.add_fitted_material(
                self.material.text(),
                res["modulus"],
                res["yield_stress"],
                res["hardening"],
                poisson=self.poisson.value(),
                temperature_tables=curve_text.parse_temperature_tables(
                    self.tables.toPlainText()
                ),
            )
        except Exception as exc:
            self.status.setText(f"Cannot add material: {exc}")
            return None
        self.status.setText(f"Added material {mat.name} to the problem")
        return mat
