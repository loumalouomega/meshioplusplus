"""Material curve editor with a bilinear fit."""

from __future__ import annotations

from math import isfinite
from pathlib import Path

from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPen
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
from .parameter_help import parameter
from .tool_panels import section


class _Plot(QWidget):
    #: emitted with the data-x bounds of a horizontal drag across the chart
    range_selected = Signal(float, float)

    def __init__(self):
        super().__init__()
        self.setMinimumHeight(140)
        self._drag = None  # (start pixel, current pixel) while the button is held
        self.selection = None  # (low, high) in data x, shaded when set
        self.curves = []  # (xs, ys, colour)
        self.setAccessibleName("Curve plot")

    def x_range(self):
        """The data-x extent of the curves, or ``None`` with no curves."""
        xs = [x for c in self.curves for x in c[0]]
        return (min(xs), max(xs)) if xs else None

    def x_at(self, pixel):
        """The data x under the horizontal pixel ``pixel`` (clamped to the
        plotted extent), ``None`` with no curves."""
        extent = self.x_range()
        if extent is None:
            return None
        t = min(max((pixel - 4) / max(self.width() - 8, 1), 0.0), 1.0)
        return extent[0] + t * (extent[1] - extent[0])

    def pixel_at(self, x):
        x0, x1 = self.x_range()
        return 4 + (x - x0) / max(x1 - x0, 1e-30) * (self.width() - 8)

    def mousePressEvent(self, event):
        if event.button() == Qt.LeftButton and self.curves:
            self._drag = (event.position().x(), event.position().x())

    def mouseMoveEvent(self, event):
        if self._drag is not None:
            self._drag = (self._drag[0], event.position().x())
            self.update()

    def mouseReleaseEvent(self, event):
        if self._drag is None:
            return
        a, b = self._drag[0], event.position().x()
        self._drag = None
        lo, hi = sorted((self.x_at(a), self.x_at(b)))
        if self.width() > 0 and abs(b - a) >= 3 and hi > lo:
            self.selection = (lo, hi)
            self.range_selected.emit(lo, hi)
        self.update()

    def paintEvent(self, _event):
        p = QPainter(self)
        if not self.curves:
            return
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), self.palette().base())
        grid = self.palette().text().color()
        grid.setAlpha(38)
        p.setPen(grid)
        for i in range(1, 4):
            x = self.width() * i // 4
            y = self.height() * i // 4
            p.drawLine(x, 0, x, self.height())
            p.drawLine(0, y, self.width(), y)
        band = self.selection
        if self._drag is not None:
            band = tuple(sorted(self.x_at(v) for v in self._drag))
        if band is not None:
            left, right = (self.pixel_at(v) for v in band)
            p.fillRect(
                int(left),
                0,
                max(int(right - left), 1),
                self.height(),
                QColor(255, 200, 0, 70),
            )
        xs = [x for c in self.curves for x in c[0]]
        ys = [y for c in self.curves for y in c[1] if isfinite(y)]
        x0, x1 = min(xs), max(xs)
        y0, y1 = min(0, min(ys, default=0)), max(0, max(ys, default=0))
        w, h = self.width() - 8, self.height() - 8

        def pt(x, y):
            return QPointF(
                4 + (x - x0) / max(x1 - x0, 1e-30) * w,
                4 + h - (y - y0) / max(y1 - y0, 1e-30) * h,
            )

        if y0 < 0:
            p.setPen(self.palette().mid().color())
            p.drawLine(pt(x0, 0), pt(x1, 0))
        light = self.palette().base().color().lightness() > 128
        colours = (
            ("#1263a3", "#b92d43", "#157445", "#9042ae", "#976209")
            if light
            else ("#76ceff", "#ff967e", "#69dfa7", "#e2a2ff", "#ffdd65")
        )
        for index, (xs_, ys_, _) in enumerate(self.curves):
            p.setPen(QPen(QColor(colours[index % len(colours)]), 2))
            previous = None
            for x, y in zip(xs_, ys_):
                if not isfinite(y):
                    previous = None
                    p.save()
                    p.setPen(QPen(QColor("#de8220"), 2))
                    p.drawLine(pt(x, y0), pt(x, y0) + QPointF(0, -6))
                    p.restore()
                    continue
                current = pt(x, y)
                if previous is None:
                    p.drawPoint(current)
                else:
                    p.drawLine(previous, current)
                previous = current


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
        parameter(form, "Offset strain", self.offset)
        self.fit_button = QPushButton("Fit bilinear")
        self.fit_button.clicked.connect(self.fit)
        layout.addWidget(self.fit_button)
        options0 = section(layout, "Assign material and temperature data")
        form = QFormLayout()
        options0.addLayout(form)
        self.material = QLineEdit("fitted_steel")
        self.material.setAccessibleName("Material name")
        self.poisson = QDoubleSpinBox()
        self.poisson.setRange(0.0, 0.499)
        self.poisson.setDecimals(3)
        self.poisson.setValue(0.3)
        self.poisson.setAccessibleName("Poisson ratio")
        parameter(form, "Material name", self.material)
        parameter(form, "Poisson ratio", self.poisson)
        options0.addWidget(
            QLabel("Temperature tables (optional): PROPERTY T:value T:value")
        )
        self.tables = QPlainTextEdit()
        self.tables.setMaximumHeight(60)
        self.tables.setAccessibleName("Temperature tables")
        options0.addWidget(self.tables)
        self.assign_button = QPushButton("Add to the problem as a material")
        self.assign_button.clicked.connect(self.assign)
        options0.addWidget(self.assign_button)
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
