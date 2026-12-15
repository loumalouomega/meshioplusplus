"""Explore the active result component without changing the source mesh."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QPainter
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QPushButton,
    QSlider,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .. import results_display as rd
from ..session import call_text


class Histogram(QWidget):
    selected = Signal(float, float)

    def __init__(self):
        super().__init__()
        self.setFixedHeight(86)
        self.setToolTip("Click a bar to select its value interval")
        self.counts = []
        self.edges = []
        self.interval = None

    def paintEvent(self, event):
        if not len(self.counts):
            return
        painter = QPainter(self)
        w = self.width() / len(self.counts)
        scale = (self.height() - 4) / max(self.counts)
        for i, count in enumerate(self.counts):
            selected = (
                self.interval
                and self.edges[i] <= self.interval[1]
                and self.edges[i + 1] > self.interval[0]
            )
            height = count * scale
            painter.fillRect(
                QRectF(i * w, self.height() - height, w - 1, height),
                QColor("#ed983a" if selected else "#398bd2"),
            )
        painter.end()

    def mousePressEvent(self, event):
        if event.button() == Qt.LeftButton and len(self.counts):
            i = min(
                len(self.counts) - 1,
                int(event.position().x() * len(self.counts) / self.width()),
            )
            high = self.edges[i + 1]
            if i + 1 < len(self.counts):
                high = np.nextafter(high, -np.inf)
            self.selected.emit(self.edges[i], high)


class FieldDock(QDockWidget):
    """Distribution, inclusive whole-cell filters and interpolated point contours."""

    def __init__(self, window):
        super().__init__("Field explorer", window)
        self.window = window
        self.setObjectName("fieldExplorerDock")
        self.key = None
        self.values = np.array([])
        body = QWidget()
        root = QVBoxLayout(body)
        self.summary = QLabel()
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setWordWrap(True)
        root.addWidget(self.summary)
        self.controls = QWidget()
        layout = QVBoxLayout(self.controls)
        layout.setContentsMargins(0, 0, 0, 0)
        root.addWidget(self.controls)
        self.chart = Histogram()
        self.chart.selected.connect(self.set_interval)
        layout.addWidget(self.chart)
        row = QHBoxLayout()
        layout.addLayout(row)
        for text, low in (("Full range", 0), ("P5 – P95", 5), ("Top 10%", 90)):
            button = QPushButton(text)
            button.clicked.connect(lambda checked=False, p=low: self.percentiles(p))
            row.addWidget(button)
        bounds = QHBoxLayout()
        self.low, self.high = QLineEdit(), QLineEdit()
        for edit, label in ((self.low, "Minimum"), (self.high, "Maximum")):
            edit.setAccessibleName(label)
            edit.textChanged.connect(self.update_count)
            bounds.addWidget(edit)
        layout.addLayout(bounds)
        self.count = QLabel()
        layout.addWidget(self.count)
        self.every = QCheckBox("Require every node of a cell")
        layout.addWidget(self.every)
        row = QHBoxLayout()
        layout.addLayout(row)
        for title, slot in (("Threshold", self.threshold), ("Fit colours", self.fit)):
            button = QPushButton(title)
            button.clicked.connect(slot)
            row.addWidget(button)
        save = QPushButton("Save interval as element set…")
        save.setToolTip("Re-evaluate this interval on the full mesh at each time step")
        save.clicked.connect(self.save_set)
        layout.addWidget(save)
        self.contours = QWidget()
        form = QFormLayout(self.contours)
        form.setContentsMargins(0, 8, 0, 0)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, 1000)
        self.slider.setAccessibleName("Contour position")
        self.slider.valueChanged.connect(self.slide)
        self.slider.sliderReleased.connect(self.preview)
        form.addRow("Iso value", self.slider)
        self.levels = QLineEdit()
        self.levels.setPlaceholderText("Comma-separated levels")
        self.levels.returnPressed.connect(self.preview)
        form.addRow("Levels", self.levels)
        row = QHBoxLayout()
        self.number = QSpinBox()
        self.number.setRange(1, 32)
        self.number.setValue(5)
        row.addWidget(self.number)
        generate = QPushButton("Space in interval")
        generate.clicked.connect(self.space_levels)
        row.addWidget(generate)
        form.addRow("Count", row)
        row = QHBoxLayout()
        for title, slot in (("Preview", self.preview), ("Extract mesh", self.extract)):
            button = QPushButton(title)
            button.clicked.connect(slot)
            row.addWidget(button)
        form.addRow(row)
        layout.addWidget(self.contours)
        self.notice = QLabel()
        self.notice.setWordWrap(True)
        layout.addWidget(self.notice)
        clear = QPushButton("Clear filter")
        clear.clicked.connect(lambda: self.window._set_view(field_filter=None))
        root.addWidget(clear)
        root.addStretch()
        self.setWidget(body)
        self.visibilityChanged.connect(self.refresh)

    def refresh(self, *_):
        if self.isHidden():
            self.key = None
            self.values = np.array([])
            return
        doc = self.window.session.document()
        view = doc.view if doc else None
        field = view.color_by if view else None
        if not field or rd.is_part(field):
            self.controls.hide()
            self.summary.setText("Choose a numeric field in Documents → Colour by.")
            self.key = None
            return
        key = (doc.name, id(doc.mesh), doc.step, field, view.component)
        if key != self.key:
            try:
                where, values = rd.field_values(doc.mesh, field, view.component)
                self.values = values[np.isfinite(values)]
                if not self.values.size:
                    raise ValueError("No finite values")
                self.chart.counts, self.chart.edges = np.histogram(self.values, bins=32)
            except (TypeError, ValueError, KeyError, OverflowError) as exc:
                self.controls.hide()
                self.summary.setText(str(exc))
                self.key = None
                return
            self.key = key
            self.bounds = float(self.values.min()), float(self.values.max())
            low, high = self.bounds
            component = rd.component_label(view.component)
            self.summary.setText(
                f"{field}  {component}\n{low:.6g} … {high:.6g}   ·   Mean {self.values.mean():.6g}\n"
                f"{self.values.size:,} finite   ·   {values.size - self.values.size:,} excluded"
            )
            self.every.setVisible(where == "point")
            self.contours.setVisible(
                where == "point" and values.size == self.values.size and low < high
            )
            self.set_interval(low, high)
            self.slider.setValue(500)
            self.slide(500)
        spec = view.field_filter
        if spec and spec[0] == "iso":
            if len(spec) == 2 and self.bounds[1] > self.bounds[0]:
                self.slider.setValue(
                    int(
                        np.clip(
                            1000
                            * (spec[1] - self.bounds[0])
                            / (self.bounds[1] - self.bounds[0]),
                            0,
                            1000,
                        )
                    )
                )
            self.levels.setText(", ".join(str(v) for v in spec[1:]))
        elif spec:
            self.every.setChecked(spec[0] == "all")
            self.set_interval(*spec[1:])
        self.controls.show()
        if spec:
            n = self.window.scene.filtered_cell_count(doc.name)
            self.notice.setText(
                f"{n:,} preview cells in the main view. Picking uses the faint source mesh."
            )
        else:
            self.notice.setText("Select an interval or click a histogram bar.")

    def set_interval(self, low, high):
        self.low.setText(str(float(low)))
        self.low.setCursorPosition(0)
        self.high.setText(str(float(high)))
        self.high.setCursorPosition(0)
        self.update_count()

    def percentiles(self, p):
        self.set_interval(*np.percentile(self.values, [p, 95 if p == 5 else 100]))

    def interval(self):
        low, high = float(self.low.text()), float(self.high.text())
        if not np.isfinite([low, high]).all() or low > high:
            raise ValueError("Enter finite bounds in ascending order.")
        return low, high

    def update_count(self):
        try:
            lo, hi = self.interval()
        except ValueError:
            self.count.setText("Enter a valid interval")
            return
        self.chart.interval = (lo, hi)
        self.chart.update()
        n = np.count_nonzero((self.values >= lo) & (self.values <= hi))
        self.count.setText(f"{n:,} of {self.values.size:,} values in interval")

    def threshold(self):
        try:
            spec = ("all" if self.every.isChecked() else "any", *self.interval())
            self.window._set_view(field_filter=spec)
        except ValueError as exc:
            self.notice.setText(str(exc))

    def save_set(self):
        try:
            interval = ("all" if self.every.isChecked() else "any", *self.interval())
        except ValueError as exc:
            self.notice.setText(str(exc))
            return
        document, _, _, field, component = self.key
        name, ok = QInputDialog.getText(self, "New element set", "Set name")
        if not ok:
            return
        name = name.strip()
        if not name or name in self.window.session.selection_sets:
            self.notice.setText("Enter a unique, non-empty set name.")
            return
        query = dict(
            kind="threshold", field=field, component=component, interval=interval
        )
        code = call_text(
            "session",
            "define_selection",
            name,
            mode="query",
            query=query,
            document=document,
        )

        def show_set():
            dock = self.window.selection_dock
            dock.show()
            dock.raise_()
            dock.select(name)

        self.window.run_command(code, then=show_set)

    def fit(self):
        try:
            lo, hi = self.interval()
            if lo == hi:
                raise ValueError("Colour limits must be different.")
            self.window._set_view(range=(lo, hi))
        except ValueError as exc:
            self.notice.setText(str(exc))

    def slide(self, value):
        lo, hi = self.bounds
        self.levels.setText(str(lo + (hi - lo) * value / 1000))

    def space_levels(self):
        try:
            lo, hi = self.interval()
            self.levels.setText(
                ", ".join(
                    str(float(v))
                    for v in np.linspace(lo, hi, self.number.value() + 2)[1:-1]
                )
            )
        except ValueError as exc:
            self.notice.setText(str(exc))

    def contour_spec(self):
        try:
            return rd.field_filter_spec(
                self.key[3], ("iso", *self.levels.text().split(","))
            )
        except ValueError:
            self.notice.setText("Enter 1 to 32 finite levels separated by commas.")
            return None

    def preview(self):
        spec = self.contour_spec()
        if spec:
            self.window._set_view(field_filter=spec)

    def extract(self):
        spec = self.contour_spec()
        if spec:
            name, _, _, field, component = self.key
            self.window.run_command(
                call_text(
                    "session",
                    "extract_contours",
                    field,
                    list(spec[1:]),
                    component=component,
                    document=name,
                ),
                True,
            )
