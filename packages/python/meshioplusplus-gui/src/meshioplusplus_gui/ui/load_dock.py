"""Time functions and load combinations over point fields."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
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

from .. import load_text
from .curve_dock import _Plot


class LoadDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Load functions", window)
        self.setObjectName("loadDock")
        self.window = window
        self.functions = {}
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.fname = QLineEdit()
        self.fname.setPlaceholderText("name")
        self.fname.setAccessibleName("Function name")
        self.kind = QComboBox()
        self.kind.addItems(("table", "ramp", "step", "sine"))
        self.kind.setAccessibleName("Function kind")
        self.params = QLineEdit("0:0 1:1 2:0.5")
        self.params.setAccessibleName("Function parameters")
        self.params.setToolTip(
            "table: time:value pairs; ramp: start= end= [value=]; step: at= [value=]; "
            "sine: frequency= [amplitude= phase=]"
        )
        self.t0 = QDoubleSpinBox()
        self.t0.setRange(-1e9, 1e9)
        self.t1 = QDoubleSpinBox()
        self.t1.setRange(-1e9, 1e9)
        self.t1.setValue(2.0)
        for label, w in (
            ("Name", self.fname),
            ("Kind", self.kind),
            ("Parameters", self.params),
            ("Preview from", self.t0),
            ("Preview to", self.t1),
        ):
            form.addRow(label, w)
        self.save_button = QPushButton("Save function")
        self.save_button.clicked.connect(self.save)
        layout.addWidget(self.save_button)
        self.plot = _Plot()
        layout.addWidget(self.plot)
        layout.addWidget(QLabel("Combination: point field, factor, optional function"))
        self.factors = QPlainTextEdit()
        self.factors.setMaximumHeight(70)
        self.factors.setAccessibleName("Combination")
        layout.addWidget(self.factors)
        form2 = QFormLayout()
        layout.addLayout(form2)
        self.result = QLineEdit("combined")
        self.result.setAccessibleName("Result field")
        self.time = QDoubleSpinBox()
        self.time.setRange(-1e9, 1e9)
        self.time.setAccessibleName("Evaluate at time")
        form2.addRow("Result field", self.result)
        form2.addRow("At time", self.time)
        self.apply_button = QPushButton("Combine into point data")
        self.apply_button.clicked.connect(self.combine)
        layout.addWidget(self.apply_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def save(self):
        name = self.fname.text().strip()
        if not name.isidentifier():
            self.status.setText("Give the function an identifier as a name")
            return None
        try:
            f = load_text.parse_function(self.kind.currentText(), self.params.text())
            t, y = load_text.preview(f, self.t0.value(), self.t1.value())
        except (ValueError, KeyError) as exc:
            self.status.setText(f"Invalid function: {exc}")
            return None
        self.functions[name] = f
        lo = float(y.min())
        self.plot.curves = [(t, y - lo, Qt.blue)]
        self.plot.update()
        self.status.setText(
            f"Saved {name}: {y.min():.6g} to {y.max():.6g} over {t[0]:g} to {t[-1]:g}"
        )
        return f

    def combine(self):
        try:
            factors, assigned = load_text.parse_factors(self.factors.toPlainText())
            unknown = sorted(set(assigned.values()) - set(self.functions))
            if unknown:
                raise ValueError(f"unknown function(s): {', '.join(unknown)}")
            rep = self.window.session.combine_point_loads(
                self.result.text().strip(),
                factors,
                {k: self.functions[v] for k, v in assigned.items()},
                self.time.value(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot combine: {exc}")
            return None
        self.status.setText(
            f"Stored {self.result.text().strip()}; largest magnitude {rep['maximum']:.6g}"
        )
        return rep
