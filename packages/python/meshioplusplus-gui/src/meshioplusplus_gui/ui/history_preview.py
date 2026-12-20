"""Preview and approve a history transformation without editing the raw record."""

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import signal_analysis as signals
from .parameter_help import parameter


class HistoryPreview(QWidget):
    def __init__(self, dock):
        super().__init__()
        self.dock = dock
        self.canvas = None
        self.panel = QVBoxLayout(self)
        self.form = QFormLayout()
        self.panel.addLayout(self.form)
        self.operation = QComboBox()
        for title, key in (
            ("Align by lag", "lag"),
            ("Align by triggers", "triggers"),
            ("Smooth", "smooth"),
            ("Detrend", "detrend"),
            ("Resample", "resample"),
            ("Calibrate sensor", "calibrate"),
        ):
            self.operation.addItem(title, key)
        self._field("Operation", self.operation)
        self.hint = QLabel()
        self.hint.setWordWrap(True)
        self.form.addRow(self.hint)
        self.interval = self._text(
            "Lag window (s)", "", "start end, blank for common interval"
        )
        self.triggers = self._text("Trigger times (s)", "", "history time, sensor time")
        self.step = self._text("Time step (s)", "0.01")
        self.edge = QComboBox()
        self.edge.addItem("Hold endpoint", "edge")
        self.edge.addItem("Reflect", "reflect")
        self._field("Smoothing edges", self.edge)
        self.bridge = QCheckBox("Allow crossing clock gaps")
        self.form.addRow(self.bridge)
        self.gain = self._text("Sensor gain", "1")
        self.offset = self._text("Sensor offset", "0")
        self.uncertainty = QComboBox()
        self.censor = QComboBox()
        self._field("Uncertainty column", self.uncertainty)
        self._field("Censor column", self.censor)
        self.preview_button = QPushButton("Preview changes")
        self.preview_button.clicked.connect(self.preview)
        self.panel.addWidget(self.preview_button)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.PlainText)
        self.panel.addWidget(self.summary)
        self.rows = QPlainTextEdit()
        self.rows.setAccessibleName("Contributing sensor rows")
        self.rows.setReadOnly(True)
        self.rows.setMaximumHeight(70)
        self.panel.addWidget(self.rows)
        self.apply_button = QPushButton("Add preview as new history")
        self.apply_button.clicked.connect(self.approve)
        self.cancel_button = QPushButton("Discard preview")
        self.cancel_button.clicked.connect(self.discard)
        self.panel.addWidget(self.apply_button)
        self.panel.addWidget(self.cancel_button)
        self.operation.currentIndexChanged.connect(self._fields)
        for box in (
            self.edge,
            self.uncertainty,
            self.censor,
            dock.curve,
            dock.reference,
        ):
            box.currentIndexChanged.connect(self.discard)
        self.bridge.toggled.connect(self.discard)
        dock.smoothing_width.valueChanged.connect(self.discard)
        self._fields()

    def _field(self, label, widget):
        widget.setAccessibleName(label)
        parameter(self.form, label, widget)

    def _text(self, label, value, hint=""):
        edit = QLineEdit(value)
        edit.setPlaceholderText(hint)
        edit.textChanged.connect(self.discard)
        self._field(label, edit)
        return edit

    def _fields(self):
        self.discard()
        kind = self.operation.currentData()
        self.form.setRowVisible(self.interval, kind == "lag")
        self.form.setRowVisible(self.triggers, kind == "triggers")
        self.form.setRowVisible(self.step, kind == "resample")
        self.form.setRowVisible(self.edge, kind == "smooth")
        self.form.setRowVisible(self.bridge, kind in ("smooth", "resample"))
        for widget in (self.gain, self.offset, self.uncertainty, self.censor):
            self.form.setRowVisible(widget, kind == "calibrate")
        if kind in ("triggers", "lag", "calibrate"):
            self.hint.setText(
                "History is the reference clock or prediction. Compare with is the sensor to change."
            )
        elif kind == "smooth":
            self.hint.setText(
                "Set the odd smoothing width under Alignment, smoothing and uncertainty."
            )
        else:
            self.hint.setText("Preview a copy of the selected History.")

    def reset_columns(self, names):
        self.discard()
        for box in (self.uncertainty, self.censor):
            box.clear()
            box.addItem("None", None)
            for name in names:
                box.addItem(name, name)

    def discard(self):
        self.pending = None
        self.apply_button.setEnabled(False)
        self.summary.clear()
        self.rows.clear()
        self.rows.hide()
        if self.canvas is not None:
            self.canvas.figure.clear()
            self.canvas.hide()

    @staticmethod
    def _pair(edit):
        values = [float(v) for v in edit.text().replace(",", " ").split()]
        if len(values) != 2:
            raise ValueError("enter two times in seconds")
        return values

    def preview(self):
        self.discard()
        try:
            doc = self.dock.window.session._require(None)
            by_name = {c["label"]: c for c in doc.histories}
            target = by_name[self.dock.curve.currentText()]
            source = by_name[self.dock.reference.currentText()]
            kind = self.operation.currentData()
            if kind in ("lag", "triggers", "calibrate") and source is target:
                raise ValueError("choose a separate sensor under Compare with")
            if kind == "calibrate":
                if self.uncertainty.currentData() is None:
                    raise ValueError("choose an uncertainty column")
                curve = signals.calibrate_history(
                    source,
                    target,
                    float(self.gain.text()),
                    float(self.offset.text()),
                    by_name[self.uncertainty.currentData()],
                    by_name.get(self.censor.currentData()),
                )
                revision = 1
                while f"{source['label']} (calibration {revision})" in by_name:
                    revision += 1
                curve["label"] = f"{source['label']} (calibration {revision})"
                curve["transform"]["revision"] = revision
            elif kind in ("lag", "triggers"):
                curve = signals.transform_history(
                    source,
                    "align",
                    target=target,
                    triggers=self._pair(self.triggers) if kind == "triggers" else None,
                    window=(
                        self._pair(self.interval)
                        if kind == "lag" and self.interval.text().strip()
                        else None
                    ),
                )
            else:
                source = target
                curve = signals.transform_history(
                    source,
                    kind,
                    edge=self.edge.currentData(),
                    width=self.dock.smoothing_width.value(),
                    bridge=self.bridge.isChecked(),
                    step=float(self.step.text()) if kind == "resample" else None,
                )
        except (KeyError, ValueError, RuntimeError) as exc:
            self.summary.setText(f"Cannot preview: {exc}")
            return None
        self.pending = (doc, source, target, curve)
        self._draw(source, target, curve)
        self.apply_button.setEnabled(True)
        return curve

    def _draw(self, source, target, curve):
        if self.canvas is None:
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            from matplotlib.figure import Figure

            self.canvas = FigureCanvasQTAgg(
                Figure(figsize=(4, 3), layout="constrained")
            )
            self.canvas.setAccessibleName("Original and proposed histories")
            self.canvas.setMinimumHeight(200)
            self.panel.insertWidget(2, self.canvas)
        axis = self.canvas.figure.subplots()
        axis.plot(source["times"], source["values"], "--", label="Original")
        if source is not target:
            axis.plot(target["times"], target["values"], label="History")
        axis.plot(curve["times"], curve["values"], label="Preview")
        meta = curve["transform"]
        if "window" in meta:
            axis.axvspan(*meta["window"], alpha=0.1)
        if "triggers" in meta:
            for t, colour in zip(meta["triggers"], ("C1", "C0")):
                axis.axvline(t, color=colour, linestyle=":")
        self.summary.setText(curve["label"])
        if "sigma" in meta:
            low, high = signals.uncertainty_band(curve["values"], meta["sigma"])
            axis.fill_between(curve["times"], low, high, alpha=0.2, color="C2")
            metrics = meta["metrics"]
            indices = ", ".join(str(i + 1) for i in metrics["used"])
            self.summary.setText(
                f"Weighted RMSE {metrics['rmse']:.6g} · {len(metrics['used'])} contributing sensor rows"
            )
            self.rows.setPlainText(indices)
            self.rows.show()
        axis.set_xlabel("Time (s)")
        axis.legend(fontsize=8)
        self.canvas.show()
        self.canvas.draw_idle()

    def approve(self):
        if self.pending is None:
            return None
        doc, source, target, curve = self.pending
        session = self.dock.window.session
        if session.document() is not doc or not all(
            any(item is c for item in doc.histories) for c in (source, target)
        ):
            self.discard()
            self.summary.setText("History changed. Preview again.")
            return None
        if any(c["label"] == curve["label"] for c in doc.histories):
            self.summary.setText("This history already exists.")
            return None
        doc.histories.append(curve)
        session.profiles_modified = True
        self.discard()
        session._emit("probe", doc.name)
        self.dock.refresh()
        self.summary.setText(f"Added {curve['label']}")
        return curve
