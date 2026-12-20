"""Inspect a resonance without changing the source modes or measured response."""

from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .. import modal
from .curve_dock import _Plot
from .parameter_help import parameter


class ResonancePanel(QWidget):
    row_selected = Signal(int)

    def __init__(self, session):
        super().__init__()
        self.session = session
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        form = QFormLayout()
        layout.addLayout(form)
        self.units = QComboBox()
        self.units.setAccessibleName("Peak frequency units")
        self.units.addItem("Hz", 1.0)
        self.units.addItem("rad/s", 2 * np.pi)
        self.units.currentIndexChanged.connect(self._labels)
        parameter(form, "Frequency units", self.units)
        self.peaks = QComboBox()
        self.peaks.setAccessibleName("Resonance peak")
        self.peaks.currentIndexChanged.connect(self._select)
        parameter(form, "Peak", self.peaks)
        self.reference = QComboBox()
        self.reference.addItems(["Cosine", "Sine"])
        self.reference.setAccessibleName("Drive phase convention")
        self.reference.currentIndexChanged.connect(self._update_cycle)
        parameter(form, "Drive reference", self.reference)
        self.phase = QSpinBox()
        self.phase.setRange(0, 360)
        self.phase.setSuffix("°")
        self.phase.setAccessibleName("Drive phase")
        self.phase.valueChanged.connect(self._update_cycle)
        parameter(form, "Drive phase", self.phase)
        self.normalise = QCheckBox("Normalise by peak amplitude")
        self.normalise.toggled.connect(self._update_cycle)
        form.addRow(self.normalise)
        self.trace = _Plot()
        self.trace.setAccessibleName("Sensor response over one period")
        layout.addWidget(self.trace)
        self.readout = QLabel()
        self.readout.setWordWrap(True)
        self.readout.setTextFormat(Qt.PlainText)
        layout.addWidget(self.readout)
        self.map_button = QPushButton("Add operating shape to viewport")
        self.map_button.clicked.connect(self.map_shape)
        layout.addWidget(self.map_button)
        self.path = QLineEdit()
        self.path.setAccessibleName("Resonance figure path")
        self.path.setPlaceholderText("resonance.png, .svg or .pdf")
        layout.addWidget(self.path)
        self.save = QPushButton("Save resonance figure")
        self.save.clicked.connect(self.export)
        layout.addWidget(self.save)
        self.notice = QLabel()
        self.notice.setWordWrap(True)
        self.notice.setTextFormat(Qt.PlainText)
        layout.addWidget(self.notice)
        self.clear()

    def clear(self):
        self.peaks.clear()
        self.model = self.shape = self.cycle = None
        self.grid = self.response = None
        self.trace.curves = []
        self.trace.selection = None
        self.trace.update()
        self.map_button.setEnabled(False)
        self.save.setEnabled(False)
        self.readout.setText("Compute or supply a response with a resonance peak.")
        self.notice.clear()

    def set_response(self, result, model):
        """Keep the original sweep inputs so edited controls cannot change a peak."""
        self.grid, self.response, peaks = result
        self.model = model
        if not peaks:
            self.readout.setText("No local magnitude maximum in this sweep.")
            return
        for frequency, _ in peaks:
            row = int(np.searchsorted(self.grid, frequency))
            self.peaks.addItem("", row)
        self._labels()

    def _labels(self):
        for i in range(self.peaks.count()):
            row = self.peaks.itemData(i)
            f = self.grid[row] * self.units.currentData()
            self.peaks.setItemText(
                i, f"{f:.8g} {self.units.currentText()} · {abs(self.response[row]):.5g}"
            )

    def select_row(self, row, *_):
        index = self.peaks.findData(row)
        if index >= 0:
            self.peaks.setCurrentIndex(index)

    def _select(self, index):
        if index < 0:
            return
        row = self.peaks.currentData()
        self.frequency = self.grid[row]
        self.shape = None
        if self.model is not None:
            self.shape = modal.operating_shape(
                self.frequency,
                self.model["freqs"],
                self.model["shapes"],
                self.model["damping"],
                self.model["drive"],
            )
        self._update_cycle()
        self.row_selected.emit(row)

    def _update_cycle(self):
        row = self.peaks.currentData()
        if row is None:
            return
        self.notice.clear()
        self.cycle = modal.harmonic_cycle(
            self.frequency,
            self.response[row],
            self.shape,
            phase=self.phase.value(),
            sine=self.reference.currentIndex() == 1,
            normalise=self.normalise.isChecked(),
        )
        self.trace.curves = [(self.cycle["seconds"], self.cycle["trace"], Qt.blue)]
        self.trace.selection = (self.cycle["instant"], self.cycle["instant"])
        self.trace.update()
        self.map_button.setEnabled(self.shape is not None)
        self.save.setEnabled(True)
        sensor = (
            "Supplied sensor" if self.model is None else f"Node {self.model['sensor']}"
        )
        self.readout.setText(
            f"{sensor} · period {1 / self.frequency:.6g} s · "
            f"{self.cycle['value']:.6g} at {self.cycle['instant']:.6g} s"
            + (" · No spatial data supplied." if self.shape is None else "")
        )

    def map_shape(self):
        if self.shape is None:
            return None
        source = self.model["source"]
        doc = self.session.documents.get(source)
        if doc is None or doc.mesh is not self.model["mesh"]:
            self.notice.setText("The source changed. Recompute the response.")
            return None
        added = self.session.add_operating_shape(
            source, self.frequency, self.shape, self.cycle["snapshot"]
        )
        self.notice.setText(f"Added {added.name} at {self.phase.value()}°")
        return added

    def figure(self):
        """Plot the sensor spectrum and one cycle with the selected phase marked."""
        from matplotlib.figure import Figure

        count = 2 if self.shape is None else 3
        fig = Figure(figsize=(8, 2.6 * count + 1), layout="constrained")
        spectrum, trace, *profile = fig.subplots(count)
        factor = self.units.currentData()
        unit = self.units.currentText()
        spectrum.plot(self.grid * factor, np.abs(self.response))
        row = self.peaks.currentData()
        spectrum.scatter(
            self.frequency * factor, abs(self.response[row]), color="#c75118", zorder=3
        )
        spectrum.set(xlabel=f"Frequency ({unit})", ylabel="Magnitude")
        trace.plot(self.cycle["seconds"], self.cycle["trace"])
        trace.scatter(
            self.cycle["instant"], self.cycle["value"], color="#c75118", zorder=3
        )
        trace.set(xlabel="Time (s)", ylabel="Sensor response")
        caption = "Supplied sensor"
        if self.model is not None:
            snapshot = self.cycle["snapshot"]
            profile[0].scatter(
                np.arange(len(snapshot)), snapshot, s=8, rasterized=len(snapshot) > 5000
            )
            profile[0].scatter(
                self.model["sensor"], self.cycle["value"], color="#c75118", zorder=3
            )
            profile[0].set(xlabel="Node index", ylabel="Operating shape")
            caption = (
                f"{self.model['source']} · drive {self.model['drive']} · "
                f"sensor {self.model['sensor']} · mass-normalised modes"
            )
        scale = (
            "raw"
            if not self.normalise.isChecked()
            else (
                "peak nodal amplitude"
                if self.shape is not None
                else "peak sensor amplitude"
            )
        )
        fig.suptitle(
            f"{caption}\n{self.frequency * factor:.8g} {unit} · {self.reference.currentText()} drive "
            f"at {self.phase.value()}° · normalisation: {scale}",
            fontsize=11,
            parse_math=False,
        )
        return fig

    def export(self):
        if self.cycle is None:
            return None
        path = Path(self.path.text().strip())
        if path.suffix.lower() not in (".png", ".svg", ".pdf"):
            self.notice.setText("Choose a PNG, SVG or PDF file.")
            return None
        try:
            self.figure().savefig(path, dpi=200)
        except (OSError, ValueError, RuntimeError) as exc:
            self.notice.setText(f"Cannot save figure: {exc}")
            return None
        self.notice.setText(f"Saved {path}")
        return path
