"""Compare two sets of mode shapes with the modal assurance criterion."""

from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QPushButton,
    QSlider,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import modal
from ..results_display import id_source
from .curve_dock import _Plot
from .parameter_help import parameter
from .resonance import ResonancePanel
from .tool_panels import section


class ModalDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Modal correlation", window)
        self.setObjectName("modalDock")
        self.window = window
        self.result = None
        self.display_side = "A"
        self.timer = QTimer(self)
        self.timer.setInterval(50)
        self.timer.timeout.connect(self._advance)
        self.frf_result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.doc_a, self.list_a = self._side(row, "Set A")
        self.doc_b, self.list_b = self._side(row, "Set B")
        self.doc_a.currentTextChanged.connect(
            lambda _t: self._fill(self.doc_a, self.list_a)
        )
        self.doc_b.currentTextChanged.connect(
            lambda _t: self._fill(self.doc_b, self.list_b)
        )
        form = QFormLayout()
        layout.addLayout(form)
        self.mass = QComboBox()
        self.mass.setAccessibleName("Diagonal mass field of set A")
        parameter(form, "Mass field (A)", self.mass)
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0.0, 1.0)
        self.threshold.setSingleStep(0.05)
        self.threshold.setValue(0.8)
        self.threshold.setAccessibleName("Match threshold")
        parameter(form, "Match threshold", self.threshold)
        self.refresh_button = QPushButton("Refresh documents")
        self.refresh_button.clicked.connect(self.refresh)
        self.compare_button = QPushButton("Compare")
        self.compare_button.clicked.connect(self.compare)
        layout.addWidget(self.refresh_button)
        layout.addWidget(self.compare_button)
        options0 = section(layout, "Mode display")
        form = QFormLayout()
        options0.addLayout(form)
        self.amplitude = QDoubleSpinBox()
        self.amplitude.setDecimals(6)
        self.amplitude.setRange(0.0, 1e9)
        self.amplitude.setValue(1.0)
        self.amplitude.setAccessibleName("Mode amplitude")
        parameter(form, "Mode amplitude (display scale)", self.amplitude)
        self.phase = QSlider(Qt.Horizontal)
        self.phase.setRange(0, 360)
        self.phase.setAccessibleName("Mode phase")
        self.normalise = QCheckBox("Normalise peak displacement to one before scaling")
        form.addRow(self.normalise)
        self.loop = QCheckBox("Loop the selected mode")
        form.addRow(self.loop)
        self.loop.toggled.connect(self._toggle_loop)
        self.phase.valueChanged.connect(self._redraw)
        self.amplitude.valueChanged.connect(self._redraw)
        self.normalise.toggled.connect(self._redraw)
        parameter(form, "Phase (degrees)", self.phase)
        self.show_a = QPushButton("Show the selected mode of set A")
        self.show_a.clicked.connect(lambda: self.show_mode("A"))
        self.show_b = QPushButton("Show the selected mode of set B")
        self.show_b.clicked.connect(lambda: self.show_mode("B"))
        options0.addWidget(self.show_a)
        options0.addWidget(self.show_b)
        self.sweep_frames = QSpinBox()
        self.sweep_frames.setRange(2, 360)
        self.sweep_frames.setValue(16)
        options1 = section(layout, "Phase animation")
        form = QFormLayout()
        options1.addLayout(form)
        self.sweep_frames.setAccessibleName("Sweep frames")
        parameter(form, "Frames in the sweep", self.sweep_frames)
        self.sweep_path = QLineEdit()
        self.sweep_path.setAccessibleName("Sweep video file")
        self.sweep_path.setPlaceholderText("mode.gif (or .mp4 / .webm with ffmpeg)")
        parameter(form, "Video file", self.sweep_path)
        self.record_button = QPushButton("Record the phase sweep of the selected mode")
        self.record_button.clicked.connect(self.record_sweep)
        options1.addWidget(self.record_button)
        options2 = section(layout, "Frequency response")
        form = QFormLayout()
        options2.addLayout(form)
        self.modal_freqs = QLineEdit()
        self.modal_freqs.setAccessibleName("Modal frequencies")
        self.modal_freqs.setPlaceholderText("Hz, one per selected mode of set A")
        parameter(form, "Modal frequencies (Hz)", self.modal_freqs)
        self.read_freqs = QPushButton("Read the frequencies from the field data")
        self.read_freqs.clicked.connect(self.read_frequencies)
        form.addRow("", self.read_freqs)
        self.damping = QDoubleSpinBox()
        self.damping.setDecimals(5)
        self.damping.setRange(0.0, 10.0)
        self.damping.setValue(0.02)
        self.damping.setAccessibleName("Damping ratio")
        parameter(form, "Damping ratio", self.damping)
        self.drive_node = QSpinBox()
        self.drive_node.setRange(0, 2_000_000_000)
        self.drive_node.setAccessibleName("Drive node")
        self.response_node = QSpinBox()
        self.response_node.setRange(0, 2_000_000_000)
        self.response_node.setAccessibleName("Response node")
        parameter(form, "Drive node", self.drive_node)
        parameter(form, "Response node", self.response_node)
        self.f_range = QLineEdit("0 100 200")
        self.f_range.setAccessibleName("Frequency range")
        parameter(form, "Sweep: from, to, points", self.f_range)
        self.frf_button = QPushButton("Browse the frequency response")
        self.frf_button.clicked.connect(self.frequency_response)
        options2.addWidget(self.frf_button)
        self.supplied = QPlainTextEdit()
        self.supplied.setAccessibleName("Supplied complex response")
        self.supplied.setPlaceholderText("One row per sample: Hz, real, imaginary")
        self.supplied.setMaximumHeight(80)
        options2.addWidget(self.supplied)
        self.load_button = QPushButton("Plot supplied response")
        self.load_button.clicked.connect(self.load_response)
        options2.addWidget(self.load_button)
        self.channel = QComboBox()
        self.channel.setAccessibleName("Response channel")
        for label, key in (
            ("Magnitude", "magnitude"),
            ("Real", "real"),
            ("Imaginary", "imaginary"),
            ("Unwrapped phase (degrees)", "phase"),
        ):
            self.channel.addItem(label, key)
        self.channel.currentIndexChanged.connect(self.plot_response)
        options2.addWidget(self.channel)
        self.frf_plot = _Plot()
        self.frf_plot.setAccessibleName("Frequency response plot")
        options2.addWidget(self.frf_plot)
        self.frf_table = QTableWidget(0, 5)
        self.frf_table.setHorizontalHeaderLabels(
            ("Hz", "Magnitude", "Phase (deg)", "Real", "Imaginary")
        )
        self.frf_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.frf_table.setAccessibleName("Frequency response")
        options2.addWidget(self.frf_table)
        self.resonance = ResonancePanel(window.session)
        section(layout, "Resonance inspection").addWidget(self.resonance)
        self.resonance.row_selected.connect(self.frf_table.selectRow)
        self.frf_table.currentCellChanged.connect(self.resonance.select_row)
        self.table = QTableWidget(0, 0)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAccessibleName("MAC matrix")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.mass.currentIndexChanged.connect(self._clear_comparison)
        self.list_a.itemSelectionChanged.connect(self._clear_comparison)
        self.list_b.itemSelectionChanged.connect(self._clear_comparison)
        self.refresh()

    def _side(self, row, title):
        box = QVBoxLayout()
        row.addLayout(box)
        box.addWidget(QLabel(title))
        combo = QComboBox()
        combo.setAccessibleName(f"{title} document")
        box.addWidget(combo)
        lst = QListWidget()
        lst.setSelectionMode(QAbstractItemView.MultiSelection)
        lst.setAccessibleName(f"{title} modes")
        box.addWidget(lst)
        return combo, lst

    def refresh(self):
        names = sorted(self.window.session.documents)
        for combo, lst in ((self.doc_a, self.list_a), (self.doc_b, self.list_b)):
            current = combo.currentText()
            combo.blockSignals(True)
            combo.clear()
            combo.addItems(names)
            if current in names:
                combo.setCurrentText(current)
            combo.blockSignals(False)
            self._fill(combo, lst)
        return names

    def _fill(self, combo, lst):
        self.loop.setChecked(False)
        self._clear_comparison()
        if combo is self.doc_a:
            self._clear_response()
            self.modal_freqs.clear()
        lst.clear()
        if combo is self.doc_a:
            self.mass.clear()
            self.mass.addItem("Uniform", None)
        name = combo.currentText()
        if name in self.window.session.documents:
            mesh = self.window.session.documents[name].mesh
            fields = sorted(set(mesh.point_data) - {id_source(mesh, "node")})
            for row in modal.mode_catalogue(mesh.field_data, fields):
                key = row["name"]
                hz = row["frequency"]
                frequency = "—" if hz is None else f"{hz:.8g} Hz"
                damping = ", ".join(f"{v:g}" for v in row["damping"]) or "—"
                factors = ", ".join(f"{v:g}" for v in row["participation"]) or "—"
                details = (
                    f"{key} · {frequency} · damping {damping} · participation {factors}"
                )
                if row["flags"]:
                    details += " · " + ", ".join(row["flags"])
                lst.addItem(details)
                item = lst.item(lst.count() - 1)
                item.setData(Qt.UserRole, key)
                item.setToolTip(details)
                if combo is self.doc_a:
                    self.mass.addItem(key, key)

    def _chosen(self, lst):
        return [i.data(Qt.UserRole) for i in lst.selectedItems()]

    def _redraw(self):
        if self.show_mode(self.display_side) is None:
            self.loop.setChecked(False)

    def _toggle_loop(self, enabled):
        if enabled:
            self._redraw()
            if self.loop.isChecked():
                self.timer.start()
        else:
            self.timer.stop()

    def _advance(self):
        self.phase.setValue((self.phase.value() + 6) % 360)

    def hideEvent(self, event):
        self.loop.setChecked(False)
        super().hideEvent(event)

    def _display_amplitude(self, mesh, name):
        amplitude = self.amplitude.value()
        values = np.asarray(mesh.point_data[name])
        if values.ndim != 2 or values.shape[1] not in (2, 3) or np.iscomplexobj(values):
            raise ValueError("select a real vector mode")
        peak = np.linalg.norm(values.astype(float), axis=1).max()
        if not np.isfinite(peak) or peak == 0:
            raise ValueError("the mode needs a finite, nonzero peak")
        return amplitude / peak if self.normalise.isChecked() else amplitude

    def show_mode(self, side="A"):
        """Update only the display scale of the selected reference shape."""
        doc, lst = (
            (self.doc_a, self.list_a) if side == "A" else (self.doc_b, self.list_b)
        )
        chosen = self._chosen(lst)
        if not chosen:
            self.status.setText("Select a mode to show")
            return None
        try:
            mesh = self.window.session.documents[doc.currentText()].mesh
            amplitude = self._display_amplitude(mesh, chosen[0])
            scale = amplitude * math.sin(math.radians(self.phase.value()))
            self.window.session.set_view(
                doc.currentText(), warp_field=chosen[0], warp_scale=scale
            )
        except (ValueError, KeyError) as exc:
            self.status.setText(f"Cannot show mode: {exc}")
            return None
        self.display_side = side
        self.status.setText(
            f"{side} · {chosen[0]} at phase {self.phase.value()}°, display scale {scale:.4g}"
        )
        return scale

    def record_sweep(self):
        """Render one full harmonic cycle of the displayed side’s first selected mode
        off-screen and join the frames into the typed video file. The frames
        stay in ``<file stem>_frames`` next to it, so a missing encoder still
        leaves a PNG sequence. Returns the video path, or ``None``."""
        from pathlib import Path

        from ..animation import assemble_video, export_modal_frames

        combo, lst = (
            (self.doc_a, self.list_a)
            if self.display_side == "A"
            else (self.doc_b, self.list_b)
        )
        chosen = self._chosen(lst)
        if not chosen:
            self.status.setText("Select a mode to record")
            return None
        target = self.sweep_path.text().strip()
        if not target:
            self.status.setText("Name the video file to write")
            return None
        out = Path(target)
        if out.suffix.lower() not in (".gif", ".mp4", ".webm"):
            self.status.setText("Use a .gif, .mp4 or .webm file name")
            return None
        folder = out.with_name(out.stem + "_frames")
        try:
            mesh = self.window.session.documents[combo.currentText()].mesh
            frames = export_modal_frames(
                mesh,
                chosen[0],
                folder,
                n_frames=self.sweep_frames.value(),
                amplitude=self._display_amplitude(mesh, chosen[0]),
                phase_offset=-math.pi / 2,
            )
        except (ValueError, KeyError, OSError) as exc:
            self.status.setText(f"Cannot record the sweep: {exc}")
            return None
        try:
            video = assemble_video(frames, out, fps=12)
        except (RuntimeError, ImportError, OSError) as exc:
            self.status.setText(
                f"Wrote {len(frames)} frames to {folder} but no video: {exc}"
            )
            return None
        self.status.setText(f"Recorded {len(frames)} frames of {chosen[0]} to {video}")
        return video

    def read_frequencies(self):
        """Fill the modal frequencies of the selected modes of set A from the
        document's field data (``<mode>_frequency`` or ``<mode>_eigenvalue``)."""
        from ..modal import modal_frequency

        names = self._chosen(self.list_a)
        if not names:
            self.status.setText("Select the modes of set A first")
            return None
        mesh = self.window.session.documents[self.doc_a.currentText()].mesh
        try:
            found = [modal_frequency(mesh.field_data, n) for n in names]
        except ValueError as exc:
            self.status.setText(f"Cannot read frequencies: {exc}")
            return None
        missing = [n for n, f in zip(names, found) if f is None]
        if missing:
            self.status.setText("No frequency recorded for " + ", ".join(missing))
            return None
        self.modal_freqs.setText(", ".join(f"{f:.6g}" for f in found))
        self.status.setText(
            f"Read {len(found)} frequenc" + ("y" if len(found) == 1 else "ies")
        )
        return found

    def frequency_response(self):
        """Receptance between two nodes by modal superposition of the selected
        scalar mode fields of set A (one value per node), over a frequency
        sweep. Fills the table and reports the resonance peaks."""

        try:
            names = self._chosen(self.list_a)
            if not names:
                raise ValueError("select the modes of set A to superpose")
            freqs = [
                float(w) for w in self.modal_freqs.text().replace(",", " ").split()
            ]
            if any(not np.isfinite(f) or f < 0 for f in freqs):
                raise ValueError("modal frequencies must be finite and non-negative")
            if len(freqs) != len(names):
                raise ValueError(
                    f"give {len(names)} modal frequenc"
                    + ("y" if len(names) == 1 else "ies")
                    + f", got {len(freqs)}"
                )
            lo, hi, count = (
                float(w) for w in self.f_range.text().replace(",", " ").split()
            )
            if (
                not np.isfinite([lo, hi, count]).all()
                or not hi > lo >= 0
                or not count.is_integer()
                or count < 3
            ):
                raise ValueError("sweep needs 0 <= from < to and at least 3 points")
            mesh = self.window.session.documents[self.doc_a.currentText()].mesh
            shapes = []
            for n in names:
                v = np.asarray(mesh.point_data[n])
                if v.ndim != 1 or np.iscomplexobj(v):
                    raise ValueError(f"mode {n!r} is not a scalar point field")
                shapes.append(v)
            shapes = np.column_stack(shapes).astype(float)
            drive, resp = self.drive_node.value(), self.response_node.value()
            if max(drive, resp) >= len(shapes):
                raise ValueError("a node is out of range")
        except (ValueError, KeyError) as exc:
            self._clear_response()
            self.status.setText(f"Cannot compute the response: {exc}")
            return None
        grid = np.linspace(lo, hi, int(count))
        with np.errstate(divide="ignore", invalid="ignore"):
            h = modal.frf(grid, freqs, shapes, self.damping.value(), drive, resp)
        model = dict(
            source=self.doc_a.currentText(),
            mesh=mesh,
            freqs=freqs,
            shapes=shapes,
            damping=self.damping.value(),
            drive=drive,
            sensor=resp,
        )
        return self._response(grid, h, model)

    def load_response(self):
        from ..curve_text import numeric_columns

        try:
            grid, real, imag = numeric_columns(
                self.supplied.toPlainText(), 3, "Hz, real, imaginary"
            )
        except ValueError as exc:
            self._clear_response()
            self.status.setText(f"Cannot read response: {exc}")
            return None
        return self._response(grid, real + 1j * imag)

    def _clear_response(self):
        self.resonance.clear()
        self.frf_result = None
        self.channels = {}
        self.frf_plot.curves = []
        self.frf_plot.selection = None
        self.frf_plot.update()
        self.frf_table.setRowCount(0)

    def _response(self, grid, h, model=None):
        self._clear_response()
        try:
            self.channels = modal.response_channels(grid, h)
        except ValueError as exc:
            self.status.setText(f"Cannot plot response: {exc}")
            return None
        self.frf_table.setRowCount(len(grid))
        phase = self.channels["phase"]
        for r, (f, z) in enumerate(zip(grid, h)):
            angle = f"{phase[r]:.6g}" if np.isfinite(phase[r]) else "Unreliable"
            for c, text in enumerate(
                (f"{f:.6g}", f"{abs(z):.6g}", angle, f"{z.real:.6g}", f"{z.imag:.6g}")
            ):
                self.frf_table.setItem(r, c, QTableWidgetItem(text))
        peaks = modal.resonance_peaks(grid, h)
        self.frf_result = (grid, h, peaks)
        self.resonance.set_response(self.frf_result, model)
        self.plot_response()
        message = "Peaks at " + (
            ", ".join(f"{f:.5g} Hz" for f, _ in peaks) if peaks else "no frequency"
        )
        missing = np.count_nonzero(~np.isfinite(phase))
        if missing:
            message += f" · unreliable phase at {missing} samples"
        self.status.setText(message)
        return self.frf_result

    def plot_response(self):
        if self.frf_result is not None:
            values = self.channels[self.channel.currentData()]
            self.frf_plot.curves = [(self.frf_result[0], values, Qt.blue)]
            self.frf_plot.update()

    def _clear_comparison(self):
        self.result = None
        self.table.setRowCount(0)
        self.table.setColumnCount(0)

    def compare(self):
        try:
            res = self.window.session.mode_correlation(
                self.doc_a.currentText(),
                self._chosen(self.list_a),
                self.doc_b.currentText(),
                self._chosen(self.list_b),
                self.threshold.value(),
                mass_field=self.mass.currentData(),
            )
        except Exception as exc:
            self._clear_comparison()
            self.status.setText(f"Cannot compare: {exc}")
            return None
        self.result = res
        m = res["mac"]
        self.table.setRowCount(m.shape[0])
        self.table.setColumnCount(m.shape[1])
        self.table.setHorizontalHeaderLabels(res["fields_b"])
        self.table.setVerticalHeaderLabels(res["fields_a"])
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                self.table.setItem(i, j, QTableWidgetItem(f"{m[i, j]:.3f}"))
        pairs = ", ".join(
            f"{res['fields_a'][i]}↔{res['fields_b'][j]} ({v:.2f})"
            for i, j, v in res["matches"]
        )
        self.status.setText(
            (f"Matches: {pairs}" if pairs else "No pair above the threshold")
            + f" · {res['alignment']}, {res['components']} components per node, mass {self.mass.currentText()}"
        )
        return res
