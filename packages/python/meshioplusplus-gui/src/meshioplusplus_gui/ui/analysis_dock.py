"""Signals, contrast, memory and size-field checks in one tabbed dock."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QColorDialog,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .. import accessibility, large_models, signal_analysis, size_field
from .appearance import colour_strip
from .history_preview import HistoryPreview
from .parameter_help import action_icon, group, parameter
from .tool_panels import section


def _label():
    w = QLabel()
    w.setWordWrap(True)
    w.setTextFormat(Qt.PlainText)
    w.setTextInteractionFlags(Qt.TextSelectableByKeyboard | Qt.TextSelectableByMouse)
    return w


class AnalysisDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Analysis", window)
        self.setObjectName("analysisDock")
        self.window = window
        self.tabs = QTabWidget()
        self.setWidget(self.tabs)
        self._signals_tab()
        self._contrast_tab()
        self._memory_tab()
        self._size_tab()

    def _tab(self, title, caption, symbol):
        page = QWidget()
        self.tabs.addTab(page, title)
        layout = QVBoxLayout(page)
        form = group(layout, caption, symbol)
        return form, layout

    # -- signals ---------------------------------------------------------
    def _signals_tab(self):
        form, layout = self._tab("Signals", "Compare time histories", "wave")
        self.curve = QComboBox()
        self.curve.setAccessibleName("History")
        self.reference = QComboBox()
        self.reference.setAccessibleName("Reference history")
        parameter(
            form,
            "History",
            self.curve,
            "Select a plotted signal to analyse. Add a node or element history from the entity table first.",
        )
        parameter(
            form,
            "Compare with",
            self.reference,
            "Select a second signal to estimate its time lag relative to the first.",
        )
        self.run_signal = QPushButton("Analyse")
        self.run_signal.clicked.connect(self.analyse)
        layout.addWidget(self.run_signal)
        self._spectral_controls(layout)
        controls = section(layout, "Alignment, smoothing and uncertainty")
        form = QFormLayout()
        controls.addLayout(form)
        self.smoothing_width = QSpinBox()
        self.smoothing_width.setRange(1, 999)
        self.smoothing_width.setSingleStep(2)
        self.smoothing_width.setValue(5)
        self.smoothing_width.setAccessibleName("Smoothing width")
        parameter(
            form,
            "Smoothing width (odd)",
            self.smoothing_width,
            "Number of samples in the moving average. Larger odd values smooth more noise and may hide sharp peaks.",
        )
        self.sigma = QDoubleSpinBox()
        self.sigma.setDecimals(6)
        self.sigma.setRange(0.0, 1e12)
        self.sigma.setAccessibleName("Reference uncertainty")
        parameter(
            form,
            "Reference uncertainty (0 = none)",
            self.sigma,
            "Enter the reference uncertainty in the same units as the signal. Zero disables it.",
        )
        self.smooth_button = QPushButton("Add smoothed history")
        action_icon(self.smooth_button, "wave")
        self.smooth_button.clicked.connect(lambda: self.derive("smooth"))
        self.detrend_button = QPushButton("Add detrended history")
        action_icon(self.detrend_button, "history")
        self.detrend_button.clicked.connect(lambda: self.derive("detrend"))
        self.align_button = QPushButton("Add reference aligned in time")
        action_icon(self.align_button, "compare")
        self.align_button.clicked.connect(self.align)
        controls.addWidget(self.align_button)
        self.band_button = QPushButton("Add uncertainty band of selected history")
        action_icon(self.band_button, "envelope")
        self.band_button.clicked.connect(self.add_band)
        controls.addWidget(self.band_button)
        self.sync_button = QPushButton("Synchronise all other histories to selected")
        action_icon(self.sync_button, "link")
        self.sync_button.clicked.connect(self.synchronise)
        controls.addWidget(self.sync_button)
        controls.addWidget(self.smooth_button)
        controls.addWidget(self.detrend_button)
        self.history_preview = HistoryPreview(self)
        section(layout, "Preview history changes").addWidget(self.history_preview)
        self.signal_out = _label()
        layout.addWidget(self.signal_out)
        layout.addStretch(1)

    def _spectral_controls(self, layout):
        panel = section(layout, "Frequency analysis")
        form = QFormLayout()
        panel.addLayout(form)
        self.spectral_kind = QComboBox()
        self.spectral_kind.setAccessibleName("Spectral estimate")
        self.spectral_kind.addItem("Peak amplitude", "amplitude")
        self.spectral_kind.addItem("Power spectral density", "psd")
        self.spectral_kind.addItem("Spectrogram", "spectrogram")
        self.spectral_kind.addItem("Channel comparison", "transfer")
        parameter(form, "Estimate", self.spectral_kind)
        self.comparison_view = QComboBox()
        self.comparison_view.setAccessibleName("Channel comparison quantity")
        self.comparison_view.addItems(
            ["Transfer gain", "Transfer phase (°)", "Coherence", "Cross-correlation"]
        )
        parameter(
            form,
            "Comparison",
            self.comparison_view,
            "Compare with supplies the input. History is the output.",
        )
        self.excitation_floor = QDoubleSpinBox()
        self.excitation_floor.setAccessibleName("Minimum relative excitation power")
        self.excitation_floor.setRange(-180, -0.01)
        self.excitation_floor.setValue(-80)
        self.excitation_floor.setSuffix(" dB")
        parameter(
            form,
            "Power floor",
            self.excitation_floor,
            "Relative to the strongest excitation bin.",
        )
        self.taper = QComboBox()
        self.taper.setAccessibleName("FFT window")
        self.taper.addItems(["hann", "rectangular"])
        parameter(form, "Window", self.taper)
        self.segment = QSpinBox()
        self.segment.setRange(0, 2_000_000_000)
        self.segment.setSpecialValueText("Automatic")
        self.segment.setAccessibleName("Samples per segment")
        parameter(form, "Samples per segment", self.segment)
        self.overlap = QSpinBox()
        self.overlap.setRange(0, 99)
        self.overlap.setValue(50)
        self.overlap.setSuffix("%")
        self.overlap.setAccessibleName("Segment overlap")
        parameter(form, "Overlap", self.overlap)
        self.spectral_button = QPushButton("Plot spectrum")
        self.spectral_button.clicked.connect(self.plot_spectrum)
        panel.addWidget(self.spectral_button)
        self.spectral_out = _label()
        panel.addWidget(self.spectral_out)
        self.spectral_panel = panel
        self.spectral_canvas = None
        for box in (
            self.curve,
            self.reference,
            self.spectral_kind,
            self.taper,
            self.comparison_view,
        ):
            box.currentIndexChanged.connect(self._clear_spectrum)
        for spin in (self.segment, self.overlap, self.excitation_floor):
            spin.valueChanged.connect(self._clear_spectrum)
        self._clear_spectrum()

    def _clear_spectrum(self):
        segmented = self.spectral_kind.currentData() != "amplitude"
        paired = self.spectral_kind.currentData() == "transfer"
        self.comparison_view.setEnabled(paired)
        self.excitation_floor.setEnabled(paired)
        self.segment.setEnabled(segmented)
        self.overlap.setEnabled(segmented)
        self.spectral_out.clear()
        if self.spectral_canvas is not None:
            self.spectral_canvas.figure.clear()
            self.spectral_canvas.hide()

    def plot_spectrum(self):
        """Use the original sample clock. Never interpolate over a gap for FFT."""
        self._clear_spectrum()
        try:
            doc = self.window.session._require(None)
            history = next(
                c for c in doc.histories if c["label"] == self.curve.currentText()
            )
            kind = self.spectral_kind.currentData()
            excitation = None
            if kind == "transfer":
                reference = next(
                    (
                        c
                        for c in doc.histories
                        if c["label"] == self.reference.currentText()
                        and c is not history
                    ),
                    None,
                )
                if reference is None:
                    raise ValueError(
                        "choose a different input history under Compare with"
                    )
                excitation = (reference["times"], reference["values"])
            result = signal_analysis.spectral_estimate(
                history["times"],
                history["values"],
                kind,
                window=self.taper.currentText(),
                segment=self.segment.value(),
                overlap=self.overlap.value(),
                excitation=excitation,
                power_floor=10 ** (self.excitation_floor.value() / 10),
            )
        except (StopIteration, ValueError, RuntimeError, KeyError) as exc:
            self.spectral_out.setText(
                f"Cannot plot spectrum: {exc or 'choose a plotted history'}"
            )
            return None
        if self.spectral_canvas is None:
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            from matplotlib.figure import Figure

            self.spectral_canvas = FigureCanvasQTAgg(
                Figure(figsize=(4, 3), layout="constrained")
            )
            self.spectral_canvas.setAccessibleName("Frequency analysis plot")
            self.spectral_canvas.setMinimumHeight(210)
            self.spectral_panel.addWidget(self.spectral_canvas)
        fig = self.spectral_canvas.figure
        axis = fig.subplots()
        f, y = result["frequency"], result["values"]
        comparison = ""
        if kind == "transfer":
            comparison = self._plot_comparison(axis, result)
        elif kind == "spectrogram":
            centres = result["centres"]
            hop = (result["segment"] - result["overlap"]) / result["rate"]
            extent = (
                centres[0] - hop / 2,
                centres[-1] + hop / 2,
                -f[1] / 2,
                f[-1] + f[1] / 2,
            )
            image = axis.imshow(
                y.T,
                origin="lower",
                aspect="auto",
                interpolation="nearest",
                extent=extent,
            )
            axis.set(xlabel="Time (s)", ylabel="Frequency (Hz)")
            fig.colorbar(image, ax=axis, label="PSD (units²/Hz)")
        else:
            axis.plot(f, y)
            axis.set(
                xlabel="Frequency (Hz)",
                ylabel="Peak amplitude" if kind == "amplitude" else "PSD (units²/Hz)",
            )
        scale = "coherent gain" if kind == "amplitude" else "window energy, units²/Hz"
        self.spectral_out.setText(
            f"{result['rate']:.8g} Hz sampling · {f[1]:.6g} Hz bins · {result['window']} · "
            f"{len(result['centres'])} frames of {result['segment']} samples · "
            f"{result['overlap']} shared · {result['unused']} unused · "
            f"one-sided, frame mean removed, {scale}{comparison}"
        )
        self.spectral_canvas.show()
        self.spectral_canvas.draw_idle()
        return result

    def _plot_comparison(self, axis, result):
        view = self.comparison_view.currentText()
        if view == "Cross-correlation":
            axis.plot(result["delays"], result["correlation"])
            axis.set_xlabel("Output delay (s)")
        else:
            if view == "Coherence":
                values = result["coherence"]
                axis.set_ylim(-0.02, 1.02)
            elif view == "Transfer gain":
                values = np.abs(result["transfer"])
            else:
                values = np.angle(result["transfer"], deg=True)
            axis.plot(result["frequency"], values, ".-", markersize=3)
            axis.set_xlabel("Frequency (Hz)")
        axis.set_ylabel(view)
        lo, hi = result["coverage"]
        bands = ", ".join(
            f"{a:g}–{b:g}" if a != b else f"{a:g}" for a, b in result["bands"]
        )
        weak = np.count_nonzero(~result["valid"])
        return (
            f" · {self.reference.currentText()} → {self.curve.currentText()} · "
            f"{result['samples']} samples from {lo:g} to {hi:g} s · "
            f"low excitation at {weak} bins · valid input bands (Hz) {bands or 'none'}"
        )

    def derive(self, kind):
        """Add a smoothed or detrended copy of the chosen history to the plot."""
        try:
            doc = self.window.session._require(None)
            a = next(c for c in doc.histories if c["label"] == self.curve.currentText())
            curve = signal_analysis.transform_history(
                a, kind, width=self.smoothing_width.value()
            )
            label = curve["label"]
        except (StopIteration, ValueError, RuntimeError, KeyError) as exc:
            self.signal_out.setText(
                f"Cannot derive: {exc or 'choose a plotted history'}"
            )
            return None
        if any(c.get("label") == label for c in doc.histories):
            self.signal_out.setText(f"{label} already exists")
            return None
        doc.histories.append(curve)
        self.window.session._emit("probe", doc.name)
        self.signal_out.setText(f"Added {label}")
        return curve

    def align(self):
        """Add a copy of the reference history shifted by the measured lag so
        its features line up with the chosen history."""
        try:
            doc = self.window.session._require(None)
            a = next(c for c in doc.histories if c["label"] == self.curve.currentText())
            b = next(
                (
                    c
                    for c in doc.histories
                    if c["label"] == self.reference.currentText() and c is not a
                ),
                None,
            )
            if b is None:
                raise ValueError("choose a second history to compare with")
            curve = signal_analysis.transform_history(b, "align", target=a)
            shift = -curve["transform"]["offset"]
        except (StopIteration, ValueError, RuntimeError, KeyError) as exc:
            self.signal_out.setText(
                f"Cannot align: {exc or 'choose a plotted history'}"
            )
            return None
        label = curve["label"]
        if any(c.get("label") == label for c in doc.histories):
            self.signal_out.setText(f"{label} already exists")
            return None
        doc.histories.append(curve)
        self.window.session._emit("probe", doc.name)
        self.signal_out.setText(f"Added {label}: {b['label']} lagged by {shift:g}")
        return curve

    def add_band(self):
        """Add the selected history minus and plus the uncertainty as two
        plotted histories."""
        try:
            doc = self.window.session._require(None)
            a = next(c for c in doc.histories if c["label"] == self.curve.currentText())
            sigma = self.sigma.value()
            if sigma <= 0:
                raise ValueError("set a reference uncertainty above 0")
            lo, hi = signal_analysis.uncertainty_band(a["values"], sigma)
        except (StopIteration, ValueError, RuntimeError, KeyError) as exc:
            self.signal_out.setText(
                f"Cannot add band: {exc or 'choose a plotted history'}"
            )
            return []
        added = []
        for sign, values in (("-", lo), ("+", hi)):
            label = f"{a['label']} {sign}{sigma:g}"
            if any(c.get("label") == label for c in doc.histories):
                continue
            curve = dict(
                a,
                label=label,
                values=[float(x) for x in values],
                band="lo" if sign == "-" else "hi",
                band_of=a["label"],
            )
            curve.pop("observed", None)
            doc.histories.append(curve)
            added.append(label)
        if added:
            self.window.session._emit("probe", doc.name)
        self.signal_out.setText(
            "Added " + ", ".join(added) if added else "Band already added"
        )
        return added

    def synchronise(self):
        """Add a time-shifted copy of every other history, aligned to the
        chosen one; the originals keep their own clock."""
        try:
            doc = self.window.session._require(None)
            a = next(c for c in doc.histories if c["label"] == self.curve.currentText())
            others = [
                c
                for c in doc.histories
                if c is not a and "label" in c and "(synchronised by" not in c["label"]
            ]
            if not others:
                raise ValueError("there is no other history to synchronise")
            result = signal_analysis.synchronise(
                (a["times"], a["values"]),
                [(c["times"], c["values"]) for c in others],
            )
        except (StopIteration, ValueError, RuntimeError, KeyError) as exc:
            self.signal_out.setText(
                f"Cannot synchronise: {exc or 'choose a plotted history'}"
            )
            return []
        added = []
        for c, r in zip(others, result):
            label = f"{c['label']} (synchronised by {r['offset']:g})"
            if any(h.get("label") == label for h in doc.histories):
                continue
            curve = dict(
                c,
                label=label,
                times=r["shifted_times"].tolist(),
                values=list(c["values"]),
                transform=dict(
                    kind="align",
                    source=c["label"],
                    target=a["label"],
                    offset=r["offset"],
                    original_times=r["times"].tolist(),
                    window=r["window"],
                ),
            )
            curve.pop("observed", None)
            doc.histories.append(curve)
            added.append(label)
        if added:
            self.window.session._emit("probe", doc.name)
        self.signal_out.setText(
            "Added " + ", ".join(added) if added else "Already synchronised"
        )
        return added

    def refresh(self, *_):
        try:
            doc = self.window.session._require(None)
            names = [c["label"] for c in doc.histories if "label" in c]
        except Exception:
            names = []
        self.history_preview.reset_columns(names)
        for box in (self.curve, self.reference):
            current = box.currentText()
            box.clear()
            box.addItems(names)
            if current in names:
                box.setCurrentText(current)

    def analyse(self):
        try:
            doc = self.window.session._require(None)
            a = next(c for c in doc.histories if c["label"] == self.curve.currentText())
            t, v = a["times"], np.asarray(a["values"], float)
            rep = signal_analysis.sampling_report(a["times"])
            lines = [
                f"Sampling: {rep['samples']} samples, "
                + (
                    "uniform"
                    if rep["uniform"]
                    else f"irregular, gaps after {rep['gaps']}"
                )
            ]
            if rep["fft_ready"]:
                peak = signal_analysis.dominant_frequency(t, signal_analysis.detrend(v))
                lines.append(f"Dominant frequency: {peak:g} Hz")
            else:
                lines.append("FFT withheld until the sampling clock is uniform.")
            b = next(
                (
                    c
                    for c in doc.histories
                    if c["label"] == self.reference.currentText() and c is not a
                ),
                None,
            )
            if b is not None:
                from ..observations import compare_histories

                match = compare_histories(a, b)
                valid = np.isfinite(match["residual"])
                measured = match["reference"][valid]
                predicted = match["prediction"][valid]
                m = signal_analysis.fit_metrics(measured, predicted)
                lag = "unavailable"
                if (
                    valid.sum() > 1
                    and signal_analysis.sampling_report(match["times"][valid])[
                        "uniform"
                    ]
                    and np.ptp(measured)
                    and np.ptp(predicted)
                ):
                    lag = f"{signal_analysis.lag(measured, predicted, self._step(match['times'][valid])):g}"
                lines.append(
                    f"RMSE {m['rmse']:g}, bias {m['bias']:g}, R² {m['r2']:g}, lag {lag}"
                )
                if self.sigma.value() > 0:
                    wm = signal_analysis.weighted_fit_metrics(
                        measured, predicted, sigma=self.sigma.value()
                    )
                    lines.append(
                        f"Weighted RMSE {wm['rmse']:g}, chi² {wm['chi2']:g} "
                        f"({len(wm['used'])} samples)"
                    )
            self.signal_out.setText("\n".join(lines))
        except (StopIteration, ValueError, RuntimeError, KeyError) as exc:
            self.signal_out.setText(
                f"Cannot analyse: {exc or 'choose a plotted history'}"
            )

    @staticmethod
    def _step(times):
        return float(np.min(np.diff(np.asarray(times, float))))

    # -- contrast --------------------------------------------------------
    def _contrast_tab(self):
        form, layout = self._tab("Contrast", "Check text and plot colours", "swatch")
        self.fg, self.bg = QColor("#1a1a1a"), QColor("#ffffff")
        self.fg_button = QPushButton("Foreground…")
        self.bg_button = QPushButton("Background…")
        self.fg_button.clicked.connect(lambda: self._pick("fg"))
        self.bg_button.clicked.connect(lambda: self._pick("bg"))
        form.addRow(self.fg_button, self.bg_button)
        self.preview = QLabel("Temperature  ·  78.5 °C")
        self.preview.setAlignment(Qt.AlignCenter)
        self.preview.setMinimumHeight(72)
        layout.addWidget(self.preview)
        self.contrast_out = _label()
        layout.addWidget(self.contrast_out)
        from .contrast import ContrastTable

        self.vision = QComboBox()
        self.vision.setAccessibleName("Colour vision preview")
        self.vision.addItem("Original colours", None)
        for kind in accessibility.CVD:
            self.vision.addItem(kind.title(), kind)
        layout.addWidget(self.vision)
        self.scale_preview = QLabel()
        self.scale_preview.setAccessibleName("Preview of the current legend")
        self.scale_preview.setScaledContents(True)
        self.scale_preview.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.scale_preview.setFixedHeight(15)
        self.scale_preview.hide()
        layout.addWidget(self.scale_preview)
        self.view_check = QPushButton("Check current viewport and plots")
        self.view_check.setEnabled(
            hasattr(self.window, "plot_dock") and hasattr(self.window, "_axes_actor")
        )
        self.view_check.clicked.connect(self.check_contrast)
        layout.addWidget(self.view_check)
        self.view_contrast = ContrastTable()
        layout.addWidget(self.view_contrast, 1)
        self.vision.currentIndexChanged.connect(self.check_contrast)
        self.tabs.currentChanged.connect(self._refresh_contrast)
        self.visibilityChanged.connect(self._refresh_contrast)
        self.check_contrast()

    def _refresh_contrast(self):
        if self.isVisible() and self.vision.isVisible():
            self.check_contrast()

    def _pick(self, which):
        color = QColorDialog.getColor(getattr(self, which), self)
        if color.isValid():
            self.set_colors(**{which: color})

    def set_colors(self, fg=None, bg=None):
        self.fg = fg or self.fg
        self.bg = bg or self.bg
        self.check_contrast()

    def check_contrast(self):
        def rgb(c):
            return (c.redF(), c.greenF(), c.blueF())

        kind = self.vision.currentData()
        fg, bg = rgb(self.fg), rgb(self.bg)
        if kind:
            fg = accessibility.simulate(fg, kind)
            bg = accessibility.simulate(bg, kind)
        if self.view_check.isEnabled():
            self.view_contrast.inspect(self.window, kind)
            bar = self.window.scene.scalar_bar
            self.scale_preview.setVisible(bool(bar.GetVisibility()))
            if bar.GetVisibility():
                self.scale_preview.setPixmap(colour_strip(bar.GetLookupTable(), kind))
        self.preview.setStyleSheet(
            f"background-color:{QColor.fromRgbF(*bg).name()}; color:{QColor.fromRgbF(*fg).name()}; font-size:18px; border-radius:6px;"
        )
        self.fg_button.setText(f"Foreground  {self.fg.name()}…")
        self.bg_button.setText(f"Background  {self.bg.name()}…")
        r = accessibility.contrast_ratio(fg, bg)
        marker, text = accessibility.status_label(
            "ok" if r >= 4.5 else "warning" if r >= 3 else "error"
        )
        self.contrast_out.setText(
            f"{marker} {text}: contrast {r:.2f}:1 (text needs 4.5, plot lines 3)"
        )
        return r

    # -- memory ----------------------------------------------------------
    def _memory_tab(self):
        form, layout = self._tab("Memory", "Estimate model memory", "volume")
        self.points = QSpinBox()
        self.points.setRange(0, 2_000_000_000)
        self.points.setAccessibleName("Points")
        self.cells = QSpinBox()
        self.cells.setRange(0, 2_000_000_000)
        self.cells.setAccessibleName("Cells")
        self.frames = QSpinBox()
        self.frames.setRange(1, 1_000_000)
        self.scalars = QSpinBox()
        self.scalars.setRange(0, 100)
        for label, w in (
            ("Points", self.points),
            ("Cells", self.cells),
            ("Frames", self.frames),
            ("Point fields", self.scalars),
        ):
            parameter(
                form,
                label,
                w,
                {
                    "Points": "Number of mesh vertices in one frame.",
                    "Cells": "Number of elements in one frame.",
                    "Frames": "Number of time steps to include in the estimate.",
                    "Point fields": "Number of scalar values stored per point and frame.",
                }[label],
            )
        self.estimate_button = QPushButton("Estimate")
        action_icon(self.estimate_button, "volume", primary=True)
        self.estimate_button.clicked.connect(self.estimate)
        layout.addWidget(self.estimate_button)
        self.memory_out = _label()
        layout.addWidget(self.memory_out)
        controls = section(layout, "Interactive resolution")
        form = QFormLayout()
        controls.addLayout(form)
        self.proxy_cells = QSpinBox()
        self.proxy_cells.setRange(1, 100_000_000)
        self.proxy_cells.setValue(500)
        self.proxy_cells.setAccessibleName("Proxy cells")
        parameter(
            form,
            "Cells in the interaction proxy",
            self.proxy_cells,
            "Target number of cells in the lightweight display used while navigating.",
        )
        self.badge_button = QPushButton("Resolution of the active document")
        self.badge_button.clicked.connect(self.resolution)
        controls.addWidget(self.badge_button)
        self.refine_button = QPushButton("Refine one level")
        self.refine_button.clicked.connect(self.refine)
        controls.addWidget(self.refine_button)
        self.proxy_button = QPushButton("Show the proxy in the viewport")
        self.proxy_button.clicked.connect(self.apply_proxy)
        controls.addWidget(self.proxy_button)
        self.load_paths = QLineEdit()
        self.load_paths.setAccessibleName("Files to load")
        self.load_paths.setPlaceholderText("a.vtu, b.vtu, c.vtu")
        layout.addWidget(self.load_paths)
        self.load_button = QPushButton("Load the files in the background")
        action_icon(self.load_button, "open")
        self.load_button.clicked.connect(self.load_in_background)
        layout.addWidget(self.load_button)
        self.cancel_load_button = QPushButton("Cancel the loading")
        self.cancel_load_button.clicked.connect(self.cancel_loading)
        layout.addWidget(self.cancel_load_button)
        self.load_out = _label()
        layout.addWidget(self.load_out)
        self.loader = large_models.BackgroundLoader()
        self._load_timer = QTimer(self)
        self._load_timer.setInterval(300)
        self._load_timer.timeout.connect(self.collect_loaded)
        controls = section(layout, "Performance benchmarks")
        self.bench_button = QPushButton("Benchmark the active document")
        self.bench_button.clicked.connect(self.benchmark)
        controls.addWidget(self.bench_button)
        self.baseline_path = QLineEdit()
        self.baseline_path.setAccessibleName("Baseline file")
        self.baseline_path.setPlaceholderText("baseline.json")
        controls.addWidget(self.baseline_path)
        self.record_button = QPushButton("Record as the baseline")
        self.record_button.clicked.connect(self.record_baseline)
        controls.addWidget(self.record_button)
        self.compare_button = QPushButton("Compare with the baseline")
        self.compare_button.clicked.connect(self.compare_baseline)
        controls.addWidget(self.compare_button)
        self.bench_table = QTableWidget(0, 3)
        self.bench_table.setHorizontalHeaderLabels(("Step", "Best (ms)", "Mean (ms)"))
        self.bench_table.setAccessibleName("Benchmark")
        controls.addWidget(self.bench_table)
        self.badge_out = _label()
        layout.addWidget(self.badge_out)
        layout.addStretch(1)

    def estimate(self):
        e = large_models.estimate_bytes(
            self.points.value(),
            self.cells.value(),
            fields=[("point", 1)] * self.scalars.value(),
            frames=self.frames.value(),
        )
        mib = {k: v / 2**20 for k, v in e.items()}
        self.memory_out.setText(
            f"Geometry {mib['geometry']:.1f} MiB, connectivity {mib['connectivity']:.1f} MiB, "
            f"fields {mib['fields']:.1f} MiB, GPU {mib['gpu']:.1f} MiB. Total {mib['total']:.1f} MiB"
        )
        return e

    def resolution(self):
        """Badge for the active document and the decimated proxy it would use
        when it has more cells than the proxy allows."""
        from .. import reliability

        try:
            doc = self.window.session._require(None)
            n = sum(len(b.data) for b in doc.mesh.cells)
            proxy = reliability.build_decimated_proxy(
                doc.mesh, self.proxy_cells.value()
            )
            shown = sum(len(b.data) for b in proxy.proxy_mesh.cells)
            text = large_models.resolution_badge(n, shown, len(doc.mesh.points))
        except Exception as exc:
            text = f"Cannot assess resolution: {exc}"
        self.badge_out.setText(text)
        return text

    def apply_proxy(self):
        """Show the decimated proxy at the chosen budget in the viewport (the
        full document once the budget covers every cell)."""
        try:
            rep = self.window.session.show_proxy(self.proxy_cells.value())
        except Exception as exc:
            self.badge_out.setText(f"Cannot show the proxy: {exc}")
            return None
        return rep

    def refine(self):
        """Raise the proxy budget to the next progressive level (x4) and
        update the badge; returns the new budget or ``None`` at full detail."""
        try:
            doc = self.window.session._require(None)
            n = sum(len(b.data) for b in doc.mesh.cells)
        except Exception as exc:
            self.badge_out.setText(f"Cannot refine: {exc}")
            return None
        level = large_models.next_level(n, self.proxy_cells.value())
        if level is None:
            self.resolution()
            return None
        self.proxy_cells.setValue(level)
        self.resolution()
        self.apply_proxy()
        return level

    def _viewport_rows(self, mesh, repeats):
        """Timings that need the viewport (a frame, a pick) or a file (an STL
        round trip of a surface mesh); rows that do not apply are left out."""
        rows = []
        scene = getattr(self.window, "scene", None)
        if scene is not None:
            window = scene.renderer.GetRenderWindow()
            if window is not None:
                rows.append(
                    (
                        "Render a frame",
                        large_models.time_operation(window.Render, repeats),
                    )
                )
            width, height = scene.renderer.GetSize()
            rows.append(
                (
                    "Pick at the view centre",
                    large_models.time_operation(
                        lambda: scene.pick(width / 2, height / 2), repeats
                    ),
                )
            )
        kinds = {b.type for b in mesh.cells}
        if kinds and kinds <= {"triangle"}:
            import os
            import tempfile

            import meshioplusplus as mio

            def round_trip():
                with tempfile.TemporaryDirectory() as tmp:
                    path = os.path.join(tmp, "bench.stl")
                    mio.write(path, mesh)
                    mio.read(path)

            rows.append(
                (
                    "Write and read back (STL)",
                    large_models.time_operation(round_trip, repeats),
                )
            )
        return rows

    def record_baseline(self):
        """Benchmark and save the best times to the baseline file."""
        path = self.baseline_path.text().strip()
        if not path:
            self.badge_out.setText("Type a baseline file name first")
            return None
        rows = self.benchmark()
        if not rows:
            return None
        data = large_models.save_baseline(rows, path)
        m = data["machine"]
        self.badge_out.setText(
            f"Recorded {len(rows)} step(s) on {m['system']} {m['machine']}, "
            + f"{m['cpus']} CPU(s)"
        )
        return data

    def compare_baseline(self):
        """Benchmark and mark each step against the recorded baseline."""
        path = self.baseline_path.text().strip()
        if not path:
            self.badge_out.setText("Type a baseline file name first")
            return None
        rows = self.benchmark()
        if not rows:
            return None
        try:
            res = large_models.compare_baseline(rows, path)
        except (OSError, ValueError, KeyError) as exc:
            self.badge_out.setText(f"Cannot read the baseline: {exc}")
            return None
        status = {r["name"]: r["status"] for r in res["results"]}
        for r in range(self.bench_table.rowCount()):
            item = self.bench_table.item(r, 0)
            item.setText(f"{item.text()} [{status.get(item.text(), '')}]")
        slower = [k for k, v in status.items() if v == "slower"]
        self.badge_out.setText(
            (
                f"{len(slower)} step(s) slower than the baseline"
                if slower
                else "No step is slower than the baseline"
            )
            + ("" if res["same_machine"] else "; recorded on a different machine")
        )
        return res

    def load_in_background(self):
        """Read the listed files on a worker thread; each one that finishes
        opens as a document while the rest are still being read."""
        paths = [p.strip() for p in self.load_paths.text().split(",") if p.strip()]
        if not paths:
            self.load_out.setText("List the files to load, separated by commas")
            return None
        self.loader.start(paths)
        self._load_timer.start()
        self.load_out.setText(f"Reading {len(paths)} file(s) in the background")
        return len(paths)

    def collect_loaded(self):
        """Open what the worker has finished; runs on a timer."""
        from pathlib import Path

        opened, errors = [], []
        for path, mesh, error in self.loader.poll():
            if error is not None:
                errors.append(f"{Path(path).name}: {error}")
                continue
            self.window.session.add(mesh, Path(path).stem, source=str(path))
            opened.append(Path(path).stem)
        if not self.loader.busy:
            self._load_timer.stop()
        done = f"{self.loader.finished}/{self.loader.total}"
        text = f"Loaded {done}"
        if opened:
            text += ": opened " + ", ".join(opened)
        if errors:
            text += "; failed " + "; ".join(errors)
        self.load_out.setText(text)
        return opened, errors

    def cancel_loading(self):
        self.loader.cancel()
        self._load_timer.stop()
        self.load_out.setText("Loading cancelled")

    def benchmark(self, repeats=3):
        """Time the proxy build and the bounds of the active document."""
        from .. import reliability

        try:
            doc = self.window.session._require(None)
            mesh = doc.mesh
            rows = [
                (
                    "Build the interaction proxy",
                    large_models.time_operation(
                        lambda: reliability.build_decimated_proxy(
                            mesh, self.proxy_cells.value()
                        ),
                        repeats,
                    ),
                ),
                (
                    "Cell centroids",
                    large_models.time_operation(
                        lambda: [
                            mesh.points[np.asarray(b.data)].mean(axis=1)
                            for b in mesh.cells
                            if np.asarray(b.data).ndim == 2
                        ],
                        repeats,
                    ),
                ),
                (
                    "Quality metrics",
                    large_models.time_operation(
                        lambda: self.window.session.acceptance_metrics(), repeats
                    ),
                ),
                (
                    "Point bounds",
                    large_models.time_operation(
                        lambda: (mesh.points.min(axis=0), mesh.points.max(axis=0)),
                        repeats,
                    ),
                ),
            ]
            rows.extend(self._viewport_rows(mesh, repeats))
        except Exception as exc:
            self.badge_out.setText(f"Cannot benchmark: {exc}")
            return []
        self.bench_table.setRowCount(len(rows))
        for r, (name, t) in enumerate(rows):
            for c, text in enumerate(
                (name, f"{t['best'] * 1e3:.3f}", f"{t['mean'] * 1e3:.3f}")
            ):
                self.bench_table.setItem(r, c, QTableWidgetItem(text))
        peak = large_models.peak_memory_mib()
        if peak is not None:
            self.badge_out.setText(f"Peak memory of the application: {peak:.0f} MiB")
        return rows

    # -- size field ------------------------------------------------------
    def _size_tab(self):
        form, layout = self._tab("Sizes", "Check neighbouring element sizes", "layers")
        self.sizes = QLineEdit("1, 2, 4")
        self.sizes.setAccessibleName("Sizes along a chain")
        parameter(
            form,
            "Sizes",
            self.sizes,
            "Enter neighbouring cell sizes in order, separated by commas. Use one unit throughout.",
        )
        self.size_button = QPushButton("Check gradation")
        action_icon(self.size_button, "quality_check", primary=True)
        self.size_button.clicked.connect(self.gradation)
        layout.addWidget(self.size_button)
        self.limit = QDoubleSpinBox()
        self.limit.setValue(1.5)
        parameter(
            form,
            "Largest ratio",
            self.limit,
            "Maximum allowed size change between neighbours. A ratio of 1.5 allows a 50% increase.",
        )
        self.size_out = _label()
        layout.addWidget(self.size_out)
        layout.addStretch(1)

    def gradation(self):
        try:
            s = [
                float(x)
                for x in self.sizes.text().replace(";", ",").split(",")
                if x.strip()
            ]
            if len(s) < 2 or min(s) <= 0:
                raise ValueError("enter at least two positive sizes")
        except ValueError as exc:
            self.size_out.setText(f"Cannot check: {exc}")
            return None
        edges = np.array([[i, i + 1] for i in range(len(s) - 1)])
        ratio = size_field.gradation(s, edges)
        verdict = "within" if ratio <= self.limit.value() else "exceeds"
        self.size_out.setText(
            f"Largest neighbour ratio {ratio:g} {verdict} {self.limit.value():g}"
        )
        return ratio
