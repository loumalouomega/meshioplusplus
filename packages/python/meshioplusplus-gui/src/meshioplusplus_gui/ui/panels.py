"""The time bar of a series document and the probe plot dock."""

from __future__ import annotations

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QDockWidget,
    QLabel,
    QSlider,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..probe import magnitude, probe_line


class TimeBar(QToolBar):
    """Slider, play/pause and the time of the active series document.

    ``step_requested(step, final)`` asks the window to show a step; ``final``
    is ``False`` while playing (not logged) and ``True`` for a step the user
    chose or the one playback stopped on (logged).
    """

    step_requested = Signal(int, bool)

    def __init__(self, parent=None):
        super().__init__("Time", parent)
        self.play_button = QToolButton()
        self.play_button.setText("Play")
        self.play_button.setCheckable(True)
        self.play_button.toggled.connect(self._toggle)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setMinimumWidth(260)
        self.slider.valueChanged.connect(self._slid)
        self.label = QLabel()
        self.addWidget(self.play_button)
        self.addWidget(self.slider)
        self.addWidget(self.label)
        self.timer = QTimer(self)
        self.timer.setInterval(250)
        self.timer.timeout.connect(self._tick)
        self._updating = False
        self.setVisible(False)

    def refresh(self, doc) -> None:
        series = None if doc is None else doc.series
        self.setVisible(series is not None)
        if series is None:
            self.play_button.setChecked(False)
            return
        self._updating = True
        try:
            self.slider.setRange(0, len(series) - 1)
            self.slider.setValue(doc.step)
            self.label.setText(
                f"  step {doc.step + 1}/{len(series)}   t = {doc.time:g}"
            )
        finally:
            self._updating = False

    def _slid(self, value: int) -> None:
        if not self._updating and not self.timer.isActive():
            self.step_requested.emit(value, True)

    def _toggle(self, playing: bool) -> None:
        self.play_button.setText("Pause" if playing else "Play")
        if playing:
            self.timer.start()
        else:
            self.timer.stop()
            self.step_requested.emit(self.slider.value(), True)

    def _tick(self) -> None:
        nxt = (self.slider.value() + 1) % (self.slider.maximum() + 1)
        self.step_requested.emit(nxt, False)


class PlotDock(QDockWidget):
    """The active document's line probes, re-evaluated on its current mesh."""

    def __init__(self, parent=None):
        super().__init__("Plot", parent)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        self.figure = Figure(figsize=(5, 3), dpi=72, tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.axes = self.figure.add_subplot(111)
        self.axes.tick_params(labelsize=8)
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.canvas)
        self.setWidget(body)
        self.lines = 0

    def refresh(self, doc) -> None:
        ax = self.axes
        ax.clear()
        self.lines = 0
        probes = [] if doc is None else doc.probes
        for k, spec in enumerate(probes):
            try:
                arc, values = probe_line(
                    doc.mesh,
                    spec.start,
                    spec.end,
                    spec.n,
                    None if spec.field is None else [spec.field],
                )
            except Exception as exc:  # a step without the field: say so
                ax.text(
                    0.02,
                    0.9 - 0.1 * k,
                    f"probe {k + 1}: {exc}",
                    transform=ax.transAxes,
                    fontsize=8,
                )
                continue
            for name, vals in values.items():
                suffix = " |v|" if vals.ndim > 1 else ""
                ax.plot(arc, magnitude(vals), label=f"{k + 1}: {name}{suffix}")
                self.lines += 1
        ax.tick_params(labelsize=8)
        if self.lines:
            ax.set_xlabel("distance along the line", fontsize=9)
            ax.legend(fontsize=8)
            ax.grid(True, alpha=0.3)
        if doc is not None and doc.series is not None:
            ax.set_title(f"t = {doc.time:g}", fontsize=9)
        self.canvas.draw_idle()
