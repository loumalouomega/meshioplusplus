"""Playback controls for a transient result document."""

from __future__ import annotations

from math import isfinite

from PySide6.QtCore import QEvent, QSignalBlocker, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QLabel,
    QLineEdit,
    QSlider,
    QSpinBox,
    QToolBar,
    QToolButton,
)

from .appearance import themed_icon
from .parameter_help import InfoButton


class TimeBar(QToolBar):
    """Emit zero-based steps. Only deliberate seeks and the final frame are logged."""

    step_requested = Signal(int, bool)

    def __init__(self, parent=None):
        super().__init__("Time", parent)
        self.setObjectName("timeline")
        self.setMovable(False)
        self._document = None
        self._direction = 1
        self._updating = False
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)
        self._buttons = {}
        self._button(
            "first", "First step in range", lambda: self.seek(self.start.value() - 1)
        )
        self._button(
            "previous", "Previous step", lambda: self.seek(self.slider.value() - 1)
        )
        self.play_button = self._button("play", "Play")
        self.play_button.setCheckable(True)
        self.play_button.toggled.connect(self._toggle)
        self._button("next", "Next step", lambda: self.seek(self.slider.value() + 1))
        self._button(
            "last", "Last step in range", lambda: self.seek(self.end.value() - 1)
        )
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setMinimumWidth(90)
        self.slider.setAccessibleName("Result step")
        self.slider.setTracking(False)
        self.slider.valueChanged.connect(self._slid)
        self.slider.sliderPressed.connect(self.pause)
        self.slider.sliderMoved.connect(self._preview)
        self.addWidget(self.slider)
        self.frame = self._spin("Current step", "Step ")
        self.frame.valueChanged.connect(lambda value: self.seek(value - 1))
        self.label = QLabel()
        self.addWidget(self.label)
        self.time = QLineEdit()
        self.time.setMaximumWidth(105)
        self.time.setAccessibleName("Physical time")
        self.time.setToolTip(
            "Enter a physical time to jump to the nearest available step"
        )
        self.time.returnPressed.connect(self._jump)
        self.time.installEventFilter(self)
        self.frame.installEventFilter(self)
        self.addWidget(QLabel("  t = "))
        self.addWidget(self.time)
        self.addSeparator()
        self.fps = self._spin("Playback speed")
        self.fps.setRange(1, 30)
        self.fps.setSuffix(" fps")
        self.fps.valueChanged.connect(
            lambda fps: self.timer.setInterval(round(1000 / fps))
        )
        self.fps.setValue(4)
        self.mode = QComboBox()
        self.mode.addItems(["Loop", "Once", "Ping-pong"])
        self.mode.setAccessibleName("Playback mode")
        self.addWidget(self.mode)
        self.mode_info = InfoButton(
            self.mode,
            "Playback mode",
            "Loop repeats the selected range. Once stops at the end. Ping-pong reverses direction at each end. From and To are inclusive step numbers.",
        )
        self.addWidget(self.mode_info)
        self.reverse = self._button("reverse", "Play backwards")
        self.reverse.setCheckable(True)
        self.reverse.toggled.connect(self._set_direction)
        self.addSeparator()
        self.start = self._spin("First playback step", "From ")
        self.end = self._spin("Last playback step", "To ")
        self.start.valueChanged.connect(self._bounds)
        self.end.valueChanged.connect(self._bounds)
        self._button("reset", "Use the full series", self.full_range)
        self.set_theme("dark")
        self.hide()

    def _spin(self, label, prefix=""):
        spin = QSpinBox()
        spin.setMinimum(1)
        spin.setKeyboardTracking(False)
        spin.setPrefix(prefix)
        spin.setAccessibleName(label)
        spin.setToolTip(label)
        self.addWidget(spin)
        return spin

    def _button(self, key, label, slot=None):
        button = QToolButton()
        button.setAccessibleName(label)
        button.setToolTip(label)
        if slot is not None:
            button.clicked.connect(slot)
        self._buttons[key] = button
        self.addWidget(button)
        return button

    def set_theme(self, theme):
        self.theme = theme
        self.mode_info.setIcon(themed_icon("info", theme))
        for key, button in self._buttons.items():
            button.setIcon(themed_icon(key, theme))
        self._play_icon()

    def _play_icon(self):
        playing = self.play_button.isChecked()
        label = "Pause" if playing else "Play"
        self.play_button.setToolTip(label)
        self.play_button.setAccessibleName(label)
        self.play_button.setIcon(themed_icon(label.lower(), self.theme))

    def pause(self):
        self.play_button.setChecked(False)

    def stop(self):
        """Stop silently when the document changes or a read fails."""
        self.timer.stop()
        with QSignalBlocker(self.play_button):
            self.play_button.setChecked(False)
        self._play_icon()

    def refresh(self, doc):
        if doc is None or doc.series is None:
            doc = None
        changed = doc is not self._document
        if changed:
            self.stop()
            self._document = doc
        self.setVisible(doc is not None)
        if doc is None:
            return
        self._updating = True
        try:
            count = len(doc.series)
            if changed or self.slider.maximum() != count - 1:
                self.slider.setRange(0, count - 1)
                self.label.setText(f" / {count} ")
                self.frame.setRange(1, count)
                with QSignalBlocker(self.start), QSignalBlocker(self.end):
                    self.start.setRange(1, count)
                    self.end.setRange(1, count)
                    self.full_range()
                self._bounds()
            self.slider.setValue(doc.step)
            self._preview(doc.step)
            self.play_button.setEnabled(self.start.value() < self.end.value())
        finally:
            self._updating = False

    def _preview(self, step):
        with QSignalBlocker(self.frame):
            self.frame.setValue(step + 1)
        self.time.setText(f"{self._document.series.times[step]:.10g}")

    def eventFilter(self, watched, event):
        if event.type() == QEvent.FocusIn and watched in (self.time, self.frame):
            self.pause()
        return super().eventFilter(watched, event)

    def _jump(self):
        try:
            self.seek_time(float(self.time.text()))
        except ValueError:
            self._preview(self.slider.value())

    def seek_time(self, value):
        if self._document is None:
            return
        if not isfinite(value):
            raise ValueError("Time must be finite")
        times = self._document.series.times
        self.seek(min(range(len(times)), key=lambda i: abs(times[i] - value)))

    def full_range(self):
        self.start.setValue(1)
        self.end.setValue(self.slider.maximum() + 1)

    def _bounds(self):
        self.start.setMaximum(self.end.value())
        self.end.setMinimum(self.start.value())
        multiple = self.start.value() < self.end.value()
        self.play_button.setEnabled(multiple)
        if not multiple:
            self.pause()

    def seek(self, step):
        if self._updating or self._document is None:
            return
        self.stop()
        step = max(0, min(self.slider.maximum(), step))
        self.step_requested.emit(step, True)

    def _slid(self, value):
        if not self._updating:
            self.seek(value)

    def _set_direction(self, reverse):
        self._direction = -1 if reverse else 1

    def _toggle(self, playing):
        self._play_icon()
        if playing:
            self._set_direction(self.reverse.isChecked())
            self.timer.start()
            lo, hi = self.start.value() - 1, self.end.value() - 1
            if not lo <= self.slider.value() <= hi or (
                self.mode.currentText() == "Once"
                and self.slider.value() == (hi if self._direction > 0 else lo)
            ):
                self.step_requested.emit(lo if self._direction > 0 else hi, False)
        else:
            self.timer.stop()
            self.step_requested.emit(self.slider.value(), True)

    def _tick(self):
        lo, hi = self.start.value() - 1, self.end.value() - 1
        if lo >= hi:
            self.pause()
            return
        current = self.slider.value()
        step = current + self._direction
        mode = self.mode.currentText()
        if not lo <= current <= hi:
            step = lo if self._direction > 0 else hi
        elif not lo <= step <= hi:
            if mode == "Once":
                self.pause()
                return
            if mode == "Ping-pong":
                self._direction *= -1
                step = current + self._direction
            else:
                step = lo if self._direction > 0 else hi
        final = mode == "Once" and step == (hi if self._direction > 0 else lo)
        if final:
            self.stop()
        self.step_requested.emit(step, final)
