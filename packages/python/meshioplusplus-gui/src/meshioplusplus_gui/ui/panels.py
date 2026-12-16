"""The time bar of a series document and the probe and history plot dock."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QInputDialog,
    QLabel,
    QMenu,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..probe import sample_curves
from .appearance import themed_icon
from .timeline import TimeBar

__all__ = ["PlotDock", "TimeBar"]


class PlotDock(QDockWidget):
    """The active document's line probes, re-evaluated on its current mesh,
    and its time histories (with a line at the current time)."""

    #: The *CSV* button: the window asks for a path and logs the export.
    export_requested = Signal()
    path_changed = Signal()
    reverse_requested = Signal(int)
    remove_requested = Signal(int)
    intervals_requested = Signal(int, int)
    pin_requested = Signal()
    unpin_requested = Signal(int)
    time_requested = Signal(float)

    def __init__(self, parent=None):
        super().__init__("Plot", parent)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        self.figure = Figure(figsize=(5, 3), dpi=72, tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setMinimumHeight(180)
        self.axes = self.figure.add_subplot(111)
        self.history_axes = None
        self.axes.tick_params(labelsize=10)
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(0, 0, 0, 0)
        bar = QToolBar()
        bar.setIconSize(bar.iconSize() * 0.75)
        self._specs = []
        self._cursor = None
        self.sample = self._distance = None
        self.sample_label = ""
        self.profiles = QComboBox()
        self.profiles.setAccessibleName("Active line probe")
        self.profiles.setToolTip(
            "Click the profile chart to locate a sample along this line"
        )
        self.profiles.setMaximumWidth(185)
        self.profiles.currentIndexChanged.connect(self._select_profile)
        bar.addWidget(self.profiles)
        self.options = QToolButton()
        self.options.setText("Line")
        self.options.setPopupMode(QToolButton.InstantPopup)
        menu = QMenu(self.options)
        self.show_path = menu.addAction("Show line on mesh")
        self.show_path.setCheckable(True)
        self.show_path.setChecked(True)
        self.show_path.toggled.connect(lambda: self.path_changed.emit())
        menu.addAction(
            "Reverse direction",
            lambda: self.reverse_requested.emit(self.profiles.currentIndex()),
        )
        menu.addAction("Sampling intervals…", self._intervals)
        menu.addSeparator()
        menu.addAction(
            "Remove line",
            lambda: self.remove_requested.emit(self.profiles.currentIndex()),
        )
        self.options.setMenu(menu)
        bar.addWidget(self.options)
        self.profiles.hide()
        self.options.hide()
        self.pin_button = QToolButton()
        self.pin_button.setText("Pin frame")
        self.pin_button.setToolTip(
            "Keep this frame’s line profiles as dashed reference curves"
        )
        self.pin_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.pin_button.clicked.connect(self.pin_requested)
        bar.addWidget(self.pin_button)
        self.pins = QComboBox()
        self.pins.setAccessibleName("Pinned frames")
        self.pins.setToolTip("Choose a reference frame to remove")
        bar.addWidget(self.pins)
        self.unpin_button = QToolButton()
        self.unpin_button.setText("Unpin")
        self.unpin_button.clicked.connect(
            lambda: self.unpin_requested.emit(self.pins.currentIndex())
        )
        bar.addWidget(self.unpin_button)
        bar.addSeparator()
        self.csv_button = QToolButton()
        self.csv_button.setText("CSV...")
        self.csv_button.setToolTip("Export the plotted curves as CSV")
        self.csv_button.clicked.connect(self.export_requested)
        bar.addWidget(self.csv_button)
        self.csv_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.readout = QLabel()
        self.readout.setObjectName("caption")
        self.readout.setTextFormat(Qt.PlainText)
        bar.addWidget(self.readout)
        self.canvas.mpl_connect("button_press_event", self._jump)
        self.canvas.mpl_connect("motion_notify_event", self._inspect)
        layout.addWidget(bar)
        layout.addWidget(self.canvas)
        self.setWidget(body)
        self.lines = 0
        self.history_lines = 0

        self._transient = False
        self.pin_button.setEnabled(False)
        self.csv_button.setEnabled(False)
        self.pins.hide()
        self.unpin_button.hide()
        self.set_theme("dark")

    def set_theme(self, theme):
        self.pin_button.setIcon(themed_icon("pin", theme))
        self.csv_button.setIcon(themed_icon("save", theme))
        self._dark = theme != "light"
        self._bg = {"light": "#ffffff", "dark": "#1d2025", "high_contrast": "#000000"}[
            theme
        ]
        self._ink = "#e1e6ed" if self._dark else "#29384a"
        self.figure.set_facecolor(self._bg)

    def selected_profile(self):
        index = self.profiles.currentIndex()
        return self._specs[index] if 0 <= index < len(self._specs) else None

    def _intervals(self):
        spec = self.selected_profile()
        if spec is not None:
            n, ok = QInputDialog.getInt(
                self,
                "Line probe",
                "Intervals (samples = intervals + 1)",
                spec.n,
                1,
                1000000,
            )
            if ok:
                self.intervals_requested.emit(self.profiles.currentIndex(), n)

    def _select_profile(self):
        if self._cursor is not None:
            self._cursor.remove()
            self._cursor = None
            self.canvas.draw_idle()
        self.sample = self._distance = None
        self.sample_label = ""
        self.path_changed.emit()

    def _locate(self, distance):
        import numpy as np

        spec = self.selected_profile()
        start = np.asarray(spec.start)
        delta = np.asarray(spec.end) - start
        length = np.linalg.norm(delta)
        if not length or not 0 <= distance <= length:
            return
        i = round(spec.n * distance / length)
        self._distance = length * (i / spec.n)
        self.sample = start + (i / spec.n) * delta
        self.sample_label = f"s = {self._distance:.5g}"
        lines = self._live_lines[self.profiles.currentIndex()]
        if len(lines) == 1:
            value = lines[0].get_ydata()[i]
            self.sample_label += (
                f"  ·  {value:.5g}" if np.isfinite(value) else "  ·  no data"
            )
        if self._cursor is not None:
            self._cursor.remove()
        self._cursor = self.axes.axvline(self._distance, color="#ef914a", linestyle=":")

    def _jump(self, event):
        spec = self.selected_profile()
        if (
            spec is not None
            and event.inaxes is self.axes
            and event.button == 1
            and event.xdata is not None
        ):
            self._locate(event.xdata)
            self.canvas.draw_idle()
            self.path_changed.emit()
            return
        if (
            self._transient
            and self.history_axes is not None
            and event.inaxes is self.history_axes
            and event.button == 1
            and event.xdata is not None
        ):
            self.time_requested.emit(event.xdata)

    def _inspect(self, event):
        if event.inaxes is None or event.xdata is None:
            self.readout.clear()
            return
        import numpy as np

        axis = "t" if event.inaxes is self.history_axes else "s"
        best = None
        for line in event.inaxes.lines:
            if line.get_label().startswith("_"):
                continue
            points = line.get_xydata()
            if not len(points):
                continue
            i = int(np.abs(points[:, 0] - event.xdata).argmin())
            x, y = points[i]
            if not np.isfinite(y):
                continue
            distance = abs(y - event.ydata)
            if best is None or distance < best[0]:
                best = (
                    distance,
                    f"    {line.get_label()}     {axis} = {x:.6g}     value = {y:.6g}",
                )
        self.readout.setText(best[1] if best else "")

    def refresh(self, doc) -> None:
        probes = [] if doc is None else doc.probes
        previous = self.selected_profile()
        index = next(
            (i for i, spec in enumerate(probes) if spec is previous), len(probes) - 1
        )
        if len(probes) > len(self._specs):
            index = len(probes) - 1
        self._specs = list(probes)
        self._cursor = self.sample = None
        if not probes or probes[index] is not previous:
            self._distance = None
        self.profiles.blockSignals(True)
        self.profiles.clear()
        for i, spec in enumerate(probes, 1):
            self.profiles.addItem(
                f"{i} · {spec.field or 'All fields'} · {spec.n + 1} pts"
            )
        self.profiles.setCurrentIndex(index)
        self.profiles.blockSignals(False)
        self.profiles.setVisible(bool(probes))
        self.options.setVisible(bool(probes))
        histories = [] if doc is None else doc.histories
        self._transient = bool(doc and doc.series is not None)
        groups = [] if doc is None else doc.pinned_profiles
        labels = [group["label"] for group in groups]
        if labels != [self.pins.itemText(i) for i in range(self.pins.count())]:
            self.pins.clear()
            self.pins.addItems(labels)
            self.pins.setCurrentIndex(len(labels) - 1)
        self.pin_button.setEnabled(bool(probes))
        self.unpin_button.setVisible(bool(groups))
        self.pins.setVisible(bool(groups))
        self.readout.clear()
        self.figure.clear()
        both = bool(probes or groups) and bool(histories)
        grid = (1, 2) if self.width() >= 800 else (2, 1)
        self.axes = (
            self.figure.add_subplot(*grid, 1) if both else self.figure.add_subplot(111)
        )
        self.history_axes = (
            self.figure.add_subplot(*grid, 2)
            if both
            else (self.axes if histories else None)
        )
        self.lines = self.history_lines = 0
        for ax in self.figure.axes:
            ax.set_facecolor(self._bg)
            ax.tick_params(colors=self._ink)
            ax.xaxis.label.set_color(self._ink)
            ax.title.set_color(self._ink)
            for spine in ax.spines.values():
                spine.set_color("#758396")
            if self._dark:
                ax.set_prop_cycle(
                    color=["#62c1ff", "#ffb65c", "#53d6ad", "#e2a2ff", "#f77f93"]
                )
        if probes or groups or not histories:
            self._plot_probes(doc, probes, self.axes)
            if self._distance is not None:
                self._locate(self._distance)
        if histories:
            self._plot_histories(doc, histories, self.history_axes)
        for ax in self.figure.axes:
            if ax.lines:
                ax.legend(
                    fontsize=10,
                    facecolor=self._bg,
                    labelcolor=self._ink,
                    edgecolor="#758396",
                )
        self.csv_button.setEnabled(bool(probes or groups or histories))
        self.canvas.draw_idle()

    def _plot_probes(self, doc, probes, ax) -> None:
        ax.tick_params(labelsize=10)
        self._live_lines = []
        for number, spec in enumerate(probes, 1):
            self._live_lines.append([])
            try:
                for label, arc, values in sample_curves(doc.mesh, spec, number):
                    self._live_lines[-1].extend(
                        ax.plot(arc, values, label=label, linewidth=2)
                    )
                    self.lines += 1
            except Exception as exc:
                ax.text(
                    0.02,
                    0.9 - 0.1 * (number - 1),
                    f"probe {number}: {exc}",
                    transform=ax.transAxes,
                    fontsize=10,
                    color=self._ink,
                )
        for group in doc.pinned_profiles if doc else ():
            for curve in group["curves"]:
                label = curve["label"]
                ax.plot(
                    curve["x"],
                    curve["y"],
                    linestyle="--",
                    alpha=0.8,
                    label=f"{label} · {group['label']}",
                )
                self.lines += 1
        if self.lines:
            ax.set_xlabel("distance along the line", fontsize=11)
            ax.grid(True, color="#8193a6", alpha=0.3)
        if doc is not None and doc.series is not None:
            ax.set_title(f"Line profiles   ·   t = {doc.time:g}", fontsize=11)

    def _plot_histories(self, doc, histories, ax) -> None:
        ax.tick_params(labelsize=10)
        for curve in histories:
            ax.plot(curve["times"], curve["values"], marker=".", label=curve["label"])
            self.history_lines += 1
        if doc is not None and doc.series is not None:
            ax.axvline(doc.time, color=self._ink, linestyle="--", linewidth=1)
            ax.set_title("Click a time to jump to the nearest step", fontsize=11)
        ax.set_xlabel("time", fontsize=11)
        ax.grid(True, color="#8193a6", alpha=0.3)
