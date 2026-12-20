"""The time bar of a series document and the probe and history plot dock."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QInputDialog,
    QLabel,
    QMenu,
    QMessageBox,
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
    pause_requested = Signal()
    remove_history_requested = Signal(int)
    time_requested = Signal(float)
    peak_requested = Signal(int, int)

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
        bar.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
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
        self._profiles_action = bar.addWidget(self.profiles)
        self.options = QToolButton()
        self.options.setText("Line")
        self.options.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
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
        self._options_action = bar.addWidget(self.options)
        self._profiles_action.setVisible(False)
        self._options_action.setVisible(False)
        self.pin_button = QToolButton()
        self.pin_button.setText("Pin frame")
        self.pin_button.setToolTip(
            "Keep this frame’s line profiles as dashed reference curves"
        )
        self.pin_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.pin_button.clicked.connect(self.pin_requested)
        self._pin_button_action = bar.addWidget(self.pin_button)
        self.pins = QComboBox()
        self.pins.setAccessibleName("Pinned frames")
        self.pins.setToolTip("Choose a reference frame to remove")
        self._pins_action = bar.addWidget(self.pins)
        self.unpin_button = QToolButton()
        self.unpin_button.setText("Unpin")
        self.unpin_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.unpin_button.clicked.connect(
            lambda: self.unpin_requested.emit(self.pins.currentIndex())
        )
        self._unpin_button_action = bar.addWidget(self.unpin_button)
        bar.addSeparator()
        self.csv_button = QToolButton()
        self.csv_button.setText("CSV...")
        self.csv_button.setToolTip("Export the plotted curves as CSV")
        self.csv_button.clicked.connect(self.export_requested)
        bar.addWidget(self.csv_button)
        self.csv_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.histories = []
        self.history_indices = {}
        self.profile_indices = {}
        self.samples_button = bar.addAction("Samples", self._samples)
        self.samples_button.setToolTip("Inspect samples, copy a row or locate a peak")
        self.samples_button.setEnabled(False)
        self.stats_button = bar.addAction("Statistics", self._statistics)
        self.stats_button.setToolTip(
            "Compare curves, jump to an extremum or remove a history"
        )
        self.compare_button = bar.addAction("Errors", self._compare)
        self.compare_button.setToolTip(
            "Compare two histories at the reference sample times"
        )
        self.compare_button.setVisible(False)
        self.image_button = bar.addAction("Save chart…", self._save_chart)
        self.stats_button.setEnabled(False)
        self.image_button.setEnabled(False)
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
        self._pins_action.setVisible(False)
        self._unpin_button_action.setVisible(False)
        self.set_theme("dark")

    def set_theme(self, theme):
        self.theme = theme
        self.options.setIcon(themed_icon("probe", theme))
        self.unpin_button.setIcon(themed_icon("close", theme))
        self.compare_button.setIcon(themed_icon("compare", theme))
        self.samples_button.setIcon(themed_icon("table", theme))
        self.stats_button.setIcon(themed_icon("explore", theme))
        self.image_button.setIcon(themed_icon("plots", theme))
        self.pin_button.setIcon(themed_icon("pin", theme))
        self.csv_button.setIcon(themed_icon("save", theme))
        self._dark = theme != "light"
        self._bg = {"light": "#ffffff", "dark": "#1d2025", "high_contrast": "#000000"}[
            theme
        ]
        self._ink = "#e1e6ed" if self._dark else "#29384a"
        self.figure.set_facecolor(self._bg)

    def _compare(self):
        from .observation_dialogs import CompareHistories

        self.pause_requested.emit()
        dialog = CompareHistories(self)
        if dialog.exec() and dialog.jump_time is not None:
            self.time_requested.emit(dialog.jump_time)
        dialog.deleteLater()

    def plotted_lines(self):
        for axis in self.figure.axes:
            for line in axis.lines:
                if not line.get_label().startswith("_"):
                    yield line

    def _samples(self):
        from .samples import SampleDialog

        self._inspect_curves(SampleDialog)

    def _statistics(self):
        from .curve_stats import CurveStats

        self._inspect_curves(CurveStats)

    def _inspect_curves(self, dialog_type):
        self.pause_requested.emit()
        dialog = dialog_type(self)
        if dialog.exec() and dialog.request:
            key, value = dialog.request
            if key == "remove":
                self.remove_history_requested.emit(value)
            elif key == "profile":
                index, distance = value
                self.profiles.setCurrentIndex(index)
                self.show_path.setChecked(True)
                self._locate(distance)
                self.canvas.draw_idle()
                self.path_changed.emit()
            else:
                self.peak_requested.emit(*value)
        dialog.deleteLater()

    def _save_chart(self):
        from pathlib import Path

        self.pause_requested.emit()
        path, kind = QFileDialog.getSaveFileName(
            self, "Save chart", "plot", "PNG (*.png);;SVG (*.svg);;PDF (*.pdf)"
        )
        if not path:
            return
        if not Path(path).suffix:
            path += "." + kind[:3].lower()
        try:
            if Path(path).suffix.lower() not in (".png", ".svg", ".pdf"):
                raise ValueError("Choose a PNG, SVG or PDF extension.")
            self.figure.savefig(path, dpi=200, facecolor=self._bg, bbox_inches="tight")
        except (OSError, ValueError, RuntimeError) as exc:
            QMessageBox.warning(self, "Save chart", str(exc))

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
        if (
            not length
            or distance < 0
            or (distance > length and not np.isclose(distance, length))
        ):
            return
        distance = min(distance, length)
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
                details = ""
                if line in self.history_indices:
                    curve = self.histories[self.history_indices[line]]
                    if "counts" in curve:
                        details = f"    {curve['counts'][i]}/{curve['size']} finite"
                        source = curve["source_ids"][i]
                        if source is not None:
                            details += f"    {curve['entity']} {source}"
                best = (
                    distance,
                    f"    {line.get_label()}     {axis} = {x:.6g}     value = {y:.6g}{details}",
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
        self._profiles_action.setVisible(bool(probes))
        self._options_action.setVisible(bool(probes))
        histories = [] if doc is None else doc.histories
        self.histories = list(histories)
        self.compare_button.setVisible(len(histories) >= 2)
        self._transient = bool(doc and doc.series is not None)
        groups = [] if doc is None else doc.pinned_profiles
        labels = [group["label"] for group in groups]
        if labels != [self.pins.itemText(i) for i in range(self.pins.count())]:
            self.pins.clear()
            self.pins.addItems(labels)
            self.pins.setCurrentIndex(len(labels) - 1)
        self._pin_button_action.setVisible(bool(probes))
        self.pin_button.setEnabled(bool(probes))
        self._unpin_button_action.setVisible(bool(groups))
        self._pins_action.setVisible(bool(groups))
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
        self.history_indices.clear()
        self.profile_indices.clear()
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
        self.samples_button.setEnabled(any(self.plotted_lines()))
        self.stats_button.setEnabled(bool(self.lines or self.history_lines))
        self.image_button.setEnabled(self.stats_button.isEnabled())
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
                    self.profile_indices[self._live_lines[-1][-1]] = number - 1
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

    @staticmethod
    def _shade_bands(ax, histories) -> None:
        """Shade between the ``-`` and ``+`` curves added as an uncertainty
        band (they share a ``band_of`` key)."""
        pairs = {}
        for curve in histories:
            meta = curve.get("transform", {})
            if meta.get("kind") == "calibrate" and not curve.get("band"):
                from ..signal_analysis import uncertainty_band

                low, high = uncertainty_band(curve["values"], meta["sigma"])
                ax.fill_between(curve["times"], low, high, alpha=0.2, linewidth=0)
            if curve.get("band_of") and curve.get("band") in ("lo", "hi"):
                pairs.setdefault(curve["band_of"], {})[curve["band"]] = curve
        for pair in pairs.values():
            if len(pair) == 2 and len(pair["lo"]["times"]) == len(pair["hi"]["times"]):
                ax.fill_between(
                    pair["lo"]["times"],
                    pair["lo"]["values"],
                    pair["hi"]["values"],
                    alpha=0.2,
                    linewidth=0,
                )

    def _plot_histories(self, doc, histories, ax) -> None:
        ax.tick_params(labelsize=10)
        for index, curve in enumerate(histories):
            (line,) = ax.plot(
                curve["times"],
                curve["values"],
                "o--" if curve.get("observed") else ".-",
                label=curve["label"],
            )
            self.history_indices[line] = index
            self.history_lines += 1
        self._shade_bands(ax, histories)
        if doc is not None and doc.series is not None:
            ax.axvline(doc.time, color=self._ink, linestyle="--", linewidth=1)
            ax.set_title("Click a time to jump to the nearest step", fontsize=11)
        ax.set_xlabel("time", fontsize=11)
        ax.grid(True, color="#8193a6", alpha=0.3)
