"""Linked plot panels: one cursor read across every history field."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from PySide6.QtCore import QSignalBlocker, Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..plot_composition import (
    CHARTS,
    SCALES,
    STYLES,
    TIME_CHARTS,
    Composition,
    grid_layout,
)
from .parameter_help import action_icon, parameter
from .tool_panels import section


class CompositionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Linked plots", window)
        self.setObjectName("compositionDock")
        self.window = window
        self.composition = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.cursor = QDoubleSpinBox()
        self.cursor.setDecimals(6)
        self.cursor.setRange(-1e12, 1e12)
        self.cursor.setAccessibleName("Shared cursor")
        self.columns = QSpinBox()
        self.columns.setRange(1, 6)
        self.columns.setValue(2)
        self.columns.setAccessibleName("Grid columns")
        parameter(
            form,
            "Cursor (time)",
            self.cursor,
            "Simulation time at which to read all linked histories.",
        )
        parameter(
            form,
            "Grid columns",
            self.columns,
            "Number of charts to place side by side before starting another row.",
        )
        self.build_button = QPushButton("Build panels from histories")
        self.build_button.clicked.connect(self.build)
        self.read_button = QPushButton("Read at cursor")
        action_icon(self.read_button, "query")
        self.read_button.clicked.connect(self.read)
        layout.addWidget(self.build_button)
        layout.addWidget(self.read_button)
        self.axes = {}
        self._press = None
        self._marks = []
        self._shown_locations = None
        self._first = None
        self.canvas = None
        self.layout_body = layout
        self._editor(layout)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Panel", "Curve", "Value"))
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setAccessibleName("Values at cursor")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def _editor(self, layout):
        panel = section(layout, "Edit panels")
        form = QFormLayout()
        panel.addLayout(form)

        def field(label, widget):
            widget.setAccessibleName(label)
            parameter(form, label, widget)
            return widget

        self.panel = field("Panel", QComboBox())
        self.panel.currentIndexChanged.connect(self._settings)
        self.caption = field("Caption", QLineEdit())
        self.link = QCheckBox("Share time axis and brush")
        form.addRow(self.link)
        self.chart = field("Chart", QComboBox())
        self.chart.addItems(CHARTS)
        self.phase_source = field("Phase X curve", QComboBox())
        self.bins = field("Histogram bins", QSpinBox())
        self.bins.setRange(1, 1000)
        self.scale = field("Y scale", QComboBox())
        self.scale.addItems(SCALES)
        self.band = field("Reference band", QLineEdit())
        self.band.setPlaceholderText("lower upper, blank for none")
        self.chart.currentTextChanged.connect(self._options)
        self.apply_button = QPushButton("Apply panel settings")
        self.apply_button.clicked.connect(self.apply_panel)
        panel.addWidget(self.apply_button)
        self.curve = field("Move curve", QComboBox())
        self.destination = field("Destination panel", QComboBox())
        self.destination.setEditable(True)
        self.move_button = QPushButton("Move to existing or new panel")
        self.move_button.clicked.connect(self.move_curve)
        panel.addWidget(self.move_button)
        export = section(layout, "Figure and recipe")
        form = QFormLayout()
        export.addLayout(form)
        self.style_token = field("Palette", QComboBox())
        self.style_token.addItems(STYLES)
        self.width_in = field("Width (inches)", QDoubleSpinBox())
        self.height_in = field("Height (inches)", QDoubleSpinBox())
        for spin, value in ((self.width_in, 8), (self.height_in, 6)):
            spin.setRange(1, 40)
            spin.setValue(value)
        self.file = field("File", QLineEdit())
        self.file.setPlaceholderText("study.json or chart.svg, .pdf, .png")
        for text, action in (
            ("Save recipe", self.save_recipe),
            ("Load recipe on active case", self.load_recipe),
            ("Export figure", self.export_figure),
        ):
            button = QPushButton(text)
            button.clicked.connect(action)
            export.addWidget(button)
        self.columns.valueChanged.connect(self.redraw)
        self.style_token.currentIndexChanged.connect(self.redraw)
        self._options()

    def _options(self):
        chart = self.chart.currentText()
        self.phase_source.setEnabled(chart == "phase")
        self.bins.setEnabled(chart == "histogram")
        self.link.setEnabled(chart in TIME_CHARTS)
        self.scale.setEnabled(chart != "heatmap")
        self.band.setEnabled(chart != "heatmap")

    def build(self):
        doc = self.window.session.document()
        try:
            comp = Composition.from_histories(doc.histories if doc else [])
        except ValueError as exc:
            self.status.setText(str(exc))
            return None
        self._install(doc, comp)
        return comp

    def _install(self, doc, comp):
        self.document = doc
        self.composition = comp
        lo, hi = comp.shared_range()
        self.cursor.setRange(lo, hi)
        self.cursor.setValue(lo)
        self._populate()
        self.redraw()
        rows, _ = grid_layout(len(comp.panels), self.columns.value())
        self.status.setText(
            f"{len(comp.panels)} panel(s) on a {rows} x {self.columns.value()} grid · "
            f"shared time range {lo:.6g} to {hi:.6g}"
        )

    def _populate(self):
        names = [p.name for p in self.composition.panels]
        self.phase_source.clear()
        self.phase_source.addItems(list(self.composition.sources))
        self.destination.clear()
        self.destination.addItems(names)
        self.panel.clear()
        self.panel.addItems(names)

    def _settings(self, index):
        if index < 0:
            return
        p = self.composition.panels[index]
        self.caption.setText(p.caption)
        self.link.setChecked(p.linked)
        self.chart.setCurrentText(p.chart)
        self.scale.setCurrentText(p.scale)
        self.band.setText(" ".join(map(str, p.band or [])))
        self.bins.setValue(p.bins)
        self.phase_source.setCurrentText(p.x_source or self.phase_source.itemText(0))
        self.curve.clear()
        self.curve.addItems(list(p.curves))

    def apply_panel(self):
        if not self.composition:
            return
        p = self.composition.panels[self.panel.currentIndex()]
        try:
            spec = p.settings()
            spec.update(
                caption=self.caption.text(),
                linked=self.link.isChecked(),
                chart=self.chart.currentText(),
                scale=self.scale.currentText(),
                bins=self.bins.value(),
                x_source=self.phase_source.currentText(),
                band=[float(x) for x in self.band.text().split()] or None,
            )
            p.configure(spec)
        except ValueError as exc:
            self.status.setText(str(exc))
            return
        self.redraw()

    def move_curve(self):
        if not self.composition:
            return
        name = self.destination.currentText().strip()
        try:
            self.composition.move(self.curve.currentText(), name)
        except ValueError as exc:
            self.status.setText(str(exc))
            return
        self._populate()
        self.panel.setCurrentText(name)
        self.redraw()

    def redraw(self):
        if self.composition is None:
            return
        if self.canvas is None:
            from matplotlib.backends.backend_qtagg import (
                FigureCanvasQTAgg,
                NavigationToolbar2QT,
            )
            from matplotlib.figure import Figure

            self.canvas = FigureCanvasQTAgg(
                Figure(figsize=(6, 4), layout="constrained")
            )
            self.canvas.setMinimumHeight(260)
            self.canvas.setAccessibleName("Linked history panels")
            self.toolbar = NavigationToolbar2QT(self.canvas, self)
            i = self.layout_body.indexOf(self.table)
            self.layout_body.insertWidget(i, self.toolbar)
            self.layout_body.insertWidget(i + 1, self.canvas)
            self.canvas.mpl_connect("button_press_event", self._start)
            self.canvas.mpl_connect("button_release_event", self._finish)
        self._first = self._press = None
        self._clear_marks()
        self.table.setRowCount(0)
        self.axes = self.composition.draw(
            self.canvas.figure, self.columns.value(), self.style_token.currentText()
        )
        self.toolbar.update()
        self.canvas.draw_idle()

    def _start(self, event):
        if self.toolbar.mode or event.button != 1 or event.inaxes not in self.axes:
            return
        if self.axes[event.inaxes].chart in TIME_CHARTS:
            self._press = event

    def _finish(self, event):
        start, self._press = self._press, None
        if start is None or start.inaxes is not event.inaxes or event.xdata is None:
            return
        if abs(start.x - event.x) >= 4:
            self.brush(start.inaxes, start.xdata, event.xdata)
        else:
            self.pick(start.inaxes, event.xdata)

    def _clear_marks(self):
        scene = getattr(self.window, "scene", None)
        if (
            self._shown_locations is not None
            and getattr(scene, "overlay_handles", None) is self._shown_locations
        ):
            scene.show_overlay_lines()
        self._shown_locations = None
        for artist in self._marks:
            artist.remove()
        self._marks.clear()

    def _rows(self, headers, rows):
        self.table.clearSelection()
        self.table.setColumnCount(len(headers))
        self.table.setHorizontalHeaderLabels(headers)
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for col, value in enumerate(row):
                self.table.setItem(r, col, QTableWidgetItem(str(value)))

    def read(self):
        if self.composition is None:
            self.status.setText("Build the panels first")
            return None
        self._clear_marks()
        self._first = None
        for axis, panel in self.axes.items():
            if panel.linked and panel.chart in TIME_CHARTS:
                self._marks.append(axis.axvline(self.cursor.value(), color="#bd5421"))
        self.canvas.draw_idle()
        values = self.composition.set_cursor(self.cursor.value())
        rows = [
            (p, c, f"{v:.6g}")
            for p, curves in values.items()
            for c, v in curves.items()
        ]
        self._rows(("Panel", "Curve", "Value"), rows)
        self.status.setText(f"Read {len(rows)} curve(s) at {self.cursor.value():.6g}")
        return values

    def pick(self, axis, time):
        panel = self.axes[axis]
        if self._first is not None and self._first[0] is not panel:
            self._first = None
        if self._first is None:
            self._clear_marks()
        tag = "A" if self._first is None else "B"
        colour = "#bd5421" if tag == "A" else "#287b56"
        rows = []
        for label, (t, y) in panel.curves.items():
            i = int(np.abs(t - time).argmin())
            rows.append((label, t[i], y[i]))
        t0 = rows[0][1]
        self.cursor.setValue(t0)
        self._marks.append(axis.axvline(t0, color=colour))
        self._marks.append(
            axis.text(
                t0,
                0.96,
                f"{tag} {t0:g}",
                transform=axis.get_xaxis_transform(),
                va="top",
                color=colour,
            )
        )
        if self._first is None:
            self._first = (panel, rows)
            self._rows(("Curve", "Time A", "Value A"), rows)
        else:
            differences = [
                (label, a, b, t, y, t - a, y - b)
                for (label, t, y), (_, a, b) in zip(rows, self._first[1])
            ]
            self._rows(
                (
                    "Curve",
                    "Time A",
                    "Value A",
                    "Time B",
                    "Value B",
                    "Δ time",
                    "Δ value",
                ),
                differences,
            )
            self._first = None
        self.canvas.draw_idle()

    def brush(self, axis, start, end):
        self._clear_marks()
        self._first = None
        origin = self.axes[axis]
        lo, hi = sorted((start, end))
        stats = self.composition.interval(origin, lo, hi)
        for ax, panel in self.axes.items():
            if panel.chart in TIME_CHARTS and (
                panel is origin or (origin.linked and panel.linked)
            ):
                self._marks.append(ax.axvspan(lo, hi, color="#eabe53", alpha=0.28))
        self._rows(
            ("Panel", "Curve", "Samples", "Minimum", "Mean", "Maximum"),
            [
                (r["panel"], r["label"], r["count"], r["min"], r["mean"], r["max"])
                for r in stats
            ],
        )
        self.table.selectAll()
        self._highlight(stats)
        self.status.setText(f"{len(stats)} curves between {lo:g} and {hi:g}")
        self.canvas.draw_idle()
        return stats

    def _highlight(self, stats):
        scene = getattr(self.window, "scene", None)
        if scene is None or self.window.session.document() is not self.document:
            return
        from .. import results_display as rd

        mesh = self.document.mesh
        view = self.document.view
        warped = (
            rd.warped_points(mesh, view.warp_field, view.warp_scale)
            if view.warp_field
            else None
        )
        points = []
        seen = set()
        for row in stats:
            source = self.composition.sources[row["label"]]
            entity = source.get("entity")
            if entity not in ("node", "cell"):
                continue
            governing = source.get("source_ids", [])
            ids = (
                [source["id"]]
                if "id" in source
                else [governing[i] for i in row["indices"] if i < len(governing)]
            )
            for item in ids:
                if item is None or (entity, item) in seen:
                    continue
                try:
                    index = rd.index_of_id(mesh, entity, item)
                except KeyError:
                    continue
                seen.add((entity, item))
                points.append(rd.entity_location(mesh, entity, index, warped))
        if points:
            self._shown_locations = points
            scene.show_overlay_lines(points, [], color=(1.0, 0.5, 0), handles=True)

    def recipe(self):
        return self.composition.recipe(
            self.columns.value(),
            self.style_token.currentText(),
            self.width_in.value(),
            self.height_in.value(),
        )

    def save_recipe(self):
        if not self.composition:
            self.status.setText("Build the panels first")
            return None
        path = Path(self.file.text().strip())
        try:
            if path.suffix.lower() != ".json":
                raise ValueError("Choose a JSON file")
            path.write_text(
                json.dumps(self.recipe(), indent=2, allow_nan=False), encoding="utf-8"
            )
        except (ValueError, OSError, TypeError) as exc:
            self.status.setText(f"Cannot save recipe: {exc}")
            return None
        self.status.setText(f"Saved {path}")
        return path

    def load_recipe(self):
        try:
            doc = self.window.session._require(None)
            spec = json.loads(
                Path(self.file.text().strip()).read_text(encoding="utf-8")
            )
            comp = Composition.relink(spec, doc.histories)
        except (ValueError, TypeError, KeyError, OSError, RuntimeError) as exc:
            self.status.setText(f"Cannot load recipe: {exc}")
            return None
        with QSignalBlocker(self.columns), QSignalBlocker(self.style_token):
            self.columns.setValue(spec["columns"])
            self.style_token.setCurrentText(spec["style"])
        self.width_in.setValue(spec["width"])
        self.height_in.setValue(spec["height"])
        self._install(doc, comp)
        return comp

    def export_figure(self):
        from matplotlib.figure import Figure

        if not self.composition:
            self.status.setText("Build the panels first")
            return None
        path = Path(self.file.text().strip())
        try:
            if path.suffix.lower() not in (".png", ".pdf", ".svg"):
                raise ValueError("Choose PNG, PDF or SVG")
            fig = Figure(
                figsize=(self.width_in.value(), self.height_in.value()),
                dpi=100,
                layout="constrained",
            )
            self.composition.draw(
                fig, self.columns.value(), self.style_token.currentText()
            )
            fig.savefig(path)
        except (ValueError, RuntimeError, OSError) as exc:
            self.status.setText(f"Cannot export: {exc}")
            return None
        self.status.setText(f"Saved {path}")
        return path
