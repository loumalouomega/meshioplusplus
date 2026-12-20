"""Define limits on plotted histories, list episodes and step through them."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from .. import events
from .parameter_help import parameter
from .tool_panels import section

COLUMNS = ("#", "Entry", "Exit", "Peak", "Governing", "State")


class EventStrip(QWidget):
    """Show intervals in physical time. The table provides keyboard navigation."""

    def __init__(self, dock):
        super().__init__()
        self.dock = dock
        self.setMinimumSize(86, 24)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.setAccessibleName("Limit events in series time")
        self.setToolTip("Click a coloured interval to seek to its entry")

    def spans(self):
        if not self.dock.result:
            return
        lo, hi = self.dock.bounds
        scale = (self.width() - 3) / (hi - lo or 1)
        for i, event in enumerate(self.dock.result["occurrences"]):
            yield i, int((event.entry - lo) * scale), max(
                3, int((event.exit - event.entry) * scale)
            )

    def paintEvent(self, event):
        painter = QPainter(self)
        palette = self.palette()
        painter.fillRect(self.rect(), palette.base())
        for i, x, width in self.spans():
            selected = i == self.dock.table.currentRow()
            painter.fillRect(
                x,
                2 if selected else 6,
                width,
                self.height() - (4 if selected else 12),
                palette.highlight() if selected else palette.text(),
            )
        painter.end()

    def mousePressEvent(self, event):
        for i, x, width in self.spans():
            if x <= event.position().x() < x + width:
                self.dock.table.selectRow(i)
                break


class EventsDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Limit events", window)
        self.setObjectName("eventsDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.limits_form = form = QFormLayout()
        layout.addLayout(form)
        self.source = QComboBox()
        self.source.setAccessibleName("Event source")
        self.source.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        parameter(form, "Source", self.source)
        self.capture = QPushButton("Use selected cells and active cell field")
        self.capture.clicked.connect(self.from_selection)
        form.addRow(self.capture)
        self.kind = QComboBox()
        self.kind.setAccessibleName("Limit kind")
        for label, key in (("Upper", "upper"), ("Lower", "lower"), ("Band", "band")):
            self.kind.addItem(label, key)
        self.kind.currentIndexChanged.connect(self._kind)
        parameter(form, "Limit", self.kind)
        self.upper = self._spin("Upper limit", 75.0)
        self.lower = self._spin("Lower limit", 0.0)
        self.hysteresis = self._spin("Hysteresis", 0.0, 0.0)
        self.min_duration = self._spin("Minimum duration", 0.0, 0.0)
        for label, w in (
            ("Upper", self.upper),
            ("Lower", self.lower),
        ):
            parameter(form, label, w)
        options0 = section(layout, "Crossings and combination rules")
        form = QFormLayout()
        options0.addLayout(form)
        parameter(form, "Hysteresis", self.hysteresis)
        parameter(form, "Min. duration", self.min_duration)
        self.interp = QComboBox()
        self.interp.setAccessibleName("Interpolation")
        self.interp.addItem("Linear", "linear")
        self.interp.addItem("Hold", "hold")
        parameter(form, "Crossings", self.interp)
        self.rule = QComboBox()
        self.rule.setAccessibleName("Combination rule")
        for key in events.RULES:
            self.rule.addItem(key.capitalize(), key)
        parameter(form, "Combine", self.rule)
        self.within = self._spin("Sequence interval", 0, 0)
        parameter(form, "Sequence interval", self.within)
        self.rule.currentIndexChanged.connect(
            lambda: self.within.setEnabled(self.rule.currentData() == "sequence")
        )
        self.within.setEnabled(False)
        self.find = QPushButton("Find events")
        self.find.clicked.connect(self.compute)
        actions = QHBoxLayout()
        layout.addLayout(actions)
        actions.addWidget(self.find)
        save = QPushButton("Save limits")
        actions.addWidget(save)
        save.clicked.connect(self.save_limits)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setAccessibleName("Occurrences")
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.itemSelectionChanged.connect(self._selected)
        layout.addWidget(self.table)
        self.bar = QToolBar("Event playback", window)
        self.bar.setObjectName("eventPlayback")
        self.bar.hide()
        self.bar.toggleViewAction().setVisible(False)
        self.strip = EventStrip(self)
        self.bar.addWidget(self.strip)
        self.previous = QPushButton("Previous")
        self.next = QPushButton("Next")
        self.loop = QCheckBox("Loop")
        self.previous.clicked.connect(lambda: self.step(-1))
        self.next.clicked.connect(lambda: self.step(1))
        for w in (self.previous, self.next, self.loop):
            self.bar.addWidget(w)
        for label, slot in (
            ("Show source", self.go_to_source),
            ("Set range", self.set_range),
            ("Add to report", self.report),
            ("Pin for review", self.pin_review),
        ):
            self.bar.addAction(label, slot)
        options1 = section(layout, "Playback padding")
        pad = QFormLayout()
        options1.addLayout(pad)
        self.lead_in = self._spin("Lead-in", 0.0, 0.0)
        self.follow_up = self._spin("Follow-up", 0.0, 0.0)
        parameter(pad, "Lead-in", self.lead_in)
        parameter(pad, "Follow-up", self.follow_up)
        self.export = QPushButton("Export table…")
        self.export.clicked.connect(lambda: self.export_table())
        layout.addWidget(self.export)
        self._kind()
        self.document_id = None
        self.signature = None
        self.controls = dict(
            kind=self.kind,
            interp=self.interp,
            rule=self.rule,
            upper=self.upper,
            lower=self.lower,
            hysteresis=self.hysteresis,
            min_duration=self.min_duration,
            within=self.within,
            lead_in=self.lead_in,
            follow_up=self.follow_up,
        )
        self.defaults = self.settings()
        for control in [self.source, *self.controls.values()]:
            if control not in (self.lead_in, self.follow_up):
                signal = (
                    control.currentIndexChanged
                    if isinstance(control, QComboBox)
                    else control.valueChanged
                )
                signal.connect(self.clear_result)
        self.sync()

    def clear_result(self, *_):
        self.result = None
        self.table.setRowCount(0)
        self.status.clear()
        self.bar.hide()
        self.export.setEnabled(False)

    def settings(self):
        return {
            key: (w.currentData() if isinstance(w, QComboBox) else w.value())
            for key, w in self.controls.items()
        }

    def save_limits(self):
        doc = self.window.session.document()
        if doc is None:
            self.status.setText("Open a document first")
            return
        try:
            self.limit()
        except ValueError as exc:
            self.status.setText(str(exc))
            return
        doc.event_settings = self.settings()
        self.window.session.profiles_modified = True
        self.status.setText("Limits stored. Save the project to keep them.")

    def sync(self):
        doc = self.window.session.document()
        key = doc.doc_id if doc else None
        signature = [id(c) for c in doc.histories] if doc else []
        if key == self.document_id and signature == self.signature:
            return
        self.clear_result()
        self.signature = signature
        self.source.clear()
        self.source.addItem("All simulated histories", None)
        if doc:
            for i, c in enumerate(doc.histories):
                if not c.get("observed"):
                    self.source.addItem(
                        f"{i + 1} · " + c.get("label", f"history {i}"), i
                    )
        if key != self.document_id:
            self.document_id = key
            saved = doc.event_settings if doc else {}
            for name, w in self.controls.items():
                value = saved.get(name, self.defaults[name])
                if isinstance(w, QComboBox):
                    w.setCurrentIndex(
                        w.findData(value)
                        if value in [w.itemData(i) for i in range(w.count())]
                        else w.findData(self.defaults[name])
                    )
                else:
                    w.setValue(
                        value
                        if isinstance(value, (int, float))
                        and w.minimum() <= value <= w.maximum()
                        else self.defaults[name]
                    )

    def from_selection(self):
        from ..results_display import entity_ids

        session = self.window.session
        doc = session.document()
        if (
            not doc
            or doc.series is None
            or not (doc.view.color_by or "").startswith("cell:")
        ):
            self.status.setText("Open a series and colour it by a cell field first.")
            return
        cells = session.working_selection()
        if not cells:
            self.status.setText("Select cells in the viewport first.")
            return
        try:
            curves = session.time_histories(
                "cell",
                entity_ids(doc.mesh, "cell")[cells],
                doc.view.color_by,
                doc.view.component,
                statistics=(
                    ("min", "max")
                    if self.kind.currentData() == "band"
                    else (("min",) if self.kind.currentData() == "lower" else ("max",))
                ),
            )
        except (RuntimeError, ValueError, KeyError, IndexError) as exc:
            self.status.setText(str(exc))
            return
        self.sync()
        if len(curves) > 1:
            self.source.addItem(
                "Selected cells · min and max",
                [len(doc.histories) - 2, len(doc.histories) - 1],
            )
            self.rule.setCurrentIndex(self.rule.findData("any"))
        self.source.setCurrentIndex(self.source.count() - 1)
        self.compute()

    def current(self):
        row = self.table.currentRow()
        if self.result and 0 <= row < len(self.result["occurrences"]):
            return self.result["occurrences"][row]

    def go_to_source(self):
        occ = self.current()
        if occ:
            g = occ.governing
            self.window._history_peak(self.result["sources"][g.source], g.peak_index)

    def set_range(self):
        occ = self.current()
        doc = self.window.session.document()
        if not occ or not doc or doc.series is None:
            return
        bar = self.window.time_bar
        bar.pause()
        a, b = events.playback_window(occ, self.lead_in.value(), self.follow_up.value())
        times = doc.series.times
        first = max((i for i, t in enumerate(times) if t <= a), default=0)
        last = next((i for i, t in enumerate(times) if t >= b), len(times) - 1)
        bar.full_range()
        bar.start.setValue(first + 1)
        bar.end.setValue(last + 1)
        bar.seek(first)

    def pin_review(self):
        occ = self.current()
        if occ is None:
            self.status.setText("Select an occurrence first")
            return None
        dock = self.window.study_report_dock
        dock.widget().setCurrentWidget(dock.review)
        dock.show()
        dock.raise_()
        return dock.review.run(
            lambda: dock.review.pin_event(self.result, occ, self.limit())
        )

    def report(self):
        occ = self.current()
        if occ:
            g = occ.governing
            report = self.window.study_report_dock
            limit = self.limit()
            threshold = " to ".join(
                f"{v:g}" for v in (limit.lower, limit.upper) if v is not None
            )
            report.add_note(
                f"{self.window.session.document().name} · {g.source} · {limit.kind} limit {threshold} · {occ.entry:g} to {occ.exit:g} · peak {g.peak_value:g} at {g.peak_time:g}"
                + (" (unresolved)" if occ.unresolved else "")
            )
            report.widget().setCurrentIndex(1)
            report.show()
            report.raise_()

    def _spin(self, name, value, minimum=-1e12):
        w = QDoubleSpinBox()
        w.setDecimals(6)
        w.setRange(minimum, 1e12)
        w.setValue(value)
        w.setAccessibleName(name)
        return w

    def _kind(self, *_):
        kind = self.kind.currentData()
        self.limits_form.setRowVisible(self.upper, kind != "lower")
        self.limits_form.setRowVisible(self.lower, kind != "upper")
        self.upper.setEnabled(kind in ("upper", "band"))
        self.lower.setEnabled(kind in ("lower", "band"))

    def limit(self):
        kind = self.kind.currentData()
        return events.Limit(
            kind,
            upper=self.upper.value() if kind != "lower" else None,
            lower=self.lower.value() if kind != "upper" else None,
            hysteresis=self.hysteresis.value(),
            min_duration=self.min_duration.value(),
            interpolation=self.interp.currentData(),
        )

    def compute(self):
        self.clear_result()
        index = self.source.currentData()
        try:
            self.result = self.window.session.history_events(
                self.limit(),
                indices=[index] if isinstance(index, int) else index,
                rule=self.rule.currentData(),
                within=self.within.value(),
            )
        except (ValueError, RuntimeError) as exc:
            self.result = None
            self.status.setText(str(exc))
            self.table.setRowCount(0)
            return
        occ = self.result["occurrences"]
        self.table.setRowCount(len(occ))
        for r, o in enumerate(occ):
            g = o.governing
            cells = (
                r + 1,
                f"{o.entry:g}",
                f"{o.exit:g}",
                f"{g.peak_value:g}",
                g.source,
                "unresolved" if o.unresolved else "resolved",
            )
            for c, text in enumerate(cells):
                self.table.setItem(r, c, QTableWidgetItem(str(text)))
        gaps = sum(len(v) for v in self.result["gaps"].values())
        self.status.setText(f"{len(occ)} occurrence(s), {gaps} unresolved interval(s)")
        self.export.setEnabled(True)
        if occ:
            doc = self.window.session.document()
            times = (
                doc.series.times
                if doc.series is not None
                else [
                    t
                    for i in self.result["sources"].values()
                    for t in doc.histories[i]["times"]
                ]
            )
            self.bounds = min(times), max(times)
            self.table.selectRow(0)
            self.bar.show()
            self.strip.update()

    def _selected(self):
        rows = self.table.selectionModel().selectedRows()
        if not (rows and self.result):
            return
        occ = self.result["occurrences"][rows[0].row()]
        self.strip.update()
        self.window.time_bar.seek_time(occ.entry - self.lead_in.value())

    def step(self, direction):
        if not (self.result and self.result["occurrences"]):
            return
        rows = self.table.selectionModel().selectedRows()
        occ = self.result["occurrences"]
        current = rows[0].row() if rows else (-1 if direction > 0 else len(occ))
        target = current + direction
        if not 0 <= target < len(occ):
            if not self.loop.isChecked():
                return
            target %= len(occ)
        self.table.selectRow(target)

    def export_table(self, path=None):
        if not self.result:
            return None
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self, "Export occurrences", "events.csv", "CSV (*.csv)"
            )
        if not path:
            return None
        events.write_occurrences(
            path, self.result["occurrences"], self.limit(), self.result["gaps"]
        )
        return path
