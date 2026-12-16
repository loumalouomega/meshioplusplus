"""Define limits on plotted histories, list episodes and step through them."""

from __future__ import annotations

from PySide6.QtCore import Qt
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
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import events

COLUMNS = ("#", "Entry", "Exit", "Peak", "Governing", "State")


class EventsDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Limit events", window)
        self.setObjectName("eventsDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.kind = QComboBox()
        self.kind.setAccessibleName("Limit kind")
        for label, key in (("Upper", "upper"), ("Lower", "lower"), ("Band", "band")):
            self.kind.addItem(label, key)
        self.kind.currentIndexChanged.connect(self._kind)
        form.addRow("Limit", self.kind)
        self.upper = self._spin("Upper limit", 75.0)
        self.lower = self._spin("Lower limit", 0.0)
        self.hysteresis = self._spin("Hysteresis", 0.0, 0.0)
        self.min_duration = self._spin("Minimum duration", 0.0, 0.0)
        for label, w in (
            ("Upper", self.upper),
            ("Lower", self.lower),
            ("Hysteresis", self.hysteresis),
            ("Min. duration", self.min_duration),
        ):
            form.addRow(label, w)
        self.interp = QComboBox()
        self.interp.setAccessibleName("Interpolation")
        self.interp.addItem("Linear", "linear")
        self.interp.addItem("Hold", "hold")
        form.addRow("Crossings", self.interp)
        self.rule = QComboBox()
        self.rule.setAccessibleName("Combination rule")
        for key in events.RULES:
            self.rule.addItem(key.capitalize(), key)
        form.addRow("Combine", self.rule)
        self.find = QPushButton("Find events")
        self.find.clicked.connect(self.compute)
        layout.addWidget(self.find)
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
        nav = QHBoxLayout()
        layout.addLayout(nav)
        self.previous = QPushButton("Previous")
        self.next = QPushButton("Next")
        self.loop = QCheckBox("Loop")
        self.previous.clicked.connect(lambda: self.step(-1))
        self.next.clicked.connect(lambda: self.step(1))
        for w in (self.previous, self.next, self.loop):
            nav.addWidget(w)
        pad = QFormLayout()
        layout.addLayout(pad)
        self.lead_in = self._spin("Lead-in", 0.0, 0.0)
        self.follow_up = self._spin("Follow-up", 0.0, 0.0)
        pad.addRow("Lead-in", self.lead_in)
        pad.addRow("Follow-up", self.follow_up)
        self.export = QPushButton("Export table…")
        self.export.clicked.connect(self.export_table)
        layout.addWidget(self.export)
        self._kind()

    def _spin(self, name, value, minimum=-1e12):
        w = QDoubleSpinBox()
        w.setDecimals(6)
        w.setRange(minimum, 1e12)
        w.setValue(value)
        w.setAccessibleName(name)
        return w

    def _kind(self, *_):
        kind = self.kind.currentData()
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
        try:
            self.result = self.window.session.history_events(
                self.limit(), rule=self.rule.currentData(), within=self.lead_in.value()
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
        if occ:
            self.table.selectRow(0)

    def _selected(self):
        rows = self.table.selectionModel().selectedRows()
        if not (rows and self.result):
            return
        occ = self.result["occurrences"][rows[0].row()]
        start, _ = events.playback_window(occ, self.lead_in.value(), 0.0)
        self.window.time_bar.seek_time(max(start, occ.entry - self.lead_in.value()))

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
