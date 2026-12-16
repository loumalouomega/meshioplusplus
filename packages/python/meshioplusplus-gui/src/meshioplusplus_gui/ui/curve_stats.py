"""Sample statistics and navigation for the Plot panel."""

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QIcon, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..probe import curve_statistics
from .appearance import themed_icon


class CurveStats(QDialog):
    """One row per plotted line, with the original history index for actions."""

    headers = (
        "Curve",
        "Axis",
        "Samples",
        "Missing",
        "Minimum",
        "At min",
        "Maximum",
        "At max",
        "Mean",
        "RMS",
        "Integral",
    )

    def __init__(self, plot):
        from matplotlib.colors import to_hex

        super().__init__(plot)
        self.setWindowTitle("Curve statistics")
        layout = QVBoxLayout(self)
        self.rows = []
        self.profiles = {}
        colours = []
        self.transient = plot._transient
        self.request = None
        for axis in plot.figure.axes:
            history = axis is plot.history_axes
            for line in axis.lines:
                if line.get_label().startswith("_"):
                    continue
                colours.append(to_hex(line.get_color()))
                stats = curve_statistics(*line.get_data())
                stats.update(
                    {
                        "Curve": line.get_label(),
                        "Axis": "Time" if history else "Distance",
                    }
                )
                if line in plot.profile_indices:
                    self.profiles[len(self.rows)] = plot.profile_indices[line]
                index = plot.history_indices.get(line)
                if index is not None and "At min" in stats:
                    curve = plot.histories[index]
                    for key in ("At min", "At max"):
                        step = stats[key + " index"]
                        if (
                            "source_ids" in curve
                            and curve["source_ids"][step] is not None
                        ):
                            stats[key + " source"] = (
                                f"{curve['entity']} {curve['source_ids'][step]}"
                            )
                self.rows.append((stats, index))
        if any("At min source" in stats for stats, _ in self.rows):
            self.headers = (*self.headers, "At min source", "At max source")
        self.table = QTableWidget(len(self.rows), len(self.headers))
        self.table.setHorizontalHeaderLabels(self.headers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().hide()
        for row, (stats, _) in enumerate(self.rows):
            for col, key in enumerate(self.headers):
                value = stats.get(key)
                item = QTableWidgetItem(
                    "—"
                    if value is None
                    else f"{value:.7g}" if isinstance(value, float) else str(value)
                )
                if col == 0:
                    mark = QPixmap(12, 12)
                    mark.fill(QColor(colours[row]))
                    item.setIcon(QIcon(mark))
                if col >= 2:
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if value is not None:
                    item.setToolTip(str(value))
                self.table.setItem(row, col, item)
        self.table.resizeColumnsToContents()
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        layout.addWidget(self.table)
        note = QLabel(
            "Mean and RMS use finite samples with equal weight. The integral uses adjacent samples on an increasing axis and skips gaps."
        )
        note.setWordWrap(True)
        layout.addWidget(note)
        bar = QHBoxLayout()
        layout.addLayout(bar)
        self.minimum = QPushButton("Go to minimum")
        self.minimum.setIcon(themed_icon("down", plot.theme))
        self.maximum = QPushButton("Go to maximum")
        self.maximum.setIcon(themed_icon("up", plot.theme))
        self.remove = QPushButton("Remove history")
        self.remove.setIcon(themed_icon("close", plot.theme))
        for button, action in (
            (self.minimum, "At min"),
            (self.maximum, "At max"),
            (self.remove, "remove"),
        ):
            button.clicked.connect(lambda checked=False, key=action: self._choose(key))
            bar.addWidget(button)
        bar.addStretch()
        copy = QPushButton("Copy table")
        copy.setIcon(themed_icon("copy", plot.theme))
        copy.clicked.connect(self.copy_table)
        bar.addWidget(copy)
        close = QPushButton("Close")
        close.clicked.connect(self.reject)
        close.setDefault(True)
        bar.addWidget(close)
        self.table.currentCellChanged.connect(self._selection)
        self.table.setCurrentCell(
            next((i for i, (_, idx) in enumerate(self.rows) if idx is not None), 0), 0
        )
        self._selection()
        self.resize(1170 if len(self.headers) > 11 else 960, 300)

    def _selection(self):
        row = self.table.currentRow()
        stats, index = self.rows[row] if row >= 0 else ({}, None)
        self.remove.setEnabled(index is not None)
        navigable = (
            (self.transient and index is not None) or row in self.profiles
        ) and "At min" in stats
        self.minimum.setEnabled(navigable)
        self.maximum.setEnabled(navigable)

    def _choose(self, key):
        stats, index = self.rows[self.table.currentRow()]
        if self.table.currentRow() in self.profiles:
            self.request = (
                "profile",
                (self.profiles[self.table.currentRow()], stats[key]),
            )
        else:
            self.request = (
                key,
                index if key == "remove" else (index, stats[key + " index"]),
            )
        self.accept()

    def copy_table(self):
        lines = ["\t".join(self.headers)]
        for stats, _ in self.rows:
            lines.append("\t".join(str(stats.get(k, "")) for k in self.headers))
        QApplication.clipboard().setText("\n".join(lines))
