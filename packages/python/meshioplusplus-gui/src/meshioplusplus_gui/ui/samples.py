"""Keyboard inspection of the original samples in a plotted curve."""

import numpy as np
from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableView,
    QVBoxLayout,
)

from ..accessibility import table_rows
from ..probe import curve_statistics


class Samples(QAbstractTableModel):
    """Format visible rows only. Missing samples keep their original indices."""

    def __init__(self, plot, line):
        super().__init__()
        self.x, self.y = line.get_data()
        self.headers = [
            "Sample",
            "Time" if line.axes is plot.history_axes else "Distance",
            "Value",
        ]
        self.history = plot.history_indices.get(line)
        self.profile = plot.profile_indices.get(line)
        self.sources = None
        if self.history is not None:
            curve = plot.histories[self.history]
            self.sources = curve.get("source_ids")
            if self.sources is not None:
                self.headers.append(f"{curve['entity'].title()} ID")
        self.stats = curve_statistics(self.x, self.y)

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.x)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.headers)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if role == Qt.DisplayRole and orientation == Qt.Horizontal:
            return self.headers[section]

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        if role == Qt.TextAlignmentRole:
            return Qt.AlignRight | Qt.AlignVCenter
        if role not in (Qt.DisplayRole, Qt.ToolTipRole):
            return None
        i, col = index.row(), index.column()
        if col == 0:
            return str(i + 1)
        if col == 3:
            return str(self.sources[i]) if self.sources[i] is not None else "—"
        value = (self.x if col == 1 else self.y)[i]
        if not np.isfinite(value):
            return "Missing"
        if role == Qt.ToolTipRole:
            return str(value)
        return table_rows([self.x[i]], [self.y[i]])[0][col - 1]


class SampleDialog(QDialog):
    def __init__(self, plot):
        super().__init__(plot)
        self.setWindowTitle("Chart samples")
        self.resize(550, 395)
        self.request = None
        self.plot = plot
        layout = QVBoxLayout(self)
        self.curves = QComboBox()
        self.curves.setAccessibleName("Plotted curve")
        self.lines = list(plot.plotted_lines())
        for line in self.lines:
            self.curves.addItem(line.get_label())
        layout.addWidget(self.curves)
        self.table = QTableView()
        self.table.setAccessibleName("Chart samples")
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.setObjectName("curveSamples")
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.activated.connect(self._locate)
        layout.addWidget(self.table)
        self.summary = QLabel()
        self.summary.setObjectName("summary")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.minimum = QPushButton("Mi&nimum")
        self.maximum = QPushButton("Ma&ximum")
        self.copy = QPushButton("&Copy row")
        self.locate = QPushButton("&Locate")
        for button in (self.minimum, self.maximum, self.copy, self.locate):
            button.setAutoDefault(False)
            row.addWidget(button)
        self.minimum.clicked.connect(lambda: self._jump("At min index"))
        self.maximum.clicked.connect(lambda: self._jump("At max index"))
        self.copy.clicked.connect(self._copy)
        self.locate.clicked.connect(self._locate)
        self.curves.currentIndexChanged.connect(self._load)
        self._load(0)
        self.table.setFocus()

    def _load(self, index):
        self.model = model = Samples(self.plot, self.lines[index])
        self.table.setModel(model)
        self.table.selectionModel().currentRowChanged.connect(self._selection)
        summary = f"{model.stats['Samples']:,} finite   ·   {model.stats['Missing']:,} missing"
        if model.stats["Samples"]:
            summary += f"   ·   Min {model.stats['Minimum']:.6g}   ·   Max {model.stats['Maximum']:.6g}"
        self.summary.setText(summary)
        self.minimum.setEnabled(bool(model.stats["Samples"]))
        self.maximum.setEnabled(bool(model.stats["Samples"]))
        self.table.setCurrentIndex(model.index(0, 0))
        self._selection()

    def _selection(self):
        row = self.table.currentIndex().row()
        self.copy.setEnabled(row >= 0)
        navigable = self.model.profile is not None or (
            self.plot._transient and self.model.history is not None
        )
        self.locate.setEnabled(
            bool(navigable and row >= 0 and np.isfinite(self.model.x[row]))
        )

    def _jump(self, key):
        self.table.setCurrentIndex(self.model.index(self.model.stats[key], 2))
        self.table.setFocus()

    def _locate(self):
        if not self.locate.isEnabled():
            return
        i = self.table.currentIndex().row()
        if self.model.profile is not None:
            self.request = ("profile", (self.model.profile, self.model.x[i]))
        else:
            self.request = ("history", (self.model.history, i))
        self.accept()

    def _copy(self):
        i = self.table.currentIndex().row()
        if i >= 0:
            row = [str(i + 1), str(self.model.x[i]), str(self.model.y[i])]
            if self.model.sources is not None:
                row.append(self.model.data(self.model.index(i, 3)))
            QApplication.clipboard().setText(
                "\t".join(self.model.headers) + "\n" + "\t".join(row)
            )

    def keyPressEvent(self, event):
        if event.matches(QKeySequence.Copy):
            self._copy()
        else:
            super().keyPressEvent(event)
