"""Map observation columns and compare histories on their actual time axes."""

import csv
from pathlib import Path

import numpy as np
from PySide6.QtCore import QSignalBlocker, Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..observations import compare_histories, export_errors, read_table
from .appearance import themed_icon
from .parameter_help import InfoButton


class ImportHistory(QDialog):
    def __init__(self, path, parent):
        super().__init__(parent)
        self.path = path
        self.setWindowTitle(f"Import observations · {Path(path).name}")
        layout = QVBoxLayout(self)
        top = QHBoxLayout()
        layout.addLayout(top)
        self.separator = QComboBox()
        for name, sep in (
            ("Automatic", None),
            ("Comma", ","),
            ("Tab", "\t"),
            ("Semicolon", ";"),
            ("Pipe", "|"),
        ):
            self.separator.addItem(name, sep)
        self.header = QCheckBox("First row holds names")
        self.header.setChecked(True)
        self.time = QComboBox()
        for item in (
            QLabel("Delimiter"),
            self.separator,
            self.header,
            QLabel("Time"),
            self.time,
        ):
            top.addWidget(item)
        self.preview = QTableWidget()
        self.preview.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.values = QListWidget()
        layout.addWidget(
            QLabel("Check value columns to plot. Preview shows up to eight records.")
        )
        middle = QHBoxLayout()
        layout.addLayout(middle)
        middle.addWidget(self.values, 1)
        middle.addWidget(self.preview, 3)
        self.factors = {}
        row = QHBoxLayout()
        layout.addLayout(row)
        for axis in ("time", "value"):
            row.addWidget(QLabel(axis.title() + " ×"))
            for key, default in (("scale", "1"), ("offset", "0")):
                edit = QLineEdit(default)
                edit.setAccessibleName(axis + " " + key)
                if key == "offset":
                    row.addWidget(QLabel("+"))
                row.addWidget(edit)
                self.factors[axis + "_" + key] = edit
        self.notice = QLabel()
        self.notice.setTextFormat(Qt.PlainText)
        layout.addWidget(self.notice)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.button(QDialogButtonBox.Ok).setText("Import")
        buttons.accepted.connect(self._submit)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.separator.currentIndexChanged.connect(self._load)
        self.header.toggled.connect(self._load)
        self.time.currentIndexChanged.connect(self._columns)
        self.resize(790, 416)
        self._load()

    def _load(self):
        self.preview.clear()
        self.preview.setColumnCount(0)
        self.values.clear()
        self.names = []
        with QSignalBlocker(self.time):
            self.time.clear()
            try:
                self.names, rows, self.delimiter = read_table(
                    self.path, self.separator.currentData(), self.header.isChecked(), 8
                )
            except (OSError, ValueError, csv.Error) as exc:
                self.notice.setText(str(exc))
                return
            self.time.addItems(
                [f"{i + 1} · {name}" for i, name in enumerate(self.names)]
            )
            self.time.setCurrentIndex(
                next(
                    (
                        i
                        for i, name in enumerate(self.names)
                        if name.lower().startswith("time")
                    ),
                    0,
                )
            )
        self.preview.setColumnCount(len(self.names))
        self.preview.setHorizontalHeaderLabels(self.names)
        self.preview.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, text in enumerate(row):
                self.preview.setItem(i, j, QTableWidgetItem(text))
        self.preview.resizeColumnsToContents()
        self._columns()
        self.notice.setText(
            "Match units to the simulation before importing. Empty values and NA are gaps."
        )

    def _columns(self):
        self.values.clear()
        for i, name in enumerate(self.names):
            if i == self.time.currentIndex():
                continue
            item = QListWidgetItem(f"{i + 1} · {name}")
            item.setData(Qt.UserRole, i)
            item.setCheckState(Qt.Checked if not self.values.count() else Qt.Unchecked)
            self.values.addItem(item)

    def _submit(self):
        if not self.names:
            return
        cols = [
            self.values.item(i).data(Qt.UserRole)
            for i in range(self.values.count())
            if self.values.item(i).checkState() == Qt.Checked
        ]
        if not cols:
            self.notice.setText("Check at least one value column.")
            return
        try:
            factors = {key: float(edit.text()) for key, edit in self.factors.items()}
            if (
                not np.isfinite(list(factors.values())).all()
                or factors["time_scale"] <= 0
            ):
                raise ValueError
        except ValueError:
            self.notice.setText(
                "Use finite conversion factors and a positive time scale."
            )
            return
        self.options = dict(
            time_column=self.time.currentIndex(),
            value_columns=cols,
            delimiter=self.delimiter,
            header=self.header.isChecked(),
            **factors,
        )
        self.accept()


class CompareHistories(QDialog):
    def __init__(self, plot):
        super().__init__(plot)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        self.setWindowTitle("Compare histories")
        self.plot = plot
        self.jump_time = None
        layout = QVBoxLayout(self)
        selectors = QHBoxLayout()
        layout.addLayout(selectors)
        self.prediction = QComboBox()
        self.reference = QComboBox()
        for title, box in (
            ("Prediction", self.prediction),
            ("Reference", self.reference),
        ):
            selectors.addWidget(QLabel(title))
            explanation = (
                "The simulated curve is interpolated at the reference times. Missing intervals are skipped."
                if box is self.prediction
                else "Use the measured curve here. Its times set the comparison points and its values are subtracted from the prediction."
            )
            info = InfoButton(box, title, explanation)
            info.setIcon(themed_icon("info", plot.theme))
            selectors.addWidget(info)
            selectors.addWidget(box, 1)
            box.addItems(
                [f"{i + 1} · {c['label']}" for i, c in enumerate(plot.histories)]
            )
        ref = next((i for i, c in enumerate(plot.histories) if c.get("observed")), 1)
        self.reference.setCurrentIndex(ref)
        self.prediction.setCurrentIndex(
            next(
                (i for i, c in enumerate(plot.histories) if not c.get("observed")),
                int(ref == 0),
            )
        )
        self.summary = QLabel()
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.figure = Figure(
            figsize=(8, 3), dpi=90, tight_layout=True, facecolor=plot._bg
        )
        self.canvas = FigureCanvasQTAgg(self.figure)
        layout.addWidget(self.canvas, 1)
        note = QLabel(
            "Error = prediction − reference. Linear interpolation at reference times skips gaps and out-of-range samples. Check units before comparing."
        )
        note.setWordWrap(True)
        layout.addWidget(note)
        buttons = QHBoxLayout()
        layout.addLayout(buttons)
        self.jump = QPushButton("Go to largest error")
        self.jump.setIcon(themed_icon("query", plot.theme))
        self.jump.clicked.connect(self._jump)
        buttons.addWidget(self.jump)
        self.export = QPushButton("Export errors…")
        self.export.setIcon(themed_icon("export", plot.theme))
        self.export.clicked.connect(self._export)
        buttons.addWidget(self.export)
        buttons.addStretch()
        close = QPushButton("Close")
        close.clicked.connect(self.reject)
        close.setDefault(True)
        buttons.addWidget(close)
        self.prediction.currentIndexChanged.connect(self._refresh)
        self.reference.currentIndexChanged.connect(self._refresh)
        self.resize(830, 415)
        self._refresh()

    def _refresh(self):
        i, j = self.prediction.currentIndex(), self.reference.currentIndex()
        self.figure.clear()
        self.comparison = None
        try:
            if i == j:
                raise ValueError("Choose two different histories.")
            self.comparison = compare_histories(
                self.plot.histories[i], self.plot.histories[j]
            )
        except ValueError as exc:
            self.summary.setText(str(exc))
        self.export.setEnabled(self.comparison is not None)
        self.jump.setEnabled(self.comparison is not None and self.plot._transient)
        if self.comparison is not None:
            data = self.comparison
            t, y = data["times"], data["residual"]
            peak = data["peak"]
            self.summary.setText(
                f"Matched {data['count']} / {len(t)}     Bias {data['bias']:.5g}     MAE {data['mae']:.5g}     RMSE {data['rmse']:.5g}     Max |error| {abs(y[peak]):.5g} at t = {t[peak]:.6g}"
            )
            ax = self.figure.add_subplot(111, facecolor=self.plot._bg)
            ink = self.plot._ink
            ax.tick_params(colors=ink)
            for spine in ax.spines.values():
                spine.set_color("#758396")
            ax.axhline(0, color=ink, linestyle="--", linewidth=1)
            ax.plot(t, y, "o-", color="#62c1ff" if self.plot._dark else "#2464ad")
            ax.plot(t[peak], y[peak], "o", color="#ef914a", markersize=9)
            ax.set_xlabel("Reference time", color=ink)
            ax.set_ylabel("Error", color=ink)
            ax.grid(True, alpha=0.25)
        self.canvas.draw_idle()

    def _jump(self):
        self.jump_time = float(self.comparison["times"][self.comparison["peak"]])
        self.accept()

    def _export(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Export errors", "errors.csv", "CSV (*.csv)"
        )
        if path:
            try:
                export_errors(path, self.comparison)
            except OSError as exc:
                QMessageBox.warning(self, "Export errors", str(exc))
