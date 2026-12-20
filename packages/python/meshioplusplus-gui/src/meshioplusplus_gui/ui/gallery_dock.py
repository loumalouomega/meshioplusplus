"""Offline sample gallery: open, verify and reset models with recorded results."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import gallery
from .parameter_help import action_icon


class GalleryDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Sample gallery", window)
        self.setObjectName("galleryDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.table = QTableWidget(0, 7)
        self.table.setAccessibleName("Samples")
        self.table.setHorizontalHeaderLabels(
            ["Sample", "Points", "Cells", "Field", "Range", "Download", "Source"]
        )
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        layout.addWidget(self.table)
        row = QHBoxLayout()
        self.open_button = QPushButton("Open")
        self.open_button.clicked.connect(self.open_sample)
        self.verify_button = QPushButton("Verify the open copy")
        action_icon(self.verify_button, "quality_check")
        self.verify_button.clicked.connect(self.verify_sample)
        self.reset_button = QPushButton("Reset to the original")
        action_icon(self.reset_button, "reset")
        self.reset_button.clicked.connect(self.reset_sample)
        for b in (self.open_button, self.verify_button, self.reset_button):
            row.addWidget(b)
        layout.addLayout(row)
        self.report = QLabel("")
        self.report.setWordWrap(True)
        self.report.setTextFormat(Qt.PlainText)
        layout.addWidget(self.report)
        self._fill()

    def _fill(self):
        rows = gallery.catalogue()
        self.table.setRowCount(len(rows))
        for i, r in enumerate(rows):
            lo, hi = r["range"]
            cells = (
                f"{r['title']} ({r['key']})",
                str(r["points"]),
                str(r["cells"]),
                r["field"],
                f"{lo:g} to {hi:g}",
                (
                    ("none (bundled)" if r["recording"] else "none (generated here)")
                    if not r["download_bytes"]
                    else f"{r['download_bytes']} bytes"
                ),
                r["solution"],
            )
            for j, text in enumerate(cells):
                self.table.setItem(i, j, QTableWidgetItem(text))
        self.table.resizeColumnsToContents()
        if rows:
            self.table.selectRow(0)

    def selected(self):
        row = self.table.currentRow()
        keys = [s.key for s in gallery.SAMPLES]
        return gallery.by_key(keys[row]) if 0 <= row < len(keys) else None

    @staticmethod
    def _name(sample):
        return f"sample-{sample.key}"

    def open_sample(self):
        """Add the selected sample as a new document, unless it is open."""
        sample = self.selected()
        if sample is None:
            return None
        missing = gallery.missing_dependencies(sample)
        if missing:
            self.report.setText(f"Needs {', '.join(missing)}, which is not installed")
            return None
        session = self.window.session
        name = self._name(sample)
        if name in session.documents:
            self.report.setText(f"{name} is already open; use Reset to start over")
            return name
        session.add(sample.build(), name)
        self.report.setText(f"Opened {name}: {sample.description}")
        return name

    def verify_sample(self):
        """Compare the open copy with what the sample promises."""
        sample = self.selected()
        if sample is None:
            return None
        doc = self.window.session.documents.get(self._name(sample))
        if doc is None:
            self.report.setText("Open the sample first")
            return None
        problems = gallery.verify(sample, doc.mesh)
        self.report.setText(
            "Matches the recorded sample"
            if not problems
            else "Differs from the sample: " + "; ".join(problems)
        )
        return problems

    def reset_sample(self):
        """Discard the open copy (and every edit to it) and open it afresh."""
        sample = self.selected()
        if sample is None:
            return None
        session = self.window.session
        name = self._name(sample)
        if name in session.documents:
            session.close(name)
        session.add(sample.build(), name)
        self.report.setText(f"Reset {name} to the original")
        return name
