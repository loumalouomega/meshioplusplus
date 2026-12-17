"""Find open boundary loops on a surface and cap them, with a repair log."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QDockWidget,
    QLabel,
    QListWidget,
    QPushButton,
    QVBoxLayout,
    QWidget,
)


class SurgeryDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Mesh surgery", window)
        self.setObjectName("surgeryDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.find_button = QPushButton("Find open loops")
        self.find_button.clicked.connect(self.find)
        layout.addWidget(self.find_button)
        self.loops = QListWidget()
        self.loops.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.loops.setAccessibleName("Open boundary loops")
        layout.addWidget(self.loops)
        self.fill_selected = QPushButton("Fill selected")
        self.fill_selected.clicked.connect(lambda: self.fill(False))
        self.fill_all = QPushButton("Fill all")
        self.fill_all.clicked.connect(lambda: self.fill(True))
        self.undo_button = QPushButton("Undo last repair")
        self.undo_button.clicked.connect(self.undo)
        for w in (self.fill_selected, self.fill_all, self.undo_button):
            layout.addWidget(w)
        self.log = QListWidget()
        self.log.setAccessibleName("Repair log")
        layout.addWidget(self.log)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def find(self):
        self.loops.clear()
        try:
            found = self.window.session.boundary_loops()
        except (RuntimeError, ValueError) as exc:
            self.status.setText(str(exc))
            return []
        for i, loop in enumerate(found):
            self.loops.addItem(f"Loop {i + 1}: {len(loop)} nodes")
        self.status.setText(f"{len(found)} open loop(s)")
        self._show_log()
        return found

    def fill(self, everything):
        s = self.window.session
        try:
            rows = (
                None
                if everything
                else sorted(i.row() for i in self.loops.selectedIndexes())
            )
            if rows == []:
                self.status.setText("Select a loop first")
                return None
            report = s.fill_holes(rows)
        except (RuntimeError, ValueError) as exc:
            self.status.setText(str(exc))
            return None
        text = f"Filled {report['filled']} loop(s) with {report['added_cells']} triangle(s)"
        if report["changed_sets"]:
            text += "; sets changed: " + ", ".join(report["changed_sets"])
        else:
            text += "; named sets unchanged"
        self.find()
        self.status.setText(text)
        return report

    def undo(self):
        s = self.window.session
        try:
            s.undo()
        except RuntimeError as exc:
            self.status.setText(str(exc))
            return False
        log = s.__dict__.get("repair_logs", {}).get(s.active)
        if log:
            log.undo()
        self.find()
        self.status.setText("Last repair undone")
        return True

    def _show_log(self):
        self.log.clear()
        try:
            for step in self.window.session.repair_log():
                self.log.addItem(f"{step['op']}: {step['added']} cell(s) added")
        except (RuntimeError, ValueError):
            pass
