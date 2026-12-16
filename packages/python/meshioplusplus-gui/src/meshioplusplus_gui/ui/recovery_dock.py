"""Recover nodal values from cell results and flag averaging jumps."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)


class RecoveryDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Nodal recovery", window)
        self.setObjectName("recoveryDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.field = QComboBox()
        self.field.setAccessibleName("Cell field")
        layout.addWidget(self.field)
        self.refresh_button = QPushButton("Refresh fields")
        self.refresh_button.clicked.connect(self.refresh)
        layout.addWidget(self.refresh_button)
        self.recover_button = QPushButton("Average to nodes")
        self.recover_button.clicked.connect(self.recover)
        self.select_button = QPushButton("Select cells at flagged nodes")
        self.select_button.clicked.connect(self.select_flagged)
        layout.addWidget(self.recover_button)
        layout.addWidget(self.select_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.report = None
        self.refresh()

    def refresh(self):
        self.field.clear()
        doc = self.window.session.document()
        if doc is None:
            return []
        names = sorted(
            k
            for k, blocks in doc.mesh.cell_data.items()
            if all(getattr(v, "ndim", 1) == 1 for v in blocks)
        )
        self.field.addItems(names)
        return names

    def recover(self):
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar cell field in the active document")
            return None
        try:
            self.report = self.window.session.recover_field(name)
        except Exception as exc:
            self.status.setText(f"Cannot recover: {exc}")
            return None
        r = self.report
        self.status.setText(
            f"{r['nodes']} node(s) averaged; largest jump index {r['max_jump']:.3g}; "
            f"{len(r['flagged'])} node(s) above 0.5 where averaging hides a jump"
        )
        return r

    def select_flagged(self):
        if not self.report or not self.report["flagged"]:
            self.status.setText("No flagged nodes")
            return []
        doc = self.window.session.document()
        flagged = set(self.report["flagged"])
        cells, offset = [], 0
        for block in doc.mesh.cells:
            for k, row in enumerate(block.data):
                if flagged & set(int(i) for i in row):
                    cells.append(offset + k)
            offset += len(block.data)
        self.window.session.select_cells(cells)
        self.status.setText(f"Selected {len(cells)} cell(s) around flagged nodes")
        return cells
