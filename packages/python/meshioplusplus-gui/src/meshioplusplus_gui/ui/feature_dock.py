"""Feature tree: dependencies, suppression and rollback."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..feature_tree import FeatureTree


class FeatureDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Features", window)
        self.setObjectName("featureDock")
        self.window = window
        self.tree = FeatureTree()
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.name = QLineEdit()
        self.name.setPlaceholderText("feature name")
        self.name.setAccessibleName("Feature name")
        self.reads = QLineEdit()
        self.reads.setPlaceholderText("reads (comma separated)")
        self.reads.setAccessibleName("Reads")
        self.add_button = QPushButton("Add")
        self.add_button.clicked.connect(lambda: self.add())
        for w in (self.name, self.reads, self.add_button):
            row.addWidget(w)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Feature", "Reads", "State"))
        self.table.setAccessibleName("Feature list")
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        layout.addWidget(self.table)
        row2 = QHBoxLayout()
        layout.addLayout(row2)
        self.buttons = {}
        for label, fn in (
            ("Suppress", self.suppress),
            ("Unsuppress", self.unsuppress),
            ("Roll back to", self.roll_back),
            ("Roll forward", self.roll_forward),
            ("Delete", self.delete),
        ):
            b = QPushButton(label)
            b.clicked.connect(lambda _=False, f=fn: f())
            row2.addWidget(b)
            self.buttons[label] = b
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    # -- selection ---------------------------------------------------------
    def selected(self):
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            self.status.setText("Select a feature first")
            return None
        return self.tree.order[rows[0].row()]

    def select(self, name):
        self.table.selectRow(self.tree.order.index(name))

    def refresh(self):
        active = set(self.tree.active())
        self.table.setRowCount(len(self.tree.order))
        for r, f in enumerate(self.tree.order):
            if f in self.tree.suppressed:
                state = "suppressed"
            elif f in active:
                state = "active"
            elif self.tree.rollback and self.tree.order.index(
                f
            ) > self.tree.order.index(self.tree.rollback):
                state = "rolled back"
            else:
                state = "blocked by a suppressed feature"
            for c, t in enumerate((f, ", ".join(self.tree.reads[f]), state)):
                self.table.setItem(r, c, QTableWidgetItem(t))

    # -- commands ----------------------------------------------------------
    def add(self, name=None, reads=None):
        name = (name if name is not None else self.name.text()).strip()
        if reads is None:
            reads = [r.strip() for r in self.reads.text().split(",") if r.strip()]
        if not name:
            self.status.setText("Enter a feature name")
            return False
        try:
            self.tree.add(name, reads)
        except (ValueError, KeyError) as exc:
            self.status.setText(f"Cannot add: {exc}")
            return False
        self.refresh()
        self.status.setText(f"Added {name}")
        return True

    def suppress(self):
        name = self.selected()
        if name is None:
            return None
        deps = self.tree.suppress(name)
        self.refresh()
        self.status.setText(
            f"Suppressed {name}"
            + (f"; also not rebuilt: {', '.join(deps)}" if deps else "")
        )
        return deps

    def unsuppress(self):
        name = self.selected()
        if name is not None:
            self.tree.unsuppress(name)
            self.refresh()
            self.status.setText(f"Unsuppressed {name}")

    def roll_back(self):
        name = self.selected()
        if name is not None:
            self.tree.rollback = name
            self.refresh()
            self.status.setText(f"Rolled back to {name}")

    def roll_forward(self):
        self.tree.rollback = None
        self.refresh()
        self.status.setText("Rolled forward to the last feature")

    def delete(self):
        name = self.selected()
        if name is None:
            return False
        try:
            self.tree.delete(name)
        except ValueError as exc:
            self.status.setText(f"Cannot delete: {exc}")
            return False
        if self.tree.rollback == name:
            self.tree.rollback = None
        self.refresh()
        self.status.setText(f"Deleted {name}")
        return True
