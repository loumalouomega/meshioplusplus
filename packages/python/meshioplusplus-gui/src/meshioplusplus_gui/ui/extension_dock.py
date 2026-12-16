"""Extension manager: enable with a conflict preview, safe mode, absent plugins."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import extension_check
from ..automation import ExtensionRegistry


class ExtensionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Extensions", window)
        self.setObjectName("extensionDock")
        self.window = window
        if not hasattr(window, "extensions"):
            window.extensions = ExtensionRegistry()
        self.registry = window.extensions
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.safe = QCheckBox("Safe mode: run no extension")
        self.safe.toggled.connect(self._set_safe)
        layout.addWidget(self.safe)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(
            ("Extension", "Version", "State", "Shortcuts")
        )
        self.table.setAccessibleName("Extensions")
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        layout.addWidget(self.table)
        self.enable_button = QPushButton("Enable")
        self.enable_button.clicked.connect(lambda: self.set_enabled(True))
        self.disable_button = QPushButton("Disable")
        self.disable_button.clicked.connect(lambda: self.set_enabled(False))
        layout.addWidget(self.enable_button)
        layout.addWidget(self.disable_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.refresh()

    def _table(self):
        return {
            n: dict(
                enabled=e.enabled,
                shortcuts=dict(getattr(e, "shortcuts", {}) or {}),
            )
            for n, e in self.registry.extensions.items()
        }

    def _set_safe(self, on):
        self.registry.safe_mode = bool(on)
        self.refresh()

    def refresh(self):
        names = sorted(self.registry.extensions)
        self.table.setRowCount(len(names))
        active = {e.name for e in self.registry.active_extensions()}
        for r, n in enumerate(names):
            e = self.registry.extensions[n]
            state = (
                "running"
                if n in active
                else ("disabled" if not e.enabled else "held by safe mode")
            )
            keys = ", ".join(sorted(getattr(e, "shortcuts", {}) or {}))
            for c, t in enumerate((n, e.version, state, keys)):
                self.table.setItem(r, c, QTableWidgetItem(t))
        found = extension_check.conflicts(self._table())
        absent = sorted(set(self.registry.stored_settings) - set(names))
        parts = []
        if found:
            parts.append(
                "Shortcut conflicts: "
                + "; ".join(f"{k} ({', '.join(n for n, _ in v)})" for k, v in found)
            )
        if absent:
            parts.append("Settings kept for absent extension(s): " + ", ".join(absent))
        self.status.setText(". ".join(parts) or "No conflicts")
        return names

    def selected(self):
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            self.status.setText("Select an extension first")
            return None
        return self.table.item(rows[0].row(), 0).text()

    def set_enabled(self, enable):
        name = self.selected()
        if name is None:
            return None
        if enable:
            clash = extension_check.preview_enable(self._table(), name)
            self.registry.extensions[name].enabled = True
            self.refresh()
            if clash:
                self.status.setText(
                    f"Enabled {name}, which claims keys already used: "
                    + "; ".join(f"{k} ({', '.join(n for n, _ in v)})" for k, v in clash)
                )
            return clash
        self.registry.extensions[name].enabled = False
        self.refresh()
        return []
