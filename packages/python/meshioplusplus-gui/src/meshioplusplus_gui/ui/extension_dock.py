"""Extension manager: enable with a conflict preview, safe mode, absent plugins."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import extension_check
from ..automation import ExtensionRegistry
from .tool_panels import section


class ExtensionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Extensions", window)
        self.setObjectName("extensionDock")
        self.window = window
        if not hasattr(window, "extensions"):
            window.extensions = ExtensionRegistry()
        self.registry = window.extensions
        session = getattr(window, "session", None)
        if session is not None:
            session.plugin_settings.update(self.registry.stored_settings)
            self.registry.stored_settings = session.plugin_settings
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.safe = QCheckBox("Safe mode: run no extension")
        self.safe.setChecked(self.registry.safe_mode)
        self.safe.toggled.connect(self._set_safe)
        layout.addWidget(self.safe)
        self.reopen_button = QPushButton("Reopen saved project without extensions")
        self.reopen_button.clicked.connect(self.reopen_safe)
        layout.addWidget(self.reopen_button)
        self.table = QTableWidget(0, 10)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setHorizontalHeaderLabels(
            (
                "Extension",
                "Version",
                "State",
                "Shortcuts",
                "Commands",
                "Compatible API",
                "Dependencies",
                "Location",
                "Startup (ms)",
                "Docks",
            )
        )
        self.table.setAccessibleName("Extensions")
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        layout.addWidget(self.table)
        self.preview = QLabel()
        self.preview.setAccessibleName("Workspace preview")
        self.preview.setTextFormat(Qt.PlainText)
        self.preview.setWordWrap(True)
        layout.addWidget(self.preview)
        self.table.itemSelectionChanged.connect(self.preview_enable)
        self.enable_button = QPushButton("Enable")
        self.enable_button.clicked.connect(lambda: self.set_enabled(True))
        self.disable_button = QPushButton("Disable")
        self.disable_button.clicked.connect(lambda: self.set_enabled(False))
        layout.addWidget(self.enable_button)
        layout.addWidget(self.disable_button)
        self.example_name = QLineEdit("example_extension")
        self.example_name.setAccessibleName("Example extension name")
        layout.addWidget(self.example_name)
        self.example_button = QPushButton("Write an example extension to a folder")
        self.example_button.clicked.connect(self.write_example)
        layout.addWidget(self.example_button)
        options0 = section(layout, "Developer checks")
        self.dock_check_button = QPushButton("Open and close every dock three times")
        self.dock_check_button.clicked.connect(self.check_docks)
        options0.addWidget(self.dock_check_button)
        self.kit_button = QPushButton(
            "Run the compatibility kit on the selected extension"
        )
        self.kit_button.clicked.connect(self.run_kit)
        options0.addWidget(self.kit_button)
        self.cancel_button = QPushButton(
            "Check that cancelling a background load holds"
        )
        self.cancel_button.clicked.connect(self.check_cancellation)
        options0.addWidget(self.cancel_button)
        self.migration_button = QPushButton(
            "Check the stored settings survive a migration"
        )
        self.migration_button.clicked.connect(self.check_migration)
        options0.addWidget(self.migration_button)
        self.events_button = QPushButton("Check the session events reach a listener")
        self.events_button.clicked.connect(self.check_events)
        options0.addWidget(self.events_button)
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
            cmds = ", ".join(sorted(e.commands))
            timing = (
                "factory + registration"
                if n in self.registry.built
                else "registration only"
            )
            elapsed = self.registry.startup_ms.get(n)
            duration = f"{elapsed:.4f} ({timing})" if elapsed is not None else "Unknown"
            for c, t in enumerate(
                (
                    n,
                    e.version,
                    state,
                    keys,
                    cmds,
                    str(e.api_version),
                    ", ".join(e.dependencies) or "None declared",
                    str(e.location or "Not supplied"),
                    duration,
                    ", ".join(sorted(e.docks)),
                )
            ):
                item = QTableWidgetItem(t)
                item.setToolTip(t)
                self.table.setItem(r, c, item)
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
        self.preview_enable()
        return names

    def showEvent(self, event):
        super().showEvent(event)
        self.refresh()

    def preview_enable(self):
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            self.preview.clear()
            return []
        name = self.table.item(rows[0].row(), 0).text()
        if name not in self.registry.extensions:
            self.preview.clear()
            return []
        lines = extension_check.workspace_preview(self.registry, name)
        for key, claims in extension_check.preview_enable(self._table(), name):
            lines.append(
                f"{key} shared by "
                + ", ".join(f"{owner} ({action})" for owner, action in claims)
            )
        self.preview.setText("\n".join(lines) or "No declared workspace changes")
        return lines

    def reopen_safe(self):
        """Open a separate copy of the last save without running optional extensions."""
        from ..session import Session
        from .main_window import MainWindow

        path = getattr(getattr(self.window, "session", None), "project_path", None)
        if not path:
            self.status.setText("Save or open a project first")
            return None
        session = Session()
        try:
            session.open_project(path)
        except (ValueError, RuntimeError, KeyError, OSError) as exc:
            self.status.setText(f"Cannot reopen project: {exc}")
            return None
        window = MainWindow(session=session, persist_workspace=False, safe_mode=True)
        window.setWindowTitle(f"{window.windowTitle()} · Safe mode")
        window.setParent(self.window, Qt.Window)
        window.setAttribute(Qt.WA_DeleteOnClose)
        window.show()
        self.status.setText(
            "Opened the last save in safe mode. Unsaved changes remain here."
        )
        return window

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

    def write_example(self, folder=None):
        """Write the example extension and its test into ``folder`` (asked
        for when omitted); returns the written paths."""
        if not isinstance(folder, (str, Path)):
            from PySide6.QtWidgets import QFileDialog

            folder = QFileDialog.getExistingDirectory(self, "Folder for the example")
            if not folder:
                return []
        try:
            files = extension_check.generate_example(self.example_name.text())
        except ValueError as exc:
            self.status.setText(str(exc))
            return []
        out = []
        for fname, text in files.items():
            path = Path(folder) / fname
            path.write_text(text)
            out.append(str(path))
        self.status.setText("Wrote " + ", ".join(out))
        return out

    def check_docks(self):
        """Open and close the window's docks repeatedly (the window must be
        shown) and report any that fails; extension-contributed docks are
        named with their owner."""
        docks = getattr(self.window, "_dock_widgets", lambda: {})()
        docks = {k: v for k, v in docks.items() if v is not self}
        rows = extension_check.dock_cycle_check(docks)
        owners = extension_check.dock_owners(self.registry)
        bad = [
            f"{name} ({', '.join(owners.get(name, [])) or 'built in'}): {why}"
            for name, ok, why in rows
            if not ok
        ]
        self.status.setText(
            f"{len(rows)} dock(s) checked; "
            + ("failed: " + "; ".join(bad) if bad else "all open and close cleanly")
        )
        return rows

    def run_kit(self):
        """Run the compatibility kit on a fresh copy of the selected
        extension's descriptor (nothing it contributes is executed)."""
        import copy

        name = self.selected()
        if name is None:
            return None
        ext = self.registry.extensions[name]
        rows = extension_check.compatibility_kit(lambda: copy.copy(ext))
        bad = [f"{n}: {d}" for n, ok, d in rows if not ok]
        self.status.setText(
            f"{name}: {len(rows) - len(bad)} of {len(rows)} check(s) passed"
            + ("; failed: " + "; ".join(bad) if bad else "")
        )
        return rows

    def check_cancellation(self):
        ok, detail = extension_check.cancellation_check()
        self.status.setText(("Passed: " if ok else "Failed: ") + detail)
        return ok

    def check_migration(self):
        """Run the settings stored for the selected extension (or a sample
        when none is selected) through a manifest migration."""
        rows = self.table.selectionModel().selectedRows()
        name = self.table.item(rows[0].row(), 0).text() if rows else None
        settings = self.registry.stored_settings.get(name) if name else None
        ok, detail = extension_check.migration_check(settings or None)
        self.status.setText(("Passed: " if ok else "Failed: ") + detail)
        return ok

    def check_events(self):
        """Confirm the session reports added, changed and removed, in order,
        to a listener (the check every extension listener is held to)."""
        ok, detail = extension_check.events_check(lambda event, name: None)
        self.status.setText(("Passed: " if ok else "Failed: ") + detail)
        return ok
