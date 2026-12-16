"""Edit command shortcuts, with conflicts reported before they are applied."""

from __future__ import annotations

from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)


class ShortcutEditor(QDialog):
    """Rows are command identifiers, so labels may change without breaking
    a saved shortcut. Only the global context is edited here; text entry and
    sketch capture keep their own keys."""

    def __init__(self, window, saved=None):
        super().__init__(window)
        self.setWindowTitle("Keyboard shortcuts")
        self.window = window
        self.saved = dict(saved or {})
        layout = QVBoxLayout(self)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Command", "Label", "Shortcut"))
        self.table.setAccessibleName("Command shortcuts")
        layout.addWidget(self.table)
        self.notice = QLabel()
        self.notice.setWordWrap(True)
        layout.addWidget(self.notice)
        buttons = QDialogButtonBox(
            QDialogButtonBox.Apply
            | QDialogButtonBox.RestoreDefaults
            | QDialogButtonBox.Close
        )
        buttons.button(QDialogButtonBox.Apply).clicked.connect(self.apply)
        buttons.button(QDialogButtonBox.RestoreDefaults).clicked.connect(self.restore)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.defaults = {}
        commands = window.commands
        for key in sorted(commands):
            act = commands[key]
            self.defaults[key] = act.shortcut().toString()
            if key in self.saved:
                act.setShortcut(QKeySequence(self.saved[key]))
            row = self.table.rowCount()
            self.table.insertRow(row)
            for col, text in enumerate(
                (key, act.text().replace("&", ""), act.shortcut().toString())
            ):
                item = QTableWidgetItem(text)
                if col < 2:
                    item.setFlags(item.flags() & ~item.flags().ItemIsEditable)
                self.table.setItem(row, col, item)

    def entries(self):
        """``{command: text}`` of the current table."""
        return {
            self.table.item(r, 0).text(): self.table.item(r, 2).text().strip()
            for r in range(self.table.rowCount())
        }

    def conflicts(self, entries=None):
        """``(key, (context, a), (context, b))`` for every pair of commands
        sharing a key; all rows are in the global context."""
        entries = self.entries() if entries is None else entries
        by_key = {}
        for cmd, text in sorted(entries.items()):
            key = QKeySequence(text).toString()
            if key:
                by_key.setdefault(key, []).append(cmd)
        out = []
        for key, cmds in sorted(by_key.items()):
            for i, a in enumerate(cmds):
                for b in cmds[i + 1 :]:
                    out.append((key, ("global", a), ("global", b)))
        return out

    def invalid(self, entries=None):
        entries = self.entries() if entries is None else entries
        return sorted(
            c for c, t in entries.items() if t and not QKeySequence(t).toString()
        )

    def apply(self) -> bool:
        entries = self.entries()
        bad = self.invalid(entries)
        if bad:
            self.notice.setText("Not a valid shortcut for: " + ", ".join(bad))
            return False
        clash = self.conflicts(entries)
        if clash:
            self.notice.setText(
                "; ".join(f"{k} is used by {a[1]} and {b[1]}" for k, a, b in clash)
            )
            return False
        for cmd, text in entries.items():
            self.window.commands[cmd].setShortcut(QKeySequence(text))
        self.saved = {c: t for c, t in entries.items() if t != self.defaults[c]}
        self.notice.setText(f"{len(self.saved)} shortcut(s) changed")
        return True

    def restore(self) -> None:
        for r in range(self.table.rowCount()):
            self.table.item(r, 2).setText(self.defaults[self.table.item(r, 0).text()])
        self.apply()
