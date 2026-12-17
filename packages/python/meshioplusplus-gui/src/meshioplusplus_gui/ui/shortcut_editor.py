"""Edit command shortcuts, with conflicts reported before they are applied."""

from __future__ import annotations

from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..workspace import CONTEXTS, shortcut_conflicts
from .appearance import themed_icon


class ShortcutEditor(QDialog):
    """Rows are command identifiers, so labels may change without breaking
    a saved shortcut. Each command has a focus context (global, viewport,
    text or sketch); two commands clash when they share a key in contexts that
    can overlap, so a viewport key and a text-entry key may match."""

    def __init__(self, window, saved=None, contexts=None):
        super().__init__(window)
        self.setWindowTitle("Keyboard shortcuts")
        self.setWindowIcon(themed_icon("keyboard", window.theme))
        self.window = window
        self.saved = dict(saved or {})
        self.contexts = {
            k: v for k, v in (contexts or {}).items() if v in CONTEXTS and v != "global"
        }
        layout = QVBoxLayout(self)
        self.resize(820, 520)
        self.search = QLineEdit()
        self.search.setAccessibleName("Filter shortcuts")
        self.search.setPlaceholderText("Find a command, shortcut or context…")
        self.search.setClearButtonEnabled(True)
        self.search.addAction(
            themed_icon("search", window.theme), QLineEdit.LeadingPosition
        )
        layout.addWidget(self.search)
        self.table = QTableWidget(0, 4)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self.table.setColumnWidth(0, 200)
        self.table.setColumnWidth(2, 155)
        self.table.setColumnWidth(3, 120)
        self.table.setHorizontalHeaderLabels(
            ("Command", "Label", "Shortcut", "Context")
        )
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
                (
                    key,
                    act.text().replace("&", ""),
                    act.shortcut().toString(),
                    self.contexts.get(key, "global"),
                )
            ):
                item = QTableWidgetItem(text)
                if col == 1:
                    item.setIcon(act.icon())
                if col < 2:
                    item.setFlags(item.flags() & ~item.flags().ItemIsEditable)
                self.table.setItem(row, col, item)

        self.search.textChanged.connect(self.filter_commands)

    def filter_commands(self, text):
        query = text.casefold().strip()
        for row in range(self.table.rowCount()):
            match = any(
                query in self.table.item(row, col).text().casefold() for col in range(4)
            )
            self.table.setRowHidden(row, not match)

    def entries(self):
        """``{command: text}`` of the current table."""
        return {
            self.table.item(r, 0).text(): self.table.item(r, 2).text().strip()
            for r in range(self.table.rowCount())
        }

    def row_contexts(self):
        """``{command: context}`` of the current table (unknown text counts
        as global)."""
        out = {}
        for r in range(self.table.rowCount()):
            ctx = self.table.item(r, 3).text().strip().lower()
            out[self.table.item(r, 0).text()] = ctx if ctx in CONTEXTS else "global"
        return out

    def conflicts(self, entries=None, contexts=None):
        """``(key, (context, a), (context, b))`` for every pair of commands
        sharing a key in contexts that can overlap."""
        entries = self.entries() if entries is None else entries
        contexts = self.row_contexts() if contexts is None else contexts
        bound = {}
        for cmd, text in sorted(entries.items()):
            key = QKeySequence(text).toString()
            if key:
                bound[(contexts.get(cmd, "global"), key)] = cmd
        # two commands on one (context, key) cannot both be kept in the dict
        dup = {}
        for cmd, text in sorted(entries.items()):
            key = QKeySequence(text).toString()
            if key:
                dup.setdefault((contexts.get(cmd, "global"), key), []).append(cmd)
        out = []
        for (ctx, key), cmds in sorted(dup.items()):
            for i, a in enumerate(cmds):
                for b in cmds[i + 1 :]:
                    out.append((key, (ctx, a), (ctx, b)))
        out += shortcut_conflicts(bound)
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
                "; ".join(
                    f"{k} is used by {a[1]} ({a[0]}) and {b[1]} ({b[0]})"
                    for k, a, b in clash
                )
            )
            return False
        for cmd, text in entries.items():
            self.window.commands[cmd].setShortcut(QKeySequence(text))
        self.saved = {c: t for c, t in entries.items() if t != self.defaults[c]}
        self.contexts = {c: x for c, x in self.row_contexts().items() if x != "global"}
        self.notice.setText(f"{len(self.saved)} shortcut(s) changed")
        return True

    def restore(self) -> None:
        for r in range(self.table.rowCount()):
            self.table.item(r, 2).setText(self.defaults[self.table.item(r, 0).text()])
        self.apply()
