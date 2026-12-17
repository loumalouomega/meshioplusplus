"""Inspect a keyword-style solver deck: blocks, references and round trip."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QFileDialog,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import deck_inspect

REFERENCES = {"SOLID SECTION": "MATERIAL", "SHELL SECTION": "MATERIAL"}


class DeckDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Solver deck", window)
        self.setObjectName("deckDock")
        self.window = window
        self.text = ""
        self.blocks = []
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.open_button = QPushButton("Open deck…")
        self.open_button.clicked.connect(lambda: self.open())
        layout.addWidget(self.open_button)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(("Keyword", "Parameters", "Lines"))
        self.tree.setAccessibleName("Deck blocks")
        self.tree.itemSelectionChanged.connect(self._show_block)
        layout.addWidget(self.tree)
        self.detail = QPlainTextEdit()
        self.detail.setReadOnly(True)
        self.detail.setAccessibleName("Block data")
        self.detail.setMaximumHeight(110)
        layout.addWidget(self.detail)
        self.issues = QLabel()
        self.issues.setWordWrap(True)
        self.issues.setTextFormat(Qt.PlainText)
        layout.addWidget(self.issues)
        self.save_button = QPushButton("Save normalised copy…")
        self.save_button.clicked.connect(lambda: self.save_normalised())
        layout.addWidget(self.save_button)

    def open(self, path=None):
        if path is None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open deck", "", "Decks (*.inp *.dat *.txt);;All (*)"
            )
        if not path:
            return None
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                self.load(fh.read())
        except OSError as exc:
            self.issues.setText(f"Cannot read the deck: {exc}")
            return None
        return path

    def load(self, text):
        self.text = text
        self.blocks = deck_inspect.parse(text)
        self.tree.clear()
        for b in self.blocks:
            params = ", ".join(
                f"{k}={v}" if v else k for k, v in sorted(b["params"].items())
            )
            item = QTreeWidgetItem((b["keyword"], params, f"{b['line']}"))
            item.setData(0, Qt.UserRole, b["line"])
            self.tree.addTopLevelItem(item)
        bad = deck_inspect.undefined_references(self.blocks, REFERENCES)
        lines = [f"{len(self.blocks)} block(s)"]
        lines += [f"line {n}: {kw} uses undefined {name}" for n, kw, name in bad]
        lines.append(
            "Round trip: exact"
            if deck_inspect.round_trips(text)
            else "Round trip: normalising changes the deck"
        )
        self.issues.setText("\n".join(lines))
        return bad

    def _show_block(self):
        items = self.tree.selectedItems()
        if not items:
            return
        line = items[0].data(0, Qt.UserRole)
        block = next(b for b in self.blocks if b["line"] == line)
        self.detail.setPlainText(
            "\n".join(", ".join(row) for row in block["data"]) or "(no data lines)"
        )

    def save_normalised(self, path=None):
        if not self.blocks:
            return None
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self, "Save normalised deck", "deck_normalised.inp", "Decks (*.inp)"
            )
        if not path:
            return None
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(deck_inspect.normalise(self.blocks))
        return path
