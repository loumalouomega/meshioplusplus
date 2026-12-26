"""The repeated parts of the engineering docks: a scrolling body, tables,
document pickers and commands that report their failure in the status line."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..accessibility import status_label
from ..session import call_text

_ERROR = ("cannot", "could not", "failed", "invalid")
_WARNING = ("warn", "missing", "blocked", "select ", "nothing", "no ", "needs")


def status_level(text: str) -> str:
    """``"error"``, ``"warning"`` or ``"ok"`` for a status line."""
    lower = text.lower()
    if lower.startswith(_ERROR) or " failed" in lower:
        return "error"
    if any(word in lower for word in _WARNING):
        return "warning"
    return "ok"


def cue_status(label) -> None:
    """Prefix every text ``label`` is given with the shape and word of its
    level, so colour is never the only cue (once per label)."""
    if getattr(label, "_cued", False):
        return
    plain = label.setText

    def cued(text):
        text = str(text)
        if text:
            shape, word = status_label(status_level(text))
            text = f"{shape} {word}: {text}"
        plain(text)

    label.setText = cued
    label._cued = True


class ToolDock(QDockWidget):
    """A dock with a column of controls and one status line."""

    def __init__(self, title: str, name: str, window):
        super().__init__(title, window)
        self.setObjectName(name)
        self.window = window
        body = QWidget()  # the window adds scroll bars to long panels
        self.setWidget(body)
        self.layout_ = QVBoxLayout(body)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        self.status.setAccessibleName(f"{title} status")

    @property
    def session(self):
        return self.window.session

    def finish(self) -> None:
        """Put the status line at the end of the column."""
        self.layout_.addWidget(self.status)
        self.layout_.addStretch(1)

    def run(self, method: str, *args, **kwargs) -> bool:
        """Run ``session.<method>(...)`` as a logged command; on failure say why
        in the status line and return ``False``."""
        before = len(self.session.log)
        self.window.run_command(call_text("session", method, *args, **kwargs))
        if len(self.session.log) == before:
            self.status.setText(f"{method.replace('_', ' ').capitalize()} failed")
            return False
        return True

    def attempt(self, what: str, func):
        """``func()``, or ``None`` with "Cannot <what>: ..." in the status."""
        try:
            return func()
        except Exception as exc:  # shown to the user, not swallowed
            self.status.setText(f"Cannot {what}: {exc}")
            return None

    def button(self, layout, text: str, slot, tip: str = "") -> QPushButton:
        button = QPushButton(text)
        button.clicked.connect(lambda _=False: slot())
        if tip:
            button.setToolTip(tip)
        layout.addWidget(button)
        return button

    def refresh(self) -> None:
        """Update shown state when the dock appears; docks override this."""

    def combo(self, name: str, items=()) -> QComboBox:
        box = QComboBox()
        box.setAccessibleName(name)
        box.addItems([str(i) for i in items])
        return box

    def number(self, name, value, low=0.0, high=1e12, decimals=6) -> QDoubleSpinBox:
        box = QDoubleSpinBox()
        box.setAccessibleName(name)
        box.setDecimals(decimals)
        box.setRange(low, high)
        box.setValue(value)
        return box

    def line(self, name: str, text: str = "", hint: str = "") -> QLineEdit:
        edit = QLineEdit(text)
        edit.setAccessibleName(name)
        edit.setPlaceholderText(hint)
        return edit

    def editor(self, name: str, hint: str = "", height: int = 90) -> QPlainTextEdit:
        edit = QPlainTextEdit()
        edit.setAccessibleName(name)
        edit.setPlaceholderText(hint)
        edit.setMaximumHeight(height)
        return edit

    def table(self, layout, name: str, headers, height: int = 140) -> QTableWidget:
        table = QTableWidget(0, len(headers))
        table.setHorizontalHeaderLabels([str(h) for h in headers])
        table.setAccessibleName(name)
        table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        table.setSelectionBehavior(QAbstractItemView.SelectRows)
        table.setSelectionMode(QAbstractItemView.SingleSelection)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        table.setMinimumHeight(height)
        layout.addWidget(table)
        return table

    def sync_documents(self, *boxes) -> None:
        """List the open documents in ``boxes``, keeping each choice."""
        names = list(self.session.documents)
        for k, box in enumerate(boxes):
            current = box.currentText()
            box.clear()
            box.addItems(names)
            if current in names:
                box.setCurrentText(current)
            elif len(names) > k:
                box.setCurrentIndex(k)

    def overlay(self, points=None, segments=None, color=(1.0, 0.3, 0.2)) -> None:
        """Draw (or with no points, clear) line segments over the model."""
        scene = getattr(self.window, "scene", None)
        if scene is not None:
            scene.show_overlay_lines(points, segments, color=color)
            self.window._render_canvas()


def fill_table(table: QTableWidget, rows) -> None:
    """Show ``rows`` of values; numbers are formatted to six digits."""
    table.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            text = f"{value:.6g}" if isinstance(value, float) else str(value)
            table.setItem(r, c, QTableWidgetItem(text))


__all__ = ["ToolDock", "fill_table"]
