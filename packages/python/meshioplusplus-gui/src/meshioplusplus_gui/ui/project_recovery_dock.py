"""Compare a project's autosave with its last complete save, then open one."""

from __future__ import annotations

from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)


def describe(cmp):
    """Plain-text account of a ``compare_recovery`` result."""
    if not cmp["has_autosave"]:
        return f"No autosave. Last complete save: {cmp['saved_at'] or 'unknown'}."
    lines = [
        f"Last complete save: {cmp['saved_at'] or 'unknown'}",
        f"Autosave: {cmp['autosave_at'] or 'unknown'}"
        + (" (newer)" if cmp["newer"] else " (not newer)"),
    ]
    for key, title in (
        ("added", "Only in the autosave"),
        ("removed", "Missing from the autosave"),
        ("changed", "Different in the autosave"),
        ("unchanged", "Identical"),
    ):
        if cmp[key]:
            lines.append(f"{title}: {', '.join(cmp[key])}")
    return "\n".join(lines)


class ProjectRecoveryDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Project recovery", window)
        self.setObjectName("projectRecoveryDock")
        self.window = window
        self.comparison = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.path = QLineEdit()
        self.path.setPlaceholderText("Project manifest (.mioproj.json)")
        self.path.setAccessibleName("Project manifest")
        layout.addWidget(self.path)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.compare_button = QPushButton("Compare the autosave")
        self.compare_button.clicked.connect(self.compare)
        row.addWidget(self.compare_button)
        self.open_saved = QPushButton("Open the last save")
        self.open_saved.clicked.connect(lambda: self.open(False))
        row.addWidget(self.open_saved)
        self.open_auto = QPushButton("Open the autosave")
        self.open_auto.clicked.connect(lambda: self.open(True))
        row.addWidget(self.open_auto)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.report.setAccessibleName("Recovery report")
        layout.addWidget(self.report)

    def compare(self):
        try:
            self.comparison = self.window.session.compare_recovery(self.path.text())
        except (OSError, ValueError, KeyError) as exc:
            self.comparison = None
            self.report.setPlainText(f"Cannot compare: {exc}")
            return None
        self.report.setPlainText(describe(self.comparison))
        return self.comparison

    def open(self, use_autosave):
        try:
            info = self.window.session.open_project(
                self.path.text(), use_autosave=use_autosave
            )
        except (OSError, ValueError, KeyError) as exc:
            self.report.setPlainText(f"Cannot open: {exc}")
            return None
        self.window._refresh_panel()
        missing = getattr(info, "missing", None)
        self.report.setPlainText(
            "Opened the "
            + ("autosave" if use_autosave else "last save")
            + (f"; missing files: {', '.join(map(str, missing))}" if missing else ".")
        )
        return info
