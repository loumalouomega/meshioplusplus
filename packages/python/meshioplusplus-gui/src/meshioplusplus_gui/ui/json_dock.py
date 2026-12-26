"""A dock that runs session helpers from editable, pre-filled arguments."""

from __future__ import annotations

import json

import numpy as np
from PySide6.QtWidgets import QPlainTextEdit

from .dock_kit import ToolDock


def _plain(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    return value


class JsonDock(ToolDock):
    """``OPERATIONS`` maps a title to ``(session method, example arguments)``."""

    TITLE = ""
    NAME = ""
    OPERATIONS: dict = {}

    def __init__(self, window):
        super().__init__(self.TITLE, self.NAME, window)
        self.operation = self.combo("Operation", tuple(self.OPERATIONS))
        self.layout_.addWidget(self.operation)
        self.arguments = self.editor("Arguments", "JSON keyword arguments", 160)
        self.layout_.addWidget(self.arguments)
        self.run_button = self.button(self.layout_, "Run", self.run_selected)
        self.output = QPlainTextEdit()
        self.output.setReadOnly(True)
        self.output.setAccessibleName("Result")
        self.layout_.addWidget(self.output)
        self.operation.currentTextChanged.connect(self.fill)
        self.fill(self.operation.currentText())
        self.finish()

    def fill(self, title):
        self.arguments.setPlainText(json.dumps(self.OPERATIONS[title][1], indent=1))

    def run_selected(self):
        method = self.OPERATIONS[self.operation.currentText()][0]
        kwargs = self.attempt(
            "read the arguments", lambda: json.loads(self.arguments.toPlainText())
        )
        if kwargs is None:
            return None
        result = self.attempt(
            self.operation.currentText().lower(),
            lambda: getattr(self.session, method)(**kwargs),
        )
        if result is not None:
            self.session.record(f"session.{method}(**{kwargs!r})")
            self.output.setPlainText(json.dumps(_plain(result), indent=1, default=str))
            self.status.setText("Done")
        return result
