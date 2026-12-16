"""Form-driven calculators for design, setup and review decisions."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .. import workflow_tools


class WorkflowDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Workflow tools", window)
        self.setObjectName("workflowDock")
        self.window = window
        self.tabs = QTabWidget()
        self.setWidget(self.tabs)
        self.fields, self.outputs = {}, {}
        for key, title, params, _ in workflow_tools.CALCULATORS:
            self._build(key, title, params)

    def _build(self, key, title, params):
        page = QWidget()
        self.tabs.addTab(page, title)
        layout = QVBoxLayout(page)
        form = QFormLayout()
        layout.addLayout(form)
        widgets = {}
        for name, label, kind, default in params:
            if kind == "float":
                w = QDoubleSpinBox()
                w.setDecimals(9)
                w.setRange(-1e30, 1e30)
                w.setValue(default)
            elif kind == "int":
                w = QSpinBox()
                w.setRange(-(10**9), 10**9)
                w.setValue(default)
            else:
                w = QPlainTextEdit(str(default))
                w.setMaximumHeight(70)
            w.setAccessibleName(label)
            form.addRow(label, w)
            widgets[name] = (w, kind)
        button = QPushButton("Calculate")
        button.clicked.connect(lambda: self.calculate(key))
        layout.addWidget(button)
        out = QLabel()
        out.setWordWrap(True)
        out.setTextFormat(Qt.PlainText)
        out.setTextInteractionFlags(
            Qt.TextSelectableByKeyboard | Qt.TextSelectableByMouse
        )
        out.setAccessibleName(f"{title} result")
        layout.addWidget(out)
        layout.addStretch()
        self.fields[key], self.outputs[key] = widgets, out

    def values(self, key):
        return {
            n: (w.toPlainText() if kind == "text" else w.value())
            for n, (w, kind) in self.fields[key].items()
        }

    def calculate(self, key):
        try:
            text = workflow_tools.run(key, **self.values(key))
        except (ValueError, KeyError, ZeroDivisionError, IndexError) as exc:
            text = f"Cannot calculate: {exc}"
        self.outputs[key].setText(text)
        return text
