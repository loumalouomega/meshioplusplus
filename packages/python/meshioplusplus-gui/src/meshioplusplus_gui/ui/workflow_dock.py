"""Form-driven calculators for design, setup and review decisions."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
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
from .parameter_help import parameter


class WorkflowDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Workflow tools", window)
        self.setObjectName("workflowDock")
        self.window = window
        self.tabs = QTabWidget()
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.chooser = QComboBox()
        self.chooser.setAccessibleName("Choose a calculator")
        self.chooser.setEditable(True)
        self.chooser.setInsertPolicy(QComboBox.NoInsert)
        self.chooser.completer().setFilterMode(Qt.MatchContains)
        self.chooser.lineEdit().setPlaceholderText("Search calculators…")
        self.tabs.tabBar().hide()
        layout.addWidget(QLabel("Calculator"))
        layout.addWidget(self.chooser)
        layout.addWidget(self.tabs)
        self.fields, self.outputs = {}, {}
        for key, title, params, _ in workflow_tools.CALCULATORS:
            self.chooser.addItem(title)
            self._build(key, title, params)
        self.chooser.currentIndexChanged.connect(self.tabs.setCurrentIndex)
        self.tabs.currentChanged.connect(self.chooser.setCurrentIndex)
        self.chooser.lineEdit().editingFinished.connect(self._restore_title)

    def _restore_title(self):
        self.chooser.setEditText(self.tabs.tabText(self.tabs.currentIndex()))

    def _build(self, key, title, params):
        page = QWidget()
        self.tabs.addTab(page, title)
        layout = QVBoxLayout(page)
        form = QFormLayout()
        form.setFormAlignment(Qt.AlignTop)
        form.setRowWrapPolicy(QFormLayout.WrapLongRows)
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
            parameter(form, label, w)
            widgets[name] = (w, kind)
        button = QPushButton("Calculate")
        button.setProperty("primaryTool", True)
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
        layout.addStretch(1)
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
