"""Promote logged commands into a workflow and replay it on other files."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDockWidget,
    QFileDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import workflow as wf


class WorkflowBuilderDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Workflow builder", window)
        self.setObjectName("workflowBuilderDock")
        self.window = window
        self.flow = None
        self.cache = wf.StepCache()
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("Select logged commands to promote"))
        self.log_list = QListWidget()
        self.log_list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.log_list.setAccessibleName("Logged commands")
        layout.addWidget(self.log_list)
        self.per_part = QLineEdit()
        self.per_part.setAccessibleName("Per-part steps")
        self.per_part.setPlaceholderText("steps to repeat for every part, e.g. 2, 3")
        layout.addWidget(self.per_part)
        self.input_type = QComboBox()
        self.input_type.addItems(("any", *wf.INPUT_TYPES))
        self.input_type.setAccessibleName("Input type")
        layout.addWidget(self.input_type)
        self.output_type = QComboBox()
        self.output_type.addItems(("any", *wf.INPUT_TYPES))
        self.output_type.setAccessibleName("Output type")
        layout.addWidget(self.output_type)
        self.result_edit = QLineEdit()
        self.result_edit.setAccessibleName("Step result types")
        self.result_edit.setPlaceholderText("step=kind, e.g. 2=volume")
        layout.addWidget(self.result_edit)
        self.bind_edit = QLineEdit()
        self.bind_edit.setAccessibleName("Bind picks to saved sets")
        self.bind_edit.setPlaceholderText("step=saved set, e.g. 3=Flange")
        layout.addWidget(self.bind_edit)
        self.promote_button = QPushButton("Promote selected")
        self.promote_button.clicked.connect(self.promote)
        layout.addWidget(self.promote_button)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.PlainText)
        layout.addWidget(self.summary)
        layout.addWidget(QLabel("Input files, one per line"))
        self.inputs = QPlainTextEdit()
        self.inputs.setMaximumHeight(70)
        self.inputs.setAccessibleName("Input files")
        layout.addWidget(self.inputs)
        self.run_button = QPushButton("Run on inputs")
        self.run_button.clicked.connect(self.run)
        layout.addWidget(self.run_button)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(
            ("Input", "Status", "Ran / cached", "Error")
        )
        self.table.setAccessibleName("Workflow results")
        layout.addWidget(self.table)
        self.export_button = QPushButton("Export recipe…")
        self.export_button.clicked.connect(self.export_recipe)
        layout.addWidget(self.export_button)

    def refresh(self, *_):
        self.log_list.clear()
        self.log_list.addItems(
            [line.splitlines()[0] for line in self.window.session.log]
        )

    def promote(self):
        rows = sorted(i.row() for i in self.log_list.selectedIndexes())
        if not rows:
            self.summary.setText("Select at least one command")
            return None
        s = self.window.session
        self.flow = wf.Workflow.from_log(s.log, rows, list(s.documents))
        try:
            repeated = {int(w) for w in self.per_part.text().replace(",", " ").split()}
            for n in repeated:
                if not 1 <= n <= len(self.flow.steps):
                    raise ValueError(f"step {n} does not exist")
        except ValueError as exc:
            self.flow = None
            self.summary.setText(f"Cannot promote: {exc}")
            return None
        for n in repeated:
            step = self.flow.steps[n - 1]
            step.each = True
            step.template = step.template.replace("{doc1}", "{part}")
        try:
            for word in self.bind_edit.text().replace(",", " ").split():
                step, _, name = word.partition("=")
                if name not in s.selection_sets:
                    raise ValueError(f"there is no saved selection {name!r}")
                self.flow.bind_selection(int(step) - 1, s.selection_sets[name].ids)
        except ValueError as exc:
            self.flow = None
            self.summary.setText(f"Cannot bind: {exc}")
            return None
        try:
            for word in self.result_edit.text().replace(",", " ").split():
                step, _, kind_name = word.partition("=")
                if kind_name not in wf.INPUT_TYPES:
                    raise ValueError(f"kind must be one of {', '.join(wf.INPUT_TYPES)}")
                n = int(step)
                if not 1 <= n <= len(self.flow.steps):
                    raise ValueError(f"step {n} does not exist")
                self.flow.steps[n - 1].result_type = kind_name
        except ValueError as exc:
            self.flow = None
            self.summary.setText(f"Cannot set result types: {exc}")
            return None
        kind = self.input_type.currentText()
        self.flow.input_type = "" if kind == "any" else kind
        out_kind = self.output_type.currentText()
        self.flow.output_type = "" if out_kind == "any" else out_kind
        notes = self.flow.validate()
        order = self.flow.dry_run(parts=list(s.documents))["order"]
        self.summary.setText(
            f"{len(rows)} step(s), {len(order)} command(s) in the resolved order."
            + ("".join(f"\n{n}" for n in notes) if notes else " Ready.")
        )
        self.order = order
        return self.flow

    def paths(self):
        return [p.strip() for p in self.inputs.toPlainText().splitlines() if p.strip()]

    def run(self):
        if self.flow is None:
            self.summary.setText("Promote commands first")
            return {}
        import meshioplusplus as mio

        from ..session import Session

        def load(session, path):
            session.add(mio.read(path), "input")
            return "input"

        report = wf.run(self.flow, self.paths(), Session, load, cache=self.cache)
        self.table.setRowCount(len(report))
        for r, (path, info) in enumerate(report.items()):
            for c, text in enumerate(
                (
                    path,
                    info["status"],
                    f"{info['ran']} / {info['cached']}",
                    info["error"] or "",
                )
            ):
                self.table.setItem(r, c, QTableWidgetItem(text))
        return report

    def export_recipe(self, path=None):
        if self.flow is None:
            self.summary.setText("Promote commands first")
            return None
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self, "Export recipe", "recipe.py", "Python (*.py)"
            )
        if not path:
            return None
        text, desktop = wf.recipe(self.flow, self.paths())
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        if desktop:
            self.summary.setText(f"Steps {desktop} still need the desktop")
        return path
