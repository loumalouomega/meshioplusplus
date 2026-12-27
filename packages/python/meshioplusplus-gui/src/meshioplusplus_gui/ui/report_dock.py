"""The report and warnings of the last operation."""

from __future__ import annotations

import json

from PySide6.QtWidgets import QApplication, QFileDialog, QHBoxLayout, QLabel

from ..report_rows import jsonable, report_rows, write_report
from .dock_kit import ToolDock, fill_table


class ReportDock(ToolDock):
    def __init__(self, window):
        super().__init__("Operation report", "operation_report_dock", window)
        self.report = None
        self.title = QLabel("No report yet")
        self.title.setWordWrap(True)
        self.layout_.addWidget(self.title)
        # A bounded, scrolling box: a wrapped label of many warnings would
        # squeeze the table and buttons below it.
        self.warnings_box = self.editor("Library warnings", height=110)
        self.warnings_box.setReadOnly(True)
        self.warnings_box.hide()
        self.layout_.addWidget(self.warnings_box)
        self.rows = self.table(
            self.layout_, "Report values", ("Field", "Value"), height=260
        )
        row = QHBoxLayout()
        self.copy_button = self.button(row, "Copy JSON", self.copy_json)
        self.button(row, "Save JSON...", self.save_dialog)
        self.layout_.addLayout(row)
        self.finish()

    def show_report(self, operation: str, report) -> None:
        self.report = report
        self.title.setText(f"Report of {operation or 'the last command'}")
        rows = report_rows(report)
        fill_table(self.rows, rows)
        self.status.setText(f"{len(rows)} values")

    def show_warnings(self, warnings) -> None:
        self.warnings_box.setPlainText(
            "\n".join(f"⚠ Warning: {text}" for text in warnings)
        )
        self.warnings_box.setVisible(bool(warnings))

    def copy_json(self) -> None:
        if self.report is None:
            self.status.setText("No report to copy")
            return
        QApplication.clipboard().setText(json.dumps(jsonable(self.report), indent=2))
        self.status.setText("Copied")

    def save(self, path) -> bool:
        if self.report is None:
            self.status.setText("No report to save")
            return False
        if self.attempt("save", lambda: write_report(path, self.report) or True):
            self.status.setText(f"Saved {path}")
            return True
        return False

    def save_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save report", "", "JSON (*.json)")
        if path:
            self.save(path)
