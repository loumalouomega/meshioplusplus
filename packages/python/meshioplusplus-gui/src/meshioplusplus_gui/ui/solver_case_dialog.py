"""Write a solver case from the problem definition, after a preflight check.

The dialog only builds the command: *Export* gives
``session.export_case('<solver>', '<folder>')``, which the window runs on its
worker thread and logs like any other command. *Check* runs the same
preflight the export runs first, so blocking errors show before anything is
written.
"""

from __future__ import annotations

from typing import Optional

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..multi_solver_export import EXPORTERS
from ..session import Session, call_text

#: What each target writes, shown under the solver box.
SOLVER_NOTES = {
    "kratos": "Kratos Multiphysics: .mdpa, ProjectParameters.json and materials.",
    "calculix": "CalculiX: one .inp deck.",
    "abaqus": "Abaqus: one .inp deck (the CalculiX writer's dialect).",
    "openfoam": "OpenFOAM: constant/polyMesh, 0/ and system/.",
    "elmer": "Elmer FEM: mesh files and a .sif.",
    "su2": "SU2: .su2 mesh and .cfg.",
    "febio": "FEBio: one .feb.",
}


class SolverCaseDialog(QDialog):
    """Choose a solver and a folder, check the setup, then export."""

    def __init__(self, session: Session, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Export solver case")
        self.resize(720, 460)
        self.session = session
        self.command: Optional[str] = None
        self.issues: list = []

        layout = QVBoxLayout(self)
        form = QFormLayout()
        self.solver = QComboBox()
        self.solver.addItems(sorted(EXPORTERS))
        self.solver.setCurrentText("kratos")
        self.solver.currentTextChanged.connect(self._solver_changed)
        form.addRow("Solver", self.solver)
        self.note = QLabel()
        self.note.setWordWrap(True)
        form.addRow("", self.note)
        folder_row = QHBoxLayout()
        self.folder = QLineEdit()
        self.folder.setPlaceholderText("folder to write the case into")
        browse = QPushButton("Browse...")
        browse.clicked.connect(self._browse)
        folder_row.addWidget(self.folder, 1)
        folder_row.addWidget(browse)
        form.addRow("Folder", folder_row)
        layout.addLayout(form)

        check_row = QHBoxLayout()
        self.check_button = QPushButton("Check")
        self.check_button.setToolTip("Run the preflight checks the export runs first")
        self.check_button.clicked.connect(self.check)
        self.summary = QLabel("Not checked yet.")
        check_row.addWidget(self.check_button)
        check_row.addWidget(self.summary, 1)
        layout.addLayout(check_row)

        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Severity", "Check", "Message"])
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setAccessibleName("Preflight issues")
        layout.addWidget(self.table, 1)

        buttons = QDialogButtonBox(QDialogButtonBox.Cancel)
        self.export_button = buttons.addButton("Export", QDialogButtonBox.AcceptRole)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self._solver_changed(self.solver.currentText())

    def _solver_changed(self, solver: str) -> None:
        self.note.setText(SOLVER_NOTES.get(solver, ""))

    def _browse(self) -> None:
        path = QFileDialog.getExistingDirectory(self, "Folder for the solver case")
        if path:
            self.folder.setText(path)

    def check(self) -> list:
        """Run the preflight and list its findings; returns them."""
        try:
            self.issues = list(self.session.preflight())
        except RuntimeError as exc:  # no problem or no document
            self.issues = []
            self.summary.setText(str(exc))
            self.table.setRowCount(0)
            return self.issues
        errors = sum(1 for i in self.issues if i.severity == "error")
        warnings = len(self.issues) - errors
        self.summary.setText(
            "Ready to export: no findings."
            if not self.issues
            else f"{errors} error(s), {warnings} warning(s)"
            + (": errors block the export." if errors else ".")
        )
        self.table.setRowCount(len(self.issues))
        for row, issue in enumerate(self.issues):
            for col, text in enumerate((issue.severity, issue.code, issue.message)):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                self.table.setItem(row, col, item)
        self.table.resizeColumnToContents(0)
        self.table.resizeColumnToContents(1)
        return self.issues

    def build_command(self) -> str:
        folder = self.folder.text().strip()
        if not folder:
            raise ValueError("choose a folder for the case")
        return call_text("session", "export_case", self.solver.currentText(), folder)

    def accept(self) -> None:
        try:
            self.command = self.build_command()
        except ValueError as exc:
            QMessageBox.warning(self, self.windowTitle(), str(exc))
            return
        super().accept()


def export_report_text(report) -> str:
    """A short account of an :class:`~.solver_export.ExportReport`."""
    lines = [
        f"{report.adapter}: {len(report.files_written)} file(s) in {report.output_dir}"
    ]
    lines += [f"  {name}" for name in report.files_written[:12]]
    if len(report.files_written) > 12:
        lines.append(f"  ... and {len(report.files_written) - 12} more")
    if report.diff_against_previous:
        lines.append(
            f"Changed since the previous export: {', '.join(sorted(report.diff_against_previous))}"
        )
    if report.loss_report:
        lines.append("Not carried over:")
        lines += [f"  {item}" for item in report.loss_report]
    warnings = [i for i in report.issues if i.severity != "error"]
    if warnings:
        lines.append(f"{len(warnings)} preflight warning(s).")
    return "\n".join(lines)
