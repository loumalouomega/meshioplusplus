"""Diagnose a mesh and preview or apply the library's repairs."""

from __future__ import annotations

from typing import Callable, Optional

from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QScrollArea,
    QTableWidget,
    QVBoxLayout,
    QWidget,
)

import meshioplusplus as mio

from ..operations import op_spec
from ..repair_review import REPAIRS, comparison_rows, defect_rows, markers
from ..session import call_text
from .dock_kit import fill_table
from .op_dialog import ParamForm


class DiagnoseTab(QWidget):
    """``meshioplusplus.diagnose`` with a preview of each repair operation.

    ``run_command(code, then=...)`` runs an applied repair as a logged command;
    without it the session executes it directly.
    """

    def __init__(
        self,
        session,
        scene=None,
        on_render: Optional[Callable[[], None]] = None,
        run_command: Optional[Callable] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__(parent)
        self.session = session
        self.scene = scene
        self._on_render = on_render
        self._run_command = run_command
        self.report: Optional[dict] = None
        self._diagnosed = None
        self._pending: Optional[tuple] = None
        self.form: Optional[ParamForm] = None

        layout = QVBoxLayout(self)
        self.diag_btn = QPushButton("Diagnose")
        self.diag_btn.clicked.connect(lambda _=False: self.run_diagnostics())
        layout.addWidget(self.diag_btn)
        self.summary = QLabel("Run Diagnose to inspect the defects of the mesh.")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.table = self._table("Defects", ("Defect", "Count", "Fixed by"))
        self.table.cellClicked.connect(lambda row, _col: self.show_defect(row))
        layout.addWidget(self.table, 1)

        row = QHBoxLayout()
        row.addWidget(QLabel("Repair:"))
        self.operation = QComboBox()
        self.operation.setAccessibleName("Repair operation")
        self.operation.addItems(list(REPAIRS))
        self.operation.currentTextChanged.connect(self._show_form)
        row.addWidget(self.operation, 1)
        layout.addLayout(row)
        self.form_area = QScrollArea()
        self.form_area.setWidgetResizable(True)
        self.form_area.setMinimumHeight(120)
        layout.addWidget(self.form_area, 1)

        row = QHBoxLayout()
        self.preview_btn = QPushButton("Preview")
        self.preview_btn.clicked.connect(lambda _=False: self.preview_repair())
        self.apply_btn = QPushButton("Apply")
        self.apply_btn.setEnabled(False)
        self.apply_btn.clicked.connect(lambda _=False: self.apply_repair())
        row.addWidget(self.preview_btn)
        row.addWidget(self.apply_btn)
        layout.addLayout(row)
        self.compare = self._table("Before and after", ("Defect", "Before", "After"))
        layout.addWidget(self.compare, 1)
        self._show_form(self.operation.currentText())

    @staticmethod
    def _table(name, headers) -> QTableWidget:
        table = QTableWidget(0, len(headers))
        table.setHorizontalHeaderLabels(list(headers))
        table.setAccessibleName(name)
        table.setEditTriggers(QTableWidget.NoEditTriggers)
        table.setSelectionBehavior(QTableWidget.SelectRows)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        table.horizontalHeader().setStretchLastSection(True)
        table.setMinimumHeight(90)
        return table

    def _show_form(self, name: str) -> None:
        self.form = ParamForm(op_spec(name).params)
        self.form_area.setWidget(self.form)
        self._pending = None
        if hasattr(self, "apply_btn"):
            self.apply_btn.setEnabled(False)
        for widget in self.form.widgets.values():
            signal = getattr(widget, "textChanged", None) or getattr(
                widget, "toggled", None
            )
            if signal is not None:  # a changed option needs a new preview
                signal.connect(lambda *_: self.apply_btn.setEnabled(False))

    def run_diagnostics(self) -> Optional[dict]:
        doc = self.session.document()
        if doc is None:
            self.summary.setText("No active document.")
            return None
        try:
            report = mio.diagnose(doc.mesh)
        except Exception as exc:  # shown to the user, not swallowed
            self.summary.setText(f"Cannot diagnose: {exc}")
            return None
        self.report, self._diagnosed = report, doc.mesh
        rows = defect_rows(report)
        fill_table(self.table, rows)
        notes = [f"{s['what']} skipped: {s['reason']}" for s in report["skipped"]]
        notes += report["warnings"]
        self.summary.setText(
            "\n".join(
                [f"{doc.name}: {report['verdict']}, {len(rows)} kind(s) listed"] + notes
            )
        )
        return report

    def show_defect(self, row: int) -> None:
        """Mark the examples of the defect in ``row`` on the model."""
        item = self.table.item(row, 0)
        doc = self.session.document()
        if item is None or doc is None or self.scene is None:
            return
        if doc.mesh is not self._diagnosed:
            self.summary.setText("The mesh changed: run Diagnose again.")
            return
        cells, points, segments = markers(doc.mesh, self.report, item.text())
        self.scene.show_overlay_lines(points, segments, color=(1.0, 0.3, 0.2))
        if cells:
            self.scene.highlight_cells(cells)
        else:
            self.scene.clear_cell_highlight()
        if self._on_render is not None:
            self._on_render()

    def preview_repair(self) -> Optional[list]:
        """Run the chosen repair on a copy and show the defects before and after."""
        doc = self.session.document()
        if doc is None:
            self.summary.setText("No active document.")
            return None
        name = self.operation.currentText()
        self._pending = None
        self.apply_btn.setEnabled(False)
        try:
            values = op_spec(name).non_default(self.form.values())
            result = getattr(mio, name)(doc.mesh, return_report=True, **values)
            rows = comparison_rows(mio.diagnose(doc.mesh), mio.diagnose(result[0]))
        except Exception as exc:  # shown to the user, not swallowed
            self.summary.setText(f"Cannot preview {name}: {exc}")
            return None
        fill_table(self.compare, rows)
        self.summary.setText(
            f"{name}: {len(doc.mesh.points)} -> {len(result[0].points)} points, "
            f"{sum(len(b) for b in doc.mesh.cells)} -> "
            f"{sum(len(b) for b in result[0].cells)} cells"
        )
        self._pending = (name, values)
        self.apply_btn.setEnabled(True)
        return rows

    def apply_repair(self) -> bool:
        """Apply the previewed repair as a logged, undoable command."""
        if self._pending is None or self.session.document() is None:
            return False
        name, values = self._pending
        code = call_text("session", "apply", name, return_report=True, **values)
        self._pending = None
        self.apply_btn.setEnabled(False)
        before = len(self.session.log)
        if self._run_command is not None:
            self._run_command(code, then=self.run_diagnostics)
            return True
        try:
            self.session.execute(code)
        except Exception as exc:  # shown to the user, not swallowed
            self.summary.setText(f"Cannot apply {name}: {exc}")
            return False
        self.run_diagnostics()
        return len(self.session.log) > before
