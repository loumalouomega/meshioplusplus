"""Field calculator and filterable entity table dock (19.1.6)."""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Optional

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..calculator import FormulaResult, attach_field, evaluate_formula, reduce_field
from ..inspection import EntityTable
from ..render import Scene
from ..session import Session


class CalculatorTableDock(QDockWidget):
    """Interactive typed field calculator and node/element inspection spreadsheet."""

    def __init__(
        self,
        session: Session,
        scene: Optional[Scene] = None,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Calculator & Table", parent)
        self.setObjectName("calculatorTableDock")
        self.session = session
        self.scene = scene
        self._on_render = on_render
        self.last_formula: Optional[FormulaResult] = None
        self.last_table: Optional[EntityTable] = None

        tabs = QTabWidget(self)
        tabs.addTab(self._build_calculator_tab(), "Calculator")
        tabs.addTab(self._build_table_tab(), "Entity Table")
        self.setWidget(tabs)

    # -- Calculator tab -------------------------------------------------------
    def _build_calculator_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.expr_edit = QLineEdit()
        self.expr_edit.setPlaceholderText("e.g. mag(U) or 2.0 * T + 10.0")
        self.name_edit = QLineEdit("derived")
        form.addRow("Expression:", self.expr_edit)
        form.addRow("Output field:", self.name_edit)
        layout.addLayout(form)

        row = QHBoxLayout()
        self.eval_btn = QPushButton("Evaluate & Attach")
        self.eval_btn.clicked.connect(self.evaluate_and_attach)
        row.addWidget(self.eval_btn)
        row.addStretch(1)
        layout.addLayout(row)

        self.calc_status = QLabel("Enter a field expression and click Evaluate.")
        self.calc_status.setWordWrap(True)
        layout.addWidget(self.calc_status)

        self.reduction_label = QLabel("")
        self.reduction_label.setWordWrap(True)
        layout.addWidget(self.reduction_label)
        layout.addStretch(1)
        return page

    def evaluate_and_attach(
        self,
        expression: Optional[str] = None,
        output_name: Optional[str] = None,
        *,
        units: Optional[dict[str, str]] = None,
    ) -> Optional[FormulaResult]:
        doc = self.session.document()
        if doc is None:
            self.calc_status.setText("No active document.")
            return None
        expr = (
            self.expr_edit.text().strip() if expression is None else expression.strip()
        )
        out = (
            self.name_edit.text().strip() or "derived"
            if output_name is None
            else output_name
        )
        if not expr:
            self.calc_status.setText("Expression is empty.")
            return None
        try:
            res = evaluate_formula(doc.mesh, expr, output_name=out, units=units)
        except Exception as exc:
            self.calc_status.setText(f"Error: {exc}")
            return None

        self.last_formula = res
        updated = attach_field(
            doc.mesh, res.name, res.values, association=res.association
        )
        self.session._replace(doc, updated)
        self.session.set_view(
            color_by=f"{res.association}:{res.name}", document=doc.name
        )

        try:
            stats = reduce_field(updated, res.name)
            self.reduction_label.setText(
                f"min={stats['min']:.4g}, max={stats['max']:.4g}, "
                f"mean={stats['mean']:.4g}"
            )
        except Exception:
            self.reduction_label.setText("")

        warn_txt = f" | warnings: {', '.join(res.warnings)}" if res.warnings else ""
        self.calc_status.setText(
            f"Attached {res.association}:{res.name} (unit={res.unit or '1'}){warn_txt}"
        )
        return res

    # -- Entity Table tab -----------------------------------------------------
    def _build_table_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)

        bar = QHBoxLayout()
        self.target_combo = QComboBox()
        self.target_combo.addItems(["node", "element"])
        self.target_combo.currentTextChanged.connect(lambda _: self.refresh_table())
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText("Filter text…")
        self.filter_edit.textChanged.connect(lambda _: self._render_rows())
        self.refresh_btn = QPushButton("Refresh")
        self.refresh_btn.clicked.connect(self.refresh_table)
        self.csv_btn = QPushButton("Export CSV…")
        self.csv_btn.clicked.connect(self._export_csv_dialog)
        bar.addWidget(self.target_combo)
        bar.addWidget(self.filter_edit, 1)
        bar.addWidget(self.refresh_btn)
        bar.addWidget(self.csv_btn)
        layout.addLayout(bar)

        self.table_summary = QLabel("Click Refresh to inspect entities.")
        layout.addWidget(self.table_summary)

        self.entity_table = QTableWidget(0, 0)
        self.entity_table.setSortingEnabled(True)
        self.entity_table.setSelectionBehavior(QTableWidget.SelectRows)
        self.entity_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeToContents
        )
        self.entity_table.cellClicked.connect(self._on_row_clicked)
        layout.addWidget(self.entity_table, 1)
        return page

    def refresh_table(self, target: Optional[str] = None) -> Optional[EntityTable]:
        doc = self.session.document()
        if doc is None:
            self.table_summary.setText("No active document.")
            self.entity_table.setRowCount(0)
            return None
        if target is not None:
            self.target_combo.blockSignals(True)
            self.target_combo.setCurrentText(target)
            self.target_combo.blockSignals(False)
        kind = self.target_combo.currentText()
        table = EntityTable.from_mesh(doc.mesh, target=kind)
        self.last_table = table
        self._render_rows()
        return table

    def _render_rows(self) -> None:
        if self.last_table is None:
            return
        needle = self.filter_edit.text().strip().lower()
        rows = self.last_table.rows
        if needle:
            rows = [
                r for r in rows if any(needle in str(v).lower() for v in r.values())
            ]
        shown = rows[:500]
        cols = list(shown[0].keys()) if shown else ["index", "id"]
        self.entity_table.setSortingEnabled(False)
        self.entity_table.setColumnCount(len(cols))
        self.entity_table.setHorizontalHeaderLabels(cols)
        self.entity_table.setRowCount(len(shown))
        for ri, row in enumerate(shown):
            for ci, col in enumerate(cols):
                val = row.get(col, "")
                text = f"{val:.4g}" if isinstance(val, float) else str(val)
                item = QTableWidgetItem(text)
                if ci == 0:
                    item.setData(Qt.UserRole, int(row.get("index", ri)))
                self.entity_table.setItem(ri, ci, item)
        self.entity_table.setSortingEnabled(True)
        self.table_summary.setText(
            f"Showing {len(shown)} of {len(rows)} {self.last_table.target}(s)"
        )

    def _on_row_clicked(self, row: int, _col: int) -> None:
        if self.last_table is None or self.last_table.target != "element":
            return
        item = self.entity_table.item(row, 0)
        if item is None:
            return
        idx = int(item.data(Qt.UserRole))
        if self.scene is not None:
            self.scene.highlight_cells([idx])
            if self._on_render is not None:
                self._on_render()

    def export_csv(self, path: str | Path) -> Optional[Path]:
        if self.last_table is None:
            self.refresh_table()
        if self.last_table is None:
            return None
        return self.last_table.export_csv(path)

    def _export_csv_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export entity table", "entities.csv", "CSV (*.csv)"
        )
        if path:
            self.export_csv(path)
