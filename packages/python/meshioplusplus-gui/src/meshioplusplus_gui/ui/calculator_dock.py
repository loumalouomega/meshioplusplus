"""Field calculator and filterable entity table dock (19.1.6)."""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Optional

import numpy as np
from PySide6.QtCore import QSignalBlocker, Qt, QTimer
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMenu,
    QMessageBox,
    QPushButton,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import results_display as rd
from ..calculator import FormulaResult, attach_field, evaluate_formula, reduce_field
from ..inspection import EntityRows, EntityTable
from ..layers import _region_cell_indices
from ..render import Scene
from ..session import Session, call_text
from .entity_table import EntityView
from .parameter_help import InfoButton, action_icon, parameter


class CalculatorTableDock(QDockWidget):
    """Interactive typed field calculator and node/element inspection spreadsheet."""

    def __init__(
        self,
        session: Session,
        scene: Optional[Scene] = None,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
        run=None,
    ):
        super().__init__("Calculator and data", parent)
        self.setObjectName("calculatorTableDock")
        self.session = session
        self._run = run or session.execute
        self._run_history = (
            (lambda code: run(code, background=True)) if run else session.execute
        )
        self.scene = scene
        self._on_render = on_render
        self._marked = False
        self.last_formula: Optional[FormulaResult] = None
        self.last_table: Optional[EntityTable] = None

        tabs = QTabWidget(self)
        tabs.addTab(self._build_calculator_tab(), "Calculator")
        tabs.addTab(self._build_table_tab(), "Entity Table")
        self.tabs = tabs
        self.setWidget(tabs)
        tabs.currentChanged.connect(self.sync)
        self.visibilityChanged.connect(self.sync)

    # -- Calculator tab -------------------------------------------------------
    def _build_calculator_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.expr_edit = QLineEdit()
        self.expr_edit.setPlaceholderText("e.g. mag(U) or 2.0 * T + 10.0")
        self.name_edit = QLineEdit("derived")
        parameter(
            form,
            "Expression:",
            self.expr_edit,
            "Enter a field expression such as mag(U) for the magnitude of the vector U.",
        )
        parameter(
            form,
            "Output field:",
            self.name_edit,
            "Give the calculated field a name to use in the viewer or in another expression.",
        )
        layout.addLayout(form)

        row = QHBoxLayout()
        self.eval_btn = QPushButton("Evaluate & Attach")
        action_icon(self.eval_btn, "analysis", primary=True)
        self.eval_btn.clicked.connect(lambda: self.evaluate_and_attach())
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
    def _build_table_tab(self):
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(6, 5, 6, 5)
        bar = QHBoxLayout()
        self.target_combo = QComboBox()
        self.target_combo.addItems(["node", "element"])
        self.target_combo.setAccessibleName("Entity type")
        self.target_combo.currentIndexChanged.connect(lambda: self.refresh_table())
        self.region = QComboBox()
        self.region.setMinimumContentsLength(10)
        self.region.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.region.setAccessibleName("Region or set")
        self.region.currentIndexChanged.connect(self._render_rows)
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText("Search all columns")
        self.filter_edit.setClearButtonEnabled(True)
        self.column = QComboBox()
        self.column.setMinimumContentsLength(14)
        self.column.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.column.setAccessibleName("Numeric column")
        self.column.currentIndexChanged.connect(self._column_changed)
        self.lower = QLineEdit()
        self.upper = QLineEdit()
        self._delay = QTimer(self)
        self._delay.setSingleShot(True)
        self._delay.timeout.connect(self._render_rows)
        self.filter_edit.textChanged.connect(lambda: self._delay.start(250))
        self.filter_edit.returnPressed.connect(self._render_rows)
        for edit, label in ((self.lower, "Min"), (self.upper, "Max")):
            edit.setPlaceholderText(label)
            edit.setAccessibleName(label + " value inclusive")
            edit.setMaximumWidth(105)
            edit.textChanged.connect(lambda: self._delay.start(250))
            edit.returnPressed.connect(self._render_rows)
        for widget in (
            self.target_combo,
            self.region,
            self.filter_edit,
            self.column,
            self.lower,
            self.upper,
        ):
            bar.addWidget(widget)
        bar.addWidget(
            InfoButton(
                self.column,
                "Numeric column",
                "Choose a field or component. Min and Max include the endpoints. Leave either blank for an open range. Colour by applies the column to the model.",
            )
        )
        reset = QPushButton("Reset")
        reset.clicked.connect(self._reset)
        self.refresh_btn = QPushButton("Refresh")
        action_icon(self.refresh_btn, "reset")
        self.refresh_btn.clicked.connect(lambda: self.refresh_table())
        self.colour_btn = QPushButton("Colour by")
        action_icon(self.colour_btn, "swatch", primary=True)
        self.colour_btn.clicked.connect(self._colour)
        for button in (reset, self.refresh_btn, self.colour_btn):
            bar.addWidget(button)
        layout.addLayout(bar)
        self.entity_table = EntityView(page)
        self.model = self.entity_table.model()
        self.entity_table.clicked.connect(
            lambda idx: self._on_row_clicked(idx.row(), idx.column())
        )
        self.entity_table.doubleClicked.connect(self._frame)
        layout.addWidget(self.entity_table, 1)
        bottom = QHBoxLayout()
        self.table_summary = QLabel()
        self.table_summary.setTextFormat(Qt.PlainText)
        self.table_summary.setWordWrap(True)
        self.table_summary.setObjectName("caption")
        bottom.addWidget(self.table_summary, 1)
        self.history_btn = QPushButton("History")
        action_icon(self.history_btn, "history")
        self.history_btn.setToolTip(
            "Select rows and a field column to compare their time histories"
        )
        self.history_btn.clicked.connect(lambda: self._history())
        bottom.addWidget(self.history_btn)
        self.region_history = QToolButton()
        self.region_history.setText("Group history")
        self.region_history.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        action_icon(self.region_history, "layers")
        self.region_history.setPopupMode(QToolButton.InstantPopup)
        menu = QMenu(self.region_history)
        for label, operations in (
            ("Minimum, mean and maximum", ("min", "mean", "max")),
            ("Minimum", ("min",)),
            ("Mean", ("mean",)),
            ("Maximum", ("max",)),
            ("Sum of column", ("sum",)),
        ):
            menu.addAction(
                label, lambda checked=False, ops=operations: self._history(ops)
            )
        self.region_history.setMenu(menu)
        bottom.addWidget(self.region_history)
        self.probe_btn = QPushButton("Probe line")
        action_icon(self.probe_btn, "probe")
        self.probe_btn.setToolTip(
            "Select two nodes and a field column to sample the line in table order. Vectors use magnitude."
        )
        self.probe_btn.clicked.connect(self._probe)
        bottom.addWidget(self.probe_btn)
        self.mark_btn = QPushButton("Highlight")
        action_icon(self.mark_btn, "selection")
        self.mark_btn.setToolTip("Highlight selected elements or all matches")
        self.mark_btn.clicked.connect(self._mark)
        bottom.addWidget(self.mark_btn)
        self.clear_btn = QPushButton("Clear mark")
        self.clear_btn.setEnabled(False)
        self.clear_btn.clicked.connect(self._clear_mark)
        bottom.addWidget(self.clear_btn)
        self.copy_btn = QPushButton("Copy rows")
        action_icon(self.copy_btn, "copy")
        self.copy_btn.clicked.connect(self.entity_table.copy_rows)
        self.set_btn = QPushButton("Create set…")
        self.set_btn.clicked.connect(self._save_set)
        self.set_btn.setToolTip(
            "Save the selected rows, or all matches if none are selected"
        )
        self.csv_btn = QPushButton("Export…")
        action_icon(self.csv_btn, "export")
        self.csv_btn.clicked.connect(self._export_csv_dialog)
        bottom.addSpacing(8)
        for button in (self.copy_btn, self.set_btn, self.csv_btn):
            bottom.addWidget(button)
        layout.addLayout(bottom)
        self.entity_table.selectionModel().selectionChanged.connect(self._summary)
        self.model.modelReset.connect(self._summary)
        self._summary()
        return page

    def show_entities(self):
        self.tabs.setCurrentIndex(1)
        self.show()
        self.raise_()
        self.sync()

    def sync(self):
        doc = self.session.document()
        if self.tabs.currentIndex() != 1 or self.isHidden():
            if self.model.rows is not None and (
                doc is None or self.model.rows.mesh is not doc.mesh
            ):
                self._delay.stop()
                self.last_table = None
                self.model.load(None)
            return
        if (
            doc is None
            or self.last_table is None
            or self.model.rows.mesh is not doc.mesh
            or self._document != doc.doc_id
        ):
            self.refresh_table()

    def refresh_table(self, target=None):
        self._clear_mark()
        doc = self.session.document()
        if doc is None:
            self.last_table = None
            self.model.load(None)
            return None
        if target is not None:
            with QSignalBlocker(self.target_combo):
                self.target_combo.setCurrentText(target)
        kind = self.target_combo.currentText()
        if (
            self.last_table is None
            or self._document != doc.doc_id
            or self.last_table.target != kind
        ):
            self._clear_inputs()
        self._document = doc.doc_id
        rows = EntityRows(doc.mesh, kind, doc.time, display_ids=True)
        self.last_table = EntityTable(kind, rows)
        self.model.load(rows)
        mesh = doc.mesh
        if kind == "element":
            names = set(mesh.cell_sets or {})
            names.update(
                r.name
                for r in getattr(mesh, "regions", [])
                if str(r.kind).lower().split(".")[-1] in ("cell", "side")
            )
        else:
            names = set(getattr(mesh, "point_sets", {}) or {})
        with QSignalBlocker(self.region):
            saved = self.region.currentData()
            self.region.clear()
            self.region.addItem("All sets", None)
            for name in sorted(names):
                self.region.addItem(name, "mesh:" + name)
            self.region.setCurrentIndex(max(0, self.region.findData(saved)))
            self.region.setEnabled(bool(names))
        self._regions = names
        self.refresh_sets(saved, render=False)
        with QSignalBlocker(self.column):
            saved = self.column.currentText()
            self.column.clear()
            self.column.addItems(
                [
                    key
                    for key, v in rows.columns.items()
                    if v is not None and v.dtype.kind in "iuf"
                ]
            )
            if saved and self.column.findText(saved) >= 0:
                self.column.setCurrentText(saved)
            else:
                self.column.setCurrentText("id")
                self.lower.clear()
                self.upper.clear()
        header = self.entity_table.horizontalHeader()
        header.setSortIndicator(
            self.model.keys.index(self.model.sort_key),
            Qt.DescendingOrder if self.model.descending else Qt.AscendingOrder,
        )
        self.entity_table.setColumnWidth(0, 75)
        self.entity_table.setColumnWidth(1, 85)
        if kind == "element":
            self.entity_table.setColumnWidth(3, 240)
        else:
            self.entity_table.setColumnWidth(3, 115)
        self._render_rows()
        return self.last_table

    def refresh_sets(self, saved=None, render=True):
        if self.last_table is None:
            return
        with QSignalBlocker(self.region):
            saved = saved or self.region.currentData()
            while self.region.count() > len(self._regions) + 1:
                self.region.removeItem(self.region.count() - 1)
            for name, selection in self.session.selection_sets.items():
                if (
                    selection.target == self.last_table.target
                    and selection.document == self.session.active
                ):
                    self.region.addItem("Set · " + name, "set:" + name)
            self.region.setEnabled(self.region.count() > 1)
            self.region.setCurrentIndex(max(0, self.region.findData(saved)))
        if render and saved and saved.startswith("set:"):
            self._render_rows()

    def _clear_inputs(self):
        for edit in (self.filter_edit, self.lower, self.upper):
            edit.clear()
        with QSignalBlocker(self.region), QSignalBlocker(self.column):
            self.region.setCurrentIndex(0)
            self.column.setCurrentText("id")

    def _reset(self):
        self._clear_inputs()
        self._render_rows()

    def _column_changed(self):
        if self.model.rows is None:
            return
        if self.lower.text() or self.upper.text():
            self._render_rows()
        else:
            self.colour_btn.setEnabled(
                self.column.currentText() in self.model.rows.fields
            )
            self._summary()

    def _render_rows(self):
        self._delay.stop()
        self._clear_mark()
        rows = self.model.rows
        if rows is None:
            return
        subset = None
        region = self.region.currentData()
        if region:
            source, name = region.split(":", 1)
            if source == "set":
                try:
                    subset = self.session.evaluate_selection(name)
                except (KeyError, ValueError, IndexError) as exc:
                    self.model._apply(np.array([], dtype=int))
                    self.table_summary.setText(str(exc))
                    return
            elif rows.target == "element":
                subset = _region_cell_indices(rows.mesh, name)
            else:
                subset = np.asarray(rows.mesh.point_sets[name], dtype=int)
        key = self.column.currentText()
        self.colour_btn.setEnabled(key in rows.fields)
        try:
            self.model.filter_rows(
                self.filter_edit.text().strip(),
                key,
                self.lower.text().strip(),
                self.upper.text().strip(),
                subset,
            )
        except ValueError:
            self.model._apply(np.array([], dtype=int))
            self.table_summary.setText("Enter numeric bounds with Min ≤ Max.")

    def _summary(self):
        rows = self.model.rows
        count = len(self.model.order)
        selected = len(self.entity_table.selectionModel().selectedRows())
        doc = self.session.document()
        self.history_btn.setVisible(doc is not None and doc.series is not None)
        self.history_btn.setText(f"History ({selected})" if selected > 1 else "History")
        self.history_btn.setEnabled(
            selected > 0
            and rows is not None
            and self.column.currentText() in rows.fields
        )
        self.region_history.setVisible(doc is not None and doc.series is not None)
        self.region_history.setEnabled(
            bool(
                count and rows is not None and self.column.currentText() in rows.fields
            )
        )
        scope = (
            f"{selected:,} selected rows"
            if selected
            else f"all {count:,} matching rows"
        )
        self.region_history.setToolTip(
            f"Track {scope} by ID across the series. Statistics use finite column values with equal weight."
        )
        self.probe_btn.setVisible(rows is not None and rows.target == "node")
        self.probe_btn.setEnabled(
            selected == 2
            and rows is not None
            and self.column.currentText() in rows.fields
        )
        self.copy_btn.setEnabled(selected > 0)
        self.csv_btn.setEnabled(count > 0)
        self.set_btn.setEnabled(count > 0)
        self.mark_btn.setVisible(rows is not None and rows.target == "element")
        self.mark_btn.setEnabled(count > 0 and self.scene is not None)
        if rows is None:
            self.table_summary.setText("No active document")
            self.colour_btn.setEnabled(False)
            return
        text = f"{count:,} / {len(rows):,} {rows.target}s    ·    {selected:,} selected"
        key = self.column.currentText()
        values = rows.columns.get(key)
        if (
            count
            and values is not None
            and key not in ("index", "id")
            and values.dtype.kind in "iuf"
        ):
            indices = (
                self.entity_table.selected_indices() if selected else self.model.order
            )
            data = values[indices]
            finite = data[np.isfinite(data)]
            if len(finite):
                text += f"    ·    Min {finite.min():.5g}    Mean {finite.mean():.5g}    Max {finite.max():.5g}"
        self.table_summary.setText(text)

    def _probe(self):
        rows = self.model.rows
        indices = self.entity_table.selected_indices()
        if len(indices) == 2 and rows.target == "node":
            field, _ = rows.fields[self.column.currentText()]
            self._run(
                call_text(
                    "session",
                    "probe_nodes",
                    *(int(rows.value(i, "id")) for i in indices),
                    field=field,
                )
            )

    def _history(self, statistics=()):
        rows = self.model.rows
        indices = self._chosen() if statistics else self.entity_table.selected_indices()
        if not len(indices):
            return
        if (
            not statistics
            and len(indices) > 32
            and QMessageBox.question(
                self,
                "Time histories",
                f"Plot {len(indices):,} curves? Large selections can slow down the chart.",
                QMessageBox.Yes | QMessageBox.No,
                QMessageBox.No,
            )
            != QMessageBox.Yes
        ):
            return
        ids = (
            None
            if statistics and len(indices) == len(rows)
            else rows.columns["id"][indices].tolist()
        )
        options = {}
        if statistics:
            label = self.region.currentText() if self.region.currentData() else ""
            if ids is None:
                label = label or "Whole mesh"
            elif not label:
                label = (
                    "Selection"
                    if self.entity_table.selectionModel().hasSelection()
                    else "Filtered"
                )
            options.update(
                statistics=statistics, group=f"{label} · {len(indices)} {rows.target}s"
            )
        field, component = rows.fields[self.column.currentText()]
        entity, prefix = (
            ("node", "point") if rows.target == "node" else ("cell", "cell")
        )
        single = not statistics and len(ids) == 1
        self._run_history(
            call_text(
                "session",
                "time_history" if single else "time_histories",
                entity,
                ids[0] if single else ids,
                f"{prefix}:{field}",
                component=component,
                **options,
            )
        )

    def _colour(self):
        rows = self.model.rows
        field, component = rows.fields[self.column.currentText()]
        prefix = "point" if rows.target == "node" else "cell"
        self._run(
            call_text(
                "session", "set_view", color_by=f"{prefix}:{field}", component=component
            )
        )

    def _chosen(self):
        if self._delay.isActive():
            self._render_rows()
        indices = self.entity_table.selected_indices()
        return indices if len(indices) else self.model.order

    def _clear_mark(self):
        if self._marked and self.scene is not None:
            self._marked = False
            self.clear_btn.setEnabled(False)
            self.scene.mark_found(None)
            self.scene.highlight_cells([])
            if self._on_render:
                self._on_render()

    def _mark(self):
        if self.scene is not None:
            self.scene.mark_found(None)
            self.scene.highlight_cells(self._chosen(), document=self.session.active)
            self._marked = True
            self.clear_btn.setEnabled(True)
            if self._on_render:
                self._on_render()

    def _save_set(self):
        name, ok = QInputDialog.getText(self, "Create selection set", "Name")
        name = name.strip()
        if not ok or not name:
            return
        if name in self.session.selection_sets:
            self.table_summary.setText("Choose a new selection name")
            return
        indices = self._chosen()
        if not len(indices):
            return
        self._run(
            call_text(
                "session",
                "define_selection",
                name,
                target=self.model.rows.target,
                ids=indices.tolist(),
            )
        )

    def _on_row_clicked(self, row, _col):
        if self.scene is None or self.last_table is None:
            return
        doc = self.session.document()
        if doc is None or doc.mesh is not self.model.rows.mesh:
            return
        self._marked = True
        self.clear_btn.setEnabled(True)
        index = int(self.model.order[row])
        if self.last_table.target == "element":
            self.scene.mark_found(None)
            self.scene.highlight_cells(
                self.entity_table.selected_indices().tolist() or [index],
                document=doc.name,
            )
        else:
            points = (
                rd.warped_points(doc.mesh, doc.view.warp_field, doc.view.warp_scale)
                if doc.view.warp_field
                else None
            )
            self.scene.highlight_cells([], document=doc.name)
            self.scene.mark_found(
                dict(
                    entity="node",
                    id=self.model.rows.value(index, "id"),
                    location=rd.entity_location(doc.mesh, "node", index, points),
                )
            )
        if self._on_render:
            self._on_render()

    def _frame(self, index):
        entity = "node" if self.last_table.target == "node" else "cell"
        entity_id = self.model.rows.value(self.model.order[index.row()], "id")
        self._run(call_text("session", "find", entity, entity_id))

    def reveal(self, hit):
        if (
            hit is None
            or not self.isVisible()
            or self.tabs.currentIndex() != 1
            or self.session.active != hit.document
        ):
            return
        index = hit.point if self.model.rows.target == "node" else hit.cell
        matches = np.flatnonzero(self.model.order == index)
        if len(matches):
            row = int(matches[0])
            self.entity_table.selectRow(row)
            self.entity_table.scrollTo(self.model.index(row, 0))
        else:
            self.entity_table.clearSelection()
            self.table_summary.setText("Picked entity is outside the current filter")

    def export_csv(self, path):
        if (
            self.last_table is None
            or self.session.document() is None
            or self.session.document().mesh is not self.model.rows.mesh
        ):
            self.refresh_table()
        if self.last_table is not None:
            if self._delay.isActive():
                self._render_rows()
            return self.model.export(path, self.model.order)
        return None

    def _export_csv_dialog(self):
        path, chosen = QFileDialog.getSaveFileName(
            self, "Export matching rows", "entities", "CSV (*.csv);;Excel (*.xlsx)"
        )
        if path:
            if not Path(path).suffix:
                path += ".xlsx" if "xlsx" in chosen else ".csv"
            try:
                self.export_csv(path)
            except ImportError:
                self.table_summary.setText(
                    "Install openpyxl for Excel export or choose CSV."
                )
            except (ValueError, OSError) as exc:
                self.table_summary.setText(str(exc))
