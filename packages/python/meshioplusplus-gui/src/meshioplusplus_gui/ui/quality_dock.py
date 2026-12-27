"""Quality histogram, failure-cell table, and mesh diagnostics dock (19.1.2)."""

from __future__ import annotations

from typing import Callable, Optional

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..quality import BUILTIN_PROFILES, QualityReview, review_quality
from ..render import Scene
from ..session import Session
from .diagnose_tab import DiagnoseTab


class QualityDiagnosticsDock(QDockWidget):
    """Interactive quality histogram, failure table, and diagnostics/repair panel."""

    cells_selected = Signal(list)

    def __init__(
        self,
        session: Session,
        scene: Optional[Scene] = None,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
        run_command: Optional[Callable] = None,
    ):
        super().__init__("Quality & Diagnostics", parent)
        self.setObjectName("qualityDiagnosticsDock")
        self.session = session
        self.scene = scene
        self._on_render = on_render
        self.last_review: Optional[QualityReview] = None

        tabs = QTabWidget(self)
        tabs.addTab(self._build_quality_tab(), "Quality")
        self.diagnose_tab = DiagnoseTab(
            session, scene, on_render, run_command=run_command
        )
        self.apply_repair_btn = self.diagnose_tab.apply_btn
        tabs.addTab(self.diagnose_tab, "Diagnostics")
        self.setWidget(tabs)

    # -- Quality tab ----------------------------------------------------------
    def _build_quality_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)

        ctrl = QHBoxLayout()
        self.profile_combo = QComboBox()
        self.profile_combo.addItems(sorted(BUILTIN_PROFILES.keys()))
        self.metric_combo = QComboBox()
        self.metric_combo.currentTextChanged.connect(self._populate_histogram)
        self.run_quality_btn = QPushButton("Review")
        self.run_quality_btn.clicked.connect(self.run_quality_review)
        self.clear_hi_btn = QPushButton("Clear")
        self.clear_hi_btn.clicked.connect(self.clear_highlight)
        ctrl.addWidget(QLabel("Profile:"))
        ctrl.addWidget(self.profile_combo)
        ctrl.addWidget(self.run_quality_btn)
        ctrl.addWidget(self.clear_hi_btn)
        layout.addLayout(ctrl)

        metric_row = QHBoxLayout()
        metric_row.addWidget(QLabel("Histogram metric:"))
        metric_row.addWidget(self.metric_combo, 1)
        layout.addLayout(metric_row)

        self.quality_summary = QLabel("Run Review to inspect element quality.")
        self.quality_summary.setWordWrap(True)
        layout.addWidget(self.quality_summary)

        self.hist_table = QTableWidget(0, 3)
        self.hist_table.setHorizontalHeaderLabels(["Bin range", "Count", "Bar"])
        self.hist_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.hist_table.setSelectionBehavior(QTableWidget.SelectRows)
        self.hist_table.cellClicked.connect(self._on_hist_clicked)
        layout.addWidget(self.hist_table, 1)

        self.failure_table = QTableWidget(0, 6)
        self.failure_table.setHorizontalHeaderLabels(
            ["ID", "Cell", "Type", "Metric", "Value", "Reason"]
        )
        self.failure_table.setSortingEnabled(True)
        self.failure_table.setSelectionBehavior(QTableWidget.SelectRows)
        self.failure_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeToContents
        )
        self.failure_table.cellClicked.connect(self._on_failure_clicked)
        self.failure_table.cellDoubleClicked.connect(self._on_failure_double_clicked)
        layout.addWidget(self.failure_table, 2)
        return page

    def run_quality_review(self) -> Optional[QualityReview]:
        doc = self.session.document()
        if doc is None:
            self.quality_summary.setText("No active document.")
            return None
        profile_name = self.profile_combo.currentText()
        profile = BUILTIN_PROFILES[profile_name]
        review = review_quality(doc.mesh, profile=profile)
        self.last_review = review

        status = "PASS" if review.passed else f"FAIL ({len(review.failures)} issues)"
        self.quality_summary.setText(
            f"{doc.name} — {profile.name}: {status} | {review.total_cells} cells"
        )

        self.metric_combo.blockSignals(True)
        self.metric_combo.clear()
        self.metric_combo.addItems(sorted(review.metrics.keys()))
        self.metric_combo.blockSignals(False)
        self._populate_histogram()

        self.failure_table.setSortingEnabled(False)
        self.failure_table.setRowCount(0)
        for item in review.sorted_failures():
            row = self.failure_table.rowCount()
            self.failure_table.insertRow(row)
            id_item = QTableWidgetItem(str(item.original_id))
            id_item.setData(Qt.UserRole, int(item.cell_index))
            self.failure_table.setItem(row, 0, id_item)
            self.failure_table.setItem(row, 1, QTableWidgetItem(str(item.cell_index)))
            self.failure_table.setItem(row, 2, QTableWidgetItem(item.cell_type))
            self.failure_table.setItem(row, 3, QTableWidgetItem(item.metric))
            self.failure_table.setItem(row, 4, QTableWidgetItem(f"{item.value:.4g}"))
            self.failure_table.setItem(row, 5, QTableWidgetItem(item.reason))
        self.failure_table.setSortingEnabled(True)
        return review

    def _populate_histogram(self) -> None:
        self.hist_table.setRowCount(0)
        if self.last_review is None:
            return
        metric = self.metric_combo.currentText()
        summary = self.last_review.metrics.get(metric)
        if summary is None or not summary.bin_counts:
            return
        peak = max(summary.bin_counts) or 1
        for idx, count in enumerate(summary.bin_counts):
            lo = summary.bin_edges[idx]
            hi = summary.bin_edges[idx + 1]
            row = self.hist_table.rowCount()
            self.hist_table.insertRow(row)
            rng_item = QTableWidgetItem(f"[{lo:.3g}, {hi:.3g}]")
            cells = summary.bin_cells[idx] if idx < len(summary.bin_cells) else []
            rng_item.setData(Qt.UserRole, list(cells))
            self.hist_table.setItem(row, 0, rng_item)
            self.hist_table.setItem(row, 1, QTableWidgetItem(str(count)))
            bar = "█" * max(1, int(round(12 * count / peak))) if count > 0 else ""
            self.hist_table.setItem(row, 2, QTableWidgetItem(bar))

    def _on_hist_clicked(self, row: int, _col: int) -> None:
        item = self.hist_table.item(row, 0)
        if item is None:
            return
        cells = list(item.data(Qt.UserRole) or [])
        self._highlight(cells, focus=False)

    def _on_failure_clicked(self, row: int, _col: int) -> None:
        item = self.failure_table.item(row, 0)
        if item is None:
            return
        cid = int(item.data(Qt.UserRole))
        self._highlight([cid], focus=False)

    def _on_failure_double_clicked(self, row: int, _col: int) -> None:
        item = self.failure_table.item(row, 0)
        if item is None:
            return
        cid = int(item.data(Qt.UserRole))
        self._highlight([cid], focus=True)

    def _highlight(self, cells: list[int], *, focus: bool) -> None:
        self.cells_selected.emit(cells)
        if self.scene is not None:
            self.scene.highlight_cells(cells)
            if focus:
                self.scene.focus_cells(cells)
            if self._on_render is not None:
                self._on_render()

    def clear_highlight(self) -> None:
        if self.scene is not None:
            self.scene.clear_cell_highlight()
            if self._on_render is not None:
                self._on_render()

    # -- Diagnostics tab ------------------------------------------------------
    def run_diagnostics(self) -> Optional[dict]:
        return self.diagnose_tab.run_diagnostics()

    def preview_repair(self) -> Optional[list]:
        return self.diagnose_tab.preview_repair()

    def apply_repair(self) -> bool:
        return self.diagnose_tab.apply_repair()
