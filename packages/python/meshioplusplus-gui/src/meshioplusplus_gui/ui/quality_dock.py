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

from ..diagnostics import DiagnosticsReport, diagnose_mesh, preview_stitch_repair
from ..quality import BUILTIN_PROFILES, QualityReview, review_quality
from ..render import Scene
from ..session import Session


class QualityDiagnosticsDock(QDockWidget):
    """Interactive quality histogram, failure table, and diagnostics/repair panel."""

    cells_selected = Signal(list)

    def __init__(
        self,
        session: Session,
        scene: Optional[Scene] = None,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Quality & Diagnostics", parent)
        self.setObjectName("qualityDiagnosticsDock")
        self.session = session
        self.scene = scene
        self._on_render = on_render
        self.last_review: Optional[QualityReview] = None
        self.last_diagnostics: Optional[DiagnosticsReport] = None
        self._preview_mesh = None

        tabs = QTabWidget(self)
        tabs.addTab(self._build_quality_tab(), "Quality")
        tabs.addTab(self._build_diagnostics_tab(), "Diagnostics")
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
    def _build_diagnostics_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)

        row = QHBoxLayout()
        self.diag_btn = QPushButton("Diagnose")
        self.diag_btn.clicked.connect(self.run_diagnostics)
        self.preview_repair_btn = QPushButton("Preview Stitch Repair")
        self.preview_repair_btn.clicked.connect(self.preview_repair)
        self.apply_repair_btn = QPushButton("Apply Repair")
        self.apply_repair_btn.setEnabled(False)
        self.apply_repair_btn.clicked.connect(self.apply_repair)
        row.addWidget(self.diag_btn)
        row.addWidget(self.preview_repair_btn)
        row.addWidget(self.apply_repair_btn)
        layout.addLayout(row)

        self.diag_summary = QLabel("Run Diagnose to inspect topology and defects.")
        self.diag_summary.setWordWrap(True)
        layout.addWidget(self.diag_summary)

        self.diag_table = QTableWidget(0, 4)
        self.diag_table.setHorizontalHeaderLabels(
            ["Kind", "Severity", "Count", "Message"]
        )
        self.diag_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeToContents
        )
        self.diag_table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.diag_table, 1)
        return page

    def run_diagnostics(self) -> Optional[DiagnosticsReport]:
        doc = self.session.document()
        if doc is None:
            self.diag_summary.setText("No active document.")
            return None
        report = diagnose_mesh(doc.mesh)
        self.last_diagnostics = report
        self._preview_mesh = None
        self.apply_repair_btn.setEnabled(False)

        self.diag_summary.setText(
            f"{doc.name}: {len(report.findings)} finding group(s), "
            f"{len(report.boundary_loops)} boundary loop(s), "
            f"area={report.surface_area:.4g}"
        )
        self.diag_table.setRowCount(0)
        for f in report.findings:
            r = self.diag_table.rowCount()
            self.diag_table.insertRow(r)
            self.diag_table.setItem(r, 0, QTableWidgetItem(f.kind))
            self.diag_table.setItem(r, 1, QTableWidgetItem(f.severity))
            self.diag_table.setItem(r, 2, QTableWidgetItem(str(f.count)))
            self.diag_table.setItem(r, 3, QTableWidgetItem(f.message))
        return report

    def preview_repair(self, tolerance: float = 1e-6) -> Optional[dict]:
        doc = self.session.document()
        if doc is None:
            return None
        result = preview_stitch_repair(doc.mesh, tolerance=tolerance)
        self._preview_mesh = result["mesh"]
        self.apply_repair_btn.setEnabled(self._preview_mesh is not None)
        self.diag_summary.setText(
            f"Stitch preview ready: {result['before_loops']} -> "
            f"{result['after_loops']} boundary loop(s), "
            f"area {result['before_area']:.4g} -> {result['after_area']:.4g}."
        )
        return result

    def apply_repair(self) -> bool:
        doc = self.session.document()
        if doc is None or self._preview_mesh is None:
            return False
        self.session._replace(doc, self._preview_mesh)
        self._preview_mesh = None
        self.apply_repair_btn.setEnabled(False)
        self.run_diagnostics()
        return True
