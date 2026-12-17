"""Live solver run monitor and convergence plot dock (19.1.4)."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..runner import (
    ConvergenceReport,
    LocalRunManager,
    parse_convergence_log,
    scan_completed_frames,
)
from ..session import Session
from .parameter_help import InfoButton, action_icon


class RunMonitorDock(QDockWidget):
    """Monitor local/remote solver jobs, logs, convergence, and completed result frames."""

    def __init__(
        self,
        session: Session,
        run_manager: Optional[LocalRunManager] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Solver Runs", parent)
        self.setObjectName("runMonitorDock")
        self.session = session
        self.run_manager = run_manager
        self._selected_run_id: Optional[str] = None
        self.last_convergence: Optional[ConvergenceReport] = None
        self._loaded_frames: set[str] = set()

        body = QWidget(self)
        root = QVBoxLayout(body)

        bar = QHBoxLayout()
        self.refresh_btn = QPushButton("Refresh")
        action_icon(self.refresh_btn, "reset")
        self.refresh_btn.clicked.connect(self.refresh)
        self.cancel_btn = QPushButton("Cancel Run")
        action_icon(self.cancel_btn, "close")
        self.cancel_btn.clicked.connect(self.cancel_selected)
        self.load_frames_btn = QPushButton("Load Frames")
        action_icon(self.load_frames_btn, "series", primary=True)
        self.load_frames_btn.clicked.connect(self.load_completed_frames)
        bar.addWidget(self.refresh_btn)
        bar.addWidget(self.cancel_btn)
        bar.addWidget(self.load_frames_btn)
        self.auto_retry = QCheckBox("Retry failed runs automatically (3 attempts)")
        self.auto_retry.setAccessibleName("Automatic retry")
        bar.addWidget(self.auto_retry)
        bar.addWidget(
            InfoButton(
                self.auto_retry,
                "Automatic retry",
                "Enable this to retry failed solver runs automatically. Each retry can consume additional compute time and licence seats.",
            )
        )
        bar.addStretch(1)
        root.addLayout(bar)

        self.status_label = QLabel("Attach a LocalRunManager to monitor solver runs.")
        self.status_label.setWordWrap(True)
        root.addWidget(self.status_label)

        self.runs_table = QTableWidget(0, 5)
        self.runs_table.setHorizontalHeaderLabels(
            ["Run ID", "Profile", "Status", "Progress", "Convergence"]
        )
        self.runs_table.setSelectionBehavior(QTableWidget.SelectRows)
        self.runs_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeToContents
        )
        self.runs_table.horizontalHeader().setStretchLastSection(True)
        self.runs_table.cellClicked.connect(self._on_run_clicked)
        root.addWidget(self.runs_table, 1)

        details = QTabWidget(body)
        self.stdout_view = QPlainTextEdit()
        self.stdout_view.setReadOnly(True)
        self.stderr_view = QPlainTextEdit()
        self.stderr_view.setReadOnly(True)
        self.conv_table = QTableWidget(0, 4)
        self.conv_table.setHorizontalHeaderLabels(
            ["Segment", "Step", "Iter", "Residual"]
        )
        self.conv_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        details.addTab(self.stdout_view, "stdout")
        details.addTab(self.stderr_view, "stderr")
        details.addTab(self.conv_table, "Convergence")
        for table in (self.runs_table, self.conv_table):
            table.setAlternatingRowColors(True)
            table.setShowGrid(False)
        root.addWidget(details, 2)

        self._timer = QTimer(self)
        self._timer.timeout.connect(self.refresh)

        self.setWidget(body)
        if self.run_manager is not None:
            self.refresh()

    def set_run_manager(self, manager: LocalRunManager) -> None:
        self.run_manager = manager
        self.refresh()

    def set_auto_refresh(self, interval_ms: int) -> None:
        if interval_ms > 0:
            self._timer.start(int(interval_ms))
        else:
            self._timer.stop()

    def refresh(self) -> None:
        if self.run_manager is None:
            self.status_label.setText("No solver run manager attached.")
            self.runs_table.setRowCount(0)
            return

        retried = (
            self.run_manager.rerun_failed(3) if self.auto_retry.isChecked() else []
        )
        runs = list(self.run_manager.runs.values())
        self.runs_table.setRowCount(len(runs))
        for ri, rec in enumerate(runs):
            id_item = QTableWidgetItem(rec.run_id)
            id_item.setData(Qt.UserRole, rec.run_id)
            self.runs_table.setItem(ri, 0, id_item)
            self.runs_table.setItem(ri, 1, QTableWidgetItem(rec.profile_name))
            self.runs_table.setItem(ri, 2, QTableWidgetItem(rec.status))
            self.runs_table.setItem(ri, 3, QTableWidgetItem(f"{rec.progress:.0f}%"))
            self.runs_table.setItem(
                ri, 4, QTableWidgetItem(rec.solver_convergence or "—")
            )
        self.status_label.setText(
            f"{len(runs)} run(s) tracked."
            + (f" Retrying: {', '.join(retried)}." if retried else "")
        )
        if self._selected_run_id is None and runs:
            self._selected_run_id = runs[-1].run_id
        if self._selected_run_id and self._selected_run_id in self.run_manager.runs:
            self._load_run_details(self._selected_run_id)

    def _on_run_clicked(self, row: int, _col: int) -> None:
        item = self.runs_table.item(row, 0)
        if item is None:
            return
        self._selected_run_id = str(item.data(Qt.UserRole))
        self._load_run_details(self._selected_run_id)

    def _load_run_details(self, run_id: str) -> None:
        if self.run_manager is None or run_id not in self.run_manager.runs:
            return
        rec = self.run_manager.runs[run_id]
        out_p = Path(rec.stdout_path)
        err_p = Path(rec.stderr_path)
        stdout_text = (
            out_p.read_text(encoding="utf-8", errors="replace")
            if out_p.is_file()
            else ""
        )
        stderr_text = (
            err_p.read_text(encoding="utf-8", errors="replace")
            if err_p.is_file()
            else ""
        )
        self.stdout_view.setPlainText(stdout_text)
        self.stderr_view.setPlainText(stderr_text)

        report = parse_convergence_log(stdout_text)
        self.last_convergence = report
        pts = [pt for seg in report.segments for pt in seg]
        self.conv_table.setRowCount(len(pts))
        for ri, pt in enumerate(pts):
            self.conv_table.setItem(ri, 0, QTableWidgetItem(str(pt.segment)))
            step_txt = "" if pt.step_value is None else f"{pt.step_value:g}"
            self.conv_table.setItem(ri, 1, QTableWidgetItem(step_txt))
            self.conv_table.setItem(ri, 2, QTableWidgetItem(str(pt.iteration)))
            self.conv_table.setItem(ri, 3, QTableWidgetItem(f"{pt.residual:.3e}"))

    def cancel_selected(self) -> bool:
        if (
            self.run_manager is None
            or not self._selected_run_id
            or self._selected_run_id not in self.run_manager.runs
        ):
            return False
        self.run_manager.cancel(self._selected_run_id)
        self.refresh()
        return True

    def load_completed_frames(self, pattern: str = "*.vtu") -> list[Path]:
        if (
            self.run_manager is None
            or not self._selected_run_id
            or self._selected_run_id not in self.run_manager.runs
        ):
            return []
        rec = self.run_manager.runs[self._selected_run_id]
        frames, _incomplete = scan_completed_frames(rec.output_dir, pattern=pattern)
        loaded: list[Path] = []
        for path in frames:
            key = str(path.resolve())
            if key not in self._loaded_frames:
                self.session.open(str(path))
                self._loaded_frames.add(key)
                loaded.append(path)
        self.status_label.setText(
            f"Loaded {len(loaded)} new frame(s) from {rec.run_id}."
        )
        return loaded
