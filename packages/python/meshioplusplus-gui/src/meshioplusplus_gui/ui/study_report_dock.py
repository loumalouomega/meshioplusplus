"""Interactive Parameter Study and Engineering Report Studio dock (19.4.3)."""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Optional

from PySide6.QtWidgets import (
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
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from .. import convergence
from ..reports import EngineeringReport
from ..session import Session
from ..studies import ParameterStudy
from .parameter_help import action_icon


class StudyReportDock(QDockWidget):
    """Dock over :class:`ParameterStudy` (sweep matrix, retry, GCI) and :class:`EngineeringReport`."""

    def __init__(
        self,
        session: Session,
        study: Optional[ParameterStudy] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Studies & Reports", parent)
        self.setObjectName("studyReportDock")
        self.session = session
        self.study = study
        self._last_runner: Optional[Callable[[dict], dict]] = None
        self.report = EngineeringReport(
            title="Engineering Study Report", study_id="study_1"
        )

        tabs = QTabWidget(self)
        tabs.addTab(self._build_study_tab(), "Parameter Study")
        tabs.addTab(self._build_report_tab(), "Report Builder")
        from .convergence_tab import ConvergenceTab
        from .review_tab import ReviewTab
        from .section_tab import SectionTab

        self.review = ReviewTab(session, parent)
        tabs.addTab(self.review, "Review")
        self.convergence_tab = ConvergenceTab(self)
        tabs.addTab(self.convergence_tab, "Convergence")
        self.section_tab = SectionTab(session)
        tabs.addTab(self.section_tab, "Section loads")
        self.setWidget(tabs)
        if self.study is not None:
            self.refresh_study()
        self.refresh_report_preview()

    # -- Parameter Study tab --------------------------------------------------
    def _build_study_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)

        bar = QHBoxLayout()
        self.retry_btn = QPushButton("Retry Failed Rows")
        action_icon(self.retry_btn, "reset")
        self.retry_btn.clicked.connect(self.retry_failed)
        self.gci_btn = QPushButton("Compute GCI")
        action_icon(self.gci_btn, "analysis")
        self.gci_btn.clicked.connect(lambda: self.compute_gci_from_study())
        bar.addWidget(self.retry_btn)
        bar.addWidget(self.gci_btn)
        self.solver_tolerance = QLineEdit("0")
        self.solver_tolerance.setAccessibleName("Study solver tolerance")
        bar.addWidget(QLabel("Absolute solver tolerance"))
        bar.addWidget(self.solver_tolerance)
        bar.addStretch(1)
        layout.addLayout(bar)

        self.study_status = QLabel("Attach a ParameterStudy to inspect sweep rows.")
        self.study_status.setWordWrap(True)
        layout.addWidget(self.study_status)

        self.study_table = QTableWidget(0, 4)
        self.study_table.setHorizontalHeaderLabels(
            ["Row", "Parameters", "Status", "Metrics / Error"]
        )
        self.study_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeToContents
        )
        self.study_table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.study_table, 1)
        return page

    def set_study(
        self,
        study: ParameterStudy,
        *,
        runner: Optional[Callable[[dict], dict]] = None,
    ) -> None:
        self.study = study
        self._last_runner = runner
        self.refresh_study()

    def refresh_study(self) -> None:
        if self.study is None:
            self.study_table.setRowCount(0)
            return
        rows = self.study.rows
        self.study_table.setRowCount(len(rows))
        n_ok = sum(1 for r in rows if r.status == "complete")
        n_fail = sum(1 for r in rows if r.status == "failed")
        for ri, row in enumerate(rows):
            self.study_table.setItem(ri, 0, QTableWidgetItem(str(row.row_id)))
            p_txt = ", ".join(f"{k}={v}" for k, v in sorted(row.params.items()))
            self.study_table.setItem(ri, 1, QTableWidgetItem(p_txt))
            self.study_table.setItem(ri, 2, QTableWidgetItem(row.status))
            resp = row.response or {}
            info = (
                str(row.error or "")
                if row.status == "failed"
                else ", ".join(
                    f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}"
                    for k, v in sorted(resp.items())
                )
            )
            self.study_table.setItem(ri, 3, QTableWidgetItem(info))
        self.study_status.setText(
            f"Study {self.study.name!r}: {len(rows)} row(s) ({n_ok} complete, {n_fail} failed)."
        )

    def retry_failed(self, runner: Optional[Callable[[dict], dict]] = None) -> int:
        fn = runner or self._last_runner
        if self.study is None or fn is None:
            return 0
        before_failed = [r.row_id for r in self.study.rows if r.status == "failed"]
        if not before_failed:
            return 0
        self.study.run(fn, only_failed=True)
        self.refresh_study()
        return len(before_failed)

    def compute_gci_from_study(
        self,
        size_key: str = "h",
        metric_key: str = "response",
    ):
        if self.study is None:
            return None
        triples = [
            (float(r.params[size_key]), float((r.response or {})[metric_key]))
            for r in self.study.rows
            if r.status == "complete"
            and size_key in r.params
            and r.response is not None
            and metric_key in r.response
        ]
        if len(triples) < 3:
            self.study_status.setText(
                f"Need >= 3 completed rows with parameter {size_key!r} and metric {metric_key!r} for GCI."
            )
            return None
        triples.sort(key=lambda x: x[0], reverse=True)
        sizes = [t[0] for t in triples[-3:]]
        vals = [t[1] for t in triples[-3:]]
        try:
            est, data = convergence.diagnose(
                sizes, vals, float(self.solver_tolerance.text())
            )
        except ValueError as exc:
            self.study_status.setText(str(exc))
            return None
        self.report.tables.pop("Support coverage", None)
        data["quantity"] = metric_key
        self.set_convergence(data)
        return est

    def set_convergence(self, data):
        self.report.convergence = data
        message = f"{data['refinement']} refinement · {data['reason']}"
        if data["valid"]:
            message += f" · order {data['observed_order']:.5g} · fine GCI {data['gci_fine']:.5g}"
        self.study_status.setText(message)
        self.refresh_report_preview()

    # -- Report Builder tab ---------------------------------------------------
    def _build_report_tab(self) -> QWidget:
        page = QWidget(self)
        layout = QVBoxLayout(page)
        form = QFormLayout()

        self.title_edit = QLineEdit(self.report.title)
        self.note_edit = QLineEdit()
        self.note_edit.setPlaceholderText("Add engineering observation or conclusion…")
        form.addRow("Title:", self.title_edit)
        form.addRow("Note:", self.note_edit)
        layout.addLayout(form)

        row = QHBoxLayout()
        self.add_note_btn = QPushButton("Add Note")
        action_icon(self.add_note_btn, "bookmark")
        self.add_note_btn.clicked.connect(self.add_note_from_ui)
        self.refresh_html_btn = QPushButton("Refresh Preview")
        action_icon(self.refresh_html_btn, "reset")
        self.refresh_html_btn.clicked.connect(self.refresh_report_preview)
        self.export_html_btn = QPushButton("Export HTML…")
        action_icon(self.export_html_btn, "export", primary=True)
        self.export_html_btn.clicked.connect(self._export_html_dialog)
        row.addWidget(self.add_note_btn)
        row.addWidget(self.refresh_html_btn)
        row.addWidget(self.export_html_btn)
        layout.addLayout(row)

        self.html_preview = QTextBrowser()
        self.html_preview.setStyleSheet(
            "QTextBrowser { background: white; color: #233446; }"
        )
        layout.addWidget(self.html_preview, 1)
        return page

    def add_note(self, text: str) -> None:
        if text.strip():
            self.report.notes.append(text.strip())
            self.refresh_report_preview()

    def add_note_from_ui(self) -> None:
        txt = self.note_edit.text().strip()
        if txt:
            self.note_edit.clear()
            self.add_note(txt)

    def refresh_report_preview(self) -> str:
        self.report.title = self.title_edit.text().strip() or "Engineering Report"
        self.report.replay_log = list(self.session.log)
        if self.study is not None:
            self.report.tables["Parameter Study"] = [
                {
                    "row_id": r.row_id,
                    "status": r.status,
                    **r.params,
                    **(r.response or {}),
                }
                for r in self.study.rows
            ]
        html_str = self.report.to_html()
        self.html_preview.setHtml(html_str)
        return html_str

    def export_html(self, path: str | Path) -> Path:
        html_str = self.refresh_report_preview()
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(html_str, encoding="utf-8")
        return out

    def _export_html_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export HTML report", "report.html", "HTML (*.html)"
        )
        if path:
            self.export_html(path)
