"""Solver log: diagnostics linked to model objects."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import solver_log
from .tool_panels import section


class SolverLogDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Solver log", window)
        self.setObjectName("solverLogDock")
        self.window = window
        self.diagnostics = []
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.path = QLineEdit()
        self.path.setPlaceholderText("log file (or paste below)")
        self.path.setAccessibleName("Log file")
        layout.addWidget(self.path)
        self.load_button = QPushButton("Load file")
        self.load_button.clicked.connect(self.load)
        layout.addWidget(self.load_button)
        self.run_button = QPushButton("Load the selected run's log")
        self.run_button.clicked.connect(self.load_run_log)
        layout.addWidget(self.run_button)
        options0 = section(layout, "Relaunch and retry")
        self.relaunch_button = QPushButton("Relaunch the selected run")
        self.relaunch_button.clicked.connect(self.relaunch)
        options0.addWidget(self.relaunch_button)
        self.relaunch_plan_button = QPushButton(
            "Relaunch the runs the rerun plan names"
        )
        self.relaunch_plan_button.clicked.connect(self.relaunch_planned)
        options0.addWidget(self.relaunch_plan_button)
        self.retry_failed_button = QPushButton("Retry failed runs (up to 3 attempts)")
        self.retry_failed_button.clicked.connect(self.retry_failed)
        options0.addWidget(self.retry_failed_button)
        self.text = QPlainTextEdit()
        self.text.setAccessibleName("Log text")
        layout.addWidget(self.text)
        self.level = QComboBox()
        self.level.addItems(("all",) + solver_log.LEVELS)
        self.level.setAccessibleName("Level filter")
        self.level.currentTextChanged.connect(lambda _t: self._fill())
        layout.addWidget(self.level)
        self.parse_button = QPushButton("Parse log")
        self.parse_button.clicked.connect(self.parse)
        layout.addWidget(self.parse_button)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Level", "Line", "Message", "Objects"))
        self.table.setAccessibleName("Diagnostics")
        layout.addWidget(self.table)
        options1 = section(layout, "Affected cases")
        options1.addWidget(QLabel("Cases: name: element 1 2; material steel"))
        self.cases = QPlainTextEdit()
        self.cases.setMaximumHeight(70)
        self.cases.setAccessibleName("Cases")
        options1.addWidget(self.cases)
        self.case_table = QTableWidget(0, 4)
        self.case_table.setHorizontalHeaderLabels(
            ("Case", "Status", "Errors", "Warnings")
        )
        self.case_table.setAccessibleName("Case status")
        options1.addWidget(self.case_table)
        self.attempts = QPlainTextEdit()
        self.attempts.setMaximumHeight(50)
        self.attempts.setAccessibleName("Attempts so far")
        self.attempts.setPlaceholderText("runs made so far, e.g. plate 2")
        options1.addWidget(self.attempts)
        self.rerun_button = QPushButton("Plan automatic reruns (at most 2 runs)")
        self.rerun_button.clicked.connect(self.rerun)
        options1.addWidget(self.rerun_button)
        self.retry_button = QPushButton("Which cases need a retry?")
        self.retry_button.clicked.connect(self.retry)
        options1.addWidget(self.retry_button)
        self.one_based = QCheckBox("Element numbers start at 1")
        self.one_based.setChecked(True)
        layout.addWidget(self.one_based)
        self.select_button = QPushButton("Select mentioned elements")
        self.select_button.clicked.connect(self.select_elements)
        layout.addWidget(self.select_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def load(self):
        try:
            self.text.setPlainText(
                Path(self.path.text().strip()).read_text("utf-8", "replace")
            )
        except OSError as exc:
            self.status.setText(f"Cannot read: {exc}")
            return False
        return True

    def load_run_log(self):
        """Read the standard output of the run selected in the Solver Runs
        dock into the log box and parse it."""
        monitor = getattr(self.window, "run_monitor_dock", None)
        manager = getattr(monitor, "run_manager", None)
        run_id = getattr(monitor, "_selected_run_id", None)
        if manager is None or run_id not in getattr(manager, "runs", {}):
            self.status.setText("Select a run in the Solver Runs dock first")
            return None
        rec = manager.runs[run_id]
        try:
            text = Path(rec.stdout_path).read_text("utf-8", "replace")
        except OSError as exc:
            self.status.setText(f"Cannot read the run's log: {exc}")
            return None
        self.text.setPlainText(text)
        self.parse()
        self.status.setText(f"Run {run_id}: " + self.status.text())
        return run_id

    def relaunch(self):
        """Start a new run from the selected run's input; the original run
        and its logs are left as they are."""
        monitor = getattr(self.window, "run_monitor_dock", None)
        manager = getattr(monitor, "run_manager", None)
        run_id = getattr(monitor, "_selected_run_id", None)
        if manager is None or run_id not in getattr(manager, "runs", {}):
            self.status.setText("Select a run in the Solver Runs dock first")
            return None
        try:
            rec = manager.relaunch(run_id)
        except Exception as exc:
            self.status.setText(f"Cannot relaunch: {exc}")
            return None
        self.status.setText(f"Started {rec.run_id} from {run_id}")
        return rec

    def relaunch_planned(self):
        """Relaunch every run whose id is a case in the rerun plan; cases
        without a run of that id are reported, not guessed at."""
        monitor = getattr(self.window, "run_monitor_dock", None)
        manager = getattr(monitor, "run_manager", None)
        plan = self.rerun()
        if plan is None:
            return None
        if manager is None:
            self.status.setText("There is no run manager to relaunch with")
            return None
        started, missing = [], []
        for case in plan["queue"]:
            if case in manager.runs:
                started.append(manager.relaunch(case).run_id)
            else:
                missing.append(case)
        self.status.setText(
            f"Started {', '.join(started) or 'nothing'}"
            + (f"; no run named {', '.join(missing)}" if missing else "")
        )
        return dict(started=started, missing=missing)

    def retry_failed(self, max_attempts=3):
        """Relaunch every failed run that still has attempts left."""
        monitor = getattr(self.window, "run_monitor_dock", None)
        manager = getattr(monitor, "run_manager", None)
        if manager is None:
            self.status.setText("There is no run manager to relaunch with")
            return None
        started = manager.rerun_failed(max_attempts)
        self.status.setText(
            f"Started {', '.join(started)}" if started else "No failed run to retry"
        )
        return started

    def parse(self):
        self.diagnostics = solver_log.parse(self.text.toPlainText())
        self._fill()
        s = solver_log.summary(self.diagnostics)
        self.status.setText(
            f"{s['error']} error(s), {s['warning']} warning(s), {s['note']} note(s)"
        )
        return self.diagnostics

    def _shown(self):
        want = self.level.currentText()
        return [d for d in self.diagnostics if want in ("all", d["level"])]

    def _fill(self):
        rows = self._shown()
        self.table.setRowCount(len(rows))
        for r, d in enumerate(rows):
            objs = "; ".join(f"{k} {', '.join(v)}" for k, v in d["objects"].items())
            for c, t in enumerate((d["level"], str(d["line"]), d["text"], objs)):
                self.table.setItem(r, c, QTableWidgetItem(t))

    def select_elements(self):
        ids = sorted(
            {int(i) for d in self._shown() for i in d["objects"].get("element", ())}
        )
        shift = 1 if self.one_based.isChecked() else 0
        try:
            doc = self.window.session._require(None)
        except Exception as exc:
            self.status.setText(f"Cannot select: {exc}")
            return None
        total = sum(len(b.data) for b in doc.mesh.cells)
        cells = [i - shift for i in ids if 0 <= i - shift < total]
        missing = len(ids) - len(cells)
        if not cells:
            self.status.setText("No mentioned element exists in the active document")
            return []
        self.window.session.select_cells(cells)
        self.status.setText(
            f"Selected {len(cells)} element(s)"
            + (f"; {missing} number(s) out of range" if missing else "")
        )
        return cells

    def rerun(self, max_attempts=2):
        """Queue failed cases that still have attempts left; the others are
        reported as given up."""
        try:
            cases = solver_log.parse_cases(self.cases.toPlainText())
            attempts = {}
            for line in self.attempts.toPlainText().splitlines():
                if line.strip():
                    name, count = line.split()
                    attempts[name] = int(count)
        except ValueError as exc:
            self.status.setText(f"Cannot plan reruns: {exc}")
            return None
        rows = solver_log.case_table(self.diagnostics, cases)
        plan = solver_log.rerun_queue(rows, attempts, max_attempts)
        self.status.setText(
            f"Rerun {', '.join(plan['queue']) or 'nothing'}"
            + (
                f"; give up on {', '.join(plan['given_up'])}"
                if plan["given_up"]
                else ""
            )
        )
        return plan

    def retry(self):
        """Cases whose objects appear in the shown error and warning lines."""
        try:
            cases = solver_log.parse_cases(self.cases.toPlainText())
        except ValueError as exc:
            self.status.setText(f"Cannot read cases: {exc}")
            return None
        shown = [d for d in self._shown() if d["level"] != "note"]
        hit = solver_log.affected_cases(shown, cases)
        rows = solver_log.case_table(self.diagnostics, cases)
        self.case_table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            vals = (row["case"], row["status"], str(row["error"]), str(row["warning"]))
            for c, t in enumerate(vals):
                self.case_table.setItem(r, c, QTableWidgetItem(t))
        self.status.setText(
            f"Retry {len(hit)} of {len(cases)} case(s): {', '.join(hit)}"
            if hit
            else "No case is named by the shown diagnostics"
        )
        return hit
