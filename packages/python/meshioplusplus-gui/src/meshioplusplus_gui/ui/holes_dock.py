"""The drilled holes of the active mesh: tables, outlines and the way to the
editable pattern."""

from __future__ import annotations

from PySide6.QtWidgets import QFileDialog, QHBoxLayout

from .. import hole_patterns
from ..report_rows import write_report
from .dock_kit import ToolDock, fill_table


class HolesDock(ToolDock):
    def __init__(self, window):
        super().__init__("Recognised holes", "recognised_holes_dock", window)
        self.report = None
        self._source = None
        row = QHBoxLayout()
        self.tolerance = self.number("Tolerance (0: automatic)", 0.0)
        row.addWidget(self.tolerance)
        self.recognise_button = self.button(
            row, "Recognise holes", self.recognise, "Find the drilled holes"
        )
        self.layout_.addLayout(row)
        self.holes = self.table(
            self.layout_,
            "Holes",
            ("Hole", "Kind", "Diameter", "Depth", "Axis", "Pattern", "Reason"),
        )
        self.holes.itemSelectionChanged.connect(self.show_hole)
        self.patterns = self.table(
            self.layout_,
            "Patterns",
            ("Pattern", "Model", "Holes", "Diameter", "Spacing"),
            height=80,
        )
        self.patterns.itemSelectionChanged.connect(self.show_pattern)
        row = QHBoxLayout()
        self.button(row, "Clear outlines", self.overlay)
        self.button(row, "Save JSON...", self.save_dialog)
        self.button(row, "Edit as CAD pattern...", self.recover)
        self.layout_.addLayout(row)
        self.finish()

    def recognise(self) -> bool:
        doc = self.session.document()
        if doc is None:
            self.status.setText("Nothing to recognise: open a mesh")
            return False
        if not self.run("recognise_holes", self.tolerance.value()):
            return False
        self.report, self._source = self.session.last_result, doc.mesh
        fill_table(self.holes, hole_patterns.hole_rows(self.report))
        fill_table(self.patterns, hole_patterns.pattern_rows(self.report))
        self.overlay()
        self.status.setText(
            f"{len(self.report['holes'])} hole(s), "
            f"{len(self.report['patterns'])} pattern(s), "
            f"{self.report['num_bosses']} boss(es)"
        )
        return True

    def _draw(self, members) -> None:
        doc = self.session.document()
        if doc is None or doc.mesh is not self._source:
            self.status.setText("The mesh changed: recognise the holes again")
            return
        self.overlay(*hole_patterns.outline(self.report, members))

    def show_hole(self) -> None:
        row = self.holes.currentRow()
        if self.report is not None and row >= 0:
            self._draw([row])

    def show_pattern(self) -> None:
        row = self.patterns.currentRow()
        if self.report is not None and row >= 0:
            self._draw(self.report["patterns"][row]["members"])

    def save(self, path) -> bool:
        if self.report is None:
            self.status.setText("No report to save")
            return False
        if self.attempt("save", lambda: write_report(path, self.report) or True):
            self.status.setText(f"Saved {path}")
            return True
        return False

    def save_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save holes", "", "JSON (*.json)")
        if path:
            self.save(path)

    def recover(self) -> None:
        self.window.cad_dock.recover_holes()
