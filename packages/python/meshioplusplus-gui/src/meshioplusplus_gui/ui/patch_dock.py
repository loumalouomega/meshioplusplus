"""Repair a triangle patch: locks, trials, transfers and one commit."""

from __future__ import annotations

from PySide6.QtWidgets import QFormLayout

from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class PatchDock(ToolDock):
    def __init__(self, window):
        super().__init__("Patch repair", "patchDock", window)
        layout = section(self.layout_, "Patch")
        form = QFormLayout()
        layout.addLayout(form)
        self.below = self.number("Angle below", 20.0, 0.0, 60.0, 2)
        self.rings = self.number("Rings", 1.0, 0.0, 20.0, 0)
        self.locked = self.line("Extra locked nodes", hint="4 17 23")
        for label, w in (
            ("Failing below (deg)", self.below),
            ("Rings", self.rings),
            ("Also lock", self.locked),
        ):
            form.addRow(label, w)
        self.start_button = self.button(layout, "Start from failing angles", self.start)

        layout = section(self.layout_, "Alternatives")
        self.button(layout, "Rank alternatives", self.rank)
        self.trials = self.table(
            layout,
            "Alternatives",
            ("#", "Trial", "Min angle", "Deviation", "Cells", "Refused"),
        )
        self.button(layout, "Take selected", self.accept)

        layout = section(self.layout_, "Move a node")
        form = QFormLayout()
        layout.addLayout(form)
        self.node = self.number("Node", 0.0, 0.0, 1e12, 0)
        self.target = self.line("Target", "0 0 0")
        self.along = self.combo("Along", ("surface", "free", "axis"))
        self.axis = self.line("Axis", "1 0 0")
        for label, w in (
            ("Node", self.node),
            ("Target", self.target),
            ("Constraint", self.along),
            ("Axis", self.axis),
        ):
            form.addRow(label, w)
        self.button(layout, "Drag", self.drag)

        layout = section(self.layout_, "Commit")
        self.button(layout, "Show transfers", self.transfers)
        self.decisions = self.line("Accepted losses", hint="paste the reported text")
        layout.addWidget(self.decisions)
        self.button(layout, "Commit as one edit", self.commit)
        self.finish()

    def _report(self, report):
        self.status.setText(
            f"min angle {report['min_quality']:.3g} deg, deviation "
            f"{report['max_deviation']:.3g}, {report['element_count']} cells"
        )

    def start(self):
        report = self.attempt(
            "start",
            lambda: self.session.patch_start(
                below=self.below.value(),
                rings=int(self.rings.value()),
                locked=[int(v) for v in self.locked.text().split()],
            ),
        )
        if report is not None:
            self._report(report)
        return report

    def rank(self):
        found = self.attempt("rank", self.session.patch_alternatives)
        if found is None:
            return None
        fill_table(
            self.trials,
            [
                (
                    i,
                    c["name"],
                    "" if "reason" in c else c["min_quality"],
                    "" if "reason" in c else c["max_deviation"],
                    "" if "reason" in c else c["element_count"],
                    c.get("reason", ""),
                )
                for i, c in enumerate(found)
            ],
        )
        return found

    def accept(self):
        row = self.trials.currentRow()
        if row < 0:
            self.status.setText("Select an alternative first")
            return
        report = self.attempt("accept", lambda: self.session.patch_accept(row))
        if report is not None:
            self._report(report)

    def drag(self):
        parsed = self.attempt(
            "read the move",
            lambda: (
                [float(v) for v in self.target.text().split()],
                [float(v) for v in self.axis.text().split()],
            ),
        )
        if parsed is None:
            return
        report = self.attempt(
            "drag",
            lambda: self.session.patch_step(
                "drag",
                int(self.node.value()),
                parsed[0],
                along=self.along.currentText(),
                axis=parsed[1],
            ),
        )
        if report is not None:
            self._report(report)

    def transfers(self):
        report = self.attempt("report", self.session.patch_transfers)
        if report is not None:
            self.status.setText(
                f"{len(report['removed_cells'])} cell(s) and "
                f"{len(report['removed_nodes'])} node(s) removed; "
                + ("; ".join(report["unsupported"]) or "every field and set follows")
            )
        return report

    def commit(self):
        decisions = [d.strip() for d in self.decisions.text().split(";") if d.strip()]
        if self.run("patch_commit", decisions):
            self.status.setText("Committed as one undoable edit")
