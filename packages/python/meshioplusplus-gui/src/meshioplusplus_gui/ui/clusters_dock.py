"""Pass matrix, failure clusters, histogram brush and bounded adaptation."""

from __future__ import annotations

from PySide6.QtWidgets import QFormLayout

from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class ClustersDock(ToolDock):
    def __init__(self, window):
        super().__init__("Failure clusters", "clustersDock", window)
        layout = section(self.layout_, "Criteria")
        self.criteria = self.editor("Criteria", "metric op limit, one per line", 70)
        self.criteria.setPlainText("min_angle >= 20")
        layout.addWidget(self.criteria)
        self.check_button = self.button(layout, "Find clusters", self.find)
        self.matrix = self.table(
            layout, "Pass matrix", ("Group", "Metric", "Status", "Failed", "Cells")
        )
        self.clusters = self.table(
            layout, "Clusters", ("#", "Kind", "Cells", "Severity", "Centre")
        )
        self.button(layout, "Go to selected cluster", self.jump)

        layout = section(self.layout_, "Histogram brush")
        form = QFormLayout()
        layout.addLayout(form)
        self.brush_metric = self.line("Metric", "min_angle")
        self.low = self.number("From", 0.0, -1e9, 1e9, 4)
        self.high = self.number("Below", 20.0, -1e9, 1e9, 4)
        for label, w in (
            ("Metric", self.brush_metric),
            ("From", self.low),
            ("Below", self.high),
        ):
            form.addRow(label, w)
        self.button(layout, "Select interval", self.brush)

        layout = section(self.layout_, "Adapt a cluster")
        form = QFormLayout()
        layout.addLayout(form)
        self.operation = self.combo("Operation", ("smooth", "refine", "coarsen"))
        self.protected = self.line("Protected cells", hint="0 1 2")
        self.budget = self.number("Cell budget", 100000, 1, 1e9, 0)
        self.iterations = self.number("Iterations", 3, 1, 50, 0)
        for label, w in (
            ("Operation", self.operation),
            ("Protected cells", self.protected),
            ("Cell budget", self.budget),
            ("Iterations", self.iterations),
        ):
            form.addRow(label, w)
        self.button(layout, "Adapt selected cluster", self.adapt)
        self.finish()

    def read_criteria(self):
        def parse():
            out = []
            for line in self.criteria.toPlainText().splitlines():
                if line.strip():
                    metric, op, limit = line.split()
                    out.append((metric, op, float(limit)))
            return out

        return self.attempt("read the criteria", parse)

    def find(self):
        criteria = self.read_criteria()
        if not criteria:
            return None
        found = self.attempt("check", lambda: self.session.failure_clusters(criteria))
        rows = self.attempt(
            "check", lambda: self.session.pass_table({"current": criteria})
        )
        if found is None or rows is None:
            return None
        fill_table(
            self.matrix,
            [
                (r["group"], r["metric"], r["status"], r["failed"], r["cells"])
                for r in rows
            ],
        )
        fill_table(
            self.clusters,
            [
                (
                    i,
                    c["kind"],
                    c["size"],
                    round(c["severity"], 3),
                    " ".join(f"{v:.3g}" for v in c["centre"]),
                )
                for i, c in enumerate(found)
            ],
        )
        self._found = found
        self.status.setText(f"{len(found)} failing cluster(s)")
        return found

    def jump(self):
        row = self.clusters.currentRow()
        if row < 0:
            self.status.setText("Select a cluster first")
            return
        centre = self._found[row]["centre"]
        self.overlay([centre], [], color=(1.0, 0.2, 0.2))
        self.status.setText(f"Cluster {row}: {self._found[row]['size']} cell(s)")

    def brush(self):
        out = self.attempt(
            "select",
            lambda: self.session.brush_failures(
                self.brush_metric.text(), self.low.value(), self.high.value()
            ),
        )
        if out is not None:
            self.status.setText(
                f"{out['expression']}: {len(out['cells'])} cell(s) in "
                f"{len(out['components'])} part(s)"
            )
        return out

    def adapt(self):
        criteria = self.read_criteria()
        row = max(self.clusters.currentRow(), 0)
        out = self.attempt(
            "adapt",
            lambda: self.session.adapt_cluster(
                criteria,
                row,
                operation=self.operation.currentText(),
                protected=[int(v) for v in self.protected.text().split()],
                cell_budget=int(self.budget.value()),
                max_iterations=int(self.iterations.value()),
            ),
        )
        if out is None:
            return None
        self.session.record(
            f"session.adapt_cluster({criteria!r}, {row}, "
            f"operation={self.operation.currentText()!r}, "
            f"cell_budget={int(self.budget.value())})"
        )
        self.status.setText(
            f"Stopped: {out['stop']}; {len(out['failing'])} failing cell(s), "
            f"{out['clusters_left']} cluster(s) left"
        )
        return out
