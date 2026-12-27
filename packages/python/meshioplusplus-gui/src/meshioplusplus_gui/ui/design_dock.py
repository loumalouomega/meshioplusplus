"""Constraint-driven sketch design: dimensions, freedom, conflicts and
configurations."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QFormLayout

from .dock_kit import ToolDock, fill_table
from .tool_panels import section

_RECTANGLE = "0 0\n4 0\n4 2\n0 2\n2 1"
_CONSTRAINTS = (
    "fix 0\nhorizontal 0 1\nvertical 1 2\nhorizontal 3 2\nvertical 0 3\n"
    "distance 0 1 w\ndistance 1 2 h\nmidpoint 4 0 2"
)


class DesignDock(ToolDock):
    def __init__(self, window):
        super().__init__("Design constraints", "designDock", window)
        layout = section(self.layout_, "Sketch definition")
        self.parameters = self.editor("Parameters", "name = expression")
        self.points = self.editor("Points (x y per line)", "x y")
        self.constraints = self.editor("Constraints, one per line", "distance 0 1 w")
        for w, text in (
            (self.parameters, "w = 4\nh = w / 2"),
            (self.points, _RECTANGLE),
            (self.constraints, _CONSTRAINTS),
        ):
            w.setPlainText(text)
            layout.addWidget(w)
        self.solve_button = self.button(layout, "Define and solve", self.define)

        layout = section(self.layout_, "Dimensions and freedom")
        self.dimensions = self.table(
            layout,
            "Dimensions",
            ("Line", "Kind", "Points", "Driving", "Expression", "Value", "Measured"),
        )
        self.freedom = self.table(layout, "Point freedom", ("Point", "x", "y", "DOF"))
        form = QFormLayout()
        layout.addLayout(form)
        self.expression = self.line("New expression", hint="e.g. w/2 + 1")
        self.drag_to = self.line("Drag target", hint="x y")
        form.addRow("Selected dimension", self.expression)
        form.addRow("Drag selected point to", self.drag_to)
        self.button(layout, "Set dimension", self.set_dimension)
        self.button(layout, "Suppress or restore dimension line", self.toggle)
        self.button(layout, "Drag point", self.drag)

        layout = section(self.layout_, "Conflicts")
        self.conflicts = self.table(
            layout, "Conflicting relations", ("Line", "Relation")
        )
        self.button(layout, "Preview suppressing selected", self.preview_suppress)
        self.button(layout, "Suppress selected", self.suppress)

        layout = section(self.layout_, "Configurations")
        form = QFormLayout()
        layout.addLayout(form)
        self.config = self.line("Configuration", "default")
        self.overrides = self.line("Overrides", hint="w=6 h=2")
        form.addRow("Name", self.config)
        form.addRow("Overrides", self.overrides)
        self.button(layout, "Add configuration", self.add_configuration)
        self.button(layout, "Preview switch", self.preview_switch)
        self.button(layout, "Switch", self.switch)
        self.finish()
        self._report = None

    def _call(self, method, *args):
        """A logged command whose report updates the tables."""
        if not self.run(method, *args):
            return False
        self.refresh()
        return True

    def define(self):
        points = self.attempt(
            "read the points",
            lambda: [
                [float(v) for v in line.split()]
                for line in self.points.toPlainText().splitlines()
                if line.strip()
            ],
        )
        if points is None:
            return
        if self._call(
            "design_define",
            points,
            self.constraints.toPlainText(),
            self.parameters.toPlainText(),
        ):
            self.report()

    def report(self):
        """Solve again without changing anything and say how it went."""
        sketch = self.session.__dict__.get("_design_sketch")
        if sketch is None:
            return
        report = sketch.solve()
        self._report = report
        text = "Solved" if report["converged"] else "Conflict: shape kept"
        self.status.setText(
            f"{text}; {report['dof']} degree(s) of freedom; "
            f"suppressible lines {report['suppress_to_resolve']}"
        )
        fill_table(
            self.conflicts,
            [(k, sketch.lines[k]["text"]) for k in report["conflicting"]],
        )
        fill_table(
            self.freedom,
            [
                (i, f"{x:.6g}", f"{y:.6g}", report["point_dof"][i])
                for i, (x, y) in enumerate(sketch.points)
            ],
        )

    def refresh(self):
        sketch = self.session.__dict__.get("_design_sketch")
        if sketch is None:
            return
        fill_table(
            self.dimensions,
            [
                (
                    d["line"],
                    d["kind"],
                    " ".join(map(str, d["points"])),
                    "yes" if d["driving"] else "reference",
                    d["expression"] or "",
                    "" if d["value"] is None else f"{d['value']:.6g}",
                    f"{d['measured']:.6g}",
                )
                for d in sketch.dimensions()
            ],
        )
        self.report()
        self.preview_outline(sketch.points)

    def preview_outline(self, points, color=(0.2, 0.9, 0.4)):
        world = np.column_stack([points, np.zeros(len(points))])
        n = len(world)
        self.overlay(world, [(i, (i + 1) % n) for i in range(n)], color=color)

    def _row(self, table, what):
        row = table.currentRow()
        if row < 0:
            self.status.setText(f"Select {what} first")
            return None
        return int(table.item(row, 0).text())

    def set_dimension(self):
        line = self._row(self.dimensions, "a dimension")
        if line is not None:
            self._call("design_set_dimension", line, self.expression.text())

    def toggle(self):
        line = self._row(self.dimensions, "a dimension")
        if line is not None:
            on = not self.session._design().lines[line]["suppressed"]
            self._call("design_suppress", line, on)

    def drag(self):
        point = self._row(self.freedom, "a point")
        if point is None:
            return
        target = self.attempt(
            "read the target", lambda: [float(v) for v in self.drag_to.text().split()]
        )
        if target and len(target) == 2:
            self._call("design_drag", point, *target)

    def preview_suppress(self):
        line = self._row(self.conflicts, "a relation")
        if line is None:
            return
        points = self.attempt(
            "preview", lambda: self.session.design_preview(suppress=line)
        )
        if points is not None:
            self.preview_outline(np.asarray(points), color=(1.0, 0.7, 0.0))
            self.status.setText(f"Previewing without line {line}")

    def suppress(self):
        line = self._row(self.conflicts, "a relation")
        if line is not None:
            self._call("design_suppress", line, True)

    def add_configuration(self):
        overrides = self.attempt(
            "read the overrides",
            lambda: dict(w.split("=", 1) for w in self.overrides.text().split()),
        )
        if overrides is not None and self.run(
            "design_add_configuration", self.config.text(), overrides
        ):
            self.status.setText(f"Added configuration {self.config.text()}")

    def preview_switch(self):
        report = self.attempt(
            "preview",
            lambda: self.session.design_preview_configuration(self.config.text()),
        )
        if report is not None:
            self.status.setText(
                f"Changes {report['changed']}; affects {report['affected']}"
            )
        return report

    def switch(self):
        self._call("design_switch_configuration", self.config.text())
