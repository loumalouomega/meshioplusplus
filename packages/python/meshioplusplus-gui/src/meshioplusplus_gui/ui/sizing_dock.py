"""Sizing rules: derived and painted sources, combination, inspection and
provider options."""

from __future__ import annotations

from PySide6.QtWidgets import QFileDialog, QFormLayout

from ..size_design import KINDS, MODES
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class SizingDock(ToolDock):
    def __init__(self, window):
        super().__init__("Sizing rules", "sizingDock", window)
        layout = section(self.layout_, "Background and combination")
        form = QFormLayout()
        layout.addLayout(form)
        self.background = self.number("Background size", 1.0, 1e-9, 1e9)
        self.minimum = self.number("Lower bound", 0.0, 0.0, 1e9)
        self.growth = self.number("Growth limit (0: none)", 0.0, 0.0, 10.0)
        self.mode = self.combo("Combination", MODES)
        for label, w in (
            ("Background", self.background),
            ("Minimum", self.minimum),
            ("Growth limit", self.growth),
            ("Combine by", self.mode),
        ):
            form.addRow(label, w)
        self.setup_button = self.button(layout, "Apply settings", self.setup)

        layout = section(self.layout_, "Rules")
        form = QFormLayout()
        layout.addLayout(form)
        self.size = self.number("Size", 0.2, 1e-9, 1e9)
        self.angle = self.number("Angle per facet", 15.0, 1.0, 90.0)
        self.elements = self.number("Elements across", 3.0, 1.0, 100.0, 0)
        self.gap = self.number("Largest gap", 1.0, 1e-9, 1e9)
        self.spec = self.line(
            "Source", hint="point x y z · line x y z x y z · box lo hi · cylinder a b r"
        )
        for label, w in (
            ("Size", self.size),
            ("Curvature angle", self.angle),
            ("Elements across", self.elements),
            ("Largest gap", self.gap),
            ("Source", self.spec),
        ):
            form.addRow(label, w)
        self.button(layout, "Add source", self.add)
        self.button(layout, "Paint the selected cells", self.paint)
        self.button(layout, "Derive from curvature", self.curvature)
        self.button(layout, "Derive from gaps", self.gaps)
        self.rules = self.table(layout, "Sizing rules", ("#", "Name", "Kind", "Size"))
        self.button(layout, "Remove selected rule", self.remove)

        layout = section(self.layout_, "Preview, inspect and translate")
        form = QFormLayout()
        layout.addLayout(form)
        self.where = self.line("Location", "0 0 0")
        self.provider = self.combo("Provider", ("mmg", "netgen", "native"))
        form.addRow("Point", self.where)
        form.addRow("Provider", self.provider)
        self.button(layout, "Explain at point", self.explain)
        self.button(layout, "Show contours and estimate", self.apply)
        self.button(layout, "Check provider support", self.translate)
        self.button(layout, "Export recipe…", self.export)
        self.finish()

    def setup(self):
        if self.run(
            "sizes_setup",
            self.background.value(),
            mode=self.mode.currentText(),
            minimum=self.minimum.value(),
            growth=self.growth.value() or None,
        ):
            self.status.setText("Settings applied")

    def add(self):
        def parse():
            words = self.spec.text().split()
            kind, values = words[0], [float(v) for v in words[1:]]
            if kind not in KINDS:
                raise ValueError(f"kinds are {KINDS}")
            rule = dict(kind=kind, size=self.size.value())
            if kind == "point":
                rule["point"] = values[:3]
            elif kind == "line":
                rule["a"], rule["b"] = values[:3], values[3:6]
            elif kind == "box":
                rule["lo"], rule["hi"] = values[:3], values[3:6]
            elif kind == "cylinder":
                rule["a"], rule["b"], rule["radius"] = (
                    values[:3],
                    values[3:6],
                    values[6],
                )
            else:
                raise ValueError("use the paint and derive buttons for that")
            return rule

        rule = self.attempt("read the source", parse)
        if rule is not None and self.run("sizes_add", rule):
            self.refresh()

    def paint(self):
        if self.run("sizes_paint", self.size.value()):
            self.refresh()

    def curvature(self):
        if self.run("sizes_curvature", self.angle.value()):
            self.refresh()

    def gaps(self):
        if self.run("sizes_gap", int(self.elements.value()), self.gap.value()):
            self.refresh()

    def remove(self):
        row = self.rules.currentRow()
        if row < 0:
            self.status.setText("Select a rule first")
        elif self.run("sizes_remove", row):
            self.refresh()

    def explain(self):
        report = self.attempt(
            "explain",
            lambda: self.session.sizes_explain(
                [float(v) for v in self.where.text().split()]
            ),
        )
        if report is not None:
            self.status.setText(
                f"Size {report['size']:.5g}, controlled by "
                f"{report['controlled_by'] or 'the background'}"
            )
        return report

    def apply(self):
        report = self.attempt("evaluate", self.session.sizes_apply)
        if report is not None:
            self.session.record("session.sizes_apply()")
            change = report["change"]
            self.status.setText(
                f"About {report['cells']} cells, {report['memory'] / 1e6:.3g} MB"
                + ("" if change is None else f", {change:+.1%} from the last recipe")
            )
        return report

    def translate(self):
        report = self.attempt(
            "translate",
            lambda: self.session.sizes_provider(self.provider.currentText()),
        )
        if report is not None:
            self.status.setText(
                "; ".join(report["unsupported"]) or "Every rule can be expressed"
            )
        return report

    def export(self, path=None):
        if not path:
            path, _ = QFileDialog.getSaveFileName(
                self, "Sizing recipe", "sizes.json", "JSON (*.json)"
            )
        if path and self.run("sizes_export", str(path)):
            self.status.setText(f"Wrote {path}")

    def refresh(self):
        state = self.session._sizes()
        fill_table(
            self.rules,
            [
                (i, r["name"], r["kind"], r.get("size", min(r.get("sizes", [0]))))
                for i, r in enumerate(state["rules"])
            ],
        )
