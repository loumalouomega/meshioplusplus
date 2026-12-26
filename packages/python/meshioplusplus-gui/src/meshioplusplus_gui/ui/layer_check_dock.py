"""Ribbon previews, probes through layers, wall y+ and provider support."""

from __future__ import annotations

from PySide6.QtWidgets import QFormLayout

from .dock_kit import ToolDock
from .tool_panels import section


def _numbers(text):
    return [float(v) for v in text.replace(",", " ").split()]


class LayerCheckDock(ToolDock):
    def __init__(self, window):
        super().__init__("Layer inspection", "layerCheckDock", window)
        layout = section(self.layout_, "Corner and channel preview")
        form = QFormLayout()
        layout.addLayout(form)
        self.plane = self.line("Section plane", "0 0 0  0 0 1")
        self.heights = self.line("Layer heights", "0.05 0.06 0.072")
        self.side = self.combo("Grow", ("inward", "outward"))
        form.addRow("Origin and normal", self.plane)
        form.addRow("Heights", self.heights)
        form.addRow("Direction", self.side)
        self.preview_button = self.button(layout, "Preview ribbons", self.ribbons)

        layout = section(self.layout_, "Section through the mesh")
        form = QFormLayout()
        layout.addLayout(form)
        self.ray = self.line("Ray", "0 0 0  0 0 1")
        form.addRow("Origin and direction", self.ray)
        self.button(layout, "Count layers along the ray", self.probe)

        layout = section(self.layout_, "Solver wall y+ and providers")
        form = QFormLayout()
        layout.addLayout(form)
        self.field = self.line("y+ field", "yplus")
        self.target = self.number("Target y+", 30.0, 1e-9, 1e6)
        self.provider = self.combo("Provider", ("native", "netgen", "mmg"))
        form.addRow("Field", self.field)
        form.addRow("Target", self.target)
        form.addRow("Provider", self.provider)
        self.button(layout, "Compare y+ with target", self.yplus)
        self.button(layout, "Check provider support", self.support)
        self.finish()

    def ribbons(self):
        parsed = self.attempt(
            "read the section",
            lambda: (_numbers(self.plane.text()), _numbers(self.heights.text())),
        )
        if parsed is None:
            return None
        plane, heights = parsed
        report = self.attempt(
            "preview",
            lambda: self.session.layer_ribbons(
                plane[:3], plane[3:6], heights, self.side.currentText() == "inward"
            ),
        )
        if report is None:
            return None
        hit = report["collision"]
        self.status.setText(
            "No layer folds"
            if hit is None
            else f"Layer {hit['layer']} folds near "
            f"{[round(v, 4) for v in hit['point']]}"
        )
        return report

    def probe(self):
        values = self.attempt("read the ray", lambda: _numbers(self.ray.text()))
        if values is None:
            return None
        report = self.attempt(
            "probe", lambda: self.session.probe_layers(values[:3], values[3:6])
        )
        if report is not None:
            self.status.setText(
                f"{report['count']} layer(s), total {report['total']:.5g}: "
                + " ".join(f"{h:.4g}" for h in report["heights"][:8])
            )
        return report

    def yplus(self):
        report = self.attempt(
            "compare",
            lambda: self.session.wall_yplus(self.field.text(), self.target.value()),
        )
        if report is not None:
            self.status.setText(
                f"y+ {report['minimum']:.3g} to {report['maximum']:.3g} (mean "
                f"{report['mean']:.3g}); {report['above']:.0%} above and "
                f"{report['below']:.0%} below target"
            )
        return report

    def support(self):
        heights = self.attempt("read heights", lambda: _numbers(self.heights.text()))
        if not heights:
            return None
        report = self.attempt(
            "check",
            lambda: self.session.layer_provider_options(
                self.provider.currentText(),
                heights[0],
                heights[1] / heights[0] if len(heights) > 1 else 1.0,
                len(heights),
            ),
        )
        if report is not None:
            self.status.setText("; ".join(report["unsupported"]) or "Supported")
        return report
