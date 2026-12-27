"""Ribbon previews, probes through layers, wall y+ and provider support."""

from __future__ import annotations

from PySide6.QtWidgets import QFormLayout

from .. import netgen_layers as nl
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
        layout = section(self.layout_, "Netgen layers on the CAD model")
        form = QFormLayout()
        layout.addLayout(form)
        self.walls_off = self.line("Excluded faces", "", "face ids, e.g. 0 1")
        self.mirrors = self.line("Symmetry faces", "", "face ids")
        self.strategy = self.combo("Where layers collide", nl.STRATEGIES)
        self.reduced = self.number("Reduced growth", 1.0, 0.1, 10.0, 3)
        self.size = self.number("Cell size (0: automatic)", 0.0, 0.0, 1e12, 4)
        form.addRow("Excluded faces", self.walls_off)
        form.addRow("Symmetry faces", self.mirrors)
        form.addRow("Collisions", self.strategy)
        form.addRow("Reduced growth", self.reduced)
        form.addRow("Cell size", self.size)
        self.netgen_button = self.button(layout, "Mesh with Netgen", self.netgen)
        self.finish()

    def netgen(self):
        def build():
            heights = _numbers(self.heights.text())
            roles = {int(v): "exclude" for v in _numbers(self.walls_off.text())}
            roles.update({int(v): "symmetry" for v in _numbers(self.mirrors.text())})
            return heights, roles

        parsed = self.attempt("read the settings", build)
        if parsed is None or not parsed[0]:
            return False
        heights, roles = parsed
        done = self.run(
            "netgen_layers",
            heights[0],
            len(heights),
            roles,
            growth=heights[1] / heights[0] if len(heights) > 1 else 1.0,
            strategy=self.strategy.currentText(),
            reduced_growth=self.reduced.value(),
            outward=self.side.currentText() == "outward",
            max_size=self.size.value(),
        )
        if done:
            self.status.setText("Netgen mesh added as a new document")
        return done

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
