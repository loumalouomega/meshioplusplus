"""Block topology: templates, edge counts, sheet edits, inspection and mesh."""

from __future__ import annotations

from PySide6.QtWidgets import QFileDialog, QFormLayout

from ..block_editor import CountConflict
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class BlockEditorDock(ToolDock):
    def __init__(self, window):
        super().__init__("Block editor", "blockEditorDock", window)
        layout = section(self.layout_, "Templates")
        form = QFormLayout()
        layout.addLayout(form)
        self.template = self.combo("Template", ("ogrid", "cgrid"))
        self.parameters = self.line("Template parameters", "0 0 1 2 4")
        form.addRow("Kind", self.template)
        form.addRow("O: cx cy rin rout sectors · C: r outer wake", self.parameters)
        self.template_button = self.button(layout, "Create template", self.create)

        layout = section(self.layout_, "Blocks")
        form = QFormLayout()
        layout.addLayout(form)
        self.block_name = self.line("Block name", "block")
        self.corners = self.line(
            "Corners", hint="x,y,z ; x,y,z ; x,y,z ; x,y,z (4 or 8 points)"
        )
        form.addRow("Name", self.block_name)
        form.addRow("Corners", self.corners)
        self.button(layout, "Add block", self.add_block)
        self.blocks = self.table(layout, "Blocks", ("Block", "Corner vertices"))

        layout = section(self.layout_, "Edges")
        self.edges = self.table(
            layout, "Edges", ("From", "To", "Count", "Bias", "Locked")
        )
        form = QFormLayout()
        layout.addLayout(form)
        self.count = self.number("Count", 4.0, 1.0, 100000.0, 0)
        self.bias = self.number("Bias", 1.0, 0.05, 20.0, 3)
        self.fraction = self.number("Split at", 0.5, 0.01, 0.99, 3)
        self.lock = self.combo("Lock", ("no", "yes"))
        for label, w in (
            ("Count", self.count),
            ("Bias", self.bias),
            ("Lock", self.lock),
            ("Split fraction", self.fraction),
        ):
            form.addRow(label, w)
        self.button(layout, "Set count on selected edge", self.set_count)
        self.button(layout, "Set bias on selected edge", self.set_bias)
        self.button(layout, "Split the sheet", self.split)
        self.button(layout, "Collapse the sheet", self.collapse)

        layout = section(self.layout_, "Inspect and mesh")
        self.button(layout, "Inspect interfaces", self.inspect)
        self.button(layout, "Build mesh", self.build)
        self.button(layout, "Export block diagram…", self.diagram)
        self.finish()

    def create(self):
        values = self.attempt(
            "read the template", lambda: [float(v) for v in self.parameters.text().split()]
        )
        if values is None:
            return
        kind = self.template.currentText()
        if kind == "ogrid":
            cx, cy, rin, rout, sectors = values
            ok = self.run("block_template", kind, (cx, cy), rin, rout, int(sectors))
        else:
            ok = self.run("block_template", kind, *values)
        if ok:
            self.refresh()

    def add_block(self):
        corners = self.attempt(
            "read the corners",
            lambda: [
                [float(v) for v in part.split(",")]
                for part in self.corners.text().split(";")
            ],
        )
        if corners and self.run("block_add", self.block_name.text(), corners):
            self.refresh()

    def edge(self):
        row = self.edges.currentRow()
        if row < 0:
            self.status.setText("Select an edge first")
            return None
        return int(self.edges.item(row, 0).text()), int(self.edges.item(row, 1).text())

    def set_count(self):
        edge = self.edge()
        if edge is None:
            return
        try:
            self.session.block_count(
                *edge, int(self.count.value()), self.lock.currentText() == "yes"
            )
        except CountConflict as exc:
            self.status.setText(str(exc))
            points = [
                self.session.blocks().stations(a, b) for a, b in exc.chain
            ]
            self.overlay(
                [p for path in points for p in (path[0], path[-1])],
                [(2 * i, 2 * i + 1) for i in range(len(points))],
                color=(1.0, 0.2, 0.2),
            )
            return
        except (ValueError, KeyError) as exc:
            self.status.setText(f"Cannot set the count: {exc}")
            return
        self.session.record(
            f"session.block_count({edge[0]}, {edge[1]}, {int(self.count.value())})"
        )
        self.refresh()
        self.status.setText("Count propagated along the chain")

    def set_bias(self):
        edge = self.edge()
        if edge and self.run("block_bias", *edge, bias=self.bias.value()):
            self.refresh()

    def split(self):
        edge = self.edge()
        if edge and self.run("block_split", *edge, self.fraction.value()):
            self.refresh()

    def collapse(self):
        edge = self.edge()
        if edge and self.run("block_collapse", *edge):
            self.refresh()

    def inspect(self):
        report = self.attempt("inspect", self.session.block_inspect)
        if report is not None:
            self.status.setText(
                f"{len(report['duplicates'])} duplicate point(s), "
                f"{len(report['hanging'])} hanging node(s), "
                f"{len(report['periodic'])} periodic mismatch(es), "
                f"singular vertices {report['singular_vertices']}"
            )
        return report

    def build(self):
        if self.run("block_mesh"):
            self.status.setText("Built the block mesh")

    def diagram(self, path=None):
        if not path:
            path, _ = QFileDialog.getSaveFileName(
                self, "Block diagram", "blocks.svg", "SVG (*.svg)"
            )
        if path and self.run("block_diagram", str(path)):
            self.status.setText(f"Wrote {path}")

    def refresh(self):
        blocking = self.session.blocks()
        fill_table(
            self.blocks,
            [(n, " ".join(map(str, ids))) for n, ids in blocking.blocks.items()],
        )
        fill_table(
            self.edges,
            [
                (
                    a,
                    b,
                    blocking.count(a, b),
                    blocking.spec(a, b).get("bias", 1.0),
                    "yes" if blocking.spec(a, b).get("locked") else "",
                )
                for a, b in sorted(blocking.edges())
            ],
        )
