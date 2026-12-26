"""Occurrences, mates, clearance and motion of an assembly."""

from __future__ import annotations

from PySide6.QtWidgets import QFormLayout

from ..assembly import MATE_KINDS
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


def _vector(text, what="vector"):
    values = [float(v) for v in text.replace(",", " ").split()]
    if len(values) != 3:
        raise ValueError(f"{what} needs three numbers")
    return values


class MatesDock(ToolDock):
    def __init__(self, window):
        super().__init__("Mates and motion", "matesDock", window)
        layout = section(self.layout_, "Components")
        form = QFormLayout()
        layout.addLayout(form)
        self.document_ = self.combo("Part document")
        self.definition = self.line("Definition name")
        self.occurrence = self.line("Occurrence name")
        self.grounded = self.combo("Grounded", ("no", "yes"))
        form.addRow("Document", self.document_)
        form.addRow("Definition", self.definition)
        form.addRow("Occurrence", self.occurrence)
        form.addRow("Grounded", self.grounded)
        self.define_button = self.button(layout, "Define part", self.define)
        self.button(layout, "Add occurrence", self.add)
        self.components = self.table(
            layout,
            "Components",
            ("Definition", "Occurrence", "Position", "State"),
        )

        layout = section(self.layout_, "Place selected")
        form = QFormLayout()
        layout.addLayout(form)
        self.translation = self.line("Translation", "0 0 0")
        self.axis = self.line("Rotation axis", "0 0 1")
        self.angle = self.number("Angle", 0.0, -360.0, 360.0, 3)
        self.pivot = self.line("Pivot", hint="x y z (default: centre)")
        self.copies = self.combo("Apply to", ("this occurrence", "every copy"))
        for label, widget in (
            ("Translate", self.translation),
            ("Axis", self.axis),
            ("Angle", self.angle),
            ("Pivot", self.pivot),
            ("Apply to", self.copies),
        ):
            form.addRow(label, widget)
        self.button(layout, "Move", self.move)
        self.button(layout, "Suppress or restore", lambda: self.flag("suppressed"))
        self.button(layout, "Show or hide", lambda: self.flag("visible"))
        self.button(layout, "Show assembly", lambda: self.run("asm_show"))

        layout = section(self.layout_, "Mates")
        form = QFormLayout()
        layout.addLayout(form)
        self.kind = self.combo("Mate kind", MATE_KINDS)
        self.first = self.line("First feature", hint="occ; x y z; nx ny nz")
        self.second = self.line("Second feature", hint="occ; x y z; nx ny nz")
        self.value = self.number("Offset or angle", 0.0, -1e9, 1e9)
        for label, widget in (
            ("Kind", self.kind),
            ("First", self.first),
            ("Second", self.second),
            ("Value", self.value),
        ):
            form.addRow(label, widget)
        self.button(layout, "Add mate and solve", self.mate)

        layout = section(self.layout_, "Clearance and motion")
        form = QFormLayout()
        layout.addLayout(form)
        self.tolerance = self.number("Tolerance", 0.001, 0.0, 1e6, 6)
        self.sweep_range = self.line("Sweep range", "0 90")
        form.addRow("Tolerance", self.tolerance)
        form.addRow("Sweep degrees", self.sweep_range)
        self.button(layout, "Check interference", self.interference)
        self.button(layout, "Sweep selected about axis and pivot", self.sweep)
        self.results = self.table(
            layout, "Clearances", ("Pair", "Kind", "Gap", "Method")
        )
        self.finish()
        self._interval = None

    def define(self):
        name = self.definition.text() or self.document_.currentText()
        if self.run("asm_define", name, self.document_.currentText()):
            self.definition.setText(name)
            self.status.setText(f"Defined {name}")

    def add(self):
        if self.run(
            "asm_add",
            self.occurrence.text(),
            self.definition.text(),
            grounded=self.grounded.currentText() == "yes",
        ):
            self.refresh()

    def selected(self):
        row = self.components.currentRow()
        if row < 0:
            self.status.setText("Select an occurrence first")
            return None
        return self.components.item(row, 1).text()

    def move(self):
        name = self.selected()
        if name is None:
            return
        args = self.attempt(
            "read the move",
            lambda: (
                _vector(self.translation.text(), "translation"),
                _vector(self.axis.text(), "axis"),
                _vector(self.pivot.text(), "pivot") if self.pivot.text() else None,
            ),
        )
        if args and self.run(
            "asm_move",
            name,
            args[0],
            args[1],
            self.angle.value(),
            args[2],
            every_copy=self.copies.currentText() == "every copy",
        ):
            self.refresh()

    def flag(self, key):
        name = self.selected()
        if name is None:
            return
        value = not self.session.assembly().occurrences[name][key]
        if self.run("asm_flags", name, **{key: value}):
            self.refresh()

    def _feature(self, text):
        occ, point, direction = (p.strip() for p in text.split(";"))
        return (occ, _vector(point, "point"), _vector(direction, "direction"))

    def mate(self):
        sides = self.attempt(
            "read the features",
            lambda: (
                self._feature(self.first.text()),
                self._feature(self.second.text()),
            ),
        )
        if sides is None:
            return
        report = self.attempt(
            "mate",
            lambda: self.session.asm_mate(
                self.kind.currentText(), *sides, value=self.value.value()
            ),
        )
        if report is not None:
            self.session.record(
                f"session.asm_mate({self.kind.currentText()!r}, {sides[0]!r}, "
                f"{sides[1]!r}, value={self.value.value()!r})"
            )
            motions = "; ".join(f"{n} {how}" for n, how, _ in report["free_motion"])
            self.status.setText(
                f"{report['dof']} degree(s) of freedom, {report['redundant']} "
                f"redundant; {motions}"
            )
            self.refresh()

    def interference(self):
        found = self.attempt(
            "check",
            lambda: self.session.asm_interference(self.tolerance.value()),
        )
        if found is not None:
            fill_table(
                self.results,
                [
                    (" / ".join(r["pair"]), r["kind"], f"{r['value']:.6g}", r["method"])
                    for r in found
                ],
            )
            self.status.setText(f"{len(found)} close pair(s)")
        return found

    def sweep(self):
        name = self.selected()
        if name is None:
            return None
        args = self.attempt(
            "read the sweep",
            lambda: (
                _vector(self.pivot.text() or "0 0 0", "pivot"),
                _vector(self.axis.text(), "axis"),
                [float(v) for v in self.sweep_range.text().split()],
            ),
        )
        if not args:
            return None
        report = self.attempt(
            "sweep",
            lambda: self.session.asm_sweep(name, args[0], args[1], *args[2]),
        )
        if report is None:
            return None
        if report["collided"]:
            lo, hi = report["interval"]
            self.sweep_range.setText(f"{lo:.6g} {hi:.6g}")
            self.status.setText(
                f"First collision near {report['stop_param']:.4g} degrees; "
                "sweep again to refine the interval"
            )
        else:
            self.status.setText("No collision in the range")
        return report

    def refresh(self):
        self.sync_documents(self.document_)
        rows = []
        for definition, items in self.session.asm_browser().items():
            for o in items:
                state = [
                    k
                    for k, on in (
                        ("hidden", not o["visible"]),
                        ("suppressed", o["suppressed"]),
                        ("grounded", o["grounded"]),
                    )
                    if on
                ]
                rows.append(
                    (
                        definition,
                        o["name"],
                        " ".join(f"{v:.4g}" for v in o["translation"]),
                        ", ".join(state),
                    )
                )
        fill_table(self.components, rows)
