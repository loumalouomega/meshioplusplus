"""Docks of the physics helpers that need forms, plots and overlays
(roadmap 20.24, 20.25, 20.27, 20.28 and 20.29)."""

from __future__ import annotations

import csv
import io

import numpy as np
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QComboBox, QFormLayout, QLabel, QWidget

from .. import flow_thermal as ft
from .. import geometry_holes as gh
from .. import load_schedule as ls
from .. import material_tables as mt
from .. import problem_schema as ps
from .dock_kit import ToolDock, fill_table
from .plots import Plot
from .tool_panels import section


class ProblemSchemaDock(ToolDock):
    """A generated form: hidden controls say why, required fields name the
    entity they apply to."""

    def __init__(self, window):
        super().__init__("Problem form", "problemSchemaDock", window)
        self.schema = ps.HEAT
        self.inputs: dict = {}
        self.form_box = QWidget()
        self.form = QFormLayout(self.form_box)
        self.layout_.addWidget(self.form_box)
        for field in self.schema["fields"]:
            self._add_field(field)
        self.reasons = QLabel()
        self.reasons.setWordWrap(True)
        self.layout_.addWidget(self.reasons)
        layout = section(self.layout_, "Solver support and export")
        self.solver = self.combo("Solver release", tuple(ps.SOLVERS))
        layout.addWidget(self.solver)
        self.matrix = self.table(
            layout, "Support matrix", ("Solver", "Category", "Name", "State")
        )
        self.previous = self.editor(
            "Current deck", "paste the deck to compare with", 90
        )
        layout.addWidget(self.previous)
        self.diff = self.editor("Deck changes", "", 120)
        self.diff.setReadOnly(True)
        layout.addWidget(self.diff)
        self.run_button = self.button(layout, "Preview deck changes", self.preview_deck)
        layout = section(self.layout_, "Older cases")
        self.old_case = self.editor("Saved case", '{"version": 1, "values": {}}', 60)
        layout.addWidget(self.old_case)
        self.button(layout, "Preview migration", self.migrate)
        self.button(layout, "Apply migration to form", self.apply_migration)
        self.solver.currentTextChanged.connect(lambda _: self.update_form())
        self.finish()
        self.update_form()

    def _add_field(self, field):
        name = field["name"]
        if field.get("type") == "choice":
            box = QComboBox()
            box.addItems(field["choices"])
            box.currentTextChanged.connect(lambda _: self.update_form())
        else:
            box = self.line(name, "", field.get("help", ""))
            box.textChanged.connect(lambda _: self.update_form())
        box.setAccessibleName(name)
        box.setToolTip(field.get("help", ""))
        self.inputs[name] = box
        required = " *" if field.get("required") else ""
        label = f"{name}{required} [{field.get('entity', '')}]"
        self.form.addRow(label, box)

    def values(self) -> dict:
        out = {}
        for field in self.schema["fields"]:
            box = self.inputs[field["name"]]
            text = (
                box.currentText() if isinstance(box, QComboBox) else box.text().strip()
            )
            if text:
                out[field["name"]] = (
                    text if field.get("type") == "choice" else float(text)
                )
        return out

    def update_form(self):
        try:
            values = self.values()
        except ValueError:
            self.status.setText("Enter numbers in the value fields")
            return
        state = ps.form(self.schema, values)
        for field in self.schema["fields"]:
            box = self.inputs[field["name"]]
            shown = field["name"] in state["visible"]
            box.setVisible(shown)
            label = self.form.labelForField(box)
            if label is not None:
                label.setVisible(shown)
        self.reasons.setText(
            "\n".join(f"{k}: {v}" for k, v in state["hidden_reasons"].items())
        )
        features = [
            f["feature"]
            for f in self.schema["fields"]
            if f["name"] in state["visible"] and "feature" in f
        ]
        fill_table(self.matrix, ps.matrix(sorted(set(features))))
        bad = ps.support(self.schema, values, self.solver.currentText())["unsupported"]
        parts = state["errors"] + [f"{b['field']} is {b['state']}" for b in bad]
        self.status.setText("; ".join(parts) or "Ready to export")

    def preview_deck(self):
        text = self.attempt(
            "export",
            lambda: ps.deck_diff(
                self.schema, self.values(), self.previous.toPlainText()
            ),
        )
        if text is not None:
            self.diff.setPlainText(text or "No changes")
        return text

    def migrate(self):
        import json

        out = self.attempt(
            "preview the migration",
            lambda: ps.migration_preview(
                self.schema, json.loads(self.old_case.toPlainText())
            ),
        )
        if out is not None:
            self.diff.setPlainText("\n".join(out["notes"]) or "Nothing to change")
            self._migrated = out
        return out

    def apply_migration(self):
        out = getattr(self, "_migrated", None)
        if out is None:
            self.status.setText("Preview the migration first")
            return
        for name, value in out["values"].items():
            box = self.inputs.get(name)
            if isinstance(box, QComboBox):
                box.setCurrentText(str(value))
            elif box is not None:
                box.setText(str(value))


class MaterialTableDock(ToolDock):
    """Tables with a plot, elastic checks and material frames on a model."""

    def __init__(self, window):
        super().__init__("Material tables", "materialTableDock", window)
        layout = section(self.layout_, "Tabulated law")
        self.text = self.editor("Table CSV", "axis,value header then rows", 110)
        self.text.setPlainText("T,E\n20,210000\n100,200000\n200,190000")
        layout.addWidget(self.text)
        form = QFormLayout()
        layout.addLayout(form)
        self.unit = self.line("Axis unit", "C")
        self.revision = self.line("Source revision", "")
        self.policy = self.combo("Outside the table", ("reject", "clamp", "extend"))
        self.query = self.number("Evaluate at", 60.0, -1e12, 1e12, 4)
        for label, w in (
            ("Unit", self.unit),
            ("Revision", self.revision),
            ("Policy", self.policy),
            ("Evaluate at", self.query),
        ):
            form.addRow(label, w)
        self.run_button = self.button(layout, "Plot and check", self.plot_table)
        self.chart = Plot("Table and interpolation", 160)
        layout.addWidget(self.chart)

        layout = section(self.layout_, "Orthotropic solid")
        self.constants = self.line(
            "Constants",
            "140e3 10e3 10e3 5e3 5e3 3e3 0.3 0.3 0.4",
            "E1 E2 E3 G12 G13 G23 nu12 nu13 nu23",
        )
        layout.addWidget(self.constants)
        self.button(layout, "Check stiffness", self.check_stiffness)

        layout = section(self.layout_, "Frames on the model")
        self.method = self.combo(
            "Frame source", ("cylinder", "reference edge", "direction field")
        )
        self.axis = self.line(
            "Axis or edge nodes",
            "0 0 1",
            "axis x y z, two node ids, or a vector cell field",
        )
        layout.addWidget(self.method)
        layout.addWidget(self.axis)
        self.button(layout, "Draw frames", self.draw_frames)
        self.finish()

    def plot_table(self):
        def build():
            table = mt.Table.from_csv(
                self.text.toPlainText(),
                unit=self.unit.text(),
                revision=self.revision.text(),
                policy=self.policy.currentText(),
            )
            return table, table.problems()

        out = self.attempt("read the table", build)
        if out is None:
            return None
        table, problems = out
        span = table.x.max() - table.x.min()
        grid = np.linspace(table.x.min() - 0.2 * span, table.x.max() + 0.2 * span, 120)
        curve = []
        for x in grid:
            try:
                curve.append(float(table.at(x)))
            except ValueError:
                curve.append(float("nan"))
        self.chart.set_data(
            [
                ("raw", table.x, table.y, "points"),
                ("interpolated", grid, curve, "line"),
            ],
            x_label=f"{table.axis} {table.unit}",
            y_label=table.value,
        )
        try:
            value = f"{float(table.at(self.query.value())):.6g}"
        except ValueError as exc:
            value = str(exc)
        self.status.setText(
            f"at {self.query.value():g}: {value}; "
            + ("; ".join(problems) or "no problems")
        )
        return table

    def check_stiffness(self):
        values = self.attempt(
            "read constants", lambda: [float(v) for v in self.constants.text().split()]
        )
        if values is None or len(values) != 9:
            self.status.setText("Nine constants are needed")
            return None
        out = self.session.orthotropic_check(
            **dict(
                zip(
                    ("E1", "E2", "E3", "G12", "G13", "G23", "nu12", "nu13", "nu23"),
                    values,
                )
            )
        )
        self.status.setText(
            "Valid stiffness" if out["valid"] else "; ".join(out["errors"])
        )
        return out

    def draw_frames(self):
        def build():
            mesh = self.session.document().mesh
            pts = np.asarray(mesh.points, float)
            pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])))
            cells = [row for b in mesh.cells if b.dim >= 2 for row in b.data]
            centres = np.array([pts[r].mean(axis=0) for r in cells])
            if self.method.currentText() == "direction field":
                field = mesh.cell_data[self.axis.text().strip()]
                t = np.concatenate(
                    [
                        np.asarray(v, float)
                        for v, b in zip(field, mesh.cells)
                        if b.dim >= 2
                    ]
                )
                length = np.linalg.norm(t, axis=1)
                ok = length > 0
                t = np.where(ok[:, None], t / np.where(ok, length, 1)[:, None], np.nan)
                return centres, t, np.flatnonzero(~ok).tolist()
            values = [float(v) for v in self.axis.text().split()]
            if self.method.currentText() == "cylinder":
                frames = mt.wrap_frames(centres, values)
                return centres, frames["frames"]["tangent"], frames["degenerate"]
            normals = []
            for r in cells:
                n = np.cross(pts[r[1]] - pts[r[0]], pts[r[2]] - pts[r[0]])
                normals.append(n / max(np.linalg.norm(n), 1e-30))
            t = gh.edge_frames(pts, cells, [int(v) for v in values], normals)
            return centres, t, np.flatnonzero(np.isnan(t[:, 0])).tolist()

        out = self.attempt("draw frames", build)
        if out is None:
            return None
        centres, tangent, degenerate = out
        length = (
            0.3
            * float(np.ptp(centres, axis=0).max() or 1)
            / max(len(centres) ** 0.5, 1)
        )
        ends = centres + length * np.nan_to_num(tangent)
        self.overlay(
            list(centres) + list(ends),
            [(i, i + len(centres)) for i in range(len(centres))],
            color=(0.1, 0.5, 0.9),
        )
        self.status.setText(f"{len(centres)} frames, {len(degenerate)} degenerate")
        return out


class LoadScheduleDock(ToolDock):
    """Knots that can be dragged, stage boundaries and animated arrows."""

    def __init__(self, window):
        super().__init__("Load schedule", "loadScheduleDock", window)
        layout = section(self.layout_, "Function")
        self.name = self.line("Name", "F")
        self.knots = self.editor("Knots", "time value per line", 90)
        self.knots.setPlainText("0 0\n1 100\n2 100\n3 0")
        self.outside = self.combo("Outside", ("hold", "zero", "reject"))
        for w in (self.name, self.knots, self.outside):
            layout.addWidget(w)
        self.run_button = self.button(layout, "Plot", self.plot_knots)
        self.chart = Plot("Load function (drag knots)", 180)
        self.chart.point_moved.connect(self.knot_moved)
        layout.addWidget(self.chart)
        layout = section(self.layout_, "Scrub")
        self.stages = self.line("Stage boundaries", "0 1 2 3")
        self.time = self.number("Time", 1.0, -1e12, 1e12, 4)
        layout.addWidget(self.stages)
        layout.addWidget(self.time)
        self.button(layout, "Previous boundary", lambda: self.step(-1))
        self.button(layout, "Next boundary", lambda: self.step(1))
        self.direction = self.line("Load direction", "0 0 -1")
        self.at = self.line("Apply at", "0 0 0", "point the arrow starts at")
        layout.addWidget(self.direction)
        layout.addWidget(self.at)
        self.animate_button = self.button(layout, "Animate arrow", self.animate)
        layout = section(self.layout_, "Audit")
        self.deck = self.editor("Deck amplitude", "time value per line", 70)
        layout.addWidget(self.deck)
        self.button(layout, "Compare with deck", self.audit)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.frames: list = []
        self.time.valueChanged.connect(lambda _: self.show_time())
        self.finish()
        self.plot_knots()

    def parse(self, text):
        return [
            tuple(float(v) for v in line.split())
            for line in text.splitlines()
            if line.strip()
        ]

    def function(self):
        return ls.Knots(
            self.parse(self.knots.toPlainText()), self.outside.currentText()
        )

    def plot_knots(self):
        f = self.attempt("read the knots", self.function)
        if f is None:
            return None
        times = [t for t, _ in f.knots]
        self.chart.set_data(
            [(self.name.text(), times, [v for _, v in f.knots], "line")],
            draggable=(0,),
            x_label="time",
        )
        jumps = f.jumps()
        self.status.setText(f"Jumps at {jumps}" if jumps else "Continuous")
        return f

    def knot_moved(self, _series, index, t, v):
        knots = self.parse(self.knots.toPlainText())
        knots[index] = (round(t, 4), round(v, 4))
        self.knots.setPlainText("\n".join(f"{a:g} {b:g}" for a, b in sorted(knots)))
        self.plot_knots()

    def step(self, direction):
        from ..load_functions import nearest_boundary

        bounds = [float(v) for v in self.stages.text().split()]
        self.time.setValue(nearest_boundary(bounds, self.time.value(), direction))

    def show_time(self):
        f = self.attempt("read the knots", self.function)
        if f is not None:
            self.status.setText(
                f"{self.name.text()}({self.time.value():g}) = {f(self.time.value()):.6g}"
            )

    def animate(self):
        if self.timer.isActive():
            self.timer.stop()
            self.overlay()
            return None

        def build():
            f = self.function()
            times = np.linspace(f.knots[0][0], f.knots[-1][0], 40)
            return ls.direction_frames(
                [float(v) for v in self.direction.text().split()], f, times
            )

        frames = self.attempt("animate", build)
        if frames is None:
            return None
        self.frames, self._k = frames, 0
        self.timer.start(80)
        return frames

    def tick(self):
        t, vector = self.frames[self._k % len(self.frames)]
        self._k += 1
        origin = np.array([float(v) for v in self.at.text().split()])
        peak = max(np.linalg.norm(v) for _, v in self.frames) or 1.0
        self.overlay([origin, origin + np.array(vector) / peak], [(0, 1)])
        self.status.setText(f"t = {t:.3g}, |F| = {np.linalg.norm(vector):.4g}")

    def audit(self):
        def compare():
            deck = {self.name.text(): self.parse(self.deck.toPlainText())}
            f = self.function()
            times = [t for t, _ in f.knots]
            return ls.audit_against_deck({self.name.text(): f}, deck, times)

        diffs = self.attempt("compare", compare)
        if diffs is not None:
            self.status.setText(
                f"{len(diffs)} difference(s)" if diffs else "Deck matches"
            )
        return diffs


class ConnectionsDesignDock(ToolDock):
    """Holes of the model, aligned pairs, the deck and result channels."""

    def __init__(self, window):
        super().__init__("Connections", "fastenerDesignDock", window)
        layout = section(self.layout_, "Holes of the active model")
        self.tolerance = self.number("Offset tolerance", 0.05, 0.0, 1e9, 4)
        layout.addWidget(self.tolerance)
        self.run_button = self.button(layout, "Find holes and pairs", self.match)
        self.pairs = self.table(
            layout, "Pairs", ("Name", "Holes", "Separation", "Offset", "Diameter")
        )
        self.released = self.line("Released DOF", "rz")
        self.preload = self.number("Preload", 1000.0, 0.0, 1e12, 2)
        self.stage = self.line("Activation stage", "clamp")
        self.footprint = self.combo("Footprint", ("hole edge", "washer", "distributed"))
        for w in (self.released, self.preload, self.stage, self.footprint):
            layout.addWidget(w)
        self.button(layout, "Write deck lines", self.deck)
        self.deck_text = self.editor("Deck lines", "", 110)
        self.deck_text.setReadOnly(True)
        layout.addWidget(self.deck_text)
        layout = section(self.layout_, "Opposed pads")
        self.gap = self.number("Largest gap", 1.0, 0.0, 1e12, 4)
        layout.addWidget(self.gap)
        self.button(layout, "Find pads", self.find_pads)
        self.pad_table = self.table(layout, "Pads", ("Name", "Gap", "Offset"))
        layout = section(self.layout_, "Result channels")
        self.history = self.editor("Force history CSV", "fastener,time,fx,fy,fz", 80)
        layout.addWidget(self.history)
        self.button(layout, "Plot channels", self.plot_channels)
        self.chart = Plot("Axial force and shear", 150)
        layout.addWidget(self.chart)
        self.fasteners: list = []
        self.holes: list = []
        self.finish()

    def match(self):
        def build():
            mesh = self.session.document().mesh
            cells = [list(r) for b in mesh.cells if b.dim == 2 for r in b.data]
            holes = gh.circular_holes(mesh.points, cells)
            return holes, self.session.bolt_pattern(
                holes, offset_tol=self.tolerance.value()
            )

        out = self.attempt("find holes", build)
        if out is None:
            return None
        self.holes, found = out
        fill_table(
            self.pairs,
            [
                (
                    p["name"],
                    "+".join(p["pair"]),
                    p["separation"],
                    p["offset"],
                    p["diameter_diff"],
                )
                for p in found["aligned"]
            ],
        )
        self._found = found
        self.status.setText(
            f"{len(self.holes)} hole(s), {len(found['aligned'])} pair(s), excluded {', '.join(found['excluded']) or 'none'}"
        )
        return found

    def deck(self):
        from .. import fastener_design as fd

        def build():
            names = {h["name"]: h["nodes"] for h in self.holes}
            self.fasteners = [
                fd.define_fastener(
                    p["name"],
                    (names[p["pair"][0]][0] + 1, names[p["pair"][1]][0] + 1),
                    preload_force=self.preload.value(),
                    stage=self.stage.text(),
                    released=self.released.text().split(),
                    footprint=self.footprint.currentText(),
                )
                for p in self._found["aligned"]
            ]
            return self.session.fastener_deck(self.fasteners)

        out = self.attempt("write the deck", build)
        if out is not None:
            self.deck_text.setPlainText(out["deck"])
            self.status.setText("; ".join(out["problems"]) or "No conflicts")
        return out

    def find_pads(self):
        out = self.attempt(
            "find pads",
            lambda: self.session.pad_pairs(self.gap.value(), self.gap.value()),
        )
        if out is None:
            return None
        fill_table(self.pad_table, [(p["name"], p["gap"], p["offset"]) for p in out])
        ends = [c for p in out for c in p["centres"]]
        if ends:
            self.overlay(ends, [(2 * i, 2 * i + 1) for i in range(len(out))])
        else:
            self.overlay()
        self.status.setText(f"{len(out)} opposed pad pair(s)")
        return out

    def plot_channels(self):
        def build():
            history: dict = {}
            for row in csv.reader(io.StringIO(self.history.toPlainText())):
                if row and row[0] != "fastener":
                    history.setdefault(row[0], []).append([float(v) for v in row[1:]])
            return self.session.fastener_channels(self.fasteners, history)

        out = self.attempt("read the history", build)
        if out is None:
            return None
        series = []
        for name, c in out.items():
            series += [
                (f"{name} axial", c["time"], c["axial"], "line"),
                (f"{name} shear", c["time"], c["shear"], "line"),
            ]
        self.chart.set_data(series, x_label="time")
        return out


class FlowThermalDock(ToolDock):
    """Inlet profiles on the selected patch, coverage and the balance."""

    def __init__(self, window):
        super().__init__("Thermal and flow case", "flowThermalDock", window)
        layout = section(self.layout_, "Inlet patch")
        self.kind = self.combo("Patch kind", ("inlet", "outlet", "wall", "symmetry"))
        self.patch_solver = self.combo("Solver release", tuple(ft.UNAVAILABLE))
        layout.addWidget(self.patch_solver)
        self.patch_solver.currentTextChanged.connect(lambda _: self.describe())
        self.controls = QLabel()
        self.controls.setWordWrap(True)
        layout.addWidget(self.kind)
        layout.addWidget(self.controls)
        self.axis = self.combo("Profile coordinate", ("x", "y", "z"))
        self.profile = self.editor("Profile", "coordinate value per line", 80)
        self.profile.setPlainText("0 0\n0.5 1\n1 0")
        self.shift = self.number("Shift", 0.0, -1e12, 1e12, 4)
        for label, w in (
            ("Coordinate", self.axis),
            ("Profile", self.profile),
            ("Shift", self.shift),
        ):
            layout.addWidget(QLabel(label))
            layout.addWidget(w)
        self.run_button = self.button(
            layout, "Preview on working selection", self.preview
        )
        self.button(layout, "Store on patch nodes", self.apply)
        self.chart = Plot("Profile and patch nodes", 160)
        layout.addWidget(self.chart)
        layout = section(self.layout_, "Heat sources and films")
        self.condition = self.combo(
            "Condition", ("heat generation", "film", "ambient schedule")
        )
        self.value = self.line(
            "Value", "1000", "a number, or time value pairs for a schedule"
        )
        self.unit = self.combo("Temperature unit", ("K", "C", "F"))
        for w in (self.condition, self.value, self.unit):
            layout.addWidget(w)
        self.button(layout, "Add to working selection", self.add_condition)
        layout = section(self.layout_, "Balance")
        self.fluxes = self.editor("Fluxes", "patch value per line", 80)
        self.fluxes.setPlainText("inlet 1\noutlet -1")
        layout.addWidget(self.fluxes)
        self.button(layout, "Balance", self.balance)
        self.kind.currentTextChanged.connect(lambda _: self.describe())
        self.describe()
        self.finish()
        self.mapping = None

    def describe(self):
        out = ft.patch_conditions(
            self.kind.currentText(), self.patch_solver.currentText()
        )
        text = f"{', '.join(out['controls']) or 'no inputs'} ({out['normal']})"
        if out["hidden"]:
            text += f"; hidden for this release: {', '.join(out['hidden'])}"
        self.controls.setText(text)

    def patch_nodes(self):
        mesh = self.session.document().mesh
        cells = self.session.working_selection()
        rows = [r for b in mesh.cells for r in b.data]
        if not cells:
            raise ValueError("select the patch cells first")
        return mesh, sorted({int(n) for i in cells for n in rows[i]})

    def preview(self):
        def build():
            mesh, nodes = self.patch_nodes()
            coord = np.asarray(mesh.points, float)[
                nodes, "xyz".index(self.axis.currentText())
            ]
            table = [
                tuple(float(v) for v in line.split())
                for line in self.profile.toPlainText().splitlines()
                if line.strip()
            ]
            x, v = zip(*table)
            out = ft.map_inlet(coord, x, v, shift=self.shift.value())
            return nodes, coord, x, v, out

        out = self.attempt("map the profile", build)
        if out is None:
            return None
        nodes, coord, x, v, mapped = out
        self.mapping = (nodes, mapped)
        shift = self.shift.value()
        lo, hi = min(x) + shift, max(x) + shift
        shaded = [(float(coord.min()), lo)] if coord.min() < lo else []
        shaded += [(hi, float(coord.max()))] if coord.max() > hi else []
        self.chart.set_data(
            [
                ("profile", np.asarray(x) + shift, v, "line"),
                ("nodes", coord, mapped["values"], "points"),
            ],
            shaded=shaded,
        )
        self.status.setText(
            f"{len(mapped['uncovered'])} uncovered node(s), coverage {mapped['coverage']:.0%}; "
            f"flow {mapped['flow']:.4g} (unshifted {mapped['flow_without_shift']:.4g})"
        )
        return mapped

    def apply(self):
        if self.mapping is None:
            self.status.setText("Preview the mapping first")
            return
        nodes, mapped = self.mapping
        # Uncovered nodes have no value; they stay NaN in the stored field.
        covered = [
            (n, float(v)) for n, v in zip(nodes, mapped["values"]) if np.isfinite(v)
        ]
        if not covered:
            self.status.setText("No patch node is covered by the profile")
            return
        kept, values = map(list, zip(*covered))
        if self.run("set_patch_values", "inlet_velocity", kept, values):
            self.status.setText("Stored inlet_velocity on the patch nodes")

    def add_condition(self):
        out = self.attempt(
            "add the condition",
            lambda: self.session.thermal_condition(
                self.condition.currentText(),
                [float(v) for v in self.value.text().split()],
                self.unit.currentText(),
            ),
        )
        if out is not None:
            self.status.setText(
                f"{out['condition']} on {len(out['cells'])} cell(s): {out['value']}"
            )
        return out

    def balance(self):
        def build():
            rows = []
            for line in self.fluxes.toPlainText().splitlines():
                parts = line.split()
                if parts:
                    rows.append(
                        dict(
                            patch=parts[0],
                            value=float(parts[1]) if len(parts) > 1 else None,
                        )
                    )
            return self.session.mass_balance(rows)

        out = self.attempt("balance", build)
        if out is not None:
            self.status.setText(
                f"in {out['total_in']:.4g}, out {out['total_out']:.4g}, "
                + (
                    "balanced"
                    if out["balanced"]
                    else f"imbalance {out['relative_imbalance']:.2%}, missing {out['missing_patches']}"
                )
            )
        return out


__all__ = [
    "ConnectionsDesignDock",
    "FlowThermalDock",
    "LoadScheduleDock",
    "MaterialTableDock",
    "ProblemSchemaDock",
]
