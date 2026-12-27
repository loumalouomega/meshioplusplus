"""Docks of the analysis helpers that need text views, plots and selection
(roadmap 20.30 to 20.34 and 20.42)."""

from __future__ import annotations

import json

import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QColor, QTextCursor, QTextFormat
from PySide6.QtWidgets import (
    QCheckBox,
    QCompleter,
    QFileDialog,
    QFormLayout,
    QPlainTextEdit,
    QTextEdit,
    QTreeWidget,
    QTreeWidgetItem,
)

from .. import deck_audit as da
from .. import design_study as ds
from .. import large_models as lm
from .. import sample_inspect as si
from .. import study_binding as sb
from ..calculator import unit_dimension
from .dock_kit import ToolDock, fill_table
from .plots import Parallel, Plot
from .tool_panels import section

_COLOURS = {
    "editable": "#e6f4ea",
    "preserved_verbatim": "#fff4d6",
    "unsupported": "#fde2e0",
}


class DeckAuditDock(ToolDock):
    """Include tree, searchable text with record states and selection of the
    entities a line names."""

    def __init__(self, window):
        super().__init__("Deck audit", "deckAuditDock", window)
        self.path = self.line("Case file", "", "path to the main .inp")
        self.layout_.addWidget(self.path)
        self.run_button = self.button(self.layout_, "Open deck…", self.open_deck)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Include file"])
        self.tree.setMaximumHeight(110)
        self.tree.setAccessibleName("Include tree")
        self.tree.itemClicked.connect(lambda item, _: self.show_file(item.text(0)))
        self.layout_.addWidget(self.tree)
        self.search = self.line("Find text", "")
        self.layout_.addWidget(self.search)
        self.button(self.layout_, "Find next", self.find_next)
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setAccessibleName("Deck text")
        self.text.setMinimumHeight(180)
        self.text.cursorPositionChanged.connect(self.line_clicked)
        self.layout_.addWidget(self.text)
        self.records = self.table(
            self.layout_, "Records", ("Keyword", "File", "Line", "State")
        )
        self.numbering = self.table(
            self.layout_, "Numbering", ("Deck node", "Model node")
        )
        layout = section(self.layout_, "Compare and rewrite")
        self.other = self.line("Other case", "", "deck to compare with")
        layout.addWidget(self.other)
        self.renumbering = QCheckBox("Ignore renumbering")
        self.renumbering.setChecked(True)
        layout.addWidget(self.renumbering)
        self.button(layout, "Compare", self.compare)
        self.changes = self.table(
            layout, "Changes", ("Kind", "Name", "Before", "After")
        )
        self.button(layout, "Save rewritten copy…", self.save_rewrite)
        self.loaded = None
        self.current = None
        self.confirmed_loss = False
        self.finish()

    def open_deck(self, path=None):
        path = path or self.path.text()
        if not path:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open deck", "", "Decks (*.inp *.dat);;All (*)"
            )
        out = self.attempt("open the deck", lambda: da.include_tree(path))
        if out is None:
            return None
        from pathlib import Path

        self.path.setText(str(path))
        self.root = Path(path).resolve().parent
        self.loaded = out
        self.tree.clear()

        def add(parent, node):
            item = QTreeWidgetItem([node["file"]])
            (
                parent.addTopLevelItem(item)
                if parent is self.tree
                else parent.addChild(item)
            )
            for child in node["includes"]:
                add(item, child)

        add(self.tree, out["tree"])
        self.tree.expandAll()
        rows = da.classify(out["records"])
        fill_table(
            self.records,
            [(r["keyword"], r["file"], r["line"], r["status"]) for r in rows],
        )
        nodes = da._nodes(out["records"])
        fill_table(self.numbering, [(i, k) for k, i in enumerate(sorted(nodes))][:200])
        self.show_file(out["tree"]["file"])
        self.status.setText(f"{len(rows)} record(s)")
        return out

    def show_file(self, name):
        if self.loaded is None:
            return
        self.current = name
        self.text.blockSignals(True)
        self.text.setPlainText((self.root / name).read_text(encoding="utf-8"))
        marks = []
        for r in da.classify(self.loaded["records"]):
            if r["file"] == name:
                mark = QTextEdit.ExtraSelection()
                mark.format.setBackground(QColor(_COLOURS[r["status"]]))
                mark.format.setForeground(QColor("#111111"))
                mark.format.setProperty(QTextFormat.FullWidthSelection, True)
                cursor = self.text.textCursor()
                cursor.movePosition(QTextCursor.Start)
                cursor.movePosition(
                    QTextCursor.Down, QTextCursor.MoveAnchor, r["line"] - 1
                )
                mark.cursor = cursor
                marks.append(mark)
        self.text.setExtraSelections(marks)
        self.text.blockSignals(False)

    def find_next(self):
        needle = self.search.text()
        if needle and not self.text.find(needle):
            self.text.moveCursor(QTextCursor.Start)
            self.text.find(needle)

    def line_clicked(self):
        if self.loaded is None or self.current is None:
            return
        line = self.text.textCursor().blockNumber() + 1
        try:
            entities = da.link_line(self.loaded["records"], self.current, line)
        except KeyError:
            return
        self.status.setText(json.dumps(entities))
        self.select_entities(entities)

    def select_entities(self, entities):
        """Select in the model the element or the cells around the nodes a
        deck line names."""
        if not self.session.documents:
            return []
        mesh = self.session.document().mesh
        rows = [r for b in mesh.cells for r in b.data]
        ids = sorted(da._nodes(self.loaded["records"]))
        index = {n: k for k, n in enumerate(ids)}
        if "element" in entities and entities["element"]:
            cells = [e - 1 for e in entities["element"] if 0 < e <= len(rows)]
        else:
            wanted = {index[n] for n in entities.get("nodes", []) if n in index}
            cells = [i for i, r in enumerate(rows) if wanted & {int(v) for v in r}]
        if cells:
            self.run("select_cells", cells)
        return cells

    def compare(self):
        out = self.attempt(
            "compare",
            lambda: self.session.deck_compare(
                self.path.text(), self.other.text(), self.renumbering.isChecked()
            ),
        )
        if out is not None:
            fill_table(
                self.changes,
                [
                    (
                        c["kind"],
                        c.get("name", ""),
                        c.get("before", c.get("removed", "")),
                        c.get("after", c.get("added", "")),
                    )
                    for c in out
                ],
            )
            self.status.setText(f"{len(out)} semantic change(s)")
        return out

    def save_rewrite(self, path=None):
        """Flatten the includes into one deck after saying what is lost."""
        if self.loaded is None:
            self.status.setText("Open a deck first")
            return None
        lost = ["include structure", "comments"]
        lost += sorted(
            {
                f"unsupported {r['keyword']}"
                for r in da.classify(self.loaded["records"])
                if r["status"] == "unsupported"
            }
        )
        if not self.confirmed_loss:
            self.confirmed_loss = True
            self.status.setText(
                f"Rewriting loses: {', '.join(lost)}. Press again to save."
            )
            return lost
        if not path:
            path, _ = QFileDialog.getSaveFileName(
                self, "Save rewritten deck", "rewritten.inp"
            )
        if not path:
            return None
        from ..deck_inspect import normalise

        with open(path, "w", encoding="utf-8") as stream:
            stream.write(normalise(self.loaded["records"]))
        exported = da.include_tree(path)["records"]
        diffs = da.reimport_check(self.loaded["records"], exported)
        self.confirmed_loss = False
        self.status.setText(f"Saved; re-import shows {len(diffs)} discrepancies")
        return diffs


class DesignStudyDock(ToolDock):
    """Bound parameters, sample coverage, scatter, parallel coordinates and
    the Pareto set."""

    def __init__(self, window):
        super().__init__("Design exploration", "designStudyDock", window)
        form = QFormLayout()
        self.layout_.addLayout(form)
        self.parameters = self.editor("Parameters", "name low high (or name a,b,c)", 70)
        self.parameters.setPlainText("t 1 5\nw 10 20")
        self.bindings = self.editor(
            "Bindings", "name sketch:dim | material:m.E | mesh:size | solver:ctl", 60
        )
        self.bindings.setPlainText("t mesh:size\nw solver:steps")
        self.kind = self.combo("Plan", ("latin", "factorial", "random"))
        self.count = self.number("Cases", 12, 1, 100000, 0)
        self.seed = self.number("Seed", 1, 0, 1e9, 0)
        for label, w in (
            ("Parameters", self.parameters),
            ("Bindings", self.bindings),
            ("Plan", self.kind),
            ("Cases", self.count),
            ("Seed", self.seed),
        ):
            form.addRow(label, w)
        self.run_button = self.button(self.layout_, "Generate design", self.generate)
        self.cases = self.table(self.layout_, "Cases", ("#", "Parameters", "Status"))
        self.button(self.layout_, "Apply selected case to model", self.apply_case)
        layout = section(self.layout_, "Results")
        self.results = self.editor(
            "Recorded outputs",
            'JSON list, one per case: {"outputs": {...}} or null',
            90,
        )
        self.responses = self.line("Responses", "f=f", "name=expression; ...")
        self.objectives = self.line("Objectives", "f=min", "name=min|max; ...")
        for w in (self.results, self.responses, self.objectives):
            layout.addWidget(w)
        self.button(layout, "Evaluate", self.evaluate)
        self.scatter = Plot("Scatter of cases", 170)
        self.scatter.point_clicked.connect(lambda _, i: self.pick(i))
        self.parallel = Parallel("Parallel coordinates", 170)
        self.parallel.row_clicked.connect(self.pick)
        layout.addWidget(self.scatter)
        layout.addWidget(self.parallel)
        self.button(layout, "Pin selected as baseline", self.pin)
        self.diff_text = self.editor("Candidate against baseline", "", 70)
        self.diff_text.setReadOnly(True)
        layout.addWidget(self.diff_text)
        self.design = self.table_data = self.baseline = None
        self.finish()

    def _parameters(self):
        out = {}
        for line in self.parameters.toPlainText().splitlines():
            parts = line.split()
            if len(parts) == 3:
                out[parts[0]] = (float(parts[1]), float(parts[2]))
            elif len(parts) == 2:
                out[parts[0]] = parts[1].split(",")
        return out

    def generate(self):
        def build():
            params = self._parameters()
            problems = sb.parameter_range_check(params)
            if problems:
                raise ValueError("; ".join(problems))
            return (
                ds.design(
                    params,
                    self.kind.currentText(),
                    int(self.count.value()),
                    int(self.seed.value()),
                ),
                ds.coverage,
            )

        out = self.attempt("generate", build)
        if out is None:
            return None
        design, coverage = out
        self.design = design
        fill_table(
            self.cases,
            [(i, json.dumps(r), "planned") for i, r in enumerate(design["rows"])],
        )
        cover = coverage(design["rows"], self._parameters())
        self.status.setText(
            f"{len(design['rows'])} case(s), {design['repeated']} repeated, coverage "
            + ", ".join(f"{k} {v:.0%}" for k, v in cover.items())
        )
        return design

    def apply_case(self):
        row = max(self.cases.currentRow(), 0)
        if self.design is None:
            self.status.setText("Generate a design first")
            return None

        def build():
            bindings = dict(
                line.split()
                for line in self.bindings.toPlainText().splitlines()
                if line.strip()
            )
            return sb.apply_case(self.session, self.design["rows"][row], bindings)

        done = self.attempt("apply the case", build)
        if done is not None:
            self.status.setText(
                "Set "
                + ", ".join(
                    f"{k} = {v:g}" for k, v in done.items() if isinstance(v, float)
                )
            )
        return done

    def evaluate(self):
        if self.design is None:
            self.status.setText("Generate a design first")
            return None

        def build():
            records = json.loads(self.results.toPlainText())
            responses = dict(
                part.split("=", 1)
                for part in self.responses.text().split(";")
                if part.strip()
            )
            objectives = dict(
                part.split("=", 1)
                for part in self.objectives.text().split(";")
                if part.strip()
            )
            responses = {k.strip(): v.strip() for k, v in responses.items()}
            objectives = {k.strip(): v.strip() for k, v in objectives.items()}
            return self.session.study_analysis(
                self.design["rows"], responses, records, objectives
            ), list(responses)

        out = self.attempt("evaluate", build)
        if out is None:
            return None
        report, names = out
        self.table_data = table = report["table"]
        front = set(report["pareto"])
        fill_table(
            self.cases,
            [
                (i, json.dumps(r["parameters"]), r["status"])
                for i, r in enumerate(table)
            ],
        )
        ok = [i for i, r in enumerate(table) if r["status"] == "ok"]
        axes = [k for k, v in self.design["rows"][0].items() if isinstance(v, float)]
        cols = axes + names
        values = [
            [
                table[i]["parameters"].get(c, table[i]["values"].get(c, np.nan))
                for c in cols
            ]
            for i in range(len(table))
        ]
        self.parallel.set_data(cols, values, front)
        x = names[0]
        y = names[1] if len(names) > 1 else (axes[0] if axes else names[0])

        def at(i, key):
            r = table[i]
            return r["values"].get(key, r["parameters"].get(key, np.nan))

        rest = [i for i in ok if i not in front]
        self.scatter_rows = [rest, sorted(front)]
        self.scatter.set_data(
            [
                (
                    "dominated",
                    [at(i, x) for i in rest],
                    [at(i, y) for i in rest],
                    "points",
                ),
                (
                    "Pareto",
                    [at(i, x) for i in sorted(front)],
                    [at(i, y) for i in sorted(front)],
                    "points",
                ),
            ],
            x_label=x,
            y_label=y,
        )
        self.status.setText(
            f"{len(ok)} usable case(s), {len(front)} on the Pareto front"
        )
        return report

    def pick(self, index):
        if self.table_data is None:
            return
        self.cases.selectRow(index)
        if self.baseline is not None:
            self.diff_text.setPlainText(
                json.dumps(
                    ds.candidate_diff(self.baseline, self.table_data[index]), indent=1
                )
            )

    def pin(self):
        row = self.cases.currentRow()
        if self.table_data is None or row < 0:
            self.status.setText("Evaluate and select a case first")
            return
        self.baseline = self.table_data[row]
        self.status.setText(f"Baseline is case {row}")


class DerivedDataDock(ToolDock):
    """Expression editor with field completion, unit check, preview on the
    picked node and provenance."""

    def __init__(self, window):
        super().__init__("Derived data", "derivedDataDock", window)
        form = QFormLayout()
        self.layout_.addLayout(form)
        self.name = self.line("Field name", "derived")
        self.expression = self.line("Expression", "", "sqrt(ux**2 + uy**2)")
        self.units = self.line("Operand units", "", "name=unit; ...")
        self.node = self.number("Preview node", 0, 0, 1e12, 0)
        for label, w in (
            ("Name", self.name),
            ("Expression", self.expression),
            ("Units", self.units),
            ("Node", self.node),
        ):
            form.addRow(label, w)
        self.fields = self.table(
            self.layout_, "Operands", ("Field", "Association", "Shape", "Hint")
        )
        self.run_button = self.button(self.layout_, "Preview", self.preview)
        self.button(self.layout_, "Create field", self.create)
        self.button(self.layout_, "Show provenance", self.show_provenance)
        self.button(self.layout_, "Freeze", self.freeze)
        layout = section(self.layout_, "Temporal operators")
        self.series = self.editor("History", "time value per line", 90)
        self.series.setPlainText("0 0\n1 1\n3 9\n4 16")
        self.chart = Plot("History, rate and integral", 170)
        layout.addWidget(self.series)
        self.gap = self.number("Largest gap", 0.0, 0.0, 1e12, 4)
        layout.addWidget(self.gap)
        self.button(layout, "Rate and integral", self.temporal)
        layout.addWidget(self.chart)
        self.completer = QCompleter([])
        self.completer.setCaseSensitivity(Qt.CaseInsensitive)
        self.expression.setCompleter(self.completer)
        self.finish()

    def refresh(self):
        if not self.session.documents:
            return
        mesh = self.session.document().mesh
        rows, names = [], []
        for name, values in mesh.point_data.items():
            v = np.asarray(values)
            names.append(name)
            hint = {
                1: "scalar",
                3: "vector x y z",
                6: "symmetric tensor xx yy zz xy yz xz",
                9: "full tensor",
            }
            rows.append(
                (
                    name,
                    "point",
                    "x".join(map(str, v.shape[1:])) or "1",
                    hint.get(v.shape[1] if v.ndim > 1 else 1, ""),
                )
            )
        rows += [
            (n, "cell", "per block", "needs a projection to mix with points")
            for n in mesh.cell_data
        ]
        fill_table(self.fields, rows)
        from PySide6.QtCore import QStringListModel

        self.completer.setModel(QStringListModel(names))

    def check_units(self):
        """Terms that are added must share a dimension."""
        units = dict(
            part.split("=", 1) for part in self.units.text().split(";") if part.strip()
        )
        dims = {k.strip(): unit_dimension(v.strip()) for k, v in units.items()}
        unknown = [k for k, d in dims.items() if d is None]
        if unknown:
            raise ValueError("unknown unit for " + ", ".join(unknown))
        import ast

        tree = ast.parse(self.expression.text(), mode="eval")
        for node in ast.walk(tree):
            if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
                sides = [
                    dims.get(s.id)
                    for s in (node.left, node.right)
                    if isinstance(s, ast.Name)
                ]
                sides = [s for s in sides if s is not None]
                if len(sides) == 2 and sides[0] != sides[1]:
                    raise ValueError("adding quantities of different dimensions")

    def preview(self):
        def build():
            from .. import field_expr

            self.check_units()
            mesh = self.session.document().mesh
            data = {
                k: np.asarray(v, float)
                for k, v in mesh.point_data.items()
                if np.asarray(v).ndim == 1
            }
            values = np.asarray(field_expr.evaluate(self.expression.text(), data))
            node = int(self.node.value())
            inputs = {
                k: float(data[k][node])
                for k in field_expr.reads(self.expression.text())
            }
            return inputs, float(values[node])

        out = self.attempt("preview", build)
        if out is not None:
            self.status.setText(
                f"node {int(self.node.value())}: {out[0]} -> {out[1]:.6g}"
            )
        return out

    def create(self):
        if self.preview() is None:
            return
        if self.run("derived_from_fields", self.name.text(), self.expression.text()):
            self.status.setText(f"Created {self.name.text()}")
            self.refresh()

    def show_provenance(self):
        record = self.session.provenance(self.name.text())
        self.status.setText(json.dumps(record) if record else "Not a derived field")
        return record

    def freeze(self):
        if self.run("freeze_derived", self.name.text()):
            self.status.setText("Frozen into an independent array")
            self.refresh()

    def temporal(self):
        def build():
            from .. import derived as dv

            rows = [
                line.split()
                for line in self.series.toPlainText().splitlines()
                if line.strip()
            ]
            t = [float(r[0]) for r in rows]
            y = [float("nan") if r[1] == "?" else float(r[1]) for r in rows]
            d, missing, stencils = dv.rate(t, y, gap=self.gap.value() or None)
            return t, y, d, dv.running_integral(t, y), missing, stencils

        out = self.attempt("differentiate", build)
        if out is None:
            return None
        t, y, d, integral, missing, stencils = out
        self.chart.set_data(
            [
                ("value", t, y, "line"),
                ("rate", t, d, "line"),
                ("integral", t, integral, "line"),
            ],
            x_label="time",
        )
        self.status.setText(
            f"missing at samples {missing}" if missing else f"stencils {stencils}"
        )
        return d, missing


class StressDock(ToolDock):
    """Quadrature points on the model, linked method comparison, node
    contributions and through-thickness profiles."""

    def __init__(self, window):
        super().__init__("Integration points", "stressInspectDock", window)
        form = QFormLayout()
        self.layout_.addLayout(form)
        self.field = self.line("Field (cells x points)", "s")
        self.material = self.line("Material field", "", "cell data naming the material")
        self.node = self.number("Node", 0, 0, 1e12, 0)
        self.method = self.combo("Method", ("raw", "element", "extrapolated", "nodal"))
        for label, w in (
            ("Field", self.field),
            ("Material", self.material),
            ("Node", self.node),
            ("Method", self.method),
        ):
            form.addRow(label, w)
        self.run_button = self.button(
            self.layout_, "Show quadrature points", self.points
        )
        self.button(self.layout_, "Compare methods", self.compare)
        self.panes = self.table(
            self.layout_, "Methods", ("Cell", "Raw", "Element", "Extrapolated", "Nodal")
        )
        self.difference_button = self.button(
            self.layout_, "Map patch recovery against the average", self.difference
        )
        self.unsupported_button = self.button(
            self.layout_, "Show cells without patch recovery", self.unsupported
        )
        self.button(self.layout_, "Inspect node", self.inspect)
        self.button(self.layout_, "Through thickness at selection", self.thickness)
        self.chart = Plot("Through thickness", 160)
        self.layout_.addWidget(self.chart)
        self.finish()

    def points(self):
        out = self.attempt("locate points", self.session.integration_points)
        if out is not None:
            positions = [
                np.pad(np.asarray(p["position"], float), (0, 3))[:3] for p in out
            ]
            size = 0.01 * float(
                np.ptp(self.session.document().mesh.points, axis=0).max() or 1
            )
            ends = [p + (size, 0, 0) for p in positions]
            self.overlay(
                positions + ends,
                [(i, i + len(positions)) for i in range(len(positions))],
                color=(0.9, 0.2, 0.7),
            )
            self.status.setText(
                f"{len(out)} points; point 0 at {out[0]['local']} weight {out[0]['weight']:.3g}"
            )
        return out

    def compare(self):
        out = self.attempt(
            "compare",
            lambda: self.session.stress_methods(
                self.field.text(), self.material.text() or None
            ),
        )
        if out is not None:
            mesh = self.session.document().mesh
            cells = next(b.data for b in mesh.cells if b.dim == 2)
            rows = []
            for e, row in enumerate(cells):
                nodal = out["nodal"][next(iter(out["nodal"]))]
                rows.append(
                    (
                        e,
                        " ".join(f"{v:.3g}" for v in out["raw"][e]),
                        float(out["element"][e]),
                        " ".join(f"{v:.3g}" for v in out["extrapolated"][e]),
                        " ".join(f"{v:.3g}" for v in nodal[row]),
                    )
                )
            fill_table(self.panes, rows)
            self.status.setText(
                f"method: {out['method']}; selected {self.method.currentText()}"
            )
        return out

    def difference(self):
        """Recover the samples by patches, and colour the model by the distance
        from the nodal average."""

        def build():
            name = self.field.text()
            out = self.session.recovery_difference(name, self.material.text() or None)
            self.session.set_view(color_by=f"point:{name}:difference", cmap="viridis")
            return out

        out = self.attempt("map the recovery difference", build)
        if out is not None:
            text = (
                f"{out['nodes']} nodes recovered; largest difference "
                f"{out['max_difference']:.4g} at node {out['node_of_max']}"
            )
            if out["unsupported_cells"]:
                text += (
                    f"; {out['unsupported_cells']} cell(s) without patch recovery "
                    f"({', '.join(out['unsupported_types'])})"
                )
            self.status.setText(text)
        return out

    def unsupported(self):
        """Select the cells the patch recovery had to leave out."""

        def build():
            data = self.session.document().mesh.cell_data
            name = f"{self.field.text()}:unsupported"
            if name not in data:
                raise ValueError("map the recovery difference first")
            cells = np.flatnonzero(np.concatenate(data[name])).tolist()
            self.session.select_cells(cells)
            return cells

        cells = self.attempt("select unsupported cells", build)
        if cells is not None:
            self.status.setText(f"Selected {len(cells)} cell(s) without patch recovery")
        return cells

    def inspect(self):
        out = self.attempt(
            "inspect",
            lambda: self.session.stress_node(
                self.field.text(), int(self.node.value()), self.material.text() or None
            ),
        )
        if out is not None:
            self.status.setText(
                "; ".join(
                    f"cell {c['element']} (mat {c['material']}): {c['value']:.4g}"
                    for c in out["contributions"]
                )
                + f"; per material {out['per_material']}"
            )
        return out

    def thickness(self):
        def build():
            mesh = self.session.document().mesh
            cells = self.session.working_selection()
            if not cells:
                raise ValueError("select a stack of cells first")
            rows = [r for b in mesh.cells for r in b.data]
            data = np.concatenate(
                [
                    np.asarray(v, float).reshape(len(v), -1)
                    for v in mesh.cell_data[self.field.text()]
                ]
            )
            pts = np.asarray(mesh.points, float)
            z = [float(pts[rows[i]][:, -1].mean()) for i in cells]
            return si.through_thickness(
                z, [float(data[i].mean()) for i in cells], ply=None, layer=None
            )

        out = self.attempt("plot", build)
        if out is not None:
            self.chart.set_data(
                [(self.field.text(), out["values"], out["z"], "line")],
                x_label="value",
                y_label="z",
            )
        return out


class LargeModelDock(ToolDock):
    """Estimate before opening, subsets, and detail that follows the camera."""

    def __init__(self, window):
        super().__init__("Large model view", "largeModelViewDock", window)
        layout = section(self.layout_, "Before opening")
        self.path = self.line("File", "")
        self.arrays = self.line("Fields to read", "", "names, blank for all")
        self.step = self.number("Time step", 0, -1e9, 1e9, 0)
        for w in (self.path, self.arrays, self.step):
            layout.addWidget(w)
        self.run_button = self.button(layout, "Estimate", self.estimate)
        self.button(layout, "Open geometry then fields", self.open_progressive)
        layout = section(self.layout_, "Detail")
        self.budget = self.number("Cell budget", 500, 1, 1e9, 0)
        layout.addWidget(self.budget)
        self.follow = QCheckBox("Refine visible blocks after camera motion")
        self.follow.toggled.connect(self.toggle)
        layout.addWidget(self.follow)
        self.badge = self.line("Resolution", "full")
        self.badge.setReadOnly(True)
        layout.addWidget(self.badge)
        self.button(layout, "Refine now", self.refine)
        layout = section(self.layout_, "Benchmark")
        self.button(layout, "Measure", self.benchmark)
        self.results = self.table(layout, "Measurements", ("Quantity", "Value"))
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.setInterval(250)
        self.timer.timeout.connect(self.refine)
        self.observer = None
        self.source = []
        self.finish()

    def estimate(self):
        def build():
            import meshioplusplus as mio

            meta = mio.read_metadata(self.path.text())
            n = meta.get("num_points", 0)
            blocks = meta.get("cell_blocks", [])
            cells = sum(b["num_cells"] for b in blocks)
            corners = sum(b["num_cells"] * b.get("nodes_per_cell", 4) for b in blocks)
            geometry = n * 24 + corners * 8
            fields = sum(n * 8 for _ in meta.get("point_data_names", []))
            fields += sum(cells * 8 for _ in meta.get("cell_data_names", []))
            return dict(
                points=n,
                cells=cells,
                geometry_bytes=geometry,
                field_bytes=fields,
                gpu_bytes=2 * geometry,
                steps=len(meta.get("time_values", [])),
            )

        out = self.attempt("estimate", build)
        if out is not None:
            self.status.setText(
                f"{out['cells']} cells, geometry {out['geometry_bytes'] / 2**20:.2f} MiB, "
                f"fields {out['field_bytes'] / 2**20:.2f} MiB, GPU {out['gpu_bytes'] / 2**20:.2f} MiB, "
                f"{out['steps']} step(s)"
            )
        return out

    def open_progressive(self):
        def build():
            names = self.arrays.text().split() or None
            kwargs = {"time_step": int(self.step.value())} if self.step.value() else {}
            stages = self.session.open_progressively(
                self.path.text(), arrays=names, **kwargs
            )
            doc = next(stages)
            self.window._render()
            for doc in stages:
                self.window._render()
            return doc.name

        out = self.attempt("open", build)
        if out is not None:
            self.status.setText(f"Opened {out}: geometry first, then fields")
        return out

    def benchmark(self):
        """First image, interaction latency, peak memory and read volume of
        the chosen file, on this machine."""

        def build():
            from pathlib import Path

            path = Path(self.path.text())
            first = lm.time_operation(self.open_progressive, repeats=1)
            latency = lm.time_operation(self.refine, repeats=3)
            return [
                ("first image and fields (s)", f"{first['best']:.3f}"),
                ("refinement latency (s)", f"{latency['mean']:.3f}"),
                ("peak memory (MiB)", f"{lm.peak_memory_mib() or float('nan'):.0f}"),
                ("file size read (MiB)", f"{path.stat().st_size / 2**20:.2f}"),
                ("machine", str(lm.machine_description())),
            ]

        out = self.attempt("benchmark", build)
        if out is not None:
            fill_table(self.results, out)
        return out

    def toggle(self, on):
        camera = self.window.scene.renderer.GetActiveCamera()
        if on and self.observer is None:
            self.observer = camera.AddObserver(
                "ModifiedEvent", lambda *_: self.timer.start()
            )
        elif not on and self.observer is not None:
            camera.RemoveObserver(self.observer)
            self.observer = None

    def refine(self):
        def build():
            scene = self.window.scene
            planes = [0.0] * 24
            scene.renderer.GetActiveCamera().GetFrustumPlanes(
                scene.renderer.GetTiledAspectRatio() or 1.0, planes
            )
            doc = self.session.document()
            mesh, source = lm.refine_visible(doc.mesh, planes, int(self.budget.value()))
            return doc, mesh, source

        out = self.attempt("refine", build)
        if out is None:
            return None
        doc, mesh, self.source = out
        total = sum(len(b) for b in doc.mesh.cells)
        self.badge.setText(f"{len(self.source)} of {total} cells")
        if len(self.source) < total:
            self.session.show_stand_in(mesh, doc.name)
        self.status.setText("Detail follows the view; picks map to source cells")
        return mesh

    def source_cell(self, picked: int) -> int:
        return lm.pick_full_resolution(self.source, picked)


__all__ = [
    "DeckAuditDock",
    "DerivedDataDock",
    "DesignStudyDock",
    "LargeModelDock",
    "StressDock",
]
