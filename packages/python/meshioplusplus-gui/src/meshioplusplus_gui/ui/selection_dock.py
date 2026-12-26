"""Named selection sets: build them from queries, combine them, see them,
and promote them to regions.

A selection set (:class:`~.selections.SelectionSet`) names a group of elements
or nodes without touching the mesh: a box, a field range, a material, a
region, the cells connected to a seed or within a feature angle of it, or the
CAD faces picked on the Inspect tab. Each change is a logged ``session.*``
line (``define_selection``, ``combine_selections``, ``delete_selection``,
``promote_selection_to_region``); highlighting a set only draws.
"""

from __future__ import annotations

import ast
from typing import Callable, Optional

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDockWidget,
    QFormLayout,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..session import Session, call_text
from .parameter_help import action_icon, group, parameter
from .tool_panels import section

#: How a set is built, with the query keys it takes.
KINDS = {
    "bbox": "cells (or nodes) whose centre lies in a box",
    "field_range": "values of a field between lo and hi",
    "material": "cells whose material id equals a value",
    "region": "the cells of a named region or cell set",
    "block": "every cell of a block (by index or cell type)",
    "connected": "cells connected to a seed cell",
    "adjacent_ring": "rings of neighbours around seed cells",
    "feature_angle": "the smooth patch around a seed, up to an angle",
    "picked": "the CAD faces and edges picked on the Inspect tab",
}

#: Boolean operations of *Combine*.
OPERATIONS = ("union", "intersection", "subtract", "invert")


class SelectionSetsDock(QDockWidget):
    """The selection sets of the session, with the commands that make them."""

    def __init__(
        self,
        session: Session,
        scene=None,
        *,
        run: Optional[Callable[[str], None]] = None,
        seed: Optional[Callable[[], Optional[int]]] = None,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Selection Sets", parent)
        self.setObjectName("selection_dock")
        self.session = session
        self.scene = scene
        self._run_command = run
        self._seed = seed
        self._on_render = on_render
        self._suggested_for: Optional[str] = None

        body = QWidget(self)
        root = QVBoxLayout(body)

        form = group(root, "New selection set", "selection")
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText("name of the new set")
        self.target_box = QComboBox()
        self.target_box.addItems(["element", "node"])
        self.kind_box = QComboBox()
        for kind, help_text in KINDS.items():
            self.kind_box.addItem(kind)
            self.kind_box.setItemData(
                self.kind_box.count() - 1, help_text, Qt.ToolTipRole
            )
        self.kind_box.currentTextChanged.connect(self.suggest_query)
        self.query_edit = QLineEdit()
        self.query_edit.setToolTip("The query's keys, as a Python dict")
        self.kind_help = QLabel()
        self.kind_help.setWordWrap(True)
        parameter(
            form,
            "Name",
            self.name_edit,
            "Give the set a name to reuse later in queries and region assignments.",
        )
        parameter(
            form,
            "Selects",
            self.target_box,
            "Choose elements for a mesh region or nodes for a point selection.",
        )
        parameter(
            form,
            "From",
            self.kind_box,
            "Choose the rule that determines which entities belong to the set.",
        )
        form.addRow("", self.kind_help)
        parameter(
            form,
            "Query",
            self.query_edit,
            "Edit the suggested Python dictionary. Fill from view restores example keys and values for the active model.",
        )
        filters = section(root, "Limit viewport picks")
        form = QFormLayout()
        filters.addLayout(form)
        self.type_filter = QLineEdit()
        self.type_filter.setAccessibleName("Pick only cell types")
        self.type_filter.setPlaceholderText("e.g. triangle, quad (empty = all)")
        parameter(
            form,
            "Pick only",
            self.type_filter,
            "List cell types separated by commas. Leave blank for all types.",
        )
        self.region_filter = QLineEdit()
        self.region_filter.setAccessibleName("Pick only in regions")
        self.region_filter.setPlaceholderText(
            "region names, comma-separated (empty = all)"
        )
        parameter(
            form,
            "Only in regions",
            self.region_filter,
            "Restrict picking to the named regions. Separate multiple names with commas.",
        )
        self.entity_filter = QLineEdit()
        self.entity_filter.setAccessibleName("Pick only on CAD entities")
        self.entity_filter.setPlaceholderText("e.g. face 3, edge 1 (empty = all)")
        parameter(
            form,
            "Pick only on CAD",
            self.entity_filter,
            "Enter face or edge identifiers such as face 3, edge 1.",
        )
        self.block_filter = QLineEdit()
        self.block_filter.setAccessibleName("Pick only in blocks")
        self.block_filter.setPlaceholderText("block numbers from 0, e.g. 0, 2")
        parameter(
            form,
            "Only in blocks",
            self.block_filter,
            "List zero-based block numbers. The first mesh block is 0.",
        )
        self.entity_kind = QComboBox()
        self.entity_kind.addItems(["element", "part", "node"])
        self.entity_kind.setAccessibleName("Pick entity")
        parameter(
            form,
            "Picks",
            self.entity_kind,
            "Elements, whole parts (blocks), or the nodes inside the gesture.",
        )
        self.depth_mode = QComboBox()
        self.depth_mode.addItems(["through", "visible only"])
        self.depth_mode.setAccessibleName("Selection depth")
        parameter(
            form,
            "Depth",
            self.depth_mode,
            "Through also selects what is hidden behind the model.",
        )
        self.filter_readout = QLabel()
        self.filter_readout.setTextFormat(Qt.PlainText)
        self.filter_readout.setAccessibleName("Effective selection filter")
        filters.addWidget(self.filter_readout)
        self.candidates = QListWidget()
        self.candidates.setAccessibleName("Picked candidates, front to back")
        self.candidates.setMaximumHeight(110)
        filters.addWidget(self.candidates)
        self.next_candidate_btn = QPushButton("Next candidate")
        self.next_candidate_btn.setToolTip(
            "Highlight the next of the coincident cells, front to back"
        )
        self.next_candidate_btn.clicked.connect(lambda: self.cycle_candidate(1))
        filters.addWidget(self.next_candidate_btn)
        self._cycler = None
        for box in (self.entity_kind, self.depth_mode):
            box.currentTextChanged.connect(lambda _: self.update_readout())
        for edit in (
            self.type_filter,
            self.region_filter,
            self.entity_filter,
            self.block_filter,
        ):
            edit.textChanged.connect(lambda _: self.update_readout())
        self.update_readout()
        create_row = QHBoxLayout()
        self.suggest_btn = QPushButton("Fill from view")
        action_icon(self.suggest_btn, "frame")
        self.suggest_btn.setToolTip(
            "Fill the query from the active document (its bounds, first field, "
            "last queried cell)"
        )
        self.suggest_btn.clicked.connect(lambda: self.suggest_query())
        self.create_btn = QPushButton("Create")
        action_icon(self.create_btn, "selection", primary=True)
        self.create_btn.clicked.connect(self.create_from_form)
        create_row.addWidget(self.suggest_btn)
        create_row.addStretch()
        create_row.addWidget(self.create_btn)
        root.addLayout(create_row)

        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(["Set", "Selects", "From", "Count"])
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeToContents)
        header.setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAccessibleName("Selection sets")
        self.table.itemSelectionChanged.connect(self.highlight_selected)
        root.addWidget(self.table, 1)

        combine = section(root, "Combine saved sets")
        combine_row = QHBoxLayout()
        self.op_box = QComboBox()
        self.op_box.addItems(OPERATIONS)
        self.other_box = QComboBox()
        self.op_box.currentTextChanged.connect(
            lambda op: self.other_box.setVisible(op != "invert")
        )
        self.other_box.setToolTip("Second set (unused by invert)")
        self.combine_btn = QPushButton("Combine")
        action_icon(self.combine_btn, "layers")
        self.combine_btn.setToolTip("Selected set <op> second set, as a new set")
        self.combine_btn.clicked.connect(self.combine_selected)
        combine_row.addWidget(self.op_box)
        combine_row.addWidget(self.other_box, 1)
        combine_row.addWidget(self.combine_btn)
        combine.addLayout(combine_row)

        action_row = QHBoxLayout()
        self.promote_btn = QPushButton("Make region")
        action_icon(self.promote_btn, "volume")
        self.promote_btn.setToolTip(
            "Write the selected element set into the mesh as a region (undoable)"
        )
        self.promote_btn.clicked.connect(self.promote_selected)
        self.delete_btn = QPushButton("Delete")
        action_icon(self.delete_btn, "close")
        self.delete_btn.clicked.connect(self.delete_selected)
        action_row.addStretch()
        action_row.addWidget(self.promote_btn)
        action_row.addWidget(self.delete_btn)
        root.addLayout(action_row)

        self.status = QLabel()
        self.status.setWordWrap(True)
        root.addWidget(self.status)
        self.isolate_btn = QPushButton("Isolate selection")
        self.isolate_btn.setCheckable(True)
        self.isolate_btn.setToolTip(
            "Show only the current working cells until you restore the view."
        )
        self.isolate_btn.clicked.connect(self._isolate)
        action_icon(self.isolate_btn, "isolate")
        root.addWidget(self.isolate_btn)
        self.growth_toggle = QToolButton()
        growth = section(root, "Growth options", toggle=self.growth_toggle)
        row = QHBoxLayout()
        self.growth_mode = QComboBox()
        self.growth_mode.setAccessibleName("Grow selection by")
        self.growth_mode.addItems(["Rings", "Surface angle"])
        self.growth_rings = QSpinBox()
        self.growth_rings.setRange(1, 10000)
        self.growth_rings.setAccessibleName("Number of rings")
        self.growth_angle = QSpinBox()
        self.growth_angle.setRange(0, 180)
        self.growth_angle.setValue(30)
        self.growth_angle.setSuffix("°")
        self.growth_angle.setAccessibleName("Maximum angle between neighbouring faces")
        self.growth_angle.hide()
        for spin in (self.growth_rings, self.growth_angle):
            spin.setButtonSymbols(QSpinBox.PlusMinus)
            spin.valueChanged.connect(self._growth_summary)
        self.growth_mode.currentIndexChanged.connect(self._growth_summary)
        row.addWidget(self.growth_mode, 1)
        row.addWidget(self.growth_rings)
        row.addWidget(self.growth_angle)
        growth.addLayout(row)
        self.stop_material = QCheckBox("Stop at material changes")
        self.stop_material.setToolTip(
            "Use assigned section materials or the mesh's material ID field."
        )
        self.stop_junction = QCheckBox("Stop at non-manifold junctions")
        self.stop_junction.setToolTip(
            "Cross only edges or faces shared by exactly two cells. Skip corner-only contacts."
        )
        self.stop_material.toggled.connect(self._growth_summary)
        self.stop_junction.toggled.connect(self._growth_summary)
        growth.addWidget(self.stop_material)
        growth.addWidget(self.stop_junction)
        work = QGridLayout()
        self.work_buttons = {}
        for key, label in (
            ("grow", "Grow"),
            ("shrink", "Shrink"),
            ("invert", "Invert"),
            ("undo", "Undo"),
            ("redo", "Redo"),
            ("save", "Save as set"),
        ):
            button = QPushButton(label)
            button.setToolTip("Working selection: " + label.lower())
            button.clicked.connect(lambda checked=False, k=key: self.work(k))
            index = len(self.work_buttons)
            action_icon(
                button, ("expand", "shrink", "flip", "undo", "redo", "save")[index]
            )
            work.addWidget(button, index // 3, index % 3)
            self.work_buttons[key] = button
        root.addLayout(work)
        self.setWidget(body)
        self.suggest_query(self.kind_box.currentText())
        self.refresh()

    # -- form -------------------------------------------------------------------
    def _run(self, code: str) -> None:
        if self._run_command is not None:
            self._run_command(code)
        else:
            self.session.execute(code)

    def suggest_query(self, kind: Optional[str] = None) -> dict:
        """Fill the query box with sensible keys for ``kind`` from the active
        document; returns the query."""
        kind = kind or self.kind_box.currentText()
        self.kind_help.setText(KINDS.get(kind, ""))
        doc = self.session.document()
        self._suggested_for = None if doc is None else doc.name
        query: dict = {}
        seed = self._seed() if self._seed is not None else None
        seed = 0 if seed is None else int(seed)
        if doc is not None and kind == "bbox":
            pts = np.asarray(doc.mesh.points, dtype=float)
            if len(pts):
                lo = np.pad(pts.min(0), (0, max(0, 3 - pts.shape[1])))[:3]
                hi = np.pad(pts.max(0), (0, max(0, 3 - pts.shape[1])))[:3]
                mid = 0.5 * (lo + hi)
                # The lower half along x: a box the user then edits.
                query["bbox"] = [
                    round(float(v), 6) for v in (*lo, mid[0], hi[1], hi[2])
                ]
        elif kind == "field_range":
            fields = []
            if doc is not None:
                target = self.target_box.currentText()
                fields = sorted(
                    doc.mesh.point_data if target == "node" else doc.mesh.cell_data
                )
            name = fields[0] if fields else ""
            query = {"field": name, "lo": 0.0, "hi": 1.0}
            if name and doc is not None:
                values = (
                    np.asarray(doc.mesh.point_data[name], dtype=float)
                    if self.target_box.currentText() == "node"
                    else np.concatenate(
                        [np.asarray(b, dtype=float) for b in doc.mesh.cell_data[name]]
                    )
                )
                if values.ndim > 1:
                    values = np.linalg.norm(values, axis=1)
                if values.size:
                    query["lo"] = round(float(np.median(values)), 6)
                    query["hi"] = round(float(values.max()), 6)
        elif kind == "material":
            query = {"material": 1}
        elif kind == "region":
            names = self.session.region_names() if doc is not None else []
            query = {"name": names[0] if names else ""}
        elif kind == "block":
            query = {"index": 0}
        elif kind in ("connected", "feature_angle"):
            query = {"seed": seed}
            if kind == "feature_angle":
                query["angle_deg"] = 30.0
        elif kind == "adjacent_ring":
            query = {"seeds": [seed], "rings": 1}
        self.query_edit.setText("" if kind == "picked" else repr(query))
        self.query_edit.setEnabled(kind != "picked")
        if not self.name_edit.text():
            self.name_edit.setText(self._fresh_name(kind))
        return query

    def _fresh_name(self, stem: str) -> str:
        i = 1
        while f"{stem}_{i}" in self.session.selection_sets:
            i += 1
        return f"{stem}_{i}"

    def build_command(self) -> str:
        """The ``session.define_selection(...)`` line the form describes."""
        name = self.name_edit.text().strip()
        if not name:
            raise ValueError("give the set a name")
        kind = self.kind_box.currentText()
        target = self.target_box.currentText()
        options = {} if target == "element" else {"target": target}
        if kind == "picked":
            from .. import cad

            doc = self.session.document()
            if doc is None or not any(doc.selection.values()):
                raise ValueError("pick CAD faces or edges on the Inspect tab first")
            cells = cad.cells_of(
                doc.mesh, doc.selection["faces"], doc.selection["edges"]
            )
            return call_text(
                "session",
                "define_selection",
                name,
                ids=sorted(int(c) for c in cells),
                **options,
            )
        try:
            query = ast.literal_eval(self.query_edit.text() or "{}")
        except (ValueError, SyntaxError) as exc:
            raise ValueError(f"the query is not a Python dict: {exc}") from None
        if not isinstance(query, dict):
            raise ValueError("the query must be a dict, such as {'seed': 0}")
        return call_text(
            "session",
            "define_selection",
            name,
            mode="query",
            query={"kind": kind, **query},
            **options,
        )

    def create_from_form(self) -> Optional[str]:
        try:
            code = self.build_command()
        except ValueError as exc:
            QMessageBox.warning(self, "Selection set", str(exc))
            return None
        self._run(code)
        self.name_edit.clear()
        self.name_edit.setText(self._fresh_name(self.kind_box.currentText()))
        return code

    # -- list -------------------------------------------------------------------
    def selected_name(self) -> Optional[str]:
        rows = (
            self.table.selectionModel().selectedRows()
            if self.table.selectionModel()
            else []
        )
        if not rows:
            return None
        item = self.table.item(rows[0].row(), 0)
        return item.text() if item is not None else None

    def select(self, name: str) -> None:
        """Select set ``name`` in the list (and highlight it)."""
        for row in range(self.table.rowCount()):
            if self.table.item(row, 0).text() == name:
                self.table.selectRow(row)
                return

    def _isolate(self, checked):
        try:
            self.scene.isolate_selection(checked)
        except (ValueError, RuntimeError) as exc:
            self._sync_isolation()
            self.status.setText(str(exc))
            return
        else:
            if not checked:
                self.scene.highlight_cells(
                    self.session.working_selection(), color=(1.0, 0.6, 0.0)
                )
            self.status.setText("Selection isolated" if checked else "View restored")
            if self._on_render:
                self._on_render()
        self._sync_isolation()

    def _sync_isolation(self):
        cells = self.scene.isolated_cells if self.scene is not None else ()
        self.isolate_btn.setEnabled(
            self.scene is not None and self.session.document() is not None
        )
        if self.isolate_btn.isChecked() and not cells:
            self.status.setText("View restored")
        self.isolate_btn.setChecked(bool(cells))
        self.isolate_btn.setText(
            f"Restore view · {len(cells)} isolated" if cells else "Isolate selection"
        )

    def refresh(self) -> None:
        self._sync_isolation()
        doc = self.session.document()
        if (None if doc is None else doc.name) != self._suggested_for:
            self.suggest_query()  # the query keys follow the active document
        current = self.selected_name()
        self.table.blockSignals(True)
        sets = self.session.selection_sets
        self.table.setRowCount(len(sets))
        for row, (name, sel) in enumerate(sets.items()):
            try:
                count = str(len(self.session.evaluate_selection(name)))
            except Exception as exc:  # a stale query (field or region gone)
                count = f"error: {exc}"
            source = sel.query.get("kind", "query") if sel.mode == "query" else "ids"
            for col, text in enumerate((name, sel.target, source, count)):
                item = QTableWidgetItem(text)
                item.setToolTip(repr(sel.query) if sel.mode == "query" else text)
                self.table.setItem(row, col, item)
        self.table.blockSignals(False)
        self.other_box.clear()
        self.other_box.addItems(list(sets))
        if current in sets:
            self.select(current)
        self._sync_buttons()

    def _sync_buttons(self) -> None:
        name = self.selected_name()
        for button in (self.combine_btn, self.delete_btn, self.promote_btn):
            button.setEnabled(name is not None)
        if name is not None:
            self.promote_btn.setEnabled(
                self.session.selection_sets[name].target != "node"
            )
        self.create_btn.setEnabled(self.session.document() is not None)

    #: Called with the effective filter text whenever it changes.
    on_readout = None

    def readout(self) -> str:
        """The effective filter, as shown in the dock, status bar and tooltip."""
        from .. import selection_ops as ops

        parts = [self.entity_kind.currentText(), self.depth_mode.currentText()]
        base = ops.SelectionFilter(
            "element",
            cell_types=[
                t.strip() for t in self.type_filter.text().split(",") if t.strip()
            ],
            blocks=[
                int(w)
                for w in self.block_filter.text().replace(",", " ").split()
                if w.isdigit()
            ],
            regions=[
                r.strip() for r in self.region_filter.text().split(",") if r.strip()
            ],
        )
        parts += base.readout().split(" · ")[2:]
        cad = self.entity_filter.text().strip()
        if cad:
            parts.append(f"CAD {cad}")
        return " · ".join(parts)

    def update_readout(self) -> None:
        text = self.readout()
        self.filter_readout.setText(f"Filter: {text}")
        if self.on_readout is not None:
            self.on_readout(text)

    def show_candidates(self, candidates) -> None:
        """List the cells under a click, front to back, and mark the first."""
        from .. import selection_ops as ops

        self._cycler = ops.CandidateCycler(list(candidates))
        self.candidates.clear()
        self.candidates.addItems([c.label() for c in self._cycler.candidates])
        if self._cycler.current is not None:
            self.candidates.setCurrentRow(0)

    def cycle_candidate(self, step: int = 1):
        """Highlight the next (or previous) candidate of the last click."""
        if self._cycler is None or not self._cycler.candidates:
            self.status.setText("Click a cell in query mode first")
            return None
        found = self._cycler.next() if step > 0 else self._cycler.prev()
        self.candidates.setCurrentRow(self._cycler.candidates.index(found))
        if self.scene is not None:
            self.scene.highlight_cells(
                [found.cell], color=(1.0, 0.0, 1.0), document=found.document
            )
            if self._on_render is not None:
                self._on_render()
        self.status.setText(found.label())
        return found

    def _pick_nodes(self, shape, geometry, cells, preview, size):
        """Save the nodes inside the gesture (of the filtered cells) as the
        node selection set ``picked nodes``."""
        from .. import selection_ops as ops

        doc = self.session.document()
        cam_points = self.scene.point_screen_positions(size=size)
        finite = np.flatnonzero(np.isfinite(cam_points).all(axis=1))
        xy = cam_points[finite]
        if shape == "rect":
            hit = ops.window_select(xy, geometry)
        elif shape == "lasso":
            hit = ops.lasso_select(xy, geometry)
        else:
            hit = ops.brush_select(xy, geometry[:2], geometry[2])
        allowed, offset = set(), 0
        for block in doc.mesh.cells:
            data = np.asarray(block.data)
            for k in range(len(block)):
                if offset + k in cells:
                    allowed.update(int(n) for n in np.ravel(data[k]))
            offset += len(block)
        nodes = sorted(set(int(n) for n in finite[hit]) & allowed)
        if preview:
            self.status.setText(f"Would pick {len(nodes)} node(s)")
        else:
            self.session.define_selection("picked nodes", target="node", ids=nodes)
            self.status.setText(f"Picked {len(nodes)} node(s) as 'picked nodes'")
        return len(nodes)

    def pick_in_view(
        self,
        shape: str,
        geometry,
        *,
        crossing=None,
        add=False,
        size=None,
        preview=False,
    ):
        """Select cells by their screen position: ``"rect"`` with
        ``(x0, y0, x1, y1)``, ``"lasso"`` with a polygon or ``"brush"`` with
        ``(x, y, radius)``. ``add`` extends the working set; ``preview`` only counts and highlights the cells
        the gesture would pick, leaving the working set alone. Returns the count."""
        from .. import selection_ops as ops

        if self.scene is None:
            self.status.setText("No view to pick in")
            return 0
        try:
            pos = self.scene.cell_screen_positions(size=size)
        except ValueError as exc:
            self.status.setText(str(exc))
            return 0
        finite = np.flatnonzero(np.isfinite(pos).all(axis=1))
        p = pos[finite]
        if shape not in ("rect", "lasso", "brush"):
            raise ValueError("shape must be rect, lasso or brush")
        boxes = None
        if shape == "rect" or crossing is not None:
            try:
                boxes = self.scene.cell_screen_bounds(size=size)[finite]
            except ValueError:
                boxes = None
        if shape == "rect":
            hit = ops.window_select(p, geometry, crossing=bool(crossing), bounds=boxes)
        elif shape == "lasso":
            hit = ops.lasso_select(p, geometry, crossing=bool(crossing), bounds=boxes)
        else:
            hit = ops.brush_select(
                p, geometry[:2], geometry[2], crossing=bool(crossing), bounds=boxes
            )
        chosen = set(map(int, finite[hit]))
        kind = self.entity_kind.currentText()
        if self.depth_mode.currentText() == "visible only":
            chosen &= self.scene.cell_visibility(
                sorted(chosen), any_part=bool(crossing)
            )
        types = [t.strip() for t in self.type_filter.text().split(",") if t.strip()]
        if types:
            blocks = [(b.type, len(b.data)) for b in self.session.document().mesh.cells]
            chosen = set(ops.filter_cell_types(sorted(chosen), blocks, types))
        wanted = [w for w in self.block_filter.text().replace(",", " ").split() if w]
        if wanted:
            blocks = [(b.type, len(b.data)) for b in self.session.document().mesh.cells]
            try:
                chosen = set(
                    ops.filter_blocks(sorted(chosen), blocks, [int(w) for w in wanted])
                )
            except ValueError as exc:
                self.status.setText(str(exc))
                return 0
        regions = [r.strip() for r in self.region_filter.text().split(",") if r.strip()]
        if regions:
            from ..layers import _region_cell_indices

            mesh = self.session.document().mesh
            allowed = set()
            for name in regions:
                found = _region_cell_indices(mesh, name)
                if not len(found):
                    self.status.setText(f"No cells in region {name!r}")
                    return 0
                allowed.update(int(c) for c in found)
            chosen &= allowed
        entities = self.entity_filter.text().strip()
        if entities:
            from .. import cad

            try:
                faces, edges = cad.parse_entities(entities)
            except ValueError as exc:
                self.status.setText(str(exc))
                return 0
            on_entity = cad.cells_of(self.session.document().mesh, faces, edges)
            if not len(on_entity):
                self.status.setText(f"No cells on the CAD entities {entities!r}")
                return 0
            chosen &= {int(c) for c in on_entity}
        if kind == "node":
            return self._pick_nodes(shape, geometry, chosen, preview, size)
        if kind == "part" and chosen:
            start, whole = 0, set()
            for block in self.session.document().mesh.cells:
                span = range(start, start + len(block))
                if chosen & set(span):
                    whole.update(span)
                start += len(block)
            chosen = whole
        if add:
            chosen |= set(self.session.working_selection())
        if preview:
            cells = sorted(chosen)
            self.status.setText(f"Would pick {len(cells)} cell(s)")
        else:
            cells = self.session.select_cells(sorted(chosen))
            self.status.setText(f"Picked {len(cells)} cell(s)")
        if self.scene is not None:
            self.scene.highlight_cells(cells, color=(1.0, 0.6, 0.0))
            if self._on_render is not None:
                self._on_render()
        return len(cells)

    def _growth_summary(self):
        angled = self.growth_mode.currentIndex() == 1
        self.growth_angle.setVisible(angled)
        self.growth_rings.setVisible(not angled)
        rings = self.growth_rings.value()
        parts = ["Growth options"]
        if angled:
            parts.append(self.growth_angle.text())
        elif rings != 1:
            parts.append(f"{rings} rings")
        if self.stop_material.isChecked():
            parts.append("materials")
        if self.stop_junction.isChecked():
            parts.append("junctions")
        label = " · ".join(parts)
        self.growth_toggle.setText(label)
        self.growth_toggle.setAccessibleName(label)

    def work(self, action: str) -> int:
        """Apply a working-selection action and draw the result."""
        s = self.session
        try:
            if action == "grow":
                cells = s.grow_selection(
                    rings=self.growth_rings.value(),
                    max_angle=(
                        self.growth_angle.value()
                        if self.growth_mode.currentIndex()
                        else None
                    ),
                    stop_at_material=self.stop_material.isChecked(),
                    stop_at_non_manifold=self.stop_junction.isChecked(),
                )
            elif action == "shrink":
                cells = s.shrink_selection()
            elif action == "invert":
                cells = s.invert_selection()
            elif action == "undo":
                cells = s.undo_selection()
            elif action == "redo":
                cells = s.redo_selection()
            else:
                name = self.name_edit.text().strip() or self._fresh_name("work")
                s.promote_selection(name)
                cells = s.working_selection()
                self.refresh()
                self.status.setText(f"Saved {len(cells)} cell(s) as {name}")
        except (ValueError, RuntimeError) as exc:
            self.status.setText(str(exc))
            return 0
        if action != "save":
            self.status.setText(f"Working selection: {len(cells)} cell(s)")
        if self.scene is not None:
            doc = s.document().name if hasattr(s, "document") else None
            self.scene.highlight_cells(cells, color=(1.0, 0.6, 0.0), document=doc)
            if self._on_render is not None:
                self._on_render()
        return len(cells)

    def highlight_selected(self) -> int:
        """Draw the selected set on its document; returns the cells drawn."""
        self._sync_buttons()
        name = self.selected_name()
        if self.scene is None:
            return 0
        if name is None:
            self.scene.clear_cell_highlight()
            count = 0
        else:
            sel = self.session.selection_sets[name]
            try:
                cells = self.session.selection_cells(name)
            except Exception as exc:
                self.status.setText(f"{name}: {exc}")
                return 0
            count = self.scene.highlight_cells(
                cells, color=(1.0, 0.0, 1.0), document=sel.document
            )
            self.status.setText(f"{name}: {len(cells)} cell(s) on {sel.document}")
        if self._on_render is not None:
            self._on_render()
        return count

    def combine_selected(self) -> Optional[str]:
        name = self.selected_name()
        if name is None:
            return None
        op = self.op_box.currentText()
        other = None if op == "invert" else self.other_box.currentText() or None
        if op != "invert" and other is None:
            QMessageBox.warning(self, "Combine", "choose the second set")
            return None
        result = f"{name}_{op}" + (f"_{other}" if other else "")
        code = call_text("session", "combine_selections", result, name, other, op=op)
        self._run(code)
        return code

    def delete_selected(self) -> Optional[str]:
        name = self.selected_name()
        if name is None:
            return None
        code = call_text("session", "delete_selection", name)
        self._run(code)
        return code

    def promote_selected(self) -> Optional[str]:
        name = self.selected_name()
        if name is None:
            return None
        code = call_text("session", "promote_selection_to_region", name)
        self._run(code)
        return code
