"""Derived point and cell fields with dependency tracking."""

from __future__ import annotations

import copy

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import field_expr
from ..field_graph import FieldGraph
from .parameter_help import action_icon, group, parameter


class DerivedFieldDock(QDockWidget):
    _ping = Signal()

    def __init__(self, window):
        super().__init__("Derived fields", window)
        self.setObjectName("derivedFieldDock")
        self.window = window
        self.graph = FieldGraph()
        self.expressions = {}
        self.where = {}  # field name -> "point" or "cell"
        self._computing = False
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Derived field", "operation")
        self.name = QLineEdit()
        self.name.setPlaceholderText("name")
        self.name.setAccessibleName("Field name")
        self.expr = QLineEdit()
        self.expr.setPlaceholderText("expression, e.g. sqrt(ux**2 + uy**2)")
        self.expr.setAccessibleName("Expression")
        self.assoc = QComboBox()
        self.assoc.addItems(("point", "cell"))
        self.assoc.setAccessibleName("Field association")
        parameter(
            form,
            "Name",
            self.name,
            "Identifier for the result. Use it in other expressions to build dependent fields.",
        )
        parameter(
            form,
            "Association",
            self.assoc,
            "Choose point for nodal values or cell for one value per element. Match the input fields.",
        )
        parameter(
            form,
            "Expression",
            self.expr,
            "Combine field names with arithmetic or functions. For example, Temperature - 20 gives the difference from a reference of 20.",
        )
        self.define_button = QPushButton("Define")
        self.define_button.clicked.connect(lambda: self.define())
        layout.addWidget(self.define_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Field", "Expression", "State"))
        self.table.setAccessibleName("Derived fields")
        layout.addWidget(self.table)
        self.compute_button = QPushButton("Recompute stale fields")
        action_icon(self.compute_button, "reset")
        self.compute_button.clicked.connect(self.recompute)
        layout.addWidget(self.compute_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self._ping.connect(self._mesh_changed)
        window.session.subscribe(
            lambda event, _n: self._ping.emit() if event == "changed" else None
        )

    def _mesh_changed(self):
        """A mesh edit may have changed any stored input of a derived field."""
        if self._computing:
            return
        for src in {r for reads in self.graph.deps.values() for r in reads}:
            if src not in self.graph.deps:
                self.graph.changed(src)
        self._fill()

    def define(self, name=None, expr=None, where=None):
        name = (name if name is not None else self.name.text()).strip()
        expr = (expr if expr is not None else self.expr.text()).strip()
        if not name.isidentifier():
            self.status.setText("Give the field an identifier as a name")
            return False
        try:
            self.graph.define(name, field_expr.reads(expr))
        except ValueError as exc:
            self.status.setText(f"Cannot define: {exc}")
            return False
        self.expressions[name] = expr
        self.where[name] = where or self.assoc.currentText()
        self._fill()
        self.status.setText(f"Defined {name}")
        return True

    def _fill(self):
        names = sorted(self.expressions)
        self.table.setRowCount(len(names))
        for r, n in enumerate(names):
            why = self.graph.explain(n)
            state = "stale" if n in self.graph.stale else "current"
            if why:
                state += f" (inputs: {', '.join(why)})"
            label = f"{n} ({self.where.get(n, 'point')})"
            for c, t in enumerate((label, self.expressions[n], state)):
                self.table.setItem(r, c, QTableWidgetItem(t))

    def recompute(self):
        try:
            doc = self.window.session._require(None)
        except Exception as exc:
            self.status.setText(f"Cannot compute: {exc}")
            return None
        order = self.graph.order()
        if not order:
            self.status.setText("Every derived field is current")
            return []
        mesh = copy.deepcopy(doc.mesh)
        point_fields = {k: np.asarray(v) for k, v in mesh.point_data.items()}
        cell_fields = {
            k: np.concatenate([np.asarray(b) for b in blocks])
            for k, blocks in mesh.cell_data.items()
        }
        sizes = [len(b.data) for b in mesh.cells]
        done, errors, failed = [], [], set()
        for n in order:
            if failed & set(self.graph.deps[n]):
                continue
            cell = self.where.get(n) == "cell"
            fields = cell_fields if cell else point_fields
            try:
                value = field_expr.evaluate(self.expressions[n], fields)
            except (KeyError, ValueError) as exc:
                errors.append(f"Cannot compute {n}: {exc}")
                failed.add(n)
                continue
            count = sum(sizes) if cell else len(mesh.points)
            value = np.broadcast_to(value, (count,)).copy()
            fields[n] = value
            if cell:
                mesh.cell_data[n] = list(np.split(value, np.cumsum(sizes)[:-1]))
            else:
                mesh.point_data[n] = value
            self.graph.computed(n)
            done.append(n)
        if done:
            self._computing = True
            try:
                self.window.session._replace(doc, mesh, label="derived fields")
            finally:
                self._computing = False
            self.status.setText("Computed " + ", ".join(done))
        if errors:
            self.status.setText(
                "; ".join(([self.status.text()] if done else []) + errors)
            )
        self._fill()
        return done

    def provenance(self, name, index):
        """Where one sample of a derived field came from: its expression, the
        association, the input values at that entity and the stored result.

        ``index`` is the point number or the global (block-major) cell number.
        Raises ``KeyError`` for a field that is not derived and ``IndexError``
        for an entity out of range."""
        if name not in self.expressions:
            raise KeyError(f"{name!r} is not a derived field")
        mesh = self.window.session._require(None).mesh
        cell = self.where.get(name) == "cell"
        if cell:
            data = {
                k: np.concatenate([np.asarray(b) for b in blocks])
                for k, blocks in mesh.cell_data.items()
            }
        else:
            data = {k: np.asarray(v) for k, v in mesh.point_data.items()}
        stored = data.get(name)
        total = sum(len(b.data) for b in mesh.cells) if cell else len(mesh.points)
        if not 0 <= index < total:
            raise IndexError(f"{'cell' if cell else 'point'} {index} is out of range")
        inputs = {
            r: float(np.ravel(data[r][index])[0])
            for r in self.graph.deps[name]
            if r in data
        }
        return dict(
            field=name,
            expression=self.expressions[name],
            association="cell" if cell else "point",
            index=index,
            inputs=inputs,
            value=None if stored is None else float(np.ravel(stored[index])[0]),
            stale=name in self.graph.stale,
        )
