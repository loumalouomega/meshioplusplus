"""Derived point fields with dependency tracking."""

from __future__ import annotations

import copy

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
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


class DerivedFieldDock(QDockWidget):
    _ping = Signal()

    def __init__(self, window):
        super().__init__("Derived fields", window)
        self.setObjectName("derivedFieldDock")
        self.window = window
        self.graph = FieldGraph()
        self.expressions = {}
        self._computing = False
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.name = QLineEdit()
        self.name.setPlaceholderText("name")
        self.name.setAccessibleName("Field name")
        self.expr = QLineEdit()
        self.expr.setPlaceholderText("expression, e.g. sqrt(ux**2 + uy**2)")
        self.expr.setAccessibleName("Expression")
        row.addWidget(self.name)
        row.addWidget(self.expr)
        self.define_button = QPushButton("Define")
        self.define_button.clicked.connect(lambda: self.define())
        layout.addWidget(self.define_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Field", "Expression", "State"))
        self.table.setAccessibleName("Derived fields")
        layout.addWidget(self.table)
        self.compute_button = QPushButton("Recompute stale fields")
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

    def define(self, name=None, expr=None):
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
            for c, t in enumerate((n, self.expressions[n], state)):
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
        fields = {k: np.asarray(v) for k, v in mesh.point_data.items()}
        done, errors, failed = [], [], set()
        for n in order:
            if failed & set(self.graph.deps[n]):
                continue
            try:
                value = field_expr.evaluate(self.expressions[n], fields)
            except (KeyError, ValueError) as exc:
                errors.append(f"Cannot compute {n}: {exc}")
                failed.add(n)
                continue
            value = np.broadcast_to(value, (len(mesh.points),)).copy()
            fields[n] = mesh.point_data[n] = value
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
