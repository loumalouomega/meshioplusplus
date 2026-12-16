"""Connector editor: list, validate, trace conflicts and show solver cards."""

from __future__ import annotations

from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import connectors


def parse_connectors(text):
    """One per line: ``name kind node_a node_b [value] [released,dofs]``."""
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        if len(w) < 4:
            raise ValueError(f"line {n}: expected name kind node_a node_b")
        value = 0.0
        released = ()
        for extra in w[4:]:
            if extra[0].isalpha():
                released = tuple(extra.split(","))
            else:
                value = float(extra)
        out.append(
            connectors.Connector(
                w[0], w[1], (int(w[2]), int(w[3])), released=released, value=value
            )
        )
    return out


class ConnectorDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Connectors", window)
        self.setObjectName("connectorDock")
        self.window = window
        self.cards = ""
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        layout.addWidget(QLabel("name kind node_a node_b [value] [released,dofs]"))
        self.text = QPlainTextEdit("s1 spring 1 2 1000 rx,ry,rz\nr1 rigid 3 4")
        self.text.setAccessibleName("Connectors")
        layout.addWidget(self.text)
        self.solver = QComboBox()
        self.solver.addItems(["calculix", "abaqus"])
        self.solver.setAccessibleName("Solver")
        layout.addWidget(self.solver)
        self.button = QPushButton("Check and show the solver cards")
        self.button.clicked.connect(self.check)
        layout.addWidget(self.button)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.report.setAccessibleName("Connector report")
        layout.addWidget(self.report)

    def check(self):
        try:
            items = parse_connectors(self.text.toPlainText())
            problems = connectors.conflicts(items)
            self.cards = "\n".join(
                connectors.solver_card(c, self.solver.currentText()) for c in items
            )
        except (ValueError, KeyError) as exc:
            self.report.setPlainText(f"Cannot check: {exc}")
            return None
        lines = [f"{k}: {', '.join(names)} ({d})" for k, names, d in problems]
        self.report.setPlainText(
            (
                "Conflicts:\n" + "\n".join(lines) + "\n\n"
                if lines
                else "No conflicts.\n\n"
            )
            + self.cards
        )
        return problems
