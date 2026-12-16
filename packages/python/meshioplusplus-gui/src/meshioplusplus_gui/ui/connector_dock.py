"""Connector editor: list, validate, trace conflicts and show solver cards."""

from __future__ import annotations

from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QLineEdit,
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
        self.draw_button = QPushButton("Draw the connectors on the active model")
        self.draw_button.clicked.connect(self.draw)
        layout.addWidget(self.draw_button)
        self.field = QLineEdit("displacement")
        self.field.setAccessibleName("Displacement field")
        layout.addWidget(self.field)
        self.motion_button = QPushButton("Report axial and shear motion from the field")
        self.motion_button.clicked.connect(self.motion)
        layout.addWidget(self.motion_button)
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

    def draw(self):
        """Draw each connector (a line and its local basis) between the
        active model's nodes, whose ids are point indices."""
        try:
            items = parse_connectors(self.text.toPlainText())
            doc = self.window.session.document()
            scene = getattr(self.window, "scene", None)
            if scene is None:
                raise ValueError("there is no viewport to draw in")
            pos = {i: p for i, p in enumerate(doc.mesh.points)}
            verts, segs, missing = connectors.overlay(items, pos)
        except (ValueError, KeyError) as exc:
            self.report.setPlainText(f"Cannot draw: {exc}")
            return None
        drawn = scene.show_overlay_lines(verts, segs, color=(0.9, 0.3, 0.6))
        note = f"; no such node for {', '.join(missing)}" if missing else ""
        self.report.setPlainText(f"Drew {len(items) - len(missing)} connector(s){note}")
        return drawn

    def motion(self):
        """Axial and shear relative motion of every connector, in its local
        basis, from a point displacement field of the active model."""
        try:
            items = parse_connectors(self.text.toPlainText())
            doc = self.window.session.document()
            name = self.field.text().strip()
            data = doc.mesh.point_data.get(name)
            if data is None:
                raise KeyError(f"the model has no point field {name!r}")
            rows = []
            for c in items:
                rel = connectors.relative_motion(c, data)
                f = connectors.connector_force(c, data)
                rows.append(
                    f"{c.name}: axial {rel['axial']:.6g}, shear {rel['shear']:.6g}"
                    + (f", force {', '.join(f'{v:.6g}' for v in f)}" if f else "")
                )
        except (ValueError, KeyError, IndexError) as exc:
            self.report.setPlainText(f"Cannot report: {exc}")
            return None
        self.report.setPlainText("\n".join(rows))
        return rows
