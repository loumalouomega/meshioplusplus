"""Static sections, path diagrams and signed load histories."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog,
    QFileDialog,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import section_loads as loads


class SectionTab(QWidget):
    def __init__(self, session):
        super().__init__()
        self.session = session
        layout = QVBoxLayout(self)
        form = QFormLayout()
        layout.addLayout(form)

        def field(name, text):
            w = QLineEdit(text)
            w.setAccessibleName(name)
            form.addRow(name, w)
            return w

        self.field = field("Stress", "cell:S")
        self.basis = field("Local axes (one XYZ per comma)", "")
        self.basis.setPlaceholderText("Use field axes")
        self.origin = field("Plane XYZ", "0.5 0 0")
        self.normal = field("Outward normal", "1 0 0")
        self.about = field("Moment about XYZ", "0 0 0")
        pick = QPushButton("Use last Find location for moment")
        form.addRow(pick)
        pick.clicked.connect(self.pick)
        self.path = field("Path stations (comma separated)", "0.1 0.5 0.5, 0.9 0.5 0.5")
        self.up = field("Path up", "0 1 0")
        self.reaction = field("Nodal reactions", "RF")
        self.applied = field("Nodal applied loads", "CF")
        for mode, label in (
            ("cut", "Integrate active section"),
            ("path", "Draw path diagrams"),
            ("balance", "Export negative-side balance CSV"),
        ):
            button = QPushButton(label)
            button.clicked.connect(lambda checked=False, m=mode: self.run(m))
            layout.addWidget(button)
        self.status = QLabel(
            "Use consistent stress and length units. External forces are world vectors."
        )
        self.status.setTextFormat(Qt.PlainText)
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        layout.addStretch()

    def pick(self):
        found = self.session.last_result
        if (
            isinstance(found, dict)
            and found.get("document") == self.session.active
            and "location" in found
        ):
            self.about.setText(" ".join(map(str, found["location"])))
        else:
            self.status.setText("Find a node or cell in the active document first.")

    def run(self, mode):
        def vector(text):
            return loads.xyz(text.split())

        def vectors(widget):
            return np.array([vector(x) for x in widget.text().split(",")])

        try:
            doc = self.session.document()
            if doc is None:
                raise ValueError("Open a result first")
            field = self.field.text().strip()
            from ..field_units import specification

            basis = (
                vectors(self.basis).T
                if self.basis.text().strip()
                else specification(doc, field)["basis"]
            )
            if mode == "path":
                rows = loads.sweep(
                    doc.mesh, field, vectors(self.path), vector(self.up.text()), basis
                )
                self.plot(rows)
                self.status.setText(f"{len(rows)} stations on {doc.name}")
                return
            args = (
                field,
                vector(self.origin.text()),
                vector(self.normal.text()),
                vector(self.about.text()),
            )
            if mode == "cut":
                r = loads.section(doc.mesh, *args, basis)
                self.status.setText(
                    f"Supported area {r['area']:.7g}\nForce {r['force']}\nMoment {r['moment']}\nUnsupported element IDs {r['unsupported']}"
                )
                return
            frames = (
                (doc.series[i] for i in range(len(doc.series)))
                if doc.series is not None
                else [(0, doc.mesh)]
            )
            rows = list(
                loads.balance(
                    frames,
                    *args,
                    self.reaction.text().strip(),
                    self.applied.text().strip(),
                    basis,
                )
            )
            if not rows:
                raise ValueError("Empty result history")
            path, _ = QFileDialog.getSaveFileName(
                self, "Signed residuals", "balance.csv", "CSV (*.csv)"
            )
            if path:
                loads.export(path, rows)
                self.status.setText(f"Exported {len(rows)} balances to {path}")
        except (
            ValueError,
            TypeError,
            KeyError,
            RuntimeError,
            ImportError,
            OSError,
        ) as exc:
            self.status.setText(str(exc))

    def plot(self, rows):
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        dialog = QDialog(self)
        dialog.setAttribute(Qt.WA_DeleteOnClose)
        dialog.setWindowTitle("Section loads")
        canvas = FigureCanvasQTAgg(Figure(figsize=(8, 5), constrained_layout=True))
        QVBoxLayout(dialog).addWidget(canvas)
        loads.draw(canvas.figure, rows)
        dialog.show()
