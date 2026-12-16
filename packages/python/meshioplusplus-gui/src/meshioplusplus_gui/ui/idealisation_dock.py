"""Surface preparation: thin-wall check, seam search and sewing."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import idealisation


class IdealisationDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Surface preparation", window)
        self.setObjectName("idealisationDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.tolerance = QDoubleSpinBox()
        self.tolerance.setDecimals(9)
        self.tolerance.setRange(1e-12, 1e6)
        self.tolerance.setValue(1e-6)
        self.tolerance.setAccessibleName("Seam tolerance")
        form.addRow("Seam tolerance", self.tolerance)
        self.thickness = QDoubleSpinBox()
        self.thickness.setRange(0.0, 1e9)
        self.thickness.setValue(1.0)
        self.thickness.setAccessibleName("Wall thickness")
        self.span = QDoubleSpinBox()
        self.span.setRange(1e-9, 1e9)
        self.span.setValue(50.0)
        self.span.setAccessibleName("Smallest span")
        form.addRow("Thickness", self.thickness)
        form.addRow("Smallest span", self.span)
        self.thin_button = QPushButton("Check thin wall")
        self.thin_button.clicked.connect(self.check_thin)
        layout.addWidget(self.thin_button)
        self.find_button = QPushButton("Find seams")
        self.find_button.clicked.connect(self.find)
        self.sew_button = QPushButton("Sew nodes")
        self.sew_button.clicked.connect(self.sew)
        layout.addWidget(self.find_button)
        layout.addWidget(self.sew_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Node", "Node", "Distance"))
        self.table.setAccessibleName("Seams")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def check_thin(self):
        ratio = idealisation.thickness_ratio(self.thickness.value(), self.span.value())
        thin = idealisation.is_thin(self.thickness.value(), self.span.value())
        self.status.setText(
            f"Thickness is {ratio:.1%} of the span: "
            + ("a shell candidate" if thin else "keep it solid")
        )
        return thin

    def find(self):
        try:
            seams = self.window.session.find_seams(self.tolerance.value())
        except Exception as exc:
            self.status.setText(f"Cannot search: {exc}")
            return None
        self.table.setRowCount(len(seams))
        for r, (a, b, d) in enumerate(seams):
            for c, t in enumerate((str(a), str(b), f"{d:.3g}")):
                self.table.setItem(r, c, QTableWidgetItem(t))
        self.status.setText(f"{len(seams)} seam pair(s) within tolerance")
        return seams

    def sew(self):
        try:
            rep = self.window.session.sew_document(self.tolerance.value())
        except Exception as exc:
            self.status.setText(f"Cannot sew: {exc}")
            return None
        self.table.setRowCount(0)
        self.status.setText(
            f"Merged {rep['merged']} node(s); dropped {rep['dropped_cells']} "
            f"collapsed cell(s); {rep['nodes']} node(s) remain"
        )
        return rep
