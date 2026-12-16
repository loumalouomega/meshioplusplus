"""Surface preparation: thin-wall check, seam search and sewing."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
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
from .parameter_help import parameter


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
        parameter(form, "Seam tolerance", self.tolerance)
        self.thickness = QDoubleSpinBox()
        self.thickness.setRange(0.0, 1e9)
        self.thickness.setValue(1.0)
        self.thickness.setAccessibleName("Wall thickness")
        self.span = QDoubleSpinBox()
        self.span.setRange(1e-9, 1e9)
        self.span.setValue(50.0)
        self.span.setAccessibleName("Smallest span")
        parameter(form, "Thickness", self.thickness)
        parameter(form, "Smallest span", self.span)
        self.thin_button = QPushButton("Check thin wall")
        self.thin_button.clicked.connect(self.check_thin)
        layout.addWidget(self.thin_button)
        self.find_button = QPushButton("Find seams")
        self.find_button.clicked.connect(self.find)
        self.select_button = QPushButton("Select cells at seams")
        self.select_button.clicked.connect(self.select_seams)
        self.sew_button = QPushButton("Sew nodes")
        self.sew_button.clicked.connect(self.sew)
        layout.addWidget(self.find_button)
        layout.addWidget(self.select_button)
        layout.addWidget(self.sew_button)
        self.top = QComboBox()
        self.top.setAccessibleName("Top face document")
        self.bottom = QComboBox()
        self.bottom.setAccessibleName("Bottom face document")
        parameter(form, "Top face", self.top)
        parameter(form, "Bottom face", self.bottom)
        self.nearest = QCheckBox(
            "Faces do not match: pair each top node with the nearest bottom node"
        )
        layout.addWidget(self.nearest)
        self.to_surface = QCheckBox(
            "Measure to the other face's surface, not to its nodes"
        )
        layout.addWidget(self.to_surface)
        self.refresh_button = QPushButton("Refresh documents")
        self.refresh_button.clicked.connect(self.refresh)
        self.mid_button = QPushButton("Extract midsurface")
        self.mid_button.clicked.connect(self.extract)
        layout.addWidget(self.refresh_button)
        layout.addWidget(self.mid_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Node", "Node", "Distance"))
        self.table.setAccessibleName("Seams")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def refresh(self):
        names = sorted(self.window.session.documents)
        for box in (self.top, self.bottom):
            current = box.currentText()
            box.clear()
            box.addItems(names)
            if current in names:
                box.setCurrentText(current)
        if len(names) > 1 and self.top.currentText() == self.bottom.currentText():
            self.bottom.setCurrentIndex(1)
        return names

    def extract(self):
        try:
            res = self.window.session.extract_midsurface(
                self.top.currentText(),
                self.bottom.currentText(),
                nearest=self.nearest.isChecked(),
                surface=self.to_surface.isChecked(),
            )
        except Exception as exc:
            self.status.setText(f"Cannot extract: {exc}")
            return None
        self.status.setText(
            f"Added {res['document'].name}: thickness {res['minimum']:.4g} to "
            f"{res['maximum']:.4g} (mean {res['mean']:.4g})"
        )
        return res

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

    def select_seams(self):
        """Put the cells that use a seam node in the working selection, so the
        viewport shows where the gaps are."""
        seams = self.find()
        if seams is None:
            return None
        if not seams:
            self.status.setText("No seams within the tolerance")
            return []
        nodes = {int(i) for a, b, _ in seams for i in (a, b)}
        doc = self.window.session.document()
        cells, offset = [], 0
        for block in doc.mesh.cells:
            for k, row in enumerate(block.data):
                if nodes & {int(i) for i in row}:
                    cells.append(offset + k)
            offset += len(block.data)
        self.window.session.select_cells(cells)
        self.status.setText(
            f"{len(seams)} seam pair(s); selected {len(cells)} cell(s) that use them"
        )
        return cells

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
