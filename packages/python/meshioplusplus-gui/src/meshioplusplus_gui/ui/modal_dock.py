"""Compare two sets of mode shapes with the modal assurance criterion."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QPushButton,
    QSlider,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)


class ModalDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Modal correlation", window)
        self.setObjectName("modalDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.doc_a, self.list_a = self._side(row, "Set A")
        self.doc_b, self.list_b = self._side(row, "Set B")
        self.doc_a.currentTextChanged.connect(
            lambda _t: self._fill(self.doc_a, self.list_a)
        )
        self.doc_b.currentTextChanged.connect(
            lambda _t: self._fill(self.doc_b, self.list_b)
        )
        form = QFormLayout()
        layout.addLayout(form)
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0.0, 1.0)
        self.threshold.setSingleStep(0.05)
        self.threshold.setValue(0.8)
        self.threshold.setAccessibleName("Match threshold")
        form.addRow("Match threshold", self.threshold)
        self.refresh_button = QPushButton("Refresh documents")
        self.refresh_button.clicked.connect(self.refresh)
        self.compare_button = QPushButton("Compare")
        self.compare_button.clicked.connect(self.compare)
        layout.addWidget(self.refresh_button)
        layout.addWidget(self.compare_button)
        self.amplitude = QDoubleSpinBox()
        self.amplitude.setRange(0.0, 1e9)
        self.amplitude.setValue(1.0)
        self.amplitude.setAccessibleName("Mode amplitude")
        form.addRow("Mode amplitude (display scale)", self.amplitude)
        self.phase = QSlider(Qt.Horizontal)
        self.phase.setRange(0, 360)
        self.phase.setAccessibleName("Mode phase")
        self.phase.valueChanged.connect(lambda _v: self.show_mode("A"))
        form.addRow("Phase (degrees)", self.phase)
        self.show_a = QPushButton("Show the selected mode of set A")
        self.show_a.clicked.connect(lambda: self.show_mode("A"))
        self.show_b = QPushButton("Show the selected mode of set B")
        self.show_b.clicked.connect(lambda: self.show_mode("B"))
        layout.addWidget(self.show_a)
        layout.addWidget(self.show_b)
        self.table = QTableWidget(0, 0)
        self.table.setAccessibleName("MAC matrix")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.refresh()

    def _side(self, row, title):
        box = QVBoxLayout()
        row.addLayout(box)
        box.addWidget(QLabel(title))
        combo = QComboBox()
        combo.setAccessibleName(f"{title} document")
        box.addWidget(combo)
        lst = QListWidget()
        lst.setSelectionMode(QAbstractItemView.MultiSelection)
        lst.setAccessibleName(f"{title} modes")
        box.addWidget(lst)
        return combo, lst

    def refresh(self):
        names = sorted(self.window.session.documents)
        for combo, lst in ((self.doc_a, self.list_a), (self.doc_b, self.list_b)):
            current = combo.currentText()
            combo.blockSignals(True)
            combo.clear()
            combo.addItems(names)
            if current in names:
                combo.setCurrentText(current)
            combo.blockSignals(False)
            self._fill(combo, lst)
        return names

    def _fill(self, combo, lst):
        lst.clear()
        name = combo.currentText()
        if name in self.window.session.documents:
            mesh = self.window.session.documents[name].mesh
            lst.addItems(sorted(mesh.point_data))

    def _chosen(self, lst):
        return [i.text() for i in lst.selectedItems()]

    def show_mode(self, side="A"):
        """Draw the first selected mode of set ``side`` as a deformed shape
        whose scale follows ``amplitude * sin(phase)``; sweeping the phase
        slider animates the mode."""
        import math

        doc, lst = (
            (self.doc_a, self.list_a) if side == "A" else (self.doc_b, self.list_b)
        )
        chosen = self._chosen(lst)
        if not chosen:
            self.status.setText("Select a mode to show")
            return None
        scale = self.amplitude.value() * math.sin(math.radians(self.phase.value()))
        try:
            self.window.session.set_view(
                doc.currentText(), warp_field=chosen[0], warp_scale=scale
            )
        except Exception as exc:
            self.status.setText(f"Cannot show mode: {exc}")
            return None
        self.status.setText(
            f"{chosen[0]} at phase {self.phase.value()}°, scale {scale:.4g}"
        )
        return scale

    def compare(self):
        try:
            res = self.window.session.mode_correlation(
                self.doc_a.currentText(),
                self._chosen(self.list_a),
                self.doc_b.currentText(),
                self._chosen(self.list_b),
                self.threshold.value(),
            )
        except Exception as exc:
            self.result = None
            self.status.setText(f"Cannot compare: {exc}")
            return None
        self.result = res
        m = res["mac"]
        self.table.setRowCount(m.shape[0])
        self.table.setColumnCount(m.shape[1])
        self.table.setHorizontalHeaderLabels(res["fields_b"])
        self.table.setVerticalHeaderLabels(res["fields_a"])
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                self.table.setItem(i, j, QTableWidgetItem(f"{m[i, j]:.3f}"))
        pairs = ", ".join(
            f"{res['fields_a'][i]}↔{res['fields_b'][j]} ({v:.2f})"
            for i, j, v in res["matches"]
        )
        self.status.setText(
            f"Matches: {pairs}" if pairs else "No pair above the threshold"
        )
        return res
