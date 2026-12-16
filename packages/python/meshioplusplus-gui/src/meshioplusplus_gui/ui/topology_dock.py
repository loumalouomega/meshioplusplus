"""Report the conformal interfaces between open surface documents."""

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


class TopologyDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Shared topology", window)
        self.setObjectName("topologyDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.tolerance = QDoubleSpinBox()
        self.tolerance.setDecimals(9)
        self.tolerance.setRange(1e-12, 1e6)
        self.tolerance.setValue(1e-9)
        self.tolerance.setAccessibleName("Merge tolerance")
        form.addRow("Merge tolerance", self.tolerance)
        self.button = QPushButton("Find shared faces")
        self.button.clicked.connect(self.analyse)
        layout.addWidget(self.button)
        self.interfaces = QTableWidget(0, 3)
        self.interfaces.setHorizontalHeaderLabels(("Part", "Part", "Shared faces"))
        self.interfaces.setAccessibleName("Interfaces")
        layout.addWidget(self.interfaces)
        self.outer = QTableWidget(0, 2)
        self.outer.setHorizontalHeaderLabels(("Part", "Outer faces"))
        self.outer.setAccessibleName("Outer faces")
        layout.addWidget(self.outer)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def analyse(self):
        s = self.window.session
        if len(s.documents) < 1:
            self.status.setText("Open at least one surface document")
            return None
        report = s.shared_interfaces(tolerance=self.tolerance.value())
        self.interfaces.setRowCount(len(report["interfaces"]))
        for r, (pair, n) in enumerate(report["interfaces"].items()):
            for c, text in enumerate((pair[0], pair[1], str(n))):
                self.interfaces.setItem(r, c, QTableWidgetItem(text))
        self.outer.setRowCount(len(report["outer"]))
        for r, (name, n) in enumerate(report["outer"].items()):
            self.outer.setItem(r, 0, QTableWidgetItem(name))
            self.outer.setItem(r, 1, QTableWidgetItem(str(n)))
        self.status.setText(
            f"{len(report['interfaces'])} interface(s); "
            f"{report['merged_nodes']} node(s) identified across parts"
        )
        return report
