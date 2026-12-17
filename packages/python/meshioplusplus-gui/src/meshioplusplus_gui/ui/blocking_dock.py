"""Edit block divisions and links, check them and plan sweep layers."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import blocking
from .parameter_help import action_icon, group, parameter


class BlockingDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Blocking", window)
        self.setObjectName("blockingDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(("Block", "i", "j", "k"))
        self.table.setAccessibleName("Blocks")
        layout.addWidget(self.table)
        self.add_button = QPushButton("Add block")
        action_icon(self.add_button, "volume")
        self.add_button.clicked.connect(lambda: self.add_block())
        layout.addWidget(self.add_button)
        layout.addWidget(
            QLabel("Links: block, axis, block, axis (axis 0, 1 or 2) per line")
        )
        self.links = QPlainTextEdit()
        self.links.setMaximumHeight(70)
        self.links.setAccessibleName("Links")
        layout.addWidget(self.links)
        self.check_button = QPushButton("Check links")
        self.check_button.clicked.connect(self.check)
        self.fix_button = QPushButton("Propagate larger divisions")
        action_icon(self.fix_button, "link")
        self.fix_button.clicked.connect(self.propagate)
        layout.addWidget(self.check_button)
        layout.addWidget(self.fix_button)
        form = group(layout, "Sweep layers", "layers")
        self.length = QDoubleSpinBox()
        self.length.setRange(1e-9, 1e9)
        self.length.setValue(10.0)
        self.first = QDoubleSpinBox()
        self.first.setDecimals(6)
        self.first.setRange(1e-9, 1e9)
        self.first.setValue(0.5)
        self.ratio = QDoubleSpinBox()
        self.ratio.setRange(0.1, 10)
        self.ratio.setValue(1.2)
        for label, w in (
            ("Sweep length", self.length),
            ("First layer", self.first),
            ("Growth ratio", self.ratio),
        ):
            w.setAccessibleName(label)
            parameter(
                form,
                label,
                w,
                (
                    "Distance to fill with layers along the sweep direction."
                    if w is self.length
                    else None
                ),
            )
        self.sweep_button = QPushButton("Plan sweep layers")
        action_icon(self.sweep_button, "layers")
        self.sweep_button.clicked.connect(self.sweep)
        layout.addWidget(self.sweep_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def add_block(self, name=None, divisions=(4, 4, 4)):
        r = self.table.rowCount()
        self.table.insertRow(r)
        self.table.setItem(r, 0, QTableWidgetItem(name or f"block{r + 1}"))
        for c, d in enumerate(divisions, 1):
            box = QSpinBox()
            box.setRange(1, 100000)
            box.setValue(int(d))
            self.table.setCellWidget(r, c, box)
        return r

    def blocks(self):
        out = []
        for r in range(self.table.rowCount()):
            name = self.table.item(r, 0).text().strip()
            if not name:
                raise ValueError(f"Row {r + 1} needs a block name")
            out.append(
                blocking.Block(
                    name, [self.table.cellWidget(r, c).value() for c in (1, 2, 3)]
                )
            )
        if len({b.name for b in out}) != len(out):
            raise ValueError("Block names must be unique")
        return out

    def parsed_links(self, blocks):
        names = {b.name for b in blocks}
        out = []
        for n, line in enumerate(self.links.toPlainText().splitlines(), 1):
            if not line.strip():
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 4 or parts[0] not in names or parts[2] not in names:
                raise ValueError(f"Link line {n}: expected block, axis, block, axis")
            out.append((parts[0], int(parts[1]), parts[2], int(parts[3])))
            if not (0 <= out[-1][1] <= 2 and 0 <= out[-1][3] <= 2):
                raise ValueError(f"Link line {n}: axis must be 0, 1 or 2")
        return out

    def check(self):
        try:
            blocks = self.blocks()
            links = self.parsed_links(blocks)
        except ValueError as exc:
            self.status.setText(str(exc))
            return None
        bad = blocking.link_check(blocks, links)
        if bad:
            self.status.setText(
                "; ".join(
                    f"{a} axis {ia} has {da} but {b} axis {ib} has {db}"
                    for a, ia, b, ib, da, db in bad
                )
            )
        else:
            self.status.setText(f"Consistent: {blocking.total_cells(blocks)} cells")
        return bad

    def propagate(self):
        try:
            blocks = self.blocks()
            links = self.parsed_links(blocks)
        except ValueError as exc:
            self.status.setText(str(exc))
            return None
        blocking.propagate(blocks, links)
        for r, b in enumerate(blocks):
            for c, d in enumerate(b.divisions, 1):
                self.table.cellWidget(r, c).setValue(d)
        self.status.setText(f"Propagated: {blocking.total_cells(blocks)} cells")
        return blocks

    def sweep(self):
        try:
            layers = blocking.sweep_layers(
                self.length.value(), self.first.value(), self.ratio.value()
            )
        except ValueError as exc:
            self.status.setText(str(exc))
            return None
        self.status.setText(
            f"{len(layers)} layers, first {layers[0]:.4g}, last {layers[-1]:.4g}"
        )
        return layers
