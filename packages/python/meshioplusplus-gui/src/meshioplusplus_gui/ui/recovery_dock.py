"""Recover nodal values from cell results and flag averaging jumps."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .parameter_help import action_icon, group, parameter


class RecoveryDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Nodal recovery", window)
        self.setObjectName("recoveryDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.field = QComboBox()
        self.field.setAccessibleName("Cell field")
        form = group(layout, "Average cell results", "layers")
        parameter(
            form,
            "Cell field",
            self.field,
            "Choose the cell result to average at shared nodes. Large jumps indicate disagreement between adjacent cells.",
        )
        self.refresh_button = QPushButton("Refresh fields")
        self.refresh_button.clicked.connect(self.refresh)
        layout.addWidget(self.refresh_button)
        self.recover_button = QPushButton("Average to nodes")
        self.recover_button.clicked.connect(self.recover)
        self.select_button = QPushButton("Select cells at flagged nodes")
        action_icon(self.select_button, "selection")
        self.select_button.clicked.connect(self.select_flagged)
        self.show_button = QPushButton("Colour the model by the jump index")
        self.show_button.clicked.connect(self.show_jump)
        layout.addWidget(self.recover_button)
        layout.addWidget(self.show_button)
        layout.addWidget(self.select_button)
        self.dat_path = QLineEdit()
        self.dat_path.setAccessibleName("Solver results file")
        self.dat_path.setPlaceholderText("CalculiX .dat or a .csv, .tsv or .txt table")
        form = group(layout, "Integration-point results", "import")
        files = QHBoxLayout()
        files.addWidget(self.dat_path)
        browse = QPushButton("Browse…")
        action_icon(browse, "open")
        browse.setAccessibleName("Browse for integration-point results")
        browse.clicked.connect(self.browse_samples)
        files.addWidget(browse)
        form.addRow("Results file", files)
        self.sample_time = QLineEdit()
        self.sample_time.setAccessibleName("Solver sample time")
        self.sample_time.setPlaceholderText("Time (leave blank for the last table)")
        parameter(
            form,
            "Time",
            self.sample_time,
            "Enter a solver time or leave blank to read the last available table.",
        )
        self.dat_button = QPushButton("Read the integration-point stresses")
        action_icon(self.dat_button, "import")
        self.dat_button.clicked.connect(self.read_dat)
        layout.addWidget(self.dat_button)
        self.sample_field = QComboBox()
        self.sample_field.setAccessibleName("Integration-point field")
        form = group(layout, "Inspect samples", "table")
        parameter(
            form,
            "Component",
            self.sample_field,
            "Choose a stress component from the imported integration points.",
        )
        self.sample_cell = QSpinBox()
        self.sample_cell.setRange(0, 2_000_000_000)
        self.sample_cell.setAccessibleName("Cell to inspect")
        parameter(
            form,
            "Cell index",
            self.sample_cell,
            "Use the zero-based mesh cell index. Index 0 selects the first element.",
        )
        self.inspect_button = QPushButton("Inspect the integration-point samples")
        action_icon(self.inspect_button, "query")
        self.inspect_button.clicked.connect(self.inspect_samples)
        layout.addWidget(self.inspect_button)
        self.sample_table = QTableWidget(0, 2)
        self.sample_table.setHorizontalHeaderLabels(("Sample", "Value"))
        self.sample_table.setAccessibleName("Integration-point samples")
        layout.addWidget(self.sample_table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)
        self.report = None
        self.refresh()

    def refresh(self):
        self.field.clear()
        self.sample_field.clear()
        doc = self.window.session.document()
        if doc is None:
            return []
        self.sample_field.addItems(
            sorted(
                k
                for k, blocks in doc.mesh.cell_data.items()
                if blocks and all(getattr(v, "ndim", 1) >= 2 for v in blocks)
            )
        )
        names = sorted(
            k
            for k, blocks in doc.mesh.cell_data.items()
            if all(getattr(v, "ndim", 1) == 1 for v in blocks)
        )
        self.field.addItems(names)
        return names

    def recover(self):
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar cell field in the active document")
            return None
        try:
            self.report = self.window.session.recover_field(name)
        except Exception as exc:
            self.status.setText(f"Cannot recover: {exc}")
            return None
        r = self.report
        self.status.setText(
            f"{r['nodes']} node(s) averaged; largest jump index {r['max_jump']:.3g}; "
            f"{len(r['flagged'])} node(s) above 0.5 where averaging hides a jump"
        )
        return r

    def show_jump(self):
        """Colour the active document by the jump index of the chosen field,
        so the places where averaging hides a jump stand out in the viewport.
        Averages first when the field has not been averaged yet."""
        name = self.field.currentText()
        if not name:
            self.status.setText("No scalar cell field in the active document")
            return None
        session = self.window.session
        point_name = f"{name}:jump"
        doc = session.document()
        if point_name not in doc.mesh.point_data and self.recover() is None:
            return None
        try:
            session.set_view(
                color_by=f"point:{point_name}", cmap="viridis", range=(0.0, 1.0)
            )
        except (KeyError, ValueError) as exc:
            self.status.setText(f"Cannot colour by the jump: {exc}")
            return None
        self.status.setText(
            f"Coloured by {point_name} from 0 (smooth) to 1 (a jump the average hides)"
        )
        return point_name

    def select_flagged(self):
        if not self.report or not self.report["flagged"]:
            self.status.setText("No flagged nodes")
            return []
        doc = self.window.session.document()
        flagged = set(self.report["flagged"])
        cells, offset = [], 0
        for block in doc.mesh.cells:
            for k, row in enumerate(block.data):
                if flagged & set(int(i) for i in row):
                    cells.append(offset + k)
            offset += len(block.data)
        self.window.session.select_cells(cells)
        self.status.setText(f"Selected {len(cells)} cell(s) around flagged nodes")
        return cells

    def browse_samples(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open integration-point results",
            self.dat_path.text(),
            "Solver results (*.dat *.csv *.tsv *.txt);;All files (*)",
        )
        if path:
            self.dat_path.setText(path)

    def read_dat(self):
        """Read a CalculiX or plain stress table as a cell field of
        integration-point samples and select it in the inspector."""
        path = self.dat_path.text().strip()
        if not path:
            self.status.setText("Name the .dat, .csv, .tsv or .txt file to read")
            return None
        try:
            value = self.sample_time.text().strip()
            rep = self.window.session.load_solver_samples(
                path, time=float(value) if value else None
            )
        except (OSError, ValueError, KeyError) as exc:
            self.status.setText(f"Cannot read the results: {exc}")
            return None
        self.refresh()
        index = self.sample_field.findText(rep["field"])
        if index >= 0:
            self.sample_field.setCurrentIndex(index)
        self.status.setText(
            f"Read {rep['field']}: {rep['cells']} cell(s) with {rep['samples']} "
            f"integration point(s), {len(rep['columns'])} component(s)"
        )
        return rep

    def inspect_samples(self):
        """List the raw samples of one cell, with their mean and spread."""
        name = self.sample_field.currentText()
        if not name:
            self.status.setText("No integration-point field in the active document")
            return None
        try:
            rep = self.window.session.integration_samples(
                name, self.sample_cell.value()
            )
        except (KeyError, ValueError, IndexError) as exc:
            self.status.setText(f"Cannot inspect: {exc}")
            return None
        samples = rep["samples"]
        self.sample_table.setRowCount(len(samples))
        for i, row in enumerate(samples):
            text = ", ".join(
                f"{v:.6g}" for v in (row if hasattr(row, "__len__") else [row])
            )
            self.sample_table.setItem(i, 0, QTableWidgetItem(str(i + 1)))
            self.sample_table.setItem(i, 1, QTableWidgetItem(text))
        mean = rep["mean"]
        mean_text = ", ".join(
            f"{v:.6g}" for v in (mean if hasattr(mean, "__len__") else [mean])
        )
        self.status.setText(
            f"Cell {rep['cell']}: {len(samples)} sample(s), mean {mean_text}, "
            + f"spread {rep['spread']:.3g} of the largest magnitude"
        )
        return rep
