"""Laminate layup editor with ABD summary and ply failure indices."""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import layup_text
from .parameter_help import group, parameter
from .tool_panels import section

# (key, label, default) in SI units
MATERIAL = (
    ("E1", "E1 (Pa)", 140e9),
    ("E2", "E2 (Pa)", 10e9),
    ("G12", "G12 (Pa)", 5e9),
    ("nu12", "nu12", 0.3),
)
STRENGTH = (
    ("Xt", "Xt (Pa)", 1500e6),
    ("Xc", "Xc (Pa)", 1200e6),
    ("Yt", "Yt (Pa)", 50e6),
    ("Yc", "Yc (Pa)", 250e6),
    ("S", "S (Pa)", 70e6),
)


class StackPicture(QWidget):
    """Plies drawn bottom to top at their relative thickness, labelled with
    the fibre angle; failed plies are outlined red."""

    def __init__(self):
        super().__init__()
        self.setMinimumHeight(120)
        self.setAccessibleName("Stacking order")
        self.plies = []
        self.failed = set()

    def set_plies(self, plies, failed=()):
        self.plies, self.failed = list(plies), set(failed)
        self.update()

    def paintEvent(self, _event):
        if not self.plies:
            return
        p = QPainter(self)
        total = sum(t for _, t in self.plies)
        h = self.height() - 10
        y = self.height() - 5
        for i, (angle, t) in enumerate(self.plies):
            ph = max(h * t / total, 1.0)
            y -= ph
            hue = int(abs(angle) % 180) * 2
            p.setBrush(QColor.fromHsv(hue, 90, 230))
            p.setPen(QPen(QColor("#c1121f") if i in self.failed else QColor("#555"), 2))
            p.drawRect(QRectF(10, y, self.width() - 20, ph))
            if ph >= 12:
                p.setPen(QColor("#222"))
                p.drawText(
                    QRectF(10, y, self.width() - 20, ph),
                    Qt.AlignCenter,
                    f"{i + 1}: {angle:g} deg",
                )


class LayupDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Laminate", window)
        self.setObjectName("layupDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Ply stiffness", "material")
        self.fields = {}
        for key, label, default in MATERIAL + STRENGTH:
            if key == "Xt":
                form = group(layout, "Ply strengths", "layers")
            box = QDoubleSpinBox()
            box.setDecimals(4 if key == "nu12" else 0)
            box.setRange(0.0, 1e15)
            box.setValue(default)
            box.setAccessibleName(label)
            self.fields[key] = box
            parameter(form, label, box)
        layout.addWidget(QLabel("Plies, bottom to top: angle thickness"))
        self.plies = QPlainTextEdit("0 0.000125\n90 0.000125\n45 0.000125")
        self.plies.setMaximumHeight(80)
        self.plies.setAccessibleName("Plies")
        layout.addWidget(self.plies)
        self.symmetric = QCheckBox("Mirror the plies about the mid-plane")
        layout.addWidget(self.symmetric)
        self.strain = QLineEdit("0.002 0 0")
        self.strain.setAccessibleName("Mid-plane strain")
        form2 = QFormLayout()
        parameter(form2, "Strain ex ey gxy", self.strain)
        layout.addLayout(form2)
        self.button = QPushButton("Analyse")
        self.button.clicked.connect(self.analyse)
        layout.addWidget(self.button)
        options0 = section(layout, "Fibre orientation")
        self.reference = QLineEdit("1 0 0")
        self.reference.setAccessibleName("Reference direction")
        self.offset = QDoubleSpinBox()
        self.offset.setRange(-360.0, 360.0)
        self.offset.setAccessibleName("Fibre angle")
        orient = QFormLayout()
        orient.addRow("Reference direction", self.reference)
        self.axis = QLineEdit()
        self.axis.setAccessibleName("Circumferential axis")
        self.axis.setPlaceholderText("x y z dx dy dz (empty = uniform)")
        orient.addRow("Circle about axis", self.axis)
        self.field_expr = QLineEdit()
        self.field_expr.setAccessibleName("Direction expressions")
        self.field_expr.setPlaceholderText("-y, x, 0  (in the centroid x, y, z)")
        orient.addRow("Direction from expressions", self.field_expr)
        self.samples = QPlainTextEdit()
        self.samples.setAccessibleName("Direction samples")
        self.samples.setPlaceholderText("x y z dx dy dz per line (interpolated)")
        self.samples.setFixedHeight(70)
        orient.addRow("Direction samples", self.samples)
        self.samples_file = QLineEdit()
        self.samples_file.setAccessibleName("Samples file")
        self.samples_file.setPlaceholderText("samples.csv (x y z dx dy dz per line)")
        orient.addRow("Samples file", self.samples_file)
        self.samples_button = QPushButton("Load the samples from the file")
        self.samples_button.clicked.connect(self.load_samples)
        orient.addRow("", self.samples_button)
        orient.addRow("Fibre angle (deg)", self.offset)
        options0.addLayout(orient)
        self.orient_button = QPushButton("Assign fibre directions to the surface cells")
        self.orient_button.clicked.connect(self.orient)
        options0.addWidget(self.orient_button)
        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(("Ply", "Angle", "s1", "s2", "Tsai-Wu"))
        self.table.setAccessibleName("Ply results")
        layout.addWidget(self.table)
        self.stack = StackPicture()
        layout.addWidget(self.stack)
        self.hide_button = QPushButton("Hide fibre arrows")
        self.hide_button.clicked.connect(self.hide_directions)
        layout.addWidget(self.hide_button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def analyse(self):
        try:
            strain = [float(x) for x in self.strain.text().replace(",", " ").split()]
            if len(strain) != 3:
                raise ValueError("three strain components are needed")
            res = layup_text.analyse(
                layup_text.parse_plies(self.plies.toPlainText()),
                {k: self.fields[k].value() for k, *_ in MATERIAL},
                {k: self.fields[k].value() for k, *_ in STRENGTH},
                strain,
                symmetric=self.symmetric.isChecked(),
            )
        except (ValueError, ZeroDivisionError) as exc:
            self.result = None
            self.status.setText(f"Cannot analyse: {exc}")
            return None
        self.result = res
        plies = layup_text.parse_plies(self.plies.toPlainText())
        if self.symmetric.isChecked():
            plies = list(plies) + list(plies)[::-1]
        self.stack.set_plies(plies, res["failed"])
        self.table.setRowCount(res["ply_count"])
        for i in range(res["ply_count"]):
            s = res["stresses"][i]
            for c, t in enumerate(
                (
                    str(i + 1),
                    f"{res['angles'][i]:g}",
                    f"{s[0]:.4g}",
                    f"{s[1]:.4g}",
                    f"{res['index'][i]:.4g}",
                )
            ):
                self.table.setItem(i, c, QTableWidgetItem(t))
        verdict = (
            f"ply {', '.join(str(i + 1) for i in res['failed'])} fail(s)"
            if res["failed"]
            else "no ply fails"
        )
        self.status.setText(
            f"{res['ply_count']} ply(ies), thickness {res['thickness']:.6g}, "
            + ("symmetric" if res["symmetric"] else "unsymmetric (coupled)")
            + f"; worst Tsai-Wu {res['index'][res['worst']]:.3g} in ply "
            f"{res['worst'] + 1}; {verdict}"
        )
        return res

    def _show_directions(self, hide=False):
        scene = getattr(self.window, "scene", None)
        if scene is None:
            return 0
        try:
            return scene.show_cell_vectors(None if hide else "fibre_direction")
        except ValueError:
            return 0

    def hide_directions(self):
        self._show_directions(hide=True)

    def load_samples(self):
        """Read direction samples from a text or CSV file into the samples
        box; ``#`` comments, blank lines and a non-numeric header line are
        skipped."""
        path = self.samples_file.text().strip()
        try:
            lines = []
            with open(path, encoding="utf-8") as handle:
                for raw in handle:
                    line = raw.split("#", 1)[0].strip()
                    if not line:
                        continue
                    words = line.replace(",", " ").replace(";", " ").split()
                    try:
                        nums = [float(w) for w in words]
                    except ValueError:
                        if lines:
                            raise
                        continue  # a header line
                    if len(nums) != 6:
                        raise ValueError(f"expected 6 numbers, got {len(nums)}")
                    lines.append(" ".join(f"{n:.9g}" for n in nums))
            if not lines:
                raise ValueError("the file has no sample rows")
        except (OSError, ValueError) as exc:
            self.status.setText(f"Cannot load samples: {exc}")
            return None
        self.samples.setPlainText("\n".join(lines))
        self.status.setText(f"Loaded {len(lines)} sample row(s)")
        return len(lines)

    def orient(self):
        try:
            ref = [float(x) for x in self.reference.text().replace(",", " ").split()]
            axis = None
            rows = [
                [float(w) for w in line.replace(",", " ").split()]
                for line in self.samples.toPlainText().splitlines()
                if line.strip()
            ]
            exprs = [e.strip() for e in self.field_expr.text().split(",") if e.strip()]
            words = self.axis.text().replace(",", " ").split()
            if words:
                if len(words) != 6:
                    raise ValueError("an axis is a point and a direction: 6 numbers")
                nums = [float(w) for w in words]
                axis = (nums[:3], nums[3:])
            rep = self.window.session.assign_fibre_directions(
                ref,
                self.offset.value(),
                axis=axis,
                expressions=exprs or None,
                samples=rows or None,
            )
        except Exception as exc:
            self.status.setText(f"Cannot assign: {exc}")
            return None
        note = (
            f"; {rep['fallback']} cell(s) used their first edge"
            if rep["fallback"]
            else ""
        )
        shown = self._show_directions()
        self.status.setText(
            (f"Showing {shown} arrow(s). " if shown else "")
            + f"Fibre directions stored for {rep['cells']} cell(s) as 'fibre_direction'{note}"
        )
        return rep
