"""Beam section editor: scaled outline preview and section properties."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import beam_sections

DEFAULTS = {
    "rect": "b=0.05 h=0.1",
    "circle": "d=0.05",
    "tube": "d=0.05 t=0.004",
    "box": "b=0.08 h=0.1 t=0.005",
    "i": "b=0.1 h=0.2 tf=0.01 tw=0.006",
    "custom": "",
}


def parse_dimensions(text):
    """``'b=2 h=6'`` -> ``{'b': 2.0, 'h': 6.0}``."""
    out = {}
    for word in text.replace(",", " ").split():
        key, sep, value = word.partition("=")
        if not sep:
            raise ValueError(f"expected name=value, got {word!r}")
        out[key] = float(value)
    return out


def parse_members(text):
    """``name node_a node_b released_a released_b`` per line; a release list
    is comma separated DOF names or ``-`` for none."""
    out = {}
    for n, line in enumerate(text.splitlines(), 1):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        if len(w) != 5:
            raise ValueError(f"line {n}: expected name a b released_a released_b")
        rel = [set() if x == "-" else set(x.split(",")) for x in w[3:]]
        out[w[0]] = (int(w[1]), int(w[2]), rel[0], rel[1])
    return out


class _Outline(QWidget):
    def __init__(self):
        super().__init__()
        self.setMinimumHeight(140)
        self.loops = []
        self.centroid = None

    def paintEvent(self, _event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        if not self.loops:
            return
        pts = np.vstack(self.loops)
        lo, hi = pts.min(0), pts.max(0)
        span = max((hi - lo).max(), 1e-12)
        scale = 0.85 * min(self.width(), self.height()) / span
        mid = (lo + hi) / 2

        def pos(v):  # y up on screen
            return QPointF(
                self.width() / 2 + (v[0] - mid[0]) * scale,
                self.height() / 2 - (v[1] - mid[1]) * scale,
            )

        p.setPen(QPen(QColor("#2a6f97"), 2))
        p.setBrush(QColor(42, 111, 151, 70))
        for loop in self.loops:
            p.drawPolygon(QPolygonF([pos(v) for v in loop]))
        if self.centroid is not None:
            p.setPen(QPen(QColor("#c1121f"), 2))
            c = pos(self.centroid)
            p.drawLine(c + QPointF(-6, 0), c + QPointF(6, 0))
            p.drawLine(c + QPointF(0, -6), c + QPointF(0, 6))


class BeamSectionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Beam section", window)
        self.setObjectName("beamSectionDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.kind = QComboBox()
        self.kind.addItems(list(DEFAULTS))
        self.kind.setAccessibleName("Profile")
        self.kind.currentTextChanged.connect(self._kind_changed)
        form.addRow("Profile", self.kind)
        self.dims = QLineEdit(DEFAULTS["rect"])
        self.dims.setAccessibleName("Dimensions")
        form.addRow("Dimensions", self.dims)
        layout.addWidget(QLabel("Custom outline, one 'y z' pair per line"))
        self.points = QPlainTextEdit("0 0\n3 0\n3 1\n1 1\n1 3\n0 3")
        self.points.setMaximumHeight(70)
        self.points.setAccessibleName("Custom outline")
        layout.addWidget(self.points)
        self.button = QPushButton("Compute the section")
        self.button.clicked.connect(self.compute)
        layout.addWidget(self.button)
        self.outline = _Outline()
        layout.addWidget(self.outline)
        layout.addWidget(QLabel("Releases: name node_a node_b released_a released_b"))
        self.members = QPlainTextEdit("m1 1 2 - rz\nm2 2 3 rz -")
        self.members.setMaximumHeight(60)
        self.members.setAccessibleName("Members with releases")
        layout.addWidget(self.members)
        self.release_button = QPushButton("Check the releases")
        self.release_button.clicked.connect(self.check_releases)
        layout.addWidget(self.release_button)
        self.report = QLabel("")
        self.report.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.report.setWordWrap(True)
        layout.addWidget(self.report)

    def _kind_changed(self, kind):
        self.dims.setText(DEFAULTS[kind])

    def compute(self):
        try:
            kind = self.kind.currentText()
            d = parse_dimensions(self.dims.text())
            if kind == "custom":
                d["points"] = [
                    [float(v) for v in line.split()]
                    for line in self.points.toPlainText().splitlines()
                    if line.strip()
                ]
            prof = beam_sections.profile(kind, **d)
            outer, hole = prof if isinstance(prof, tuple) else (prof, None)
            self.result = beam_sections.section_properties(outer, hole)
        except (ValueError, KeyError, TypeError) as exc:
            self.report.setText(f"Cannot compute: {exc}")
            return None
        r = self.result
        self.outline.loops = [outer] + ([hole] if hole is not None else [])
        self.outline.centroid = r["centroid"]
        self.outline.update()
        self.report.setText(
            f"Area {r['area']:.6g}; centroid ({r['centroid'][0]:.5g}, "
            f"{r['centroid'][1]:.5g})\n"
            f"Iyy {r['iyy']:.6g}, Izz {r['izz']:.6g}, Iyz {r['iyz']:.6g}\n"
            f"Principal I1 {r['i1']:.6g}, I2 {r['i2']:.6g} at "
            f"{r['principal_angle']:.2f} deg"
        )
        return r

    def check_releases(self):
        try:
            rows = beam_sections.check_releases(
                parse_members(self.members.toPlainText())
            )
        except ValueError as exc:
            self.report.setText(f"Cannot check: {exc}")
            return None
        self.report.setText(
            "\n".join(f"{who}: {why}" for who, why in rows) or "No mechanism found"
        )
        return rows
