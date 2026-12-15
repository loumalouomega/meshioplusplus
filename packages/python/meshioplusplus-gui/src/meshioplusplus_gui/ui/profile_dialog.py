"""Snap and move profile vertices in a planar millimetre grid."""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from ..solid import profile_points


class ProfileCanvas(QWidget):
    changed = Signal()

    def __init__(self, points, revolve):
        super().__init__()
        self.points = points
        self.revolve = revolve
        self.snap = 1.0
        self.drag = None
        self.setMinimumSize(480, 350)
        self.setMouseTracking(True)
        self.setAccessibleName("Profile vertices in millimetres")
        self.fit()

    def fit(self):
        self.extent = max(
            25.0, 1.2 * max((abs(x) for pt in self.points for x in pt), default=0)
        )
        self.update()

    def scale(self):
        return min(self.width(), self.height()) / (2 * self.extent)

    def screen(self, point):
        x, y = point
        return QPointF(
            self.width() / 2 + x * self.scale(), self.height() / 2 - y * self.scale()
        )

    def location(self, pos):
        delta = pos - self.screen((0, 0))
        x, y = [
            round(c / self.scale() / self.snap) * self.snap
            for c in (delta.x(), -delta.y())
        ]
        return (max(0.0, x) if self.revolve else x, y)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.fillRect(self.rect(), QColor("#172432"))
        spacing = self.snap * self.scale()
        spacing *= max(1, math.ceil(10 / spacing))
        for dim in (0, 1):
            length = (self.width(), self.height())[dim]
            for i in range(-int(length / 2 / spacing), int(length / 2 / spacing) + 1):
                painter.setPen(QColor("#6687a3" if i == 0 else "#283b4d"))
                p = round(length / 2 + i * spacing)
                if dim:
                    painter.drawLine(0, p, self.width(), p)
                else:
                    painter.drawLine(p, 0, p, self.height())
        painter.setRenderHint(QPainter.Antialiasing)
        vertices = QPolygonF([self.screen(pt) for pt in self.points])
        painter.setPen(QPen(QColor("#6bceff"), 2))
        painter.setBrush(QColor(48, 164, 230, 60))
        painter.drawPolygon(vertices)
        painter.setBrush(QColor("#ffb556"))
        for pt in vertices:
            painter.drawEllipse(pt, 4.0, 4.0)
        painter.end()

    def mousePressEvent(self, event):
        i = next(
            (
                i
                for i, p in enumerate(self.points)
                if (self.screen(p) - event.position()).manhattanLength() < 10
            ),
            None,
        )
        if event.button() == Qt.RightButton:
            if i is not None:
                self.points.pop(i)
        elif event.button() == Qt.LeftButton:
            if i is None:
                i = len(self.points)
                self.points.append(self.location(event.position()))
            self.drag = i
        self.changed.emit()
        self.update()

    def mouseMoveEvent(self, event):
        if self.drag is not None:
            self.points[self.drag] = self.location(event.position())
            self.changed.emit()
            self.update()

    def mouseReleaseEvent(self, event):
        self.drag = None


class ProfileDialog(QDialog):
    def __init__(self, text, revolve, parent=None):
        super().__init__(parent)
        self.setWindowTitle(
            "Revolve · radius and height" if revolve else "Sketch · XY plane"
        )
        layout = QVBoxLayout(self)
        layout.addWidget(
            QLabel(
                "Click to add vertices. Drag to move. Right-click a vertex to remove it."
            )
        )
        try:
            points = profile_points(text)
        except ValueError:
            points = []
        self.canvas = ProfileCanvas(points, revolve)
        layout.addWidget(self.canvas)
        controls = QHBoxLayout()
        layout.addLayout(controls)
        controls.addWidget(QLabel("Snap (mm)"))
        snap = QDoubleSpinBox()
        snap.setRange(0.01, 10000.0)
        snap.setValue(1.0)
        snap.valueChanged.connect(self.set_snap)
        controls.addWidget(snap)
        for label, slot in (
            ("Zoom +", lambda: self.zoom(0.7)),
            ("Zoom −", lambda: self.zoom(1.4)),
            ("Fit", self.canvas.fit),
            ("Clear", self.clear),
        ):
            button = QPushButton(label)
            button.clicked.connect(slot)
            controls.addWidget(button)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        self.canvas.changed.connect(self.refresh)
        self.refresh()

    def text(self):
        return "; ".join(f"{x:.12g},{y:.12g}" for x, y in self.canvas.points)

    def refresh(self):
        points = self.canvas.points
        self.summary.setText(
            self.text() or "Draw a closed profile with at least three vertices."
        )
        self.buttons.button(QDialogButtonBox.Ok).setEnabled(
            3 <= len(points) <= 512 and len(set(points)) == len(points)
        )

    def set_snap(self, value):
        self.canvas.snap = value
        self.canvas.update()

    def zoom(self, factor):
        self.canvas.extent = max(0.01, min(1e8, self.canvas.extent * factor))
        self.canvas.update()

    def clear(self):
        self.canvas.points.clear()
        self.canvas.update()
        self.refresh()
