"""Small painted charts: lines and markers with drag and pick, and parallel
coordinates.  No charting library is needed."""

from __future__ import annotations

from math import isfinite

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import QWidget

_PALETTE = ("#1263a3", "#b92d43", "#157445", "#9042ae", "#976209", "#7a7a7a")


def _range(values, pad=0.05):
    finite = [v for v in values if isfinite(v)]
    if not finite:
        return 0.0, 1.0
    lo, hi = min(finite), max(finite)
    if hi == lo:
        hi, lo = hi + 0.5, lo - 0.5
    span = hi - lo
    return lo - pad * span, hi + pad * span


class Plot(QWidget):
    """Series of ``(label, xs, ys, kind)`` with ``kind`` line, points or
    steps.  Markers can be picked, and dragged when ``draggable`` is set."""

    point_clicked = Signal(int, int)  # series, index
    point_moved = Signal(int, int, float, float)

    def __init__(self, name: str, height: int = 180):
        super().__init__()
        self.setAccessibleName(name)
        self.setMinimumHeight(height)
        self.series: list = []
        self.shaded: list = []  # (x0, x1) intervals
        self.draggable: set = set()  # series indices
        self.highlight: set = set()  # (series, index)
        self.x_label = self.y_label = ""
        self._grab = None

    def set_data(self, series, *, shaded=(), x_label="", y_label="", draggable=()):
        self.series = [
            (s[0], [float(v) for v in s[1]], [float(v) for v in s[2]], s[3])
            for s in series
        ]
        self.shaded = list(shaded)
        self.draggable = set(draggable)
        self.x_label, self.y_label = x_label, y_label
        self.highlight = set()
        self.update()

    def limits(self):
        xs = [v for s in self.series for v in s[1]]
        ys = [v for s in self.series for v in s[2]]
        return (*_range(xs), *_range(ys))

    def area(self):
        return QRectF(44, 8, max(self.width() - 52, 1), max(self.height() - 30, 1))

    def to_pixel(self, x, y) -> QPointF:
        x0, x1, y0, y1 = self.limits()
        a = self.area()
        return QPointF(
            a.left() + (x - x0) / (x1 - x0) * a.width(),
            a.bottom() - (y - y0) / (y1 - y0) * a.height(),
        )

    def from_pixel(self, p):
        x0, x1, y0, y1 = self.limits()
        a = self.area()
        return (
            x0 + (p.x() - a.left()) / a.width() * (x1 - x0),
            y0 + (a.bottom() - p.y()) / a.height() * (y1 - y0),
        )

    def nearest(self, pos, radius: float = 9.0):
        best, found = radius, None
        for k, (_, xs, ys, _) in enumerate(self.series):
            for i, (x, y) in enumerate(zip(xs, ys)):
                if not (isfinite(x) and isfinite(y)):
                    continue
                d = self.to_pixel(x, y) - pos
                dist = (d.x() ** 2 + d.y() ** 2) ** 0.5
                if dist <= best:
                    best, found = dist, (k, i)
        return found

    def mousePressEvent(self, event):
        hit = self.nearest(event.position())
        if hit is None or event.button() != Qt.LeftButton:
            return
        self.highlight = {hit}
        self.point_clicked.emit(*hit)
        if hit[0] in self.draggable:
            self._grab = hit
        self.update()

    def mouseMoveEvent(self, event):
        if self._grab is not None:
            k, i = self._grab
            x, y = self.from_pixel(event.position())
            self.series[k][1][i], self.series[k][2][i] = x, y
            self.update()

    def mouseReleaseEvent(self, event):
        if self._grab is not None:
            k, i = self._grab
            self._grab = None
            self.point_moved.emit(k, i, self.series[k][1][i], self.series[k][2][i])

    def paintEvent(self, _event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), self.palette().base())
        ink = self.palette().text().color()
        a = self.area()
        p.setPen(ink)
        p.drawRect(a)
        if not self.series:
            return
        x0, x1, y0, y1 = self.limits()
        for lo, hi in self.shaded:
            left = self.to_pixel(max(lo, x0), y0).x()
            right = self.to_pixel(min(hi, x1), y0).x()
            p.fillRect(
                QRectF(left, a.top(), right - left, a.height()), QColor(255, 170, 0, 70)
            )
        p.drawText(QPointF(2, a.top() + 10), f"{y1:.3g}")
        p.drawText(QPointF(2, a.bottom()), f"{y0:.3g}")
        p.drawText(QPointF(a.left(), self.height() - 6), f"{x0:.3g}")
        p.drawText(QPointF(a.right() - 40, self.height() - 6), f"{x1:.3g}")
        p.drawText(QPointF(a.center().x() - 30, self.height() - 6), self.x_label)
        p.drawText(QPointF(a.left() + 4, a.top() + 12), self.y_label)
        for k, (label, xs, ys, kind) in enumerate(self.series):
            colour = QColor(_PALETTE[k % len(_PALETTE)])
            p.setPen(QPen(colour, 2))
            previous = None
            for i, (x, y) in enumerate(zip(xs, ys)):
                if not (isfinite(x) and isfinite(y)):
                    previous = None
                    continue
                here = self.to_pixel(x, y)
                if kind in ("line", "steps") and previous is not None:
                    if kind == "steps":
                        corner = QPointF(here.x(), previous.y())
                        p.drawLine(previous, corner)
                        p.drawLine(corner, here)
                    else:
                        p.drawLine(previous, here)
                if kind == "points" or k in self.draggable:
                    radius = 6 if (k, i) in self.highlight else 3
                    p.drawEllipse(here, radius, radius)
                previous = here
            p.drawText(QPointF(a.right() - 90, a.top() + 14 * (k + 1)), label)


class Parallel(QWidget):
    """Parallel coordinates; clicking a line picks its row."""

    row_clicked = Signal(int)

    def __init__(self, name: str, height: int = 180):
        super().__init__()
        self.setAccessibleName(name)
        self.setMinimumHeight(height)
        self.axes: list = []
        self.rows: list = []
        self.marked: set = set()
        self.selected = None

    def set_data(self, axes, rows, marked=()):
        self.axes = list(axes)
        self.rows = [[float(v) for v in r] for r in rows]
        self.marked = set(marked)
        self.selected = None
        self.update()

    def _points(self, row):
        n = max(len(self.axes) - 1, 1)
        out = []
        for j, value in enumerate(self.rows[row]):
            lo, hi = _range([r[j] for r in self.rows], 0.0)
            x = 20 + j / n * max(self.width() - 40, 1)
            y = (
                self.height()
                - 22
                - (value - lo) / (hi - lo) * max(self.height() - 36, 1)
            )
            out.append(QPointF(x, y) if isfinite(value) else None)
        return out

    def mousePressEvent(self, event):
        pos, best, found = event.position(), 8.0, None
        for i in range(len(self.rows)):
            pts = self._points(i)
            for a, b in zip(pts, pts[1:]):
                if a is None or b is None or not a.x() <= pos.x() <= b.x():
                    continue
                t = (pos.x() - a.x()) / max(b.x() - a.x(), 1e-9)
                d = abs(a.y() + t * (b.y() - a.y()) - pos.y())
                if d < best:
                    best, found = d, i
        if found is not None:
            self.selected = found
            self.row_clicked.emit(found)
            self.update()

    def paintEvent(self, _event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), self.palette().base())
        ink = self.palette().text().color()
        for j, name in enumerate(self.axes):
            x = 20 + j / max(len(self.axes) - 1, 1) * max(self.width() - 40, 1)
            p.setPen(ink)
            p.drawLine(QPointF(x, 14), QPointF(x, self.height() - 22))
            p.drawText(QPointF(x - 16, self.height() - 6), name)
        for i in range(len(self.rows)):
            colour = QColor(_PALETTE[1] if i in self.marked else _PALETTE[0])
            colour.setAlpha(255 if i in self.marked or i == self.selected else 90)
            p.setPen(QPen(colour, 3 if i == self.selected else 1.5))
            pts = self._points(i)
            for a, b in zip(pts, pts[1:]):
                if a is not None and b is not None:
                    p.drawLine(a, b)


__all__ = ["Parallel", "Plot"]
