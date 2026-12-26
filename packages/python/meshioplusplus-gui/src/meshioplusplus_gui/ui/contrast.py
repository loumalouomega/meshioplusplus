"""Inspect a snapshot of the colours used by the viewport and Plot dock."""

from PySide6.QtGui import QColor, QIcon, QPainter, QPixmap
from PySide6.QtWidgets import QHeaderView, QTableWidget, QTableWidgetItem

from .. import accessibility


def _blend(fg, bg, alpha):
    return tuple(a * alpha + b * (1 - alpha) for a, b in zip(fg, bg))


def _geometry_colours(scene):
    """The colours the model itself is drawn with: each visible actor's
    colour, or samples of its lookup table when it is coloured by a field."""
    actors = scene.renderer.GetActors()
    actors.InitTraversal()
    for _ in range(actors.GetNumberOfItems()):
        actor = actors.GetNextActor()
        mapper = actor.GetMapper()
        if not actor.GetVisibility() or mapper is None:
            continue
        if mapper.GetScalarVisibility() and mapper.GetLookupTable() is not None:
            table = mapper.GetLookupTable()
            lo, hi = mapper.GetScalarRange()
            for k in range(5):
                colour = [0.0, 0.0, 0.0]
                table.GetColor(lo + (hi - lo) * k / 4, colour)
                yield tuple(colour)
        else:
            yield actor.GetProperty().GetColor()


def _colours(window):
    scene = window.scene
    bg = scene.renderer.GetBackground()
    bar = scene.scalar_bar
    if bar.GetVisibility():
        yield "Legend title", bar.GetTitleTextProperty().GetColor(), bg, False
        yield "Legend labels", bar.GetLabelTextProperty().GetColor(), bg, False
    if window.axes.GetEnabled():
        caption = window._axes_actor.GetXAxisCaptionActor2D()
        yield "Axis labels", caption.GetCaptionTextProperty().GetColor(), bg, False
    actors = scene.renderer.GetViewProps()
    actors.InitTraversal()
    for _ in range(actors.GetNumberOfItems()):
        actor = actors.GetNextProp()
        if actor.IsA("vtkTextActor") and actor.GetVisibility():
            prop = actor.GetTextProperty()
            opacity = prop.GetBackgroundOpacity()
            fill = _blend(prop.GetBackgroundColor(), bg, opacity)
            text = actor.GetInput() or "Annotation"
            if opacity < 1.0:
                # A translucent label sits on the model: keep the worst case.
                for under in _geometry_colours(window.scene):
                    worst = _blend(prop.GetBackgroundColor(), under, opacity)
                    ink = prop.GetColor()
                    if accessibility.contrast_ratio(
                        ink, worst
                    ) < accessibility.contrast_ratio(ink, fill):
                        fill = worst
            yield text, prop.GetColor(), fill, False

    from matplotlib.colors import to_rgba

    plot = window.plot_dock
    for axis in plot.figure.axes:
        paper = plot.figure.get_facecolor()[:3]
        face = axis.get_facecolor()
        area = _blend(face, paper, face[3])
        if axis.lines:
            for label in (axis.title, axis.xaxis.label, axis.yaxis.label):
                if label.get_visible() and label.get_text():
                    ink = to_rgba(label.get_color(), label.get_alpha())
                    yield label.get_text(), _blend(ink, paper, ink[3]), paper, False
        for line in axis.lines:
            if line.get_visible() and not line.get_label().startswith("_"):
                ink = to_rgba(line.get_color(), line.get_alpha())
                yield line.get_label(), _blend(ink, area, ink[3]), area, True


class ContrastTable(QTableWidget):
    def __init__(self):
        super().__init__(0, 3)
        self.setAccessibleName("Current view contrast checks")
        self.setHorizontalHeaderLabels(["Item", "Ratio", "Status"])
        self.setEditTriggers(QTableWidget.NoEditTriggers)
        self.setSelectionBehavior(QTableWidget.SelectRows)
        self.setAlternatingRowColors(True)
        self.setShowGrid(False)
        self.verticalHeader().hide()
        self.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.setMinimumHeight(124)

    def inspect(self, window, simulation):
        self.setRowCount(0)
        for row, (name, ink, bg, line) in enumerate(_colours(window)):
            if simulation:
                ink = accessibility.simulate(ink, simulation)
                bg = accessibility.simulate(bg, simulation)
            ratio = accessibility.contrast_ratio(ink, bg)
            ok = accessibility.passes(ink, bg, large=line)
            marker, status = accessibility.status_label("ok" if ok else "warning")
            swatch = QPixmap(24, 24)
            swatch.fill(QColor.fromRgbF(*bg))
            painter = QPainter(swatch)
            painter.fillRect(4, 9, 16, 6, QColor.fromRgbF(*ink))
            painter.end()
            self.insertRow(row)
            item = QTableWidgetItem(QIcon(swatch), name)
            item.setToolTip(name)
            self.setItem(row, 0, item)
            self.setItem(row, 1, QTableWidgetItem(f"{ratio:.2f}:1"))
            verdict = QTableWidgetItem(f"{marker} {status}")
            verdict.setToolTip("Line needs 3:1" if line else "Text needs 4.5:1")
            self.setItem(row, 2, verdict)
        for col in (1, 2):
            self.resizeColumnToContents(col)
