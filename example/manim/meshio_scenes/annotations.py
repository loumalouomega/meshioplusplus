"""Labels: a colour bar, node numbers, callouts and code."""

import manim as m
import numpy as np

import meshioplusplus as mio

from .common import MONO, palette, text
from .mesh import cell_center


def ticks(vmin, vmax, count):
    """``count`` evenly spaced values of a range, as short text."""
    return [(v, f"{v:.3g}") for v in np.linspace(vmin, vmax, count)]


def color_table(cmap, count, steps=0):
    """``count`` colours along a colormap, from the function that colours a mesh."""
    line = mio.Mesh(np.zeros((count, 1)), [])
    line.point_data["t"] = np.linspace(0.0, 1.0, count)
    out = mio.colorize(line, "t", cmap=cmap, steps=steps, vmin=0.0, vmax=1.0)
    channels = [np.ravel(out.point_data[c]) for c in ("red", "green", "blue")]
    return np.stack(channels, axis=1) / 255.0


class ColorBar(m.VGroup):
    """The colours and the range of a payload; add it with ``Shot.fixed``."""

    def __init__(self, payload, label=None, count=5, height=4.0, bands=64):
        super().__init__()
        vmin, vmax = payload.scalar_range
        bands = payload.steps if payload.steps > 1 else bands
        colors = color_table(payload.cmap, bands, payload.steps)
        h = height / bands
        for k, rgb in enumerate(colors):
            band = m.Rectangle(width=0.3, height=h, stroke_width=0.5)
            color = m.ManimColor.from_rgb(tuple(rgb))
            band.set_fill(color, 1).set_stroke(color)
            self.add(band.move_to([0, (k + 0.5) * h - height / 2, 0]))
        for value, words in ticks(vmin, vmax, count):
            share = (value - vmin) / ((vmax - vmin) or 1.0)
            number = text(words, 20)
            number.next_to([0.15, (share - 0.5) * height, 0], m.RIGHT, buff=0.12)
            self.add(number)
        name = text(label or payload.scalar_name, 22)
        self.add(name.next_to([0, height / 2, 0], m.UP, buff=0.2))
        self.move_to([5.9, 0.2, 0])


class NodeLabels(m.VGroup):
    """Numbers beside points, always facing the camera."""

    def __init__(self, scene, positions, labels=None, size=24, color=palette.INK):
        super().__init__()
        positions = np.asarray(positions, dtype=np.float64)
        labels = range(len(positions)) if labels is None else labels
        middle = positions.mean(axis=0)
        for point, label in zip(positions, labels):
            out = point - middle
            out = out / (np.linalg.norm(out) or 1.0)
            number = text(str(label), size, color).move_to(point + 0.3 * out)
            self.add(number)
        # Upright and in front of the mesh, at the place of their points.
        scene.add_fixed_orientation_mobjects(*self.submobjects)


class CellCallout(m.VGroup):
    """A text beside a cell, with a line to it."""

    def __init__(self, scene, group, cell, words, offset=(0, 1.6, 1.0)):
        super().__init__()
        center = cell_center(group, cell)
        place = center + np.asarray(offset, dtype=np.float64)
        short = place - 0.12 * (place - center)
        line = m.Line(center, short, color=palette.INK_2, stroke_width=2)
        label = text(words, 24).move_to(place)
        self.add(line.set_z_index(1), label)
        scene.add_fixed_orientation_mobjects(label)


class CodeCaption(m.VGroup):
    """Lines of code on a panel."""

    def __init__(self, code, size=22):
        super().__init__()
        rows = m.VGroup()
        lines = code.splitlines()
        letter = text("m", size, font=MONO).width / 1.0
        for k, line in enumerate(lines):
            words = line.strip()
            if not words:
                continue
            color = palette.MUTED if words.startswith(("#", "//")) else palette.INK
            row = text(words, size, color, font=MONO, disable_ligatures=True)
            indent = len(line) - len(line.lstrip())
            row.move_to([0, -k * 0.021 * size, 0], aligned_edge=m.LEFT)
            rows.add(row.shift([1.12 * letter * indent, 0, 0]))
        panel = m.RoundedRectangle(
            corner_radius=0.12, width=rows.width + 0.5, height=rows.height + 0.35
        )
        panel.set_fill(palette.WHITE, 1).set_stroke(palette.PAPER_BORDER, 1.5)
        self.add(panel.move_to(rows), rows)


class Histogram(m.VGroup):
    """How many cells have a value in each part of a range."""

    def __init__(
        self,
        values,
        low=0.0,
        high=1.0,
        bins=10,
        top=None,
        label="",
        color=palette.CORE,
        width=3.2,
        height=2.2,
    ):
        super().__init__()
        counts, _ = np.histogram(np.clip(values, low, high), bins, (low, high))
        self.top = top or max(int(counts.max()), 1)
        w = width / bins
        for k, count in enumerate(counts):
            h = max(height * count / self.top, 0.01)
            bar = m.Rectangle(width=0.85 * w, height=h, stroke_width=0)
            bar.set_fill(color, 1)
            self.add(bar.move_to([(k + 0.5) * w - width / 2, h / 2, 0]))
        base = m.Line([-width / 2, 0, 0], [width / 2, 0, 0], stroke_width=2)
        self.add(base.set_color(palette.INK_2))
        for x, value in ((-width / 2, low), (width / 2, high)):
            self.add(text(f"{value:g}", 18).move_to([x, -0.2, 0]))
        self.add(text(label, 20).move_to([0, -0.5, 0]))
