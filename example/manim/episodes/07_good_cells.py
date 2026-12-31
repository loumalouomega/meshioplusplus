"""What makes a good cell (storyboards/07_good_cells.md)"""

import pathlib
import sys

import manim as m
import numpy as np

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402
from meshio_scenes.common import BLUE, palette, text  # noqa: E402


class Title(ms.TitleCard):
    pass


def square(corners):
    points = np.c_[np.asarray(corners, dtype=float), np.zeros(4)]
    return mio.Mesh(points, [("quad", [[0, 1, 2, 3]])])


class _Live(ms.Shot):
    """A quadrilateral that changes while its quality is computed every frame."""

    flat = True
    metrics = ()

    def corners(self, t):
        raise NotImplementedError

    def draw(self):
        self.caption()
        progress = m.ValueTracker(0.0)

        def cell():
            shape = 2.4 * np.asarray(self.corners(progress.get_value())) - [2.5, 0]
            out = m.Polygon(*np.c_[shape, np.zeros(4)], color=palette.INK)
            return out.set_fill(BLUE, 1).set_stroke(width=2)

        def values():
            mesh = square(self.corners(progress.get_value()))
            rows = m.VGroup()
            for k, (metric, name) in enumerate(self.metrics):
                value = ms.fixtures.quality(mesh, metric).item()
                row = text(f"{name}: {value:.2f}", 30)
                bad = metric == "scaled_jacobian" and value <= 0
                row.set_color(palette.PYTHON if bad else palette.INK)
                rows.add(row.move_to([2.4, 0.4 - 0.8 * k, 0], aligned_edge=m.LEFT))
            return rows

        self.add(m.always_redraw(cell), m.always_redraw(values))
        self.wait(1)
        self.play(progress.animate.set_value(1.0), run_time=self.row.seconds - 3)


class Stretched(_Live):
    metrics = (("aspect_ratio", "aspect ratio"),)

    def corners(self, t):
        x = 0.5 + 1.0 * np.sin(np.pi * t) * 0.9
        y = 0.25 / x
        return [[-x, -y], [x, -y], [x, y], [-x, y]]


class Sheared(_Live):
    metrics = (("scaled_jacobian", "scaled Jacobian"), ("skewness", "skewness"))

    def corners(self, t):
        # One corner runs over the diagonal: the cell leans, then folds.
        end = np.array([0.5, 0.5]) + 1.15 * t * np.array([-0.62, -0.62])
        return [[-0.5, -0.5], [0.5, -0.5], end, [-0.5, 0.5]]


class Whole(ms.Shot):
    flat = True

    def draw(self):
        mesh = mio.attach_quality(ms.fixtures.rough_disk(6, 0.45))
        values = mesh.cell_data["quality:shape"][0]
        self.caption(worst=f"{values.min():.2f}")
        group = mio.to_manim(mesh, color=BLUE, fit_height=5.4)
        payload = group.meshio_payload
        options = {"cmap": "turbo_r", "vmin": 0.0, "vmax": 1.0}
        rgba = ms.field_rgba(mesh, payload, "quality:shape", **options)
        bar = mio.to_manim(mesh, color_by="quality:shape", **options).meshio_payload
        self.add(group)
        self.wait(1)
        self.fixed(ms.ColorBar(bar, "shape"))
        self.play(ms.Recolor(group, rgba), run_time=2)
        self.wait(1)
        worst = int(values.argmin())
        words = f"cell {worst}"
        callout = ms.CellCallout(self, group, worst, words, offset=(-3.2, 1.6, 0))
        self.play(m.FadeIn(callout), run_time=1)


class End(ms.EndCard):
    pass
