"""Results over time (storyboards/11_results_over_time.md)"""

import pathlib
import sys

import manim as m
import numpy as np

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402
from meshio_scenes.common import text  # noqa: E402


class Title(ms.TitleCard):
    pass


import tempfile  # noqa: E402


class Played(ms.Shot):
    flat = True

    def draw(self):
        with tempfile.TemporaryDirectory() as folder:
            series = ms.fixtures.ripples(pathlib.Path(folder))
            self.caption(steps=len(series))
            options = {"cmap": "coolwarm", "vmin": -1.0, "vmax": 1.0}
            group = mio.to_manim(
                series[0][1], color_by="height", fit_height=5.4, **options
            )
            self.fixed(ms.ColorBar(group.meshio_payload))
            clock = m.ValueTracker(0.0)
            words = m.always_redraw(
                lambda: text(f"t = {clock.get_value():.2f}", 28).move_to([-5.4, 2, 0])
            )
            self.add(group, words)
            play = ms.FieldPlayback(
                group, series, "height", blend=True, run_time=10, **options
            )
            tick = clock.animate(rate_func=m.linear, run_time=10).set_value(1.0)
            self.play(play, tick)


class Modes(ms.Shot):
    def draw(self):
        self.caption()
        mesh = ms.fixtures.plate(9)
        points = np.c_[mesh.points[:, :2], np.zeros(len(mesh.points))]
        flat = mio.Mesh(points, mesh.cells)
        modes = mio.laplacian_eigenmodes(flat, 6).point_data["laplacian:modes"]
        self.set_camera_orientation(phi=60 * m.DEGREES, theta=20 * m.DEGREES)
        for column in (1, 3, 5):
            shape = modes[:, column] / np.abs(modes[:, column]).max()
            shown = flat.copy()
            shown.point_data["mode"] = shape
            group = mio.to_manim(
                shown, color_by="mode", cmap="coolwarm", symmetric=True, fit_height=5.6
            )
            moves = np.zeros_like(points)
            moves[:, 2] = shape
            number = text(f"mode {column}", 30).move_to([-5.2, 2.4, 0])
            self.fixed(number)
            self.play(m.FadeIn(group), m.FadeIn(number), run_time=0.6)
            self.play(
                ms.WarpByVector(group, moves, lambda t: 0.3 * np.sin(4 * np.pi * t)),
                run_time=4.4,
            )
            self.remove(group, number)
        self.add(group)


class End(ms.EndCard):
    pass
