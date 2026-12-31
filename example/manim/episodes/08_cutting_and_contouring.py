"""Cutting and contouring (storyboards/08_cutting_and_contouring.md)"""

import pathlib
import sys

import manim as m
import numpy as np

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402


class Title(ms.TitleCard):
    pass


def volume(n=8):
    """A box with a smooth field on its points."""
    mesh = mio.box((n, n, n))
    x, y, z = (mesh.points - 0.5).T
    mesh.point_data["distance"] = np.sqrt(x**2 + 1.6 * y**2 + 0.7 * z**2)
    return mesh


def frame(fit):
    """The twelve edges of the box, for where a cut lies."""
    box = mio.box((1, 1, 1))
    lines = mio.to_manim(box, edges="feature", opacity=0.0, fit=fit)
    return m.VGroup(*lines.submobjects[6:])


class Cropped(ms.Shot):
    def draw(self):
        self.caption()
        mesh = volume()
        whole = mio.to_manim(mesh, color_by="distance", fit_height=3.8)
        payload = whole.meshio_payload
        low, high = payload.scalar_range
        part = mio.crop(mesh, plane=((0.5, 0.5, 0.5), (0, -1, 0)))
        inside = mio.to_manim(
            part, color_by="distance", vmin=low, vmax=high, fit=payload.fit
        )
        self.fixed(ms.ColorBar(payload))
        self.add(whole)
        self.set_camera_orientation(phi=70 * m.DEGREES, theta=50 * m.DEGREES)
        self.wait(3)
        self.play(m.FadeOut(whole), m.FadeIn(inside), run_time=1.5)
        self.orbit(35 * m.DEGREES, 6)


class Sliced(ms.Shot):
    def draw(self):
        self.caption()
        mesh = volume()
        payload = mio.to_manim(mesh, color_by="distance", fit_height=3.8).meshio_payload
        low, high = payload.scalar_range
        self.fixed(ms.ColorBar(payload))
        self.add(frame(payload.fit))
        height = m.ValueTracker(0.02)

        def cut():
            at = (0.0, 0.0, height.get_value())
            section = mio.slice(mesh, origin=at, normal=(0, 0, 1))
            return mio.to_manim(
                section, color_by="distance", vmin=low, vmax=high, fit=payload.fit
            )

        self.add(m.always_redraw(cut))
        self.wait(1)
        self.play(height.animate.set_value(0.98), run_time=6)
        self.play(height.animate.set_value(0.52), run_time=3)


class Contoured(ms.Shot):
    def draw(self):
        mesh = volume(10)
        payload = mio.to_manim(mesh, color_by="distance", fit_height=3.8).meshio_payload
        low, high = payload.scalar_range
        self.caption(value="0.45")
        self.fixed(ms.ColorBar(payload))
        self.add(frame(payload.fit))
        value = m.ValueTracker(0.08)

        def surface():
            level = value.get_value()
            shell = mio.isosurface(mesh, "distance", level)
            return mio.to_manim(
                shell, color_by="distance", vmin=low, vmax=high, fit=payload.fit
            )

        self.add(m.always_redraw(surface))
        self.play(value.animate.set_value(0.45), run_time=6)
        self.orbit(60 * m.DEGREES, 5)


class End(ms.EndCard):
    pass
