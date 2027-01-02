"""Curved cells (storyboards/04_curved_cells.md)"""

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


def disk(order):
    return mio.disk(1.0, 1, cell_type="triangle", order=order)


def missing(order):
    """The share of the circle's area that the cells of this order leave out."""
    payload = mio.to_manim(disk(order), edge_samples=64).meshio_payload
    area = 0.0
    for face in range(payload.num_faces):
        x, y, _ = payload.fit.undo(payload.face(face)).T
        area += abs(x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
    return f"{100 * abs(1 - area / np.pi):.2g}%"


def circle(payload):
    ring = m.Circle(radius=payload.fit.scale, color=palette.PYTHON, stroke_width=4)
    return ring.move_to(payload.fit.apply(np.zeros(3)))


def nodes(mesh, payload):
    cloud = mio.Mesh(mesh.points, [])
    return mio.to_manim(cloud, color=palette.CORE, fit=payload.fit, point_radius=0.09)


class Straight(ms.Shot):
    flat = True

    def draw(self):
        self.caption(error=missing(1))
        group = mio.to_manim(disk(1), color=BLUE, fit_height=5.2)
        payload = group.meshio_payload
        self.play(m.Create(circle(payload)), run_time=2)
        self.play(ms.GrowCells(group), run_time=3)
        self.play(m.FadeIn(nodes(disk(1), payload)), run_time=1)


class Curved(ms.Shot):
    flat = True

    def draw(self):
        self.caption(second=missing(2), third=missing(3))
        old = mio.to_manim(disk(1), color=BLUE, fit_height=5.2)
        fit = old.meshio_payload.fit
        self.add(old, circle(old.meshio_payload))
        label = None
        for order in (2, 3):
            mesh = disk(order)
            new = mio.to_manim(mesh, color=BLUE, fit=fit, edge_samples=16)
            dots = nodes(mesh, new.meshio_payload)
            words = text(f"order {order}\n{missing(order)}", 28).move_to([5, 1.5, 0])
            moves = [m.FadeOut(old), m.FadeIn(new), m.FadeIn(dots), m.FadeIn(words)]
            moves += [m.FadeOut(mobject) for mobject in label or ()]
            self.play(*moves, run_time=1.2)
            self.wait(3)
            old, label = new, (dots, words)


class Displayed(ms.Shot):
    flat = True

    def draw(self):
        self.caption()
        mesh = disk(2)
        old = mio.to_manim(mesh, color=BLUE, fit_height=5.2)
        fit = old.meshio_payload.fit
        self.add(circle(old.meshio_payload), old)
        words = None
        for levels in (1, 2, 3):
            fine = mio.tessellate(mesh, levels=levels).mesh
            new = mio.to_manim(fine, color=BLUE, fit=fit)
            count = text(f"{len(fine.cells[0])} triangles", 28).move_to([5, 1.5, 0])
            moves = [m.FadeOut(old), m.FadeIn(new), m.FadeIn(count)]
            if words:
                moves.append(m.FadeOut(words))
            self.play(*moves, run_time=1)
            self.wait(2)
            old, words = new, count


class End(ms.EndCard):
    pass
