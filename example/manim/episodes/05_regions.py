"""Regions and sets (storyboards/05_regions.md)"""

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


COLORS = ("#8fb8de", "#f0b775", "#9bd0a0")


def bar():
    """A box of three materials, one per third of its length."""
    mesh = mio.box((9, 3, 3), size=(3.0, 1.0, 1.0))
    middle = mesh.points[mesh.cells[0].data].mean(axis=1)
    mesh.cell_data["material"] = [middle[:, 0].astype(int)]
    return mesh, mesh.cell_data["material"][0]


def painted(group, labels):
    rgba = ms.get_rgba(group)
    colors = np.array([m.ManimColor(c).to_rgb() for c in COLORS])
    rgba[:, :3] = colors[labels[group.meshio_payload.face_cell]]
    return rgba


class Sides(ms.Shot):
    def draw(self):
        mesh = mio.box((6, 4, 3), size=(1.5, 1.0, 0.75))
        sides = [region for region in mesh.regions if region.kind == "side"]
        self.caption(count=len(sides))
        group = mio.to_manim(mesh, color=BLUE, fit_height=5.5)
        payload = group.meshio_payload
        self.add(group)
        self.begin_ambient_camera_rotation(rate=0.55)
        centers = np.array([payload.face(f).mean(axis=0) for f in range(len(group))])
        plain = ms.get_rgba(group)
        for region in sides:
            # The faces of the skin that lie on this side of the box.
            axis = "xyz".index(region.name[0])
            end = (
                centers[:, axis].max()
                if "max" in region.name
                else centers[:, axis].min()
            )
            rgba = plain.copy()
            on = np.isclose(centers[:, axis], end)
            assert on.sum() == len(region.entries)
            rgba[on, :3] = m.ManimColor(palette.DATA).to_rgb()
            name = text(region.name, 34).move_to([5, 2, 0])
            self.fixed(name)
            recolor = ms.Recolor(group, rgba)
            if region.name == "zmin":  # the bottom: look from below
                self.stop_ambient_camera_rotation()
                below = 115 * m.DEGREES
                self.move_camera(phi=below, added_anims=[recolor], run_time=0.7)
            else:
                self.play(recolor, run_time=0.7)
            self.wait(1.1)
            if region is not sides[-1]:
                self.remove(name)


class Cells(ms.Shot):
    def draw(self):
        self.caption()
        mesh, labels = bar()
        group = mio.to_manim(mesh, color=BLUE, fit_height=6.0)
        self.add(group)
        names = m.VGroup()
        for k, name in enumerate(("steel", "rubber", "foam")):
            square = m.Square(0.35, stroke_width=0).set_fill(COLORS[k], 1)
            row = m.VGroup(square.move_to([4.6, 2 - 0.6 * k, 0]), text(name, 26))
            row[1].next_to(square, m.RIGHT, buff=0.25)
            names.add(row)
        self.fixed(names)
        self.play(ms.Recolor(group, painted(group, labels)), run_time=2)
        self.orbit(60 * m.DEGREES, 6)


class Exploded(ms.Shot):
    def draw(self):
        self.caption()
        mesh, labels = bar()
        parts = [mio.crop(mesh, where=("material", "==", k)) for k in range(3)]
        # The parts have their own skins, so the sides between them are there.
        whole = mio.merge(parts, source_tag=True)
        group = mio.to_manim(whole, color=BLUE, fit_height=4.4)
        tags = np.repeat(np.arange(3), [len(part.cells[0]) for part in parts])
        ms.set_field(group, painted(group, tags))
        self.add(group)
        self.play(ms.Explode(group, tags, 0.45), run_time=3)
        self.orbit(60 * m.DEGREES, 5)
        self.play(ms.Explode(group, tags, -0.31), run_time=2)


class End(ms.EndCard):
    pass
