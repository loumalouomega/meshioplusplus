"""Refine, smooth, decimate (storyboards/06_refine_smooth_decimate.md)"""

import pathlib
import sys

import manim as m
import numpy as np

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402
from meshio_scenes.common import BLUE  # noqa: E402


class Title(ms.TitleCard):
    pass


class Refined(ms.Shot):
    flat = True

    def draw(self):
        meshes = [ms.fixtures.plate(3)]
        meshes += [mio.refine(meshes[0]), mio.refine(meshes[0], 2)]
        counts = [len(mesh.cells[0]) for mesh in meshes]
        self.caption(coarse=counts[0], middle=counts[1], fine=counts[2])
        old = mio.to_manim(meshes[0], color=BLUE, fit_height=5.6)
        self.add(old)
        self.wait(1.5)
        for mesh in meshes[1:]:
            new = mio.to_manim(mesh, color=BLUE, fit=old.meshio_payload.fit)
            self.add(new)
            self.play(ms.RefineMorph(new), run_time=2)
            self.remove(old)
            self.wait(1)
            old = new


class Subdivided(ms.Shot):
    def draw(self):
        self.caption()
        coarse = mio.torus(1.0, 0.45, 7, 4, cell_type="triangle")
        old = mio.to_manim(coarse, color=BLUE, fit_height=5.0)
        fit = old.meshio_payload.fit
        self.add(old)
        self.begin_ambient_camera_rotation(rate=0.12)
        self.wait(1)
        for _ in range(2):
            fine = mio.subdivide_surface(coarse, crease_angle=0)
            new = mio.to_manim(fine, color=BLUE, fit=fit)
            self.remove(old)
            self.add(new)
            start = ms.fixtures.midpoint_start(coarse, fine)
            self.play(ms.RefineMorph(new, start), run_time=2.5)
            self.wait(1)
            coarse, old = fine, new


class Smoothed(ms.Shot):
    flat = True

    def draw(self):
        rough = ms.fixtures.rough_disk()
        even = mio.smooth(rough, "laplacian", iterations=20)
        values = [ms.fixtures.quality(mesh, "shape") for mesh in (rough, even)]
        self.caption(before=f"{values[0].min():.2f}", after=f"{values[1].min():.2f}")
        group = mio.to_manim(rough, color=BLUE, fit_height=5.2)
        progress = m.ValueTracker(0.0)
        counts, _ = np.histogram(values[1], 10, (0, 1))

        def bars():
            t = progress.get_value()
            now = rough.copy()
            now.points = (1 - t) * rough.points + t * even.points
            return ms.Histogram(
                ms.fixtures.quality(now, "shape"),
                top=int(1.2 * counts.max()),
                label="shape of a cell (1 is best)",
            ).move_to([5.0, 0, 0], aligned_edge=m.DOWN)

        self.add(group.shift([0, 0, 0]), m.always_redraw(bars))
        self.wait(2)
        moves = even.points - rough.points
        self.play(
            ms.WarpByVector(group, moves),
            progress.animate.set_value(1.0),
            run_time=5,
        )


class Decimated(ms.Shot):
    def draw(self):
        many, few = ms.fixtures.hook(2500), ms.fixtures.hook(700)
        counts = [sum(len(block) for block in mesh.cells) for mesh in (many, few)]
        self.caption(many=counts[0], few=counts[1])
        before = mio.to_manim(many, color=BLUE, fit_height=5.6)
        fit = before.meshio_payload.fit
        after = mio.to_manim(few, color=BLUE, fit=fit)
        self.add(before)
        self.wait(2)
        self.add(after)
        self.play(ms.OperationWipe(before, after, (0, 0, -1)), run_time=5)


class End(ms.EndCard):
    pass
