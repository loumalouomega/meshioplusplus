"""What is a mesh? (storyboards/01_what_is_a_mesh.md)"""

import pathlib
import sys

import manim as m
import numpy as np

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402
from meshio_scenes.common import BLUE, palette  # noqa: E402


class Title(ms.TitleCard):
    pass


class Points(ms.Shot):
    flat = True

    def draw(self):
        mesh = ms.fixtures.plate()
        self.caption(points=len(mesh.points))
        dots = mio.to_manim(mio.Mesh(mesh.points, []), color=palette.CORE)
        self.play(m.LaggedStart(*(m.GrowFromCenter(d) for d in dots), run_time=4))


class Cells(ms.Shot):
    flat = True

    def draw(self):
        mesh = ms.fixtures.plate()
        group = mio.to_manim(mesh, color=BLUE)
        payload = group.meshio_payload
        dots = mio.to_manim(
            mio.Mesh(mesh.points, []), color=palette.CORE, fit=payload.fit
        )
        self.caption(cells=len(mesh.cells[0]))
        self.add(dots)
        cell = 12
        nodes = mesh.cells[0].data[cell]
        corners = dots.meshio_payload.vertices[nodes]
        labels = ms.NodeLabels(self, corners, nodes, color=palette.PYTHON)
        self.play(m.FadeIn(labels), run_time=1)
        self.wait(1)
        first = group[cell].copy()
        self.play(m.Create(first), run_time=2)
        self.wait(1)
        self.play(m.FadeOut(labels), run_time=0.5)
        self.remove(first)
        self.play(ms.GrowCells(group), run_time=5)
        self.play(ms.highlight_cells(group, cell, palette.DATA), run_time=1)


class Solid(ms.Shot):
    def draw(self):
        mesh = mio.ball(1.0, 2, cell_type="tetra")
        self.caption(cells=len(mesh.cells[0]), points=len(mesh.points))
        whole = mio.to_manim(mesh, color=BLUE, fit_height=4.6)
        self.add(whole)
        self.begin_ambient_camera_rotation(rate=0.15)
        self.wait(3)
        apart = mio.to_manim(
            mesh, color=BLUE, shrink=0.65, fit=whole.meshio_payload.fit
        )
        self.play(m.FadeOut(whole), m.FadeIn(apart), run_time=1.5)
        self.wait(5)


class Fields(ms.Shot):
    flat = True

    def draw(self):
        mesh = ms.fixtures.plate(8)
        mesh.point_data["wave"] = ms.fixtures.wave(mesh.points)
        mesh = mio.point_data_to_cell_data(mesh)
        point = mesh.copy()
        point.cell_data = {}
        cell = mesh.copy()
        cell.point_data = {}
        self.caption(point_values=len(mesh.points), cell_values=len(mesh.cells[0]))
        dots = mio.to_manim(point, color=BLUE, fit_height=5.6)
        payload = dots.meshio_payload
        values = mio.to_manim(
            mio.Mesh(mesh.points, [], point_data=point.point_data),
            color_by="wave",
            fit=payload.fit,
            point_radius=0.07,
        )
        self.fixed(ms.ColorBar(values.meshio_payload, "wave"))
        self.add(dots)
        self.play(m.FadeIn(values), run_time=2)
        self.wait(2)
        limits = dict(zip(("vmin", "vmax"), values.meshio_payload.scalar_range))
        rgba = ms.field_rgba(cell, payload, "wave", **limits)
        self.play(m.FadeOut(values), ms.Recolor(dots, rgba), run_time=2)
        assert np.isfinite(rgba).all()


class End(ms.EndCard):
    pass
