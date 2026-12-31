"""Cell types and node ordering (storyboards/02_cell_types.md)"""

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


from meshioplusplus._node_order import node_order  # noqa: E402


def placed(mesh, height, x, **options):
    """A mesh drawn ``height`` units tall at ``x``, and its payload."""
    group = mio.to_manim(mesh, fit_height=height, **options)
    return group.shift([x, 0, 0])


class Linear(ms.Shot):
    flat = True

    def draw(self):
        self.caption()
        names = ["triangle", "quad", "tetra", "pyramid", "wedge", "hexahedron"]
        for k, name in enumerate(names):
            cell = placed(ms.fixtures.reference_cell(name), 1.5, 0, color=BLUE)
            if k > 1:  # stand the solids up, seen as the documentation draws them
                cell.rotate(-70 * m.DEGREES, m.RIGHT, about_point=m.ORIGIN)
                cell.rotate(-20 * m.DEGREES, m.UP, about_point=m.ORIGIN)
            place = [4.2 * (k % 3 - 1), 1.4 - 2.9 * (k // 3), 0]
            label = text(name, 22).move_to([place[0], place[1] - 1.35, 0])
            self.play(m.FadeIn(cell.shift(place)), m.FadeIn(label), run_time=0.9)


class Orders(ms.Shot):
    def draw(self):
        cell = ms.fixtures.reference_cell("hexahedron")
        meshes = [cell]
        meshes += [
            mio.convert_cells(cell, "elevate", order=order, full=full)
            for order, full in ((2, False), (2, True), (3, True))
        ]
        counts = [len(mesh.points) for mesh in meshes]
        self.caption(counts=", ".join(map(str, counts[:-1])) + f" or {counts[-1]}")
        body = mio.to_manim(cell, color=BLUE, opacity=0.35, fit_height=3.6)
        self.add(body)
        self.begin_ambient_camera_rotation(rate=0.12)
        shown = None
        for mesh in meshes:
            cloud = mio.Mesh(mesh.points, [])
            fit = body.meshio_payload.fit
            dots = mio.to_manim(cloud, color=palette.CORE, fit=fit, point_radius=0.08)
            name = text(f"{mesh.cells[0].type}: {len(mesh.points)} nodes", 26)
            self.fixed(name.move_to([0, 2.6, 0]))
            moves = [m.FadeIn(dots), m.FadeIn(name)]
            if shown:
                moves += [m.FadeOut(mobject) for mobject in shown]
            self.play(*moves, run_time=0.6)
            self.wait(2.2)
            shown = (dots, name)


class Numbering(ms.Shot):
    def draw(self):
        cell = ms.fixtures.reference_cell("tetra10")
        order = node_order("gmsh", "tetra10").from_meshio
        moved = [k for k in range(10) if order[k] != k]
        self.caption(first=moved[0], second=moved[1])
        right = np.array([-np.sin(20 * m.DEGREES), np.cos(20 * m.DEGREES), 0])
        for side, name, numbers in (
            (-1, "VTK, meshio++", range(10)),
            (1, "Gmsh", np.argsort(order)),
        ):
            group = mio.to_manim(cell, color=BLUE, opacity=0.35, fit_height=2.8)
            payload = group.meshio_payload
            shift = side * 3.2 * right
            where = payload.fit.apply(cell.points) + shift
            group.shift(shift)
            dots = m.VGroup(*(m.Dot3D(p, 0.06, color=palette.CORE) for p in where))
            label = text(name, 28).move_to([side * 3.2, 2.5, 0])
            self.fixed(label)
            self.play(m.FadeIn(group), m.FadeIn(dots), m.FadeIn(label), run_time=1)
            labels = ms.NodeLabels(self, where, numbers, size=26)
            for k in moved:
                labels[k].set_color(palette.PYTHON)
            self.play(m.FadeIn(labels), run_time=1)
            self.wait(2)


class Folded(ms.Shot):
    flat = True

    def draw(self):
        points = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]])
        good = mio.Mesh(points, [("quad", [[0, 1, 2, 3]])])
        bad = mio.Mesh(points, [("quad", [[0, 1, 3, 2]])])
        values = [ms.fixtures.quality(mesh, "volume").item() for mesh in (good, bad)]
        self.caption(good=f"{values[0]:.1f}", bad=f"{values[1]:.1f}")
        for side, mesh, color in ((-1, good, BLUE), (1, bad, "#f2a097")):
            group = placed(mesh, 3.0, 3 * side, color=color)
            nodes = mesh.cells[0].data[0]
            where = group.meshio_payload.fit.apply(points)
            where = where + [3 * side, 0, 0]
            labels = ms.NodeLabels(self, where, size=28)
            words = text(str(nodes.tolist()), 28).move_to([3 * side, 2.4, 0])
            self.play(m.FadeIn(labels), m.FadeIn(words), run_time=0.8)
            self.play(m.Create(group[0]), run_time=2.5)


class End(ms.EndCard):
    pass
