"""From CAD to a volume mesh (storyboards/10_cad_to_volume.md)"""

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


COLORS = ("#8fb8de", "#f0b775", "#9bd0a0")


def skin(size=0.35):
    return mio.mesh_cad_surface(ms.fixtures.cad_model(), size, edges=False)


class Faces(ms.Shot):
    def draw(self):
        mesh = skin()
        faces = np.unique(mesh.cell_data["cad:face"][0], return_inverse=True)[1]
        self.caption(faces=faces.max() + 1)
        group = mio.to_manim(mesh, color=BLUE, fit_height=4.4)
        rgba = ms.get_rgba(group)
        colors = np.array([m.ManimColor(c).to_rgb() for c in COLORS])
        rgba[:, :3] = colors[faces[group.meshio_payload.face_cell] % 3]
        ms.set_field(group, rgba)
        self.begin_ambient_camera_rotation(rate=0.12)
        self.play(ms.GrowCells(group, faces), run_time=7)


class Layers(ms.Shot):
    def draw(self):
        layers = 3
        self.caption(layers=layers)
        body = mio.boundary_layer(skin(), 0.05, num_layers=layers, reverse=True)
        body = mio.Mesh(body.points, body.cells[:1])  # the wedges alone
        whole = mio.to_manim(body, color=BLUE, fit_height=4.4, max_faces=None)
        fit = whole.meshio_payload.fit
        middle = fit.center
        half = mio.crop(body, plane=(middle, (-1, 0, 0)))
        opened = mio.to_manim(half, color=BLUE, fit=fit, max_faces=None)
        self.add(whole)
        self.wait(2)
        self.play(m.FadeOut(whole), m.FadeIn(opened), run_time=1.5)
        self.orbit(25 * m.DEGREES, 5)


class Volume(ms.Shot):
    def draw(self):
        body = mio.tetrahedralize(skin(0.45), backend="native", max_size=0.6)
        body = mio.Mesh(body.points, body.cells[:1])
        self.caption(cells=len(body.cells[0]))
        whole = mio.to_manim(body, color=BLUE, fit_height=4.4)
        fit = whole.meshio_payload.fit
        half = mio.crop(body, plane=(fit.center, (-1, 0, 0)))
        opened = mio.to_manim(half, color=BLUE, fit=fit)
        apart = mio.to_manim(half, color=BLUE, fit=fit, shrink=0.75)
        self.add(whole)
        self.wait(2)
        self.play(m.FadeOut(whole), m.FadeIn(opened), run_time=1.5)
        self.wait(2)
        self.play(m.FadeOut(opened), m.FadeIn(apart), run_time=1.5)
        self.orbit(25 * m.DEGREES, 4)


class End(ms.EndCard):
    pass
