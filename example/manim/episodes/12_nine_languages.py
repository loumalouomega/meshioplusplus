"""The same call in nine languages (storyboards/12_nine_languages.md)"""

import pathlib
import sys

import manim as m

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402
from meshio_scenes.common import palette, text  # noqa: E402


class Title(ms.TitleCard):
    pass


#: The calls of each binding's own page.
CODE = {
    "Python": """import meshioplusplus as mio

mesh = mio.read("part.msh")
mesh.write("part.vtu")""",
    "C++": """using namespace meshioplusplus;

auto mesh = registry_read("part.msh", "", {});
registry_write("part.vtu", mesh, "");""",
    "C": """mio_mesh *mesh = mio_read("part.msh", NULL);
mio_write("part.vtu", mesh, NULL);
mio_mesh_free(mesh);""",
    "Fortran": """type(mio_mesh_t) :: mesh

call mesh%read("part.msh")
call mesh%write("part.vtu")""",
    "Julia": """import MeshioPlusPlus as mio

mesh = mio.read("part.msh")
mio.write(mesh, "part.vtu")""",
    "R": """library(meshioplusplus)

mesh <- mio_read("part.msh")
mio_write(mesh, "part.vtu")""",
    "Octave": """pkg load meshioplusplus

mesh = mio.read('part.msh');
mio.write(mesh, 'part.vtu');""",
    "Rust": """let mesh = read("part.msh", None)?;
write("part.vtu", &mesh, None)?;""",
    "JavaScript": """const meshio = await loadMeshio();

const mesh = meshio.readMesh("part.msh");
meshio.writeMesh("part.vtu", mesh);""",
}


class Languages(ms.Shot):
    flat = True

    def draw(self):
        assert len(CODE) == 9
        self.caption()
        mesh = ms.fixtures.plate(6)
        mesh.point_data["wave"] = ms.fixtures.wave(mesh.points)
        group = mio.to_manim(mesh, color_by="wave", fit_height=4.4)
        self.add(group.shift([-4.4, 0, 0]))
        old = None
        for name, code in CODE.items():
            panel = ms.CodeCaption(code, size=22)
            panel.move_to([-1.6, 0, 0], aligned_edge=m.LEFT)
            title = text(name, 36, palette.CORE).next_to(panel, m.UP, buff=0.35)
            new = m.VGroup(panel, title)
            moves = [m.FadeIn(new, shift=0.3 * m.UP)]
            if old:
                moves.append(m.FadeOut(old, shift=0.3 * m.UP))
            self.play(*moves, run_time=0.6)
            self.wait(2.6)
            old = new


class End(ms.EndCard):
    pass
