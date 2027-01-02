"""The base scene: colours, fonts, the camera, captions and cards."""

import json
import os
import pathlib
import sys

import manim as m

from . import storyboard

# Videos and figures share one palette.
sys.path.insert(0, str(storyboard.ROOT.parent.parent / "doc" / "diagrams"))
from diaglib import palette  # noqa: E402

sys.path.pop(0)

FONT = "DejaVu Sans"
MONO = "DejaVu Sans Mono"

#: The view of the documentation's cell figures (``diaglib/project.py``), as the
#: angles ``set_camera_orientation`` takes.
PHI = 70 * m.DEGREES
THETA = 20 * m.DEGREES

#: What a mesh is filled with when no field colours it.
BLUE = "#7fafe2"


def text(string, size=24, color=palette.INK, font=FONT, **options):
    return m.Text(string, font=font, font_size=size, color=color, **options)


class Shot(m.ThreeDScene):
    """One shot of an episode. A subclass writes :meth:`draw`.

    The caption, the code line and the least length come from the episode's
    storyboard, by the name of the class.
    """

    #: True looks straight down on the xy plane, for flat meshes.
    flat = False

    def setup(self):
        super().setup()
        episode = pathlib.Path(sys.modules[type(self).__module__].__file__).stem
        self.board = storyboard.load(episode)
        self.row = self.board.shots[type(self).__name__]
        self.said = ""
        self.camera.background_color = palette.PAPER
        if self.flat:
            # A light would tint a flat mesh from one corner to the other.
            self.camera.should_apply_shading = False
            self.set_camera_orientation(phi=0, theta=-90 * m.DEGREES)
        else:
            self.set_camera_orientation(phi=PHI, theta=THETA)

    def construct(self):
        self.draw()
        # Hold the last frame until the storyboard's length, for reading time.
        rest = self.row.seconds - self.renderer.time
        if rest > 1 / m.config.frame_rate:
            self.wait(rest)

    def draw(self):
        raise NotImplementedError

    def fixed(self, *mobjects):
        """Add mobjects that stay put while the camera moves."""
        self.add_fixed_in_frame_mobjects(*mobjects)
        return mobjects[0] if len(mobjects) == 1 else mobjects

    def caption(self, **values):
        """Show the storyboard's caption and code line for this shot.

        ``values`` fill the caption's ``{names}``: numbers the scene computed.
        """
        self.said = self.row.caption.format(**values)
        words = text(self.said, 26)
        words.set(width=min(words.width, 13.2)).move_to([0, -3.5, 0])
        self.fixed(words)
        if self.row.code:
            from .annotations import CodeCaption

            self.fixed(CodeCaption(self.row.code).move_to([0, 3.5, 0]))
        return words

    def orbit(self, angle=90 * m.DEGREES, run_time=6.0):
        """Turn the camera about the vertical axis by ``angle``."""
        self.begin_ambient_camera_rotation(rate=angle / run_time)
        self.wait(run_time)
        self.stop_ambient_camera_rotation()

    def tear_down(self):
        super().tear_down()
        # What the caption file is written from (render_all.py).
        out = os.environ.get("MESHIO_SCENES_CUES")
        if out:
            name = type(self).__name__
            cue = {"shot": name, "seconds": self.renderer.time, "caption": self.said}
            path = pathlib.Path(out) / f"{name}.json"
            path.write_text(json.dumps(cue), encoding="utf-8")


class TitleCard(Shot):
    """The first shot: the episode's title."""

    flat = True

    def draw(self):
        title = text(self.board.title, 54)
        title.set(width=min(title.width, 12.0)).move_to([0, 0.4, 0])
        name = text("meshio++", 30, palette.CORE).next_to(title, m.DOWN, buff=0.5)
        self.said = self.row.caption
        self.play(m.FadeIn(title, shift=0.2 * m.UP), run_time=0.8)
        self.play(m.FadeIn(name), run_time=0.5)


class EndCard(Shot):
    """The last shot: the lines of Python that reproduce the episode."""

    flat = True

    def draw(self):
        from .annotations import CodeCaption

        code = CodeCaption(self.board.code, size=26)
        code.set(width=min(code.width, 12.5)).move_to([0, 0.3, 0])
        self.said = self.row.caption
        words = text(self.said, 28).next_to(code, m.UP, buff=0.6)
        name = text("meshio++", 30, palette.CORE).next_to(code, m.DOWN, buff=0.6)
        self.play(m.FadeIn(words), m.FadeIn(code), run_time=0.8)
        self.play(m.FadeIn(name), run_time=0.5)
