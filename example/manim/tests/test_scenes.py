"""The scene library: its arithmetic, its storyboards, and the last frame of every
shot against ``reference/``.

    python -m pytest example/manim/tests                      # compares
    MESHIO_SCENES_RECORD=1 python -m pytest example/manim/tests   # records
"""

import os
import pathlib
import re
import subprocess
import sys

import numpy as np
import pytest

pytest.importorskip("manim")
PIL_Image = pytest.importorskip("PIL.Image")

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import meshio_scenes as ms  # noqa: E402
import render_all  # noqa: E402
from meshio_scenes import animations, annotations, storyboard  # noqa: E402

import meshioplusplus as mio  # noqa: E402

EPISODES = render_all.episodes()
#: The size references are kept at: small enough to commit, and to forgive a font.
SIZE = (427, 240)


# --------------------------------------------------------------------------- #
# arithmetic                                                                  #
# --------------------------------------------------------------------------- #
def test_a_step_holds_until_the_next():
    times = [0.0, 1.0, 4.0]
    assert animations.step_at(times, -1.0)[0] == 0
    assert animations.step_at(times, 0.5) == (0, 0.5)
    assert animations.step_at(times, 1.0) == (1, 0.0)
    assert animations.step_at(times, 3.25) == (1, 0.75)
    assert animations.step_at(times, 9.0) == (2, 0.0)


def test_a_ramp_starts_empty_and_ends_full():
    order = np.linspace(0, 1, 11)
    assert not animations.ramp(order, 0.0).any()
    assert (animations.ramp(order, 1.0) == 1).all()
    half = animations.ramp(order, 0.5)
    assert (np.diff(half) <= 0).all() and half[0] == 1 and half[-1] == 0


def test_a_plane_passes_every_face_once():
    centers = np.random.default_rng(3).normal(size=(50, 3))
    before = np.zeros(50, dtype=bool)
    for alpha in np.linspace(0, 1, 9):
        now = animations.passed(centers, (0, 1, 0), alpha)
        assert (now | ~before).all()  # none comes back
        before = now
    assert not animations.passed(centers, (0, 1, 0), 0.0).any()
    assert before.all()
    half = animations.passed(centers, (1, 0, 0), 0.5)
    assert centers[half, 0].max() < centers[~half, 0].min()


def test_parts_move_from_the_common_center():
    centers = np.array([[0.0, 0, 0], [1, 0, 0], [9, 0, 0], [10, 0, 0]])
    shifts = animations.away_from_center(centers, [7, 7, 2, 2], 0.5)
    assert np.allclose(shifts[:, 0], [-2.25, -2.25, 2.25, 2.25])


def test_ticks_and_colors_of_a_bar():
    assert [w for _, w in annotations.ticks(0, 1, 5)] == "0 0.25 0.5 0.75 1".split()
    colors = annotations.color_table("grey", 3)
    assert np.allclose(colors[0], 0) and np.allclose(colors[-1], 1)
    assert len(np.unique(annotations.color_table("viridis", 40, 4), axis=0)) == 4


def test_a_morph_starts_on_the_coarse_faces():
    coarse = mio.torus(1.0, 0.4, 8, 5, cell_type="triangle")
    fine = mio.subdivide_surface(coarse, crease_angle=0)
    start = ms.fixtures.midpoint_start(coarse, fine)
    corners = coarse.points[coarse.cells[0].data]
    children = start.points[start.cells[0].data].reshape(-1, 4, 3, 3)
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    for k in range(4):  # every child lies in its parent, a quarter of it
        p = children[:, k]
        own = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        assert np.allclose(own, normal / 4)


def test_captions_follow_each_other():
    cues = [
        {"seconds": 4.0, "caption": "One."},
        {"seconds": 61.5, "caption": ""},
        {"seconds": 2.0, "caption": "Two."},
    ]
    assert render_all.web_vtt(cues).splitlines() == [
        "WEBVTT",
        "",
        "00:00:00.000 --> 00:00:04.000",
        "One.",
        "",
        "00:01:05.500 --> 00:01:07.500",
        "Two.",
    ]


# --------------------------------------------------------------------------- #
# animations on a group                                                       #
# --------------------------------------------------------------------------- #
def finish(animation, *alphas):
    animation.begin()
    for alpha in alphas or (0.3, 1.0):
        animation.interpolate(alpha)
    return animation


def corners(group):
    return np.array([face.get_vertices()[:4] for face in ms.faces_of(group)])


def test_a_warp_moves_the_corners():
    mesh = mio.rectangle((2, 2))
    group = mio.to_manim(mesh)
    before = corners(group)
    finish(ms.WarpByVector(group, np.tile([0.5, 0.0], (9, 1)), 2.0))
    shift = corners(group) - before
    assert np.allclose(shift, [group.meshio_payload.fit.scale, 0, 0])


def test_growing_hides_and_shows():
    group = mio.to_manim(mio.rectangle((4, 1)), color="#ff0000", opacity=0.8)
    finish(ms.GrowCells(group), 0.5)
    shown = ms.get_rgba(group)[:, 3]
    assert shown[0] == pytest.approx(0.8) and shown[-1] == 0
    finish(ms.GrowCells(group))
    assert np.allclose(ms.get_rgba(group), group.meshio_payload.face_rgba)
    finish(ms.GrowCells(group, reverse=True))
    assert not ms.get_rgba(group)[:, 3].any()


def test_highlighting_takes_the_cells_faces():
    mesh = mio.box((2, 1, 1))
    group = mio.to_manim(mesh, color="#0000ff")
    finish(ms.highlight_cells(group, 1, "#ff0000"))
    red = np.isclose(ms.get_rgba(group)[:, 0], 1)
    assert np.array_equal(red, group.meshio_payload.face_cell == 1)
    assert len(ms.cell_submobject(group, [1])) == red.sum()
    assert ms.cell_center(group, 1)[0] > ms.cell_center(group, 0)[0]


def test_an_explosion_keeps_each_part_rigid():
    mesh = mio.box((2, 1, 1))
    group = mio.to_manim(mesh, edges="feature")
    before = corners(group)
    finish(ms.Explode(group, [0, 1], 0.5))
    shift = corners(group) - before
    own = group.meshio_payload.face_cell
    for cell in (0, 1):
        assert np.allclose(shift[own == cell], shift[own == cell][0, 0])
    assert shift[own == 1][0, 0, 0] > 0 > shift[own == 0][0, 0, 0]


def test_a_wipe_shows_one_mesh_on_each_side():
    before = mio.to_manim(mio.rectangle((4, 1)))
    after = mio.to_manim(mio.rectangle((8, 2)), fit=before.meshio_payload.fit)
    finish(ms.OperationWipe(before, after, (1, 0, 0)), 0.5)
    for group, side in ((before, 1), (after, -1)):
        x = np.array([face.get_center()[0] for face in ms.faces_of(group)])
        shown = np.array([face.get_fill_opacity() for face in group]) > 0
        assert np.array_equal(shown, side * x > 1e-9)


def test_a_field_is_played_in_a_fixed_range(tmp_path):
    mesh = mio.rectangle((3, 1))
    paths = []
    for step in range(3):
        mesh.cell_data["v"] = [np.array([0.0, 1.0, 2.0]) * step]
        paths.append(str(tmp_path / f"s{step}.vtu"))
        mesh.write(paths[-1])
    series = mio.TimeSeries(paths, times=[0.0, 1.0, 2.0])
    group = mio.to_manim(mesh, color_by="v", cmap="grey")
    play = finish(ms.FieldPlayback(group, series, "v"), 0.5)
    assert (play.options["vmin"], play.options["vmax"]) == (0.0, 4.0)
    assert np.allclose(ms.get_rgba(group)[:, 0], [0, 0.25, 0.5], atol=0.01)
    play.interpolate(1.0)
    assert np.allclose(ms.get_rgba(group)[:, 0], [0, 0.5, 1.0], atol=0.01)


# --------------------------------------------------------------------------- #
# storyboards and frames                                                      #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("episode", EPISODES)
def test_a_storyboard_lists_its_scenes(episode):
    source = (HERE.parent / "episodes" / f"{episode}.py").read_text(encoding="utf-8")
    scenes = re.findall(r"^class ([A-Z]\w*)\(", source, re.M)
    board = storyboard.load(episode)
    assert scenes == list(board.shots)
    assert (scenes[0], scenes[-1]) == ("Title", "End")
    assert all(4 <= row.seconds <= 30 and row.caption for row in board.shots.values())
    assert board.poster in board.shots
    assert board.shots["Title"].caption == board.title
    compile(re.sub(r"(?m)^(pip|meshioplusplus) .*$", "", board.code), episode, "exec")


@pytest.fixture(scope="session")
def frames(tmp_path_factory):
    out = tmp_path_factory.mktemp("frames")
    command = [sys.executable, str(HERE.parent / "render_all.py"), "--last-frame"]
    subprocess.run([*command, "--out", str(out)], check=True)
    return out / "480p15"


@pytest.mark.parametrize("episode", EPISODES)
def test_the_last_frames_are_the_references(episode, frames):
    """The pictures agree but for a few pixels, which fonts and Cairo move."""
    for shot in storyboard.load(episode).shots:
        name = f"{episode}/{shot}.png"
        with PIL_Image.open(frames / name) as picture:
            now = picture.convert("RGB").resize(SIZE, PIL_Image.Resampling.BOX)
        if os.environ.get("MESHIO_SCENES_RECORD"):
            (HERE / "reference" / episode).mkdir(parents=True, exist_ok=True)
            now.quantize(64).save(HERE / "reference" / name, optimize=True)
            continue
        with PIL_Image.open(HERE / "reference" / name) as picture:
            then = np.asarray(picture.convert("RGB"), dtype=int)
        off = np.abs(np.asarray(now, dtype=int) - then).max(axis=2) > 48
        assert off.mean() < 0.02, f"{name}: {100 * off.mean():.1f}% of it differs"
