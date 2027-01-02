"""Partitioning (storyboards/09_partitioning.md)"""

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


COLORS = ("#8fb8de", "#f0b775", "#9bd0a0", "#d79ac8")
PARTS = 4


def painted(group, labels):
    rgba = ms.get_rgba(group)
    colors = np.array([m.ManimColor(c).to_rgb() for c in COLORS])
    rgba[:, :3] = colors[np.asarray(labels)[group.meshio_payload.face_cell]]
    return rgba


def divided():
    mesh = ms.fixtures.plate(8)
    return mesh, np.concatenate(mio.partition_labels(mesh, PARTS))


def cut_edges(mesh, labels):
    """The inner edges, and those of them between two parts."""
    owners = {}
    for cell, nodes in enumerate(mesh.cells[0].data):
        for k in range(3):
            edge = tuple(sorted((nodes[k], nodes[(k + 1) % 3])))
            owners.setdefault(edge, []).append(cell)
    inner = {edge: cells for edge, cells in owners.items() if len(cells) == 2}
    cut = [e for e, (a, b) in inner.items() if labels[a] != labels[b]]
    return inner, np.array(cut)


class Parts(ms.Shot):
    flat = True

    def draw(self):
        mesh, labels = divided()
        sizes = np.bincount(labels).tolist()
        self.caption(parts=PARTS, sizes=", ".join(map(str, sizes)))
        group = mio.to_manim(mesh, color=BLUE, fit_height=5.6)
        self.add(group)
        self.wait(1.5)
        for part in range(PARTS):
            mask = labels[group.meshio_payload.face_cell] == part
            rgba = ms.get_rgba(group)
            rgba[mask] = painted(group, labels)[mask]
            self.play(ms.Recolor(group, rgba), run_time=1)


class Apart(ms.Shot):
    flat = True

    def draw(self):
        mesh, labels = divided()
        inner, cut = cut_edges(mesh, labels)
        self.caption(cut=len(cut), edges=len(inner))
        group = mio.to_manim(mesh, color=BLUE, fit_height=4.6)
        ms.set_field(group, painted(group, labels))
        lines = mio.to_manim(
            mio.Mesh(mesh.points, [("line", cut)]),
            color=palette.PYTHON,
            fit=group.meshio_payload.fit,
            stroke_width=6,
        )
        self.add(group)
        self.play(m.FadeIn(lines), run_time=1.5)
        self.wait(3)
        self.play(m.FadeOut(lines), run_time=0.7)
        self.play(ms.Explode(group, labels, 0.35), run_time=3)


class Ghosts(ms.Shot):
    flat = True

    def draw(self):
        mesh, labels = divided()
        piece = mio.partition(mesh, PARTS, ghost_layers=1)[0]
        ghost = np.concatenate(piece.cell_data["partition:ghost"]) > 0
        owner = np.concatenate(piece.cell_data["partition:owner"])
        self.caption(own=int((~ghost).sum()), ghost=int(ghost.sum()))
        whole = mio.to_manim(mesh, color=BLUE, fit_height=5.6)
        ms.set_field(whole, painted(whole, labels))
        fit = whole.meshio_payload.fit
        self.add(whole)
        self.wait(1)
        others = np.flatnonzero(labels != 0)
        self.play(ms.fade_cells(whole, others, 0.0), run_time=1.5)
        self.wait(1)
        shown = mio.to_manim(piece, color=BLUE, fit=fit)
        rgba = painted(shown, owner)
        rgba[:, 3] = np.where(ghost, 0.4, 1.0)
        ms.set_field(shown, rgba)
        self.play(m.FadeIn(shown), run_time=2)


class End(ms.EndCard):
    pass
