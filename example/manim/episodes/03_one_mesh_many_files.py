"""One mesh, many files (storyboards/03_one_mesh_many_files.md)"""

import pathlib
import sys

import manim as m
import numpy as np

import meshioplusplus as mio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import meshio_scenes as ms  # noqa: E402
from meshio_scenes.common import palette, text  # noqa: E402


class Title(ms.TitleCard):
    pass


import tempfile  # noqa: E402


def part():
    """Quads and a value on the points and one on the cells."""
    mesh = mio.disk(1.0, 5, cell_type="quad")
    mesh.point_data["wave"] = ms.fixtures.wave(mesh.points)
    mesh.cell_data["index"] = [np.arange(len(mesh.cells[0]), dtype=float)]
    return mesh


def drawn(mesh, height=4.4, x=-3.8):
    group = mio.to_manim(mesh, color_by="wave", fit_height=height)
    return group.shift([x, 0, 0])


class Written(ms.Shot):
    flat = True

    def draw(self):
        mesh = part()
        self.caption()
        self.add(drawn(mesh))
        columns = (0.9, 2.9, 4.1, 5.3, 6.4)
        for x, words in zip(columns, ("file", "kB", "points", "cells", "sets")):
            head = text(
                {"points": "point\ndata", "cells": "cell\ndata"}.get(words, words), 20
            )
            self.add(head.set_color(palette.MUTED).move_to([x, 2.5, 0]))
        with tempfile.TemporaryDirectory() as folder:
            for k, name in enumerate(("vtu", "vtk", "msh", "inp", "su2", "stl")):
                path = pathlib.Path(folder) / f"part.{name}"
                source = mesh
                if name == "stl":  # triangles alone
                    source = mio.convert_cells(mesh, "simplexify")
                options = {"msh": {"file_format": "gmsh"}}.get(name, {})
                source.write(path, **options)
                back = mio.read(path)
                sets = any(r.name == "rim" for r in back.regions)
                kept = ("wave" in back.point_data, "index" in back.cell_data, sets)
                row = [
                    text(path.name, 24),
                    text(f"{path.stat().st_size / 1e3:.1f}", 24),
                ]
                for yes in kept:
                    color = palette.CORE if yes else palette.MUTED
                    row.append(text("yes" if yes else "no", 24, color))
                line = m.VGroup(*row)
                for x, cell in zip(columns, row):
                    cell.move_to([x, 1.7 - 0.7 * k, 0])
                self.play(m.FadeIn(line, shift=0.3 * m.RIGHT), run_time=0.9)
                self.wait(0.6)


class TextBinary(ms.Shot):
    flat = True

    def draw(self):
        mesh = part()
        large = mio.refine(mesh, 3)
        sizes = []
        with tempfile.TemporaryDirectory() as folder:
            for binary in (False, True):
                path = pathlib.Path(folder) / f"part{binary}.vtk"
                large.write(path, binary=binary)
                sizes.append(path.stat().st_size / 1e3)
        self.caption(
            cells=len(large.cells[0]),
            text_size=f"{sizes[0]:.0f}",
            binary_size=f"{sizes[1]:.0f}",
        )
        self.add(drawn(mesh))
        for k, (name, size) in enumerate(zip(("text", "binary"), sizes)):
            y = 1.0 - 2.0 * k
            bar = m.Rectangle(width=5.2 * size / max(sizes), height=0.8, stroke_width=0)
            bar.set_fill(palette.CORE, 1).move_to([0.8, y, 0], aligned_edge=m.LEFT)
            label = text(f"{name}: {size:.1f} kB", 26)
            label.move_to([0.8, y + 0.7, 0], aligned_edge=m.LEFT)
            self.play(m.FadeIn(label), m.GrowFromEdge(bar, m.LEFT), run_time=1.5)
            self.wait(1.5)


class Converted(ms.Shot):
    flat = True

    def draw(self):
        self.caption()
        mesh = drawn(part(), 3.0, 0)
        for x, name in ((-5, "part.msh"), (5, "part.vtu")):
            page = m.RoundedRectangle(corner_radius=0.15, width=2.3, height=2.8)
            page.set_fill(palette.WHITE, 1).set_stroke(palette.INK_2, 2)
            page.move_to([x, 0, 0])
            arrow = m.Arrow([-3.7, 0, 0], [-1.8, 0, 0], color=palette.INK_2, buff=0)
            word = text("read", 24)
            if x > 0:
                arrow.shift([5.5, 0, 0])
                word = text("write", 24)
            word.next_to(arrow, m.UP, buff=0.15)
            label = text(name, 24).move_to(page)
            sheet = m.VGroup(page, label)
            if x < 0:
                self.play(m.FadeIn(sheet), run_time=0.8)
                self.play(m.GrowArrow(arrow), m.FadeIn(word), run_time=0.8)
                self.play(m.FadeIn(mesh), run_time=1.2)
            else:
                self.play(m.GrowArrow(arrow), m.FadeIn(word), run_time=0.8)
                self.play(m.FadeIn(sheet), run_time=0.8)


class End(ms.EndCard):
    pass
