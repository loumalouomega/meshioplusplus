#!/usr/bin/env python3
"""Seconds per frame against the number of faces, for the table of doc/manim.md.

python bench_frames.py            # prints the table's rows, 480p
"""

import argparse
import statistics
import time

import manim as m
import numpy as np
from meshio_scenes import raster_mesh, set_field

import meshioplusplus as mio


def shell(faces):
    """A torus of that many quadrilaterals, with a field on it."""
    n = max(4, round((faces / 2) ** 0.5))
    mesh = mio.torus(1.0, 0.45, 2 * n, n, cell_type="quad")
    mesh.point_data["x"] = mesh.points[:, 0]
    return mesh


def seconds(scene, change=None, repeat=3):
    """The median time to draw what the scene holds."""
    times = []
    for k in range(repeat):
        start = time.perf_counter()
        if change:
            change(k)
        scene.renderer.update_frame(scene, ignore_skipping=True)
        times.append(time.perf_counter() - start)
    return statistics.median(times)


def case(mesh, change=None, **options):
    scene = m.ThreeDScene()
    scene.set_camera_orientation(phi=70 * m.DEGREES, theta=20 * m.DEGREES)
    start = time.perf_counter()
    group = mio.to_manim(mesh, color_by="x", max_faces=None, **options)
    built = time.perf_counter() - start
    scene.add(group)
    return built, seconds(scene, change and (lambda k: change(group, k)))


def recolor(group, k):
    set_field(group, np.roll(group.meshio_payload.face_rgba, k + 1, axis=0))


def picture(mesh):
    scene = m.ThreeDScene()
    return seconds(scene, lambda k: scene.add(raster_mesh(mesh, color_by="x")))


def lines(count):
    """Line cells, as many separate polylines."""
    points = np.random.default_rng(1).normal(size=(2 * count, 3))
    cells = np.arange(2 * count).reshape(count, 2)
    scene = m.ThreeDScene()
    scene.add(mio.to_manim(mio.Mesh(points, [("line", cells)])))
    return seconds(scene)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument(
        "--faces", type=int, nargs="*", default=[100, 1000, 5000, 10000]
    )
    args = parser.parse_args()
    names = "build,opaque,translucent,no edges,feature edges,recoloured,raster,lines"
    print("| Faces | " + " | ".join(names.split(",")) + " |")
    with m.tempconfig({"quality": "low_quality", "dry_run": True}):
        for count in args.faces:
            mesh = shell(count)
            built, opaque = case(mesh)
            row = [built, opaque, case(mesh, opacity=0.5)[1]]
            row += [case(mesh, edges=edges)[1] for edges in ("none", "feature")]
            row += [case(mesh, recolor)[1], picture(mesh), lines(count)]
            print(
                f"| {len(mesh.cells[0])} | " + " | ".join(f"{t:.3f}" for t in row), "|"
            )


if __name__ == "__main__":
    main()
