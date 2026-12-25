#!/usr/bin/env python3
"""Measure ``adapt_surface`` against ``mmgs`` and ``remesh`` (doc/adapt_surface.md).

Each skin is remeshed with ``adapt_surface`` at its defaults, with Mmg's surface
remesher ``mmgs`` at the same ``hmin``, ``hmax``, ``hgrad``, ``hausd`` and ridge
angle, and with ``remesh`` (a clustering, which has no distance bound) at the number
of points ``adapt_surface`` came to. ``mmgs`` is LGPL: it runs as a separate program on
a Medit file, and nothing here links it.

Usage::

    python tools/adapt_surface_bench.py [--csv benchmark/adapt_surface.csv]
        [--mmgs mmgs_O3] [--cases sphere,torus,cylinder,box,bunny] [--extra a.obj,b.vtk]
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import tempfile
import time

import numpy as np

import meshioplusplus as mp

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _uneven_sphere():
    """A UV sphere: needles at the poles, nearly squares at the equator."""
    return mp.uv_sphere(nu=96, nv=48)


def _cylinder():
    """A capped cylinder as a CAD kernel exports it: long needles and fans."""
    return mp.extract_surface(
        mp.convert_cells(
            mp.cylinder(radius=0.5, height=2.0, nxy=16, nz=1), "simplexify"
        )
    )


def _bunny():
    return mp.read(os.path.join(REPO, "example", "data", "Bunny.stl"))


CASES = {
    "sphere": lambda: mp.icosa_sphere(1, 5),
    "uv sphere": _uneven_sphere,
    "torus": lambda: mp.torus(),
    "cylinder": _cylinder,
    "box": lambda: mp.box_surface(dims=(12, 12, 12)),
    "bunny": _bunny,
}


def _triangles(mesh):
    """``mesh``'s surface as one welded triangle block."""
    mesh = mp.convert_cells(mesh, mode="simplexify")
    tri = np.vstack([b.data for b in mesh.cells if b.type == "triangle"])
    _, first, inverse = np.unique(
        np.asarray(mesh.points), axis=0, return_index=True, return_inverse=True
    )
    tri = inverse.reshape(-1)[tri]
    keep = (
        (tri[:, 0] != tri[:, 1]) & (tri[:, 1] != tri[:, 2]) & (tri[:, 0] != tri[:, 2])
    )
    points = np.asarray(mesh.points, dtype=float)[first]
    return mp.Mesh(points, [("triangle", tri[keep])])


def _measures(mesh, skin, diagonal):
    p = np.asarray(mesh.points, dtype=float)
    t = p[np.vstack([b.data for b in mesh.cells if b.type == "triangle"])]
    angles = []
    for k in range(3):
        u, v = t[:, (k + 1) % 3] - t[:, k], t[:, (k + 2) % 3] - t[:, k]
        cross = np.linalg.norm(np.cross(u, v), axis=1)
        angles.append(np.degrees(np.arctan2(cross, np.einsum("ij,ij->i", u, v))))
    least = np.min(angles, axis=0)
    distance = mp.hausdorff_distance(mesh, skin, face_samples=2)["distance"]
    return {
        "triangles": len(t),
        "points": len(p),
        "min_angle": float(least.min()),
        "mean_min_angle": float(least.mean()),
        "under_20": float((least < 20).mean()),
        "under_30": float((least < 30).mean()),
        "deviation": float(distance) / diagonal,
    }


def _mmgs(program, skin, report):
    with tempfile.TemporaryDirectory() as folder:
        source, target = os.path.join(folder, "in.mesh"), os.path.join(
            folder, "out.mesh"
        )
        mp.write(source, skin)
        command = [program, "-in", source, "-out", target, "-v", "0", "-ar", "30"]
        command += ["-hmin", repr(report["hmin"]), "-hmax", repr(report["hmax"])]
        command += ["-hausd", repr(report["hausd"]), "-hgrad", "1.3"]
        t0 = time.perf_counter()
        subprocess.run(command, check=True, capture_output=True, timeout=600)
        seconds = time.perf_counter() - t0
        out = mp.read(target)
    return mp.Mesh(out.points, [b for b in out.cells if b.type == "triangle"]), seconds


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument(
        "--csv", default=os.path.join(REPO, "benchmark", "adapt_surface.csv")
    )
    ap.add_argument("--mmgs", default=shutil.which("mmgs_O3") or shutil.which("mmgs"))
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--extra", default="", help="surface files to measure too")
    args = ap.parse_args(argv)
    cases = [(name, CASES[name]) for name in args.cases.split(",") if name]
    for path in filter(None, args.extra.split(",")):
        name = os.path.splitext(os.path.basename(path))[0]
        cases.append((name, lambda path=path: mp.read(path)))
    rows = []

    def add(case, method, mesh, skin, diagonal, seconds):
        row = {"case": case, "method": method, **_measures(mesh, skin, diagonal)}
        row["seconds"] = seconds
        rows.append(row)
        print(
            f"{case:12s} {method:14s} {row['triangles']:7d} tri  least {row['min_angle']:6.2f}"
            f"  mean {row['mean_min_angle']:5.1f}  <20 {100 * row['under_20']:6.3f}%"
            f"  <30 {100 * row['under_30']:6.3f}%  dev {row['deviation']:.2e}  {seconds:.2f} s",
            flush=True,
        )

    for case, make in cases:
        skin = _triangles(make())
        diagonal = float(np.linalg.norm(np.ptp(np.asarray(skin.points), axis=0)))
        add(case, "input", skin, skin, diagonal, 0.0)
        t0 = time.perf_counter()
        out, report = mp.adapt_surface(skin, return_report=True)
        add(case, "adapt_surface", out, skin, diagonal, time.perf_counter() - t0)
        if args.mmgs:
            try:
                mesh, seconds = _mmgs(args.mmgs, skin, report)
                add(case, "mmgs", mesh, skin, diagonal, seconds)
            except Exception as exc:  # pragma: no cover - optional program
                print(f"{case}: mmgs failed: {exc}")
        t0 = time.perf_counter()
        mesh = mp.remesh(skin, len(out.points), metric="quadric")
        add(case, "remesh quadric", mesh, skin, diagonal, time.perf_counter() - t0)
    with open(args.csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(
            {k: f"{v:.6g}" if isinstance(v, float) else v for k, v in row.items()}
            for row in rows
        )


if __name__ == "__main__":
    main()
