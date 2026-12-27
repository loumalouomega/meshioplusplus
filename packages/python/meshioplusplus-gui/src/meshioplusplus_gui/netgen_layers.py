"""Boundary layers grown by Netgen on a CAD solid, with the roles, truncation
and growth direction chosen in the dock (roadmap 20.21).  No Qt.

Netgen is an optional dependency (``pip install netgen-mesher``).  It takes
faces and a list of layer heights; it has no per-node growth directions, only
the side of the surface the layers grow on.
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import meshioplusplus as mio

STRATEGIES = ("truncate", "reduce growth", "exclude")
_TYPES = {4: "tetra", 5: "pyramid", 6: "wedge", 8: "hexahedron"}


def available() -> bool:
    return importlib.util.find_spec("netgen") is not None


def thicknesses(first_height: float, layers: int, growth: float) -> list:
    if first_height <= 0 or layers < 1 or growth <= 0:
        raise ValueError("give a positive height and growth and at least one layer")
    return [first_height * growth**i for i in range(int(layers))]


def _oriented(kind, cells, points):
    """Netgen's node order turned into VTK's wherever the volume is negative."""
    swap = {
        "tetra": [1, 0, 2, 3],
        "pyramid": [3, 2, 1, 0, 4],
        "wedge": [0, 2, 1, 3, 5, 4],
        "hexahedron": [0, 3, 2, 1, 4, 7, 6, 5],
    }[kind]
    mesh = mio.Mesh(points, [(kind, cells)])
    volume = np.ravel(mio.attach_quality(mesh).cell_data["quality:volume"][0])
    out = cells.copy()
    out[volume < 0] = cells[volume < 0][:, swap]
    return out


def grow(
    shape,
    roles=None,
    *,
    first_height: float,
    layers: int,
    growth: float = 1.2,
    strategy: str = "truncate",
    reduced_growth: float = 1.0,
    outward: bool = False,
    max_size: float = 0.0,
    timeout: float = 600.0,
):
    """Mesh the CadQuery ``shape`` with Netgen, layers on the wall faces.

    ``roles`` maps a face id (the index in ``shape.Faces()``) to ``"wall"``,
    ``"exclude"`` or ``"symmetry"``; unnamed faces are walls. ``truncate``
    lets Netgen shorten growth vectors where layers would collide, ``reduce
    growth`` uses ``reduced_growth`` as the ratio and ``exclude`` relies on
    the excluded faces alone."""
    if not available():
        raise ImportError("install netgen-mesher to grow layers with Netgen")
    if strategy not in STRATEGIES:
        raise ValueError("strategy is " + ", ".join(STRATEGIES))
    faces = shape.Faces()
    roles = {int(k): v for k, v in (roles or {}).items()}
    bad = [k for k, v in roles.items() if not 0 <= k < len(faces)]
    if bad:
        raise ValueError(f"no face {bad[0]}")
    unknown = set(roles.values()) - {"wall", "exclude", "symmetry"}
    if unknown:
        raise ValueError("roles are wall, exclude and symmetry")
    centres = {i: list(f.Center().toTuple()) for i, f in enumerate(faces)}
    wall = [centres[i] for i in centres if roles.get(i, "wall") == "wall"]
    if not wall:
        raise ValueError("at least one face must be a wall")
    ratio = reduced_growth if strategy == "reduce growth" else growth
    size = max_size or shape.BoundingBox().DiagonalLength / 10
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        shape.exportBrep(str(folder / "part.brep"))
        job = dict(
            brep=str(folder / "part.brep"),
            out=str(folder / "mesh.npz"),
            wall=wall,
            symmetry=[centres[i] for i, r in roles.items() if r == "symmetry"],
            thickness=thicknesses(first_height, layers, ratio),
            outward=bool(outward),
            limit=strategy == "truncate",
            max_size=float(size),
        )
        (folder / "job.json").write_text(json.dumps(job), encoding="utf-8")
        worker = Path(__file__).with_name("_netgen_worker.py")
        done = subprocess.run(
            [sys.executable, str(worker), str(folder / "job.json")],
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        if done.returncode != 0 or not (folder / "mesh.npz").exists():
            tail = (done.stderr or done.stdout).strip().splitlines()[-1:]
            raise RuntimeError("Netgen failed: " + " ".join(tail))
        with np.load(folder / "mesh.npz") as data:
            points = data["points"]
            arrays = {int(k[1:]): data[k] for k in data.files if k != "points"}
    blocks, layer = [], []
    for nodes, rows in sorted(arrays.items()):
        kind = _TYPES[nodes]
        blocks.append((kind, _oriented(kind, rows[:, :-1], points)))
        layer.append(rows[:, -1])
    return mio.Mesh(points, blocks, cell_data={"boundary_layer:layer": layer})
