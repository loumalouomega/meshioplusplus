"""No writer changes the mesh it is given, in either engine."""

import contextlib
import importlib
import io

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _helpers

_CORNERS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
_CUBE = _CORNERS + [(x, y, 1) for x, y, _ in _CORNERS]
_CELLS = {
    "line": [0, 1],
    "triangle": [0, 1, 2],
    "quad": [0, 1, 2, 3],
    "tetra": [0, 1, 3, 4],
    "hexahedron": list(range(8)),
}


def _snapshot(mesh):
    """What the mesh holds: which arrays, and their types and bytes."""

    def array(a):
        return id(a), a.dtype.str, a.shape, a.tobytes()

    return {
        "points": array(mesh.points),
        "cells": [(c.type, array(c.data)) for c in mesh.cells],
        "point_data": {k: array(v) for k, v in mesh.point_data.items()},
        "cell_data": {k: list(map(array, v)) for k, v in mesh.cell_data.items()},
        "field_data": {k: array(v) for k, v in mesh.field_data.items()},
        "regions": [(r.name, r.kind, array(r.entries)) for r in mesh.regions],
    }


def _meshes():
    for dim, kinds in (
        (2, ["triangle", "quad"]),
        (2, ["line"]),
        (3, ["triangle"]),
        (3, ["tetra"]),
        (3, ["tetra", "hexahedron"]),
    ):
        for order in "<>":
            points = np.array(_CUBE if "tetra" in kinds else _CORNERS, f"{order}f8")
            n = len(points)
            # Without regions and vectors too: formats that refuse them still run.
            for rich in (False, True):
                mesh = meshioplusplus.Mesh(
                    points[:, :dim],
                    [(k, np.array([_CELLS[k]], f"{order}i8")) for k in kinds],
                )
                if rich:
                    mesh.point_data = {
                        "s": np.arange(n, dtype=f"{order}f4"),
                        "i": np.arange(n, dtype=f"{order}i4"),
                        "v": np.ones((n, 2), f"{order}f8"),
                    }
                    mesh.cell_data = {
                        "c": [np.ones(1, f"{order}i4") for _ in kinds],
                        "w": [np.ones((1, 2), f"{order}f8") for _ in kinds],
                    }
                    mesh.field_data = {"f": np.array([1.0, 2.0])}
                    mesh.regions = [
                        meshioplusplus.Region("p", "point", [0, 1]),
                        meshioplusplus.Region("q", "cell", [0]),
                    ]
                yield f"{dim}D {kinds} {order} {rich}", mesh


def _python_writer(name):
    package = _helpers._writer_map[name].__module__.split(".")
    if len(package) < 2:
        return None
    try:
        module = importlib.import_module(f"meshioplusplus.{package[1]}._{package[1]}")
    except ImportError:
        return None
    return getattr(module, "write", None)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("engine", ["default", "python"])
def test_writers_leave_the_mesh_alone(tmp_path, engine):
    ran, changed = set(), set()
    for name, write in sorted(_helpers._writer_map.items()):
        if engine == "python":
            write = _python_writer(name)
        if write is None:
            continue
        extensions = _helpers.extension_to_filetypes.items()
        extension = next((e for e, names in extensions if name in names), ".out")
        for k, (label, mesh) in enumerate(_meshes()):
            directory = tmp_path / f"{name}{k}"
            directory.mkdir()
            before = _snapshot(mesh)
            with contextlib.redirect_stdout(io.StringIO()):
                with contextlib.redirect_stderr(io.StringIO()):
                    # A mesh the format refuses has to stay as it is too.
                    with contextlib.suppress(Exception):
                        write(str(directory / f"out{extension}"), mesh)
                        ran.add(name)
            after = _snapshot(mesh)
            changed |= {(name, label, k) for k in before if before[k] != after[k]}
    assert not changed
    assert len(ran) > 60
