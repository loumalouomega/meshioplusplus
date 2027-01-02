"""The preCICE bridge (roadmap 4.16.3): the payload anywhere, a coupling where it is."""

import os
import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, Region, _precice
from meshioplusplus._common import num_nodes_per_cell
from meshioplusplus._interop import InteropError


class Recorder:
    """The four calls of a ``precice.Participant`` the bridge makes."""

    def __init__(self, dim, needs=True):
        self.dim, self.needs, self.calls = dim, needs, {}

    def get_mesh_dimensions(self, name):
        return self.dim

    def requires_mesh_connectivity_for(self, name):
        return self.needs

    def __getattr__(self, name):
        if not name.startswith("set_mesh_"):
            raise AttributeError(name)

        def call(mesh, rows):
            self.calls[name[len("set_mesh_") :]] = np.array(rows)
            # preCICE promises ids, not that they count from zero.
            return np.arange(len(rows)) * 2 + 10

        return call


def _measure(x, rows):
    """The total length, area or volume of simplices, or of quadrilaterals."""
    x = np.column_stack([x, np.zeros((len(x), 3 - x.shape[1]))])[rows]
    if rows.shape[1] == 2:
        return np.linalg.norm(x[:, 1] - x[:, 0], axis=1).sum()
    if rows.shape[1] == 3:
        a, b = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]
        return np.linalg.norm(np.cross(a, b), axis=1).sum() / 2
    return abs(np.linalg.det(x[:, 1:] - x[:, :1])).sum() / 6


def test_side_region():
    mesh = meshioplusplus.box((2, 3, 1))
    participant = Recorder(3)
    result = meshioplusplus.to_precice_mesh(mesh, participant, "M", region="xmax")
    assert (np.asarray(mesh.points)[result.points, 0] == 1).all()
    assert len(result.points) == 4 * 2
    np.testing.assert_array_equal(
        participant.calls["vertices"], np.asarray(mesh.points)[result.points]
    )
    quads = participant.calls["quads"]
    assert quads.shape == (3, 4)
    assert set(quads.reshape(-1)) == set(result.vertex_ids)
    # Without a mapping that asks for it there is no connectivity.
    participant = Recorder(3, needs=False)
    meshioplusplus.to_precice_mesh(mesh, participant, "M", region="xmax")
    assert set(participant.calls) == {"vertices"}
    meshioplusplus.to_precice_mesh(
        mesh, participant, "M", region="xmax", connectivity=True
    )
    assert "quads" in participant.calls


def test_which_region():
    mesh = meshioplusplus.rectangle((2, 2), cell_type="triangle")
    mesh.regions = [
        Region("a", "point", [0, 4]),
        Region("b", "cell", [1]),
        Region("b", "point", [8]),
    ]
    payload = _precice._to_precice_payload(mesh, 2, "a")
    assert payload.points.tolist() == [0, 4] and not payload.connectivity
    payload = _precice._to_precice_payload(mesh, 2, "b")
    assert len(payload.connectivity["triangles"]) == 1 and len(payload.points) == 3
    with pytest.raises(InteropError, match="no region 'c'.*'a', 'b'"):
        _precice._to_precice_payload(mesh, 2, "c")


@pytest.mark.parametrize("cell_type", sorted(_precice._PIECES))
def test_pieces(cell_type):
    """Every node of a cell is a vertex of some piece, and they fill the cell."""
    n = num_nodes_per_cell[cell_type]
    pieces = _precice._PIECES[cell_type]
    if cell_type == "vertex":
        assert not pieces
        return
    assert {i for rows in pieces.values() for row in rows for i in row} == set(range(n))
    linear = {"l": "line", "t": "triangle", "q": "quad"}[cell_type[0]]
    if cell_type == "tetra":
        return
    base = {
        "line": lambda: meshioplusplus.line(n=1),
        "triangle": lambda: meshioplusplus.rectangle((1, 1), cell_type="triangle"),
        "quad": lambda: meshioplusplus.rectangle((1, 1), cell_type="quad"),
    }[linear]()
    if n != num_nodes_per_cell[linear]:
        base = meshioplusplus.convert_cells(
            base, "elevate", full=cell_type in ("quad9",)
        )
    assert base.cells[0].type == cell_type
    payload = _precice._to_precice_payload(base, 3)
    total = 0
    for kind, rows in payload.connectivity.items():
        if kind == "quads":
            rows = np.concatenate([rows[:, [0, 1, 2]], rows[:, [0, 2, 3]]])
        total += _measure(payload.coordinates, rows)
    assert total == pytest.approx(1)


@pytest.mark.parametrize("cell_type", ["tetra", "hexahedron", "wedge"])
def test_volume_is_tetrahedra(cell_type):
    mesh = meshioplusplus.box((2, 1, 1), cell_type=cell_type)
    payload = _precice._to_precice_payload(mesh, 3)
    assert set(payload.connectivity) == {"tetrahedra"}
    assert len(payload.points) == len(mesh.points)
    np.testing.assert_array_equal(
        payload.coordinates, np.asarray(mesh.points)[payload.points]
    )
    assert _measure(payload.coordinates, payload.connectivity["tetrahedra"]) == (
        pytest.approx(1)
    )
    assert bool(payload.notes) == (cell_type != "tetra")


def test_dimension():
    mesh = meshioplusplus.rectangle((2, 2), cell_type="quad")
    payload = _precice._to_precice_payload(mesh, 2)
    assert payload.coordinates.shape == (9, 2)
    assert set(payload.connectivity) == {"triangles"}
    assert len(payload.connectivity["triangles"]) == 8
    flat = Mesh(np.asarray(mesh.points)[:, :2], mesh.cells)
    assert _precice._to_precice_payload(flat, 3).coordinates.shape == (9, 3)
    with pytest.raises(InteropError, match="z = 0"):
        _precice._to_precice_payload(meshioplusplus.box(), 2)
    with pytest.raises(InteropError, match="no vertex"):
        _precice._to_precice_payload(Mesh(np.zeros((1, 3)), []), 3)


CONFIG = """<?xml version="1.0" encoding="UTF-8" ?>
<precice-configuration>
  <log enabled="false" />
  <data:scalar name="T" />
  <mesh name="A-Mesh" dimensions="3"><use-data name="T" /></mesh>
  <mesh name="B-Mesh" dimensions="3"><use-data name="T" /></mesh>
  <participant name="A">
    <provide-mesh name="A-Mesh" />
    <write-data name="T" mesh="A-Mesh" />
  </participant>
  <participant name="B">
    <provide-mesh name="B-Mesh" />
    <receive-mesh name="A-Mesh" from="A" />
    <read-data name="T" mesh="B-Mesh" />
    <mapping:{mapping} direction="read" from="A-Mesh" to="B-Mesh"
      constraint="consistent" />
  </participant>
  <m2n:sockets acceptor="A" connector="B" exchange-directory="{directory}" />
  <coupling-scheme:serial-explicit>
    <participants first="A" second="B" />
    <max-time-windows value="1" />
    <time-window-size value="1" />
    <exchange data="T" mesh="A-Mesh" from="A" to="B" />
  </coupling-scheme:serial-explicit>
</precice-configuration>
"""

SOLVER = """
import sys
import numpy as np
import precice
import meshioplusplus

name, region, cells = sys.argv[1], sys.argv[2] or None, sys.argv[3]
n = {"A": (3, 2, 4), "B": (2, 5, 3)}[name]
mesh = meshioplusplus.box(n, cell_type=cells)
x, y, z = np.asarray(mesh.points).T
field = 1 + 2 * x - 3 * y + 0.5 * z
participant = precice.Participant(name, "config.xml", 0, 1)
interface = meshioplusplus.to_precice_mesh(
    mesh, participant, name + "-Mesh", region=region
)
participant.initialize()
if name == "A":
    participant.write_data("A-Mesh", "T", interface.vertex_ids, field[interface.points])
    participant.advance(1.0)
else:
    got = participant.read_data("B-Mesh", "T", interface.vertex_ids, 1.0)
    np.testing.assert_allclose(got, field[interface.points], atol=1e-12)
    print("compared", len(got))
    participant.advance(1.0)
participant.finalize()
"""


@pytest.mark.parametrize(
    "mapping, region, cells, count",
    [
        ("nearest-projection", "xmax", "hexahedron", 6 * 4),
        ("nearest-projection", "xmax", "tetra", 6 * 4),
        ("linear-cell-interpolation", "", "hexahedron", 3 * 6 * 4),
        ("linear-cell-interpolation", "", "wedge", 3 * 6 * 4),
    ],
)
def test_two_solvers(tmp_path, mapping, region, cells, count):
    """A linear field crosses between meshes that do not match without an error, which
    takes the connectivity: the nearest vertex alone gives another value."""
    pytest.importorskip("precice")
    (tmp_path / "config.xml").write_text(
        CONFIG.format(mapping=mapping, directory=tmp_path)
    )
    (tmp_path / "solver.py").write_text(SOLVER)
    root = os.path.dirname(os.path.dirname(meshioplusplus.__file__))
    env = {
        **os.environ,
        "PYTHONPATH": os.pathsep.join([root, os.environ.get("PYTHONPATH", "")]),
        "OMP_NUM_THREADS": "1",
    }
    solvers = [
        subprocess.Popen(
            [sys.executable, "solver.py", name, region, cells],
            cwd=tmp_path,
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        for name in "AB"
    ]
    try:
        output = [solver.communicate(timeout=60)[0] for solver in solvers]
    finally:
        for solver in solvers:
            solver.kill()
    assert [s.returncode for s in solvers] == [0, 0], "\n".join(output)
    assert f"compared {count}" in output[1]
