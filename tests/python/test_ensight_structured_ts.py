"""EnSight Gold structured block writing and multi-time-set pairing (roadmap 2.3.3.4)."""

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _fallback
from meshioplusplus.ensight import _ensight


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    if request.param == "core":
        monkeypatch.setattr(_fallback, "_strict", True)
        return mio.ensight.read, mio.ensight.write, request.param
    return _ensight.read, _ensight.write, request.param


def _structured_hex_mesh(with_blank=False):
    ni, nj, nk = 3, 2, 2
    pts = np.array(
        [
            [float(i), float(j), float(k) + 0.05 * i * j]
            for k in range(nk)
            for j in range(nj)
            for i in range(ni)
        ],
        dtype=np.float64,
    )

    def idx(i, j, k):
        return i + ni * (j + nj * k)

    cells = [
        [
            idx(i, j, k),
            idx(i + 1, j, k),
            idx(i + 1, j + 1, k),
            idx(i, j + 1, k),
            idx(i, j, k + 1),
            idx(i + 1, j, k + 1),
            idx(i + 1, j + 1, k + 1),
            idx(i, j + 1, k + 1),
        ]
        for k in range(nk - 1)
        for j in range(nj - 1)
        for i in range(ni - 1)
    ]
    pdata = {}
    if with_blank:
        ghost = np.zeros(len(pts), dtype=np.int32)
        ghost[0] = 1
        pdata["vtkGhostType"] = ghost
    return mio.Mesh(
        pts,
        [("hexahedron", np.asarray(cells, dtype=np.int64))],
        point_data=pdata,
        field_data={"meshio:structured:0": np.array([ni, nj, nk], dtype=np.int64)},
    )


@pytest.mark.parametrize(
    "binary,fortran", [(False, False), (True, False), (True, True)]
)
def test_structured_block_round_trip(tmp_path, engine, binary, fortran):
    read, write, _ = engine
    mesh = _structured_hex_mesh(with_blank=False)
    case_path = tmp_path / "struct.case"
    write(case_path, mesh, binary=binary, fortran=fortran)
    geo_bytes = (tmp_path / "struct.geo").read_bytes()
    assert b"block" in geo_bytes
    assert b"coordinates" not in geo_bytes

    out = read(case_path)
    assert out.cells[0].type == "hexahedron"
    assert out.cells[0].data.shape == mesh.cells[0].data.shape
    assert np.allclose(out.points, mesh.points, atol=1e-4)
    assert out.field_data["meshio:structured:0"].tolist() == [3, 2, 2]


def test_structured_block_iblanked_round_trip(tmp_path, engine):
    read, write, _ = engine
    mesh = _structured_hex_mesh(with_blank=True)
    case_path = tmp_path / "blank.case"
    write(case_path, mesh, binary=False)
    geo_text = (tmp_path / "blank.geo").read_text()
    assert "block iblanked" in geo_text

    out = read(case_path)
    assert out.cells[0].type == "hexahedron"
    assert np.allclose(out.points, mesh.points, atol=1e-4)


def test_multi_time_set_variable_pairing(tmp_path, engine):
    read, _, _ = engine
    geo = (
        "EnSight Gold Geometry File\n"
        "multi time set test\n"
        "node id assign\n"
        "element id assign\n"
        "part\n"
        "         1\n"
        "Tri\n"
        "coordinates\n"
        "         3\n"
        "0.0\n1.0\n0.0\n"
        "0.0\n0.0\n1.0\n"
        "0.0\n0.0\n0.0\n"
        "tria3\n"
        "         1\n"
        "         1         2         3\n"
    )
    (tmp_path / "m.geo").write_text(geo)

    def write_var(name, vals):
        text = (
            "desc\npart\n         1\ncoordinates\n"
            + "\n".join(f"{v:.5f}" for v in vals)
            + "\n"
        )
        (tmp_path / name).write_text(text)

    # Time set 1: steps 10, 11; time set 2: steps 200, 202.
    write_var("a_0010.scl", [1.0, 2.0, 3.0])
    write_var("a_0011.scl", [4.0, 5.0, 6.0])
    write_var("b_0200.scl", [10.0, 20.0, 30.0])
    write_var("b_0202.scl", [40.0, 50.0, 60.0])

    case_text = (
        "FORMAT\n"
        "type: ensight gold\n"
        "\n"
        "GEOMETRY\n"
        "model: m.geo\n"
        "\n"
        "VARIABLE\n"
        "scalar per node: 1 A a_****.scl\n"
        "scalar per node: 2 B b_****.scl\n"
        "\n"
        "TIME\n"
        "time set: 1\n"
        "number of steps: 2\n"
        "filename start number: 10\n"
        "filename increment: 1\n"
        "time values: 0.0 1.0\n"
        "time set: 2\n"
        "number of steps: 2\n"
        "filename start number: 200\n"
        "filename increment: 2\n"
        "time values: 0.0 2.0\n"
    )
    case_path = tmp_path / "multi.case"
    case_path.write_text(case_text)

    m0 = read(case_path, time_step=0)
    assert np.allclose(m0.point_data["A"], [1.0, 2.0, 3.0])
    assert np.allclose(m0.point_data["B"], [10.0, 20.0, 30.0])

    m1 = read(case_path, time_step=1)
    assert np.allclose(m1.point_data["A"], [4.0, 5.0, 6.0])
    assert np.allclose(m1.point_data["B"], [40.0, 50.0, 60.0])
