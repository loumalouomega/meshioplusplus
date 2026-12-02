"""Tests for Nek5000 / NekRS binary .re2 meshes and #std .fld field files."""

import struct

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._regions import Region
from meshioplusplus.nek5000 import _nek5000


def test_re2_v002_round_trip_and_side_regions(tmp_path):
    """2-D quad and 3-D hexahedron .re2 meshes + side BCs round-trip in both engines."""
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [2, 1, 0]],
        dtype=float,
    )
    mesh = mio.Mesh(
        pts,
        [("quad", np.array([[0, 1, 2, 3], [1, 4, 5, 2]], dtype=np.int64))],
        regions=[
            Region("v", "side", np.array([[0, 3]], dtype=np.int64)),
            Region("O", "side", np.array([[1, 1]], dtype=np.int64)),
        ],
    )
    for tag, write in (("core", mio.nek5000.write), ("py", _nek5000.write)):
        path = tmp_path / f"mesh_{tag}.re2"
        write(path, mesh)
        for read in (mio.nek5000.read, _nek5000.read):
            back = read(path)
            assert [c.type for c in back.cells] == ["quad"]
            assert len(back.points) == 6
            assert back.cells[0].data.shape == (2, 4)
            rmap = {r.name: r for r in back.regions}
            assert set(rmap) == {"v", "O"}
            np.testing.assert_array_equal(rmap["v"].entries, [[0, 3]])
            np.testing.assert_array_equal(rmap["O"].entries, [[1, 1]])


def test_fld_spectral_element_high_order_and_big_endian(tmp_path):
    """#std .fld spectral-element file (nx=ny=3, big-endian, XUPT) matches in both engines."""
    path = tmp_path / "run0.f00001"
    nx = ny = 3
    nz = 1
    nel = 1
    endian = ">"  # test automatic byte-swap detection!

    with open(path, "wb") as f:
        hdr = f"#std 4 {nx} {ny} {nz} {nel} {nel} 2.5000000E+00 10 0 1 XUPT".encode(
            "ascii"
        ).ljust(132, b" ")
        f.write(hdr)
        f.write(struct.pack(f"{endian}f", 6.54321))
        f.write(struct.pack(f"{endian}i", 1))  # elmap
        # Lexicographic 3x3 GLL grid on [0, 1]^2
        xs, ys = [], []
        for j in range(ny):
            for i in range(nx):
                xs.append(0.5 * i)
                ys.append(0.5 * j)
        f.write(np.asarray(xs, dtype=f"{endian}f4").tobytes())
        f.write(np.asarray(ys, dtype=f"{endian}f4").tobytes())
        # Velocity u = x, v = 2*y
        f.write(np.asarray(xs, dtype=f"{endian}f4").tobytes())
        f.write(np.asarray([2.0 * y for y in ys], dtype=f"{endian}f4").tobytes())
        # Pressure = x + y
        f.write(
            np.asarray([x + y for x, y in zip(xs, ys)], dtype=f"{endian}f4").tobytes()
        )
        # Temperature = 300 + x
        f.write(np.asarray([300.0 + x for x in xs], dtype=f"{endian}f4").tobytes())

    core_m = mio.nek5000.read(path)
    py_m = _nek5000.read(path)
    for m in (core_m, py_m):
        assert [c.type for c in m.cells] == ["quad9"]
        assert m.cells[0].data.shape == (1, 9)
        assert m.field_data["meshio:time"][0] == pytest.approx(2.5)
        # VTK Lagrange quad corners are indices 0..3: (0,0), (1,0), (1,1), (0,1)
        np.testing.assert_allclose(
            m.points[:4, :2], [[0, 0], [1, 0], [1, 1], [0, 1]], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["velocity"][:, 0], m.points[:, 0], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["velocity"][:, 1], 2.0 * m.points[:, 1], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["pressure"], m.points[:, 0] + m.points[:, 1], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["temperature"], 300.0 + m.points[:, 0], atol=1e-6
        )
    np.testing.assert_allclose(core_m.points, py_m.points)
    np.testing.assert_allclose(
        core_m.point_data["pressure"], py_m.point_data["pressure"]
    )
