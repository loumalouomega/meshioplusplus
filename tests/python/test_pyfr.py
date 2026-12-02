"""Tests for PyFR HDF5 meshes (.pyfrm) and companion solutions (.pyfrs)."""

import h5py
import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._regions import Region
from meshioplusplus.pyfr import _pyfr


def test_pyfrm_round_trip_with_side_regions(tmp_path):
    """Linear mixed 3-D mesh + Side regions round-trip identically in C++ and Python."""
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ],
        dtype=float,
    )
    mesh = mio.Mesh(
        pts,
        [
            ("tetra", np.array([[0, 1, 2, 4]], dtype=np.int64)),
            ("hexahedron", np.array([[0, 1, 2, 3, 4, 5, 6, 7]], dtype=np.int64)),
        ],
        regions=[
            Region("inlet", "side", np.array([[0, 0], [1, 3]], dtype=np.int64)),
            Region("wall", "side", np.array([[1, 5]], dtype=np.int64)),
        ],
    )
    for tag, write in (("core", mio.pyfr.write), ("py", _pyfr.write)):
        path = tmp_path / f"mesh_{tag}.pyfrm"
        write(path, mesh)
        for read in (mio.pyfr.read, _pyfr.read):
            back = read(path)
            assert [c.type for c in back.cells] == ["tetra", "hexahedron"]
            assert len(back.points) == 8
            reg_map = {r.name: r for r in back.regions}
            assert set(reg_map) == {"inlet", "wall"}
            assert reg_map["inlet"].kind == "side"
            np.testing.assert_array_equal(reg_map["inlet"].entries, [[0, 0], [1, 3]])
            np.testing.assert_array_equal(reg_map["wall"].entries, [[1, 5]])


def test_pyfrs_companion_solution_and_high_order(tmp_path):
    """Curved quad9 .pyfrm + companion .pyfrs solution match between C++ and Python."""
    mesh_path = tmp_path / "curved.pyfrm"
    sol_path = tmp_path / "curved-1.25.pyfrs"

    # Build a 2-element quadratic quad (9 shape points) mesh + boundary + solution.
    with h5py.File(mesh_path, "w") as f:
        f.create_dataset("mesh_uuid", data=np.bytes_(b"test-uuid"))
        spt = np.zeros((9, 2, 2), dtype=np.float64)
        for e in range(2):
            x0 = float(e)
            coords = [
                (x0, 0.0),
                (x0 + 1.0, 0.0),
                (x0 + 1.0, 1.0),
                (x0, 1.0),
                (x0 + 0.5, 0.0),
                (x0 + 1.0, 0.5),
                (x0 + 0.5, 1.0),
                (x0, 0.5),
                (x0 + 0.5, 0.5),
            ]
            for s, (x, y) in enumerate(coords):
                spt[s, e, 0] = x
                spt[s, e, 1] = y
        f.create_dataset("spt_quad_p0", data=spt)
        bcon_dt = np.dtype([("f0", "S4"), ("f1", "i4"), ("f2", "i1"), ("f3", "i2")])
        f.create_dataset(
            "bcon_bottom_p0",
            data=np.array([(b"quad", 0, 0, 0), (b"quad", 1, 0, 0)], dtype=bcon_dt),
        )

    with h5py.File(sol_path, "w") as sf:
        sf.create_dataset(
            "stats",
            data=np.bytes_(b"[data]\nfields = rho,u,p\n[tcurr]\ntcurr = 1.25\n"),
        )
        # (n_upts=4, n_vars=3, n_elems=2)
        sol = np.zeros((4, 3, 2), dtype=np.float64)
        sol[:, 0, 0] = 1.0
        sol[:, 0, 1] = 2.0
        sol[:, 1, 0] = [0.0, 1.0, 2.0, 3.0]  # mean 1.5
        sol[:, 1, 1] = 4.0
        sol[:, 2, 0] = 100.0
        sol[:, 2, 1] = 101.0
        sf.create_dataset("soln_quad_p0", data=sol)

    core_mesh = mio.pyfr.read(mesh_path, solution=sol_path)
    py_mesh = _pyfr.read(mesh_path, solution=sol_path)

    for m in (core_mesh, py_mesh):
        assert [c.type for c in m.cells] == ["quad9"]
        assert m.cells[0].data.shape == (2, 9)
        assert len(m.points) == 15  # 9 + 9 - 3 shared edge nodes
        assert m.field_data["meshio:time"][0] == pytest.approx(1.25)
        np.testing.assert_allclose(m.cell_data["rho"][0], [1.0, 2.0])
        np.testing.assert_allclose(m.cell_data["u"][0], [1.5, 4.0])
        np.testing.assert_allclose(m.cell_data["p"][0], [100.0, 101.0])
        assert len(m.regions) == 1
        assert m.regions[0].name == "bottom"
        np.testing.assert_array_equal(m.regions[0].entries, [[0, 0], [1, 0]])
