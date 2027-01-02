"""``(n, 3, 3)`` tensor data: what a format or ``merge`` keeps of it is what it keeps of
the same values as ``(n, 9)``, never a part of each row."""

import importlib

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._merge import _merge_py

#: The writers that take an arbitrary array by name, and the extension of each.
FORMATS = {
    "avsucd": ".avs",
    "cgns": ".cgns",
    "ensight": ".case",
    "femap": ".neu",
    "frd": ".frd",
    "gid": ".post.msh",
    "gmsh": ".msh",
    "h5m": ".h5m",
    "med": ".med",
    "pvtu": ".pvtu",
    "tecplot": ".dat",
    "vtk": ".vtk",
    "vtkhdf": ".vtkhdf",
    "vtm": ".vtm",
    "vtu": ".vtu",
    "xdmf": ".xdmf",
}


def _mesh(flat):
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], dtype=float
    )
    cells = [("tetra", np.array([[0, 1, 2, 3], [1, 2, 3, 4]]))]
    point = np.arange(45, dtype=float).reshape(5, 3, 3) + 0.5
    cell = np.arange(18, dtype=float).reshape(2, 3, 3) + 100.5
    if flat:
        point, cell = point.reshape(5, 9), cell.reshape(2, 9)
    return mio.Mesh(points, cells, point_data={"P": point}, cell_data={"C": [cell]})


def _values(mesh):
    out = {f"point {k}": np.ravel(v) for k, v in mesh.point_data.items()}
    for k, blocks in mesh.cell_data.items():
        out[f"cell {k}"] = np.concatenate([np.ravel(b) for b in blocks])
    return out


def _assert_same(got, expected):
    got, expected = _values(got), _values(expected)
    assert sorted(got) == sorted(expected)
    for name in got:
        np.testing.assert_allclose(got[name], expected[name], err_msg=name)


@pytest.mark.parametrize("fmt", sorted(FORMATS))
def test_formats_write_whole_tensor_rows(tmp_path, fmt):
    if fmt in ("cgns", "h5m", "med", "vtkhdf"):
        pytest.importorskip("h5py")
    read = []
    for flat in (False, True):
        path = tmp_path / f"{flat}{FORMATS[fmt]}"
        mio.write(path, _mesh(flat), file_format=fmt)
        read.append(mio.read(path, file_format=fmt))
    _assert_same(*read)


@pytest.mark.parametrize(
    "fmt", ["avsucd", "ensight", "femap", "frd", "gmsh", "tecplot", "vtu", "xdmf"]
)
def test_python_writers_write_whole_tensor_rows(tmp_path, fmt):
    name = "main" if fmt in ("gmsh", "xdmf") else f"_{fmt}"
    twin = importlib.import_module(f"meshioplusplus.{fmt}.{name}")
    read = []
    for flat in (False, True):
        path = tmp_path / f"{flat}{FORMATS[fmt]}"
        twin.write(path, _mesh(flat))
        read.append(mio.read(path, file_format=fmt))
    _assert_same(*read)


@pytest.mark.parametrize("engine", ["core", "python"])
def test_merge_keeps_tensors(engine):
    a, b = _mesh(False), _mesh(False)
    if engine == "core":
        out = mio.merge([a, b])
    else:
        out = _merge_py([a, b], False, 1e-8, False, "fill", False)[0]
    assert out.point_data["P"].shape == (10, 3, 3)
    np.testing.assert_array_equal(
        out.point_data["P"], np.concatenate([a.point_data["P"]] * 2)
    )
    assert out.cell_data["C"][0].shape == (4, 3, 3)
    np.testing.assert_array_equal(
        out.cell_data["C"][0], np.concatenate([a.cell_data["C"][0]] * 2)
    )
    # Rows of the same width but another shape: flat.
    mixed = mio.merge([a, _mesh(True)])
    assert mixed.point_data["P"].shape == (10, 9)


def test_diff_compares_whole_tensor_rows():
    a, b = _mesh(False), _mesh(False)
    b.point_data["P"] = b.point_data["P"].copy()
    b.point_data["P"][-1, 2, 2] += 1.0
    assert not mio.meshes_equal(a, b)
    assert mio.meshes_equal(a, _mesh(False))
