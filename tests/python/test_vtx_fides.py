"""The Fides schema of ``vtx`` against ParaView's ``FidesReader`` / ``FidesWriter``.

``tests/python/meshes/fides`` holds ``.bp`` files ``FidesWriter`` wrote (and a
rectilinear one written through ``adios2``) with ``<name>.reference.npz``, what
``FidesReader`` shows for each (``tools/gen_fides_reference.py``). A file meshio++
writes is also read back by ParaView when ``MESHIOPLUSPLUS_PVPYTHON`` names a
``pvpython``.
"""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import vtx
from meshioplusplus._vtk_common import meshio_to_vtk_type

adios2 = pytest.importorskip("adios2")

FIXTURES = Path(__file__).parent / "meshes" / "fides"
PVPYTHON = os.environ.get("MESHIOPLUSPLUS_PVPYTHON")


def _flat(mesh):
    """points, connectivity, types as ParaView shows them (VTK order)."""
    from meshioplusplus._vtk_common import meshio_to_vtk_order

    conn, types = [], []
    for block in mesh.cells:
        data = np.asarray(block.data)
        order = meshio_to_vtk_order(block.type)
        if order is not None and data.shape[1] == len(order):
            data = data[:, order]
        conn.append(data.ravel())
        types.append(np.full(len(data), meshio_to_vtk_type[block.type]))
    return np.concatenate(conn), np.concatenate(types)


def _same_as_reference(mesh, ref):
    np.testing.assert_allclose(mesh.points, ref["points"])
    conn, types = _flat(mesh)
    ref_conn, ref_types = ref["connectivity"].copy(), ref["types"].copy()
    voxels = (
        ref_types == 11
    )  # ParaView reads an image as VTK_VOXEL cells: same cell, other order
    if voxels.any():
        rows = ref_conn.reshape(-1, 8)
        rows[:, [2, 3, 6, 7]] = rows[:, [3, 2, 7, 6]]
        ref_types[voxels] = 12
    np.testing.assert_array_equal(conn, ref_conn)
    np.testing.assert_array_equal(types, ref_types)
    for key in ref.files:
        kind, _, name = key.partition("/")
        if kind == "point":
            np.testing.assert_allclose(
                mesh.point_data[name],
                ref[key].reshape(-1, *mesh.point_data[name].shape[1:]),
            )
        elif kind == "cell":
            joined = np.concatenate([np.asarray(a) for a in mesh.cell_data[name]])
            np.testing.assert_allclose(joined, ref[key].reshape(joined.shape))


@pytest.mark.parametrize("name", ["unstructured", "uniform", "rectilinear"])
def test_reads_what_paraview_shows(name):
    ref = np.load(FIXTURES / f"{name}.reference.npz")
    mesh = vtx.read(FIXTURES / f"{name}.bp")
    _same_as_reference(mesh, ref)
    assert (
        vtx.read(FIXTURES / f"{name}.bp", schema="fides").points.shape
        == mesh.points.shape
    )


def test_read_points_only_and_arrays():
    path = FIXTURES / "unstructured.bp"
    assert vtx.read(path, points_only=True).cells == []
    mesh = vtx.read(path, arrays=["sc"])
    assert list(mesh.point_data) == ["sc"] and not mesh.cell_data


def _mesh():
    points = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1]], float)
    return mio.Mesh(
        points,
        [("tetra", np.array([[0, 1, 2, 4]])), ("triangle", np.array([[0, 1, 2]]))],
        point_data={"vec": np.arange(15.0).reshape(5, 3), "sc": np.arange(5.0)},
        cell_data={"ci": [np.array([7], np.int32), np.array([8], np.int32)]},
    )


def test_roundtrip_mixed_and_single(tmp_path):
    mesh = _mesh()
    path = tmp_path / "mixed.bp"
    vtx.write(path, mesh, schema="fides")
    back = vtx.read(path)
    assert [(c.type, c.data.tolist()) for c in back.cells] == [
        (c.type, c.data.tolist()) for c in mesh.cells
    ]
    np.testing.assert_array_equal(back.point_data["vec"], mesh.point_data["vec"])
    np.testing.assert_array_equal(back.cell_data["ci"][1], [8])
    single = mio.Mesh(
        mesh.points,
        [("triangle", np.array([[0, 1, 2], [0, 2, 3]]))],
        point_data={"sc": np.arange(5.0)},
    )
    path = tmp_path / "single.bp"
    vtx.write(path, single, schema="fides")
    with adios2.FileReader(str(path)) as f:
        assert f.read_attribute_string("Fides_Data_Model") == "unstructured_single"
        assert f.read_attribute_string("Fides_Cell_Type") == "triangle"
    assert vtx.read(path).cells[0].data.tolist() == [[0, 1, 2], [0, 2, 3]]


def test_series_and_time(tmp_path):
    path = tmp_path / "series.bp"
    with vtx.SeriesWriter(path, schema="fides") as writer:
        for t in (0.5, 1.5, 2.5):
            writer.write(t, _mesh())
    assert vtx.time_values(path) == [0.5, 1.5, 2.5]
    mesh = vtx.read(path, time_step=2)
    assert float(mesh.field_data["meshio:time"][0]) == 2.5
    with pytest.raises(mio.ReadError):
        vtx.read(path, time_step=3)


def test_bad_schema(tmp_path):
    with pytest.raises(ValueError):
        vtx.write(tmp_path / "x.bp", _mesh(), schema="nope")
    with pytest.raises(ValueError):
        vtx.read(FIXTURES / "uniform.bp", schema="nope")


@pytest.mark.skipif(not PVPYTHON, reason="MESHIOPLUSPLUS_PVPYTHON is not set")
def test_paraview_reads_what_meshio_writes(tmp_path):
    tool = Path(__file__).parents[2] / "tools" / "gen_fides_reference.py"
    mesh = _mesh()
    path = tmp_path / "out.bp"
    vtx.write(path, mesh, schema="fides")
    subprocess.run(
        [PVPYTHON, str(tool), "read", str(path), str(tmp_path / "ref.npz")],
        check=True,
        timeout=600,
    )
    _same_as_reference(mesh, np.load(tmp_path / "ref.npz"))
    assert sys.version_info >= (3, 8)
