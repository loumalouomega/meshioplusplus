import pathlib

import pytest

import meshioplusplus

from . import helpers

test_set = [
    # helpers.empty_mesh,
    helpers.tet_mesh
]


@pytest.mark.parametrize("mesh", test_set)
def test(mesh, tmp_path):
    helpers.write_read(
        tmp_path,
        meshioplusplus.tetgen.write,
        meshioplusplus.tetgen.read,
        mesh,
        1.0e-15,
        extension=".node",
    )


@pytest.mark.parametrize(
    "filename, point_ref_sum, cell_ref_sum", [("mesh.ele", 12, 373)]
)
def test_point_cell_refs(filename, point_ref_sum, cell_ref_sum):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "tetgen" / filename

    mesh = meshioplusplus.read(filename)
    assert mesh.point_data["tetgen:ref"].sum() == point_ref_sum
    assert mesh.cell_data["tetgen:ref"][0].sum() == cell_ref_sum


@pytest.mark.parametrize("empty", ["node", "ele"])
def test_python_reader_refuses_an_empty_file_instead_of_looping(tmp_path, empty):
    # The header scan used to loop for ever at EOF (readline() returns "").
    from meshioplusplus.tetgen._tetgen import read as py_read

    (tmp_path / "m.node").write_text("" if empty == "node" else "1 3 0 0\n0 0 0 0\n")
    (tmp_path / "m.ele").write_text("" if empty == "ele" else "1 4 0\n0 0 0 0 0\n")
    with pytest.raises(meshioplusplus.ReadError, match="no header line"):
        py_read(tmp_path / "m.node")


@pytest.mark.parametrize("engine", ["core", "python"])
def test_smesh_surface_round_trips(engine, tmp_path):
    """Roadmap 7.7.2: the ``.smesh`` surface TetGen meshes, in both engines,
    each reading what the other wrote."""
    import numpy as np

    from meshioplusplus.tetgen import _tetgen

    points = (
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], dtype=float)
        + np.pi * 1e-3
    )
    mesh = meshioplusplus.Mesh(
        points,
        [
            ("triangle", [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]]),
            ("quad", [[1, 2, 4, 3]]),
        ],
        cell_data={"tetgen:ref": [np.array([1, 2, 3, 4]), np.array([5])]},
    )
    path = tmp_path / "surface.smesh"
    if engine == "core":
        meshioplusplus.write(path, mesh)
        back = _tetgen.read(path)
    else:
        _tetgen.write(path, mesh)
        back = meshioplusplus.read(path)
    assert np.array_equal(back.points, points)
    assert [c.type for c in back.cells] == ["triangle", "quad"]
    assert np.array_equal(back.cells[1].data, [[1, 2, 4, 3]])
    assert np.array_equal(back.cell_data["tetgen:ref"][0], [1, 2, 3, 4])
    assert np.array_equal(back.cell_data["tetgen:ref"][1], [5])


def test_smesh_refuses_volume_cells_and_bad_facets(tmp_path):
    import numpy as np

    from meshioplusplus.tetgen import _tetgen

    tet = meshioplusplus.Mesh(np.eye(4, 3), [("tetra", [[0, 1, 2, 3]])])
    for write in (meshioplusplus.write, _tetgen.write):
        with pytest.raises(meshioplusplus.WriteError, match="tetra"):
            write(tmp_path / "bad.smesh", tet)
    bad = tmp_path / "range.smesh"
    bad.write_text("3 3 0 0\n0 0 0 0\n1 1 0 0\n2 0 1 0\n1 0\n3 0 1 9\n0\n0\n")
    for read in (meshioplusplus.read, _tetgen.read):
        with pytest.raises(meshioplusplus.ReadError):
            read(bad)


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize("format_name", ["tetgen", "triangle"])
def test_data_of_every_shape_survives(engine, format_name, tmp_path):
    """A vector is one column per component, a fraction stays one, and several
    blocks are one table numbered through. All three went wrong in the core:
    component 1 of node 0 was written for node 1, 0.75 became 0, and a second
    block had a header and numbers of its own, which no reader takes."""
    import importlib

    import numpy as np

    public = importlib.import_module(f"meshioplusplus.{format_name}")
    twin = importlib.import_module(f"meshioplusplus.{format_name}._{format_name}")
    write = twin.write if engine == "python" else public.write
    dim, kind = (3, "tetra") if format_name == "tetgen" else (2, "triangle")
    rng = np.random.default_rng(4)
    points = rng.random((6, dim))
    first, second = np.arange(dim + 1)[None], np.arange(6 - dim - 1, 6)[None]
    vector, scalar = rng.random((6, 3)), np.arange(6.0)
    mesh = meshioplusplus.Mesh(
        points,
        [(kind, first), (kind, second)],
        point_data={"a": vector, "b": scalar},
        cell_data={
            "fraction": [np.array([0.75]), np.array([-1.5])],
            "pair": [np.array([[1.0, 2.0]]), np.array([[3.0, 4.5]])],
            "x:ref": [np.array([7]), np.array([8])],
        },
    )
    write(tmp_path / "m.node", mesh)
    for read in (public.read, twin.read):
        back = read(tmp_path / "m.node")
        (block,) = back.cells
        assert np.array_equal(block.data, np.concatenate([first, second]))
        assert np.array_equal(back.points, points)
        columns = [back.point_data[f"{format_name}:attr{k}"] for k in (1, 2, 3)]
        assert np.array_equal(np.stack(columns, axis=1), vector)
        assert np.array_equal(back.point_data[f"{format_name}:ref"], scalar)
        names = [f"{format_name}:ref{k}" for k in ("", 2, 3, 4)]
        got = [back.cell_data[name][0].tolist() for name in names]
        assert got == [[7, 8], [0.75, -1.5], [1, 3], [2, 4.5]]
    other = tmp_path / "other"
    other.mkdir()
    (public.write if engine == "python" else twin.write)(other / "m.node", mesh)
    for name in ("m.node", "m.ele"):
        assert (other / name).read_bytes() == (tmp_path / name).read_bytes()
