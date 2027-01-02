import numpy as np
import pytest

import meshioplusplus

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.line_mesh,
        helpers.tri_mesh,
        helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        helpers.tri_quad_mesh,
        helpers.tet_mesh,
        helpers.tet10_mesh,
        helpers.hex_mesh,
        helpers.hex20_mesh,
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.permas.write, meshioplusplus.permas.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.post")
    helpers.generic_io(tmp_path / "test.post.gz")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.post")
    helpers.generic_io(tmp_path / "test.0.post.gz")


@pytest.mark.parametrize("name", ["core", "python"])
def test_unknown_node(name, tmp_path, monkeypatch):
    from meshioplusplus.permas import _permas

    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    read = meshioplusplus.permas.read if name == "core" else _permas.read
    path = tmp_path / "a.post"
    path.write_text(
        "$COOR\n1 0 0 0\n! a note\n2 1 0 0\n$ELEMENT TYPE=PLOTL2\n1 1 2\n2 1 7\n"
    )
    with pytest.raises(meshioplusplus.ReadError, match="unknown node 7"):
        read(path)


@pytest.mark.parametrize(
    "cell_type, nodes",
    [
        ("triangle6", 6),
        ("quad9", 9),
        ("tetra10", 10),
        ("wedge15", 15),
        ("hexahedron20", 20),
    ],
)
def test_second_order_connectivity_survives(cell_type, nodes, tmp_path, monkeypatch):
    from meshioplusplus.permas import _permas

    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    points = np.random.default_rng(0).random((2 * nodes, 3))
    cells = np.arange(2 * nodes).reshape(2, nodes)
    mesh = meshioplusplus.Mesh(points, [(cell_type, cells)])
    written = []
    for name, engine in (("core", meshioplusplus.permas), ("python", _permas)):
        path = tmp_path / f"{name}.post"
        engine.write(path, mesh)
        written.append(path.read_text().partition("$ELEMENT")[2])
        for reader in (meshioplusplus.permas.read, _permas.read):
            assert np.array_equal(reader(path).cells[0].data, cells)
    assert written[0] == written[1]


def test_blanks_around_the_type(tmp_path):
    from meshioplusplus.permas import _permas

    path = tmp_path / "a.post"
    path.write_text(
        "$COOR\n1 0 0 0\n2  1 0  0\n$ELEMENT TYPE = PLOTL2 ESET = A\n1 1  2\n"
        "$NSET NAME = B\n1 2\n"
    )
    for read in (meshioplusplus.permas.read, _permas.read):
        mesh = read(path)
        assert mesh.cells[0].type == "line"
        assert mesh.cells[0].data.tolist() == [[0, 1]]
