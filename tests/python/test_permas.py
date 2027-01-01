import pytest

import meshioplusplus

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.line_mesh,
        helpers.tri_mesh,
        # helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        helpers.tri_quad_mesh,
        helpers.tet_mesh,
        # helpers.tet10_mesh,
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
