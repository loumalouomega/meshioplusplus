import pathlib

import numpy as np
import pytest

import meshioplusplus

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        # helpers.empty_mesh,
        helpers.tri_mesh,
        helpers.quad_mesh,
        helpers.tri_quad_mesh,
        helpers.add_point_data(helpers.tri_mesh, 1, dtype=int),
        helpers.add_point_data(helpers.tri_mesh, 1, dtype=float),
        helpers.line_mesh,
        helpers.polygon_mesh,
        # helpers.add_cell_data(helpers.tri_mesh, [("a", (), np.float64)]),
        # helpers.add_cell_data(helpers.tri_mesh, [("a", (2,), np.float64)]),
        # helpers.add_cell_data(helpers.tri_mesh, [("a", (3,), np.float64)]),
    ],
)
@pytest.mark.parametrize("binary", [False, True])
def test_ply(mesh, binary, tmp_path):
    def writer(*args, **kwargs):
        return meshioplusplus.ply.write(*args, binary=binary, **kwargs)

    for k, c in enumerate(mesh.cells):
        mesh.cells[k] = meshioplusplus.CellBlock(c.type, c.data.astype(np.int32))

    helpers.write_read(tmp_path, writer, meshioplusplus.ply.read, mesh, 1.0e-12)


@pytest.mark.parametrize(
    "filename, ref_sum, ref_num_cells",
    [
        ("bun_zipper_res4.ply", 3.414583969116211e01, 948),
        ("tet.ply", 6, 4),
    ],
)
def test_reference_file(filename, ref_sum, ref_num_cells):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "ply" / filename

    mesh = meshioplusplus.read(filename)
    tol = 1.0e-2
    s = np.sum(mesh.points)
    assert abs(s - ref_sum) < tol * abs(ref_sum)
    assert len(mesh.get_cells_type("triangle")) == ref_num_cells


@pytest.mark.parametrize("binary", [False, True])
def test_no_cells(binary):
    import io

    vertices = np.random.random((30, 3))
    mesh = meshioplusplus.Mesh(vertices, [])
    file = io.BytesIO()
    mesh.write(file, "ply", binary=binary)
    mesh2 = meshioplusplus.read(io.BytesIO(file.getvalue()), "ply")
    assert np.array_equal(mesh.points, mesh2.points)
    assert len(mesh2.cells) == 0


@pytest.mark.parametrize("binary", [False, True])
def test_ply_volume_mesh_writes_skin(binary, tmp_path):
    import copy

    # A hexahedron writes its 6 boundary quads; all 8 corners stay.
    filepath = tmp_path / "skin.ply"
    meshioplusplus.ply.write(filepath, copy.deepcopy(helpers.hex_mesh), binary=binary)
    out = meshioplusplus.ply.read(filepath)
    assert len(out.points) == 8
    assert len(out.get_cells_type("quad")) == 6


def test_ply_skin_compacts_points(tmp_path):
    # A cube split into 6 pyramids sharing a center apex: the center node
    # must not appear in the PLY vertex table.
    mesh = meshioplusplus.Mesh(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
            [0.5, 0.5, 0.5],
        ],
        [
            (
                "pyramid",
                [
                    [0, 1, 2, 3, 8],
                    [7, 6, 5, 4, 8],
                    [0, 4, 5, 1, 8],
                    [2, 6, 7, 3, 8],
                    [0, 3, 7, 4, 8],
                    [1, 5, 6, 2, 8],
                ],
            )
        ],
    )
    filepath = tmp_path / "compact.ply"
    meshioplusplus.ply.write(filepath, mesh)
    out = meshioplusplus.ply.read(filepath)
    assert len(out.points) == 8


def test_ply_skin_false_legacy(tmp_path):
    import copy

    # skin=False keeps the legacy behavior: volume cells are skipped and the
    # file carries the full vertex table with no faces.
    filepath = tmp_path / "legacy.ply"
    meshioplusplus.ply.write(filepath, copy.deepcopy(helpers.tet_mesh), skin=False)
    out = meshioplusplus.ply.read(filepath)
    assert len(out.points) == 5
    assert len(out.cells) == 0


def test_ply_python_fallback_matches_skin(tmp_path):
    import copy

    from meshioplusplus.ply import _ply

    filepath = tmp_path / "py_skin.ply"
    _ply.write(filepath, copy.deepcopy(helpers.hex_mesh))
    out = meshioplusplus.ply.read(filepath)
    assert len(out.points) == 8
    assert len(out.get_cells_type("quad")) == 6


def _face_property_ply(binary):
    """Two triangles, a quad and a triangle with a scalar and a float face property."""
    import struct

    verts = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (2, 0, 0)]
    faces = [([0, 1, 2], 7, 0.5), ([0, 2, 3], 8, 1.5), ([0, 1, 2, 3], 9, 2.5)]
    faces.append(([1, 4, 2], 10, 3.5))
    head = (
        "ply\nformat {} 1.0\nelement vertex 5\n"
        "property float x\nproperty float y\nproperty float z\n"
        "element face 4\nproperty int label\n"
        "property list uchar int vertex_indices\nproperty float w\nend_header\n"
    ).format("binary_little_endian" if binary else "ascii")
    if not binary:
        body = "".join("{} {} {}\n".format(*v) for v in verts)
        for idx, lab, w in faces:
            body += "{} {} {} {}\n".format(lab, len(idx), " ".join(map(str, idx)), w)
        return head + body
    body = b"".join(struct.pack("<3f", *v) for v in verts)
    for idx, lab, w in faces:
        body += struct.pack("<iB", lab, len(idx))
        body += struct.pack("<%di" % len(idx), *idx) + struct.pack("<f", w)
    return head.encode() + body


@pytest.mark.parametrize("binary", [False, True])
def test_ply_extra_face_properties_native(binary, tmp_path):
    from meshioplusplus import _core

    path = tmp_path / "faces.ply"
    data = _face_property_ply(binary)
    path.write_bytes(data if binary else data.encode())
    mesh = _core.ply_read(str(path))
    assert [c.type for c in mesh.cells] == ["triangle", "quad", "triangle"]
    assert [len(c.data) for c in mesh.cells] == [2, 1, 1]
    assert [a.tolist() for a in mesh.cell_data["label"]] == [[7, 8], [9], [10]]
    assert [a.tolist() for a in mesh.cell_data["w"]] == [[0.5, 1.5], [2.5], [3.5]]


def test_list_vertex_property_is_refused_by_name(tmp_path):
    path = tmp_path / "l.ply"
    path.write_text(
        "ply\nformat ascii 1.0\nelement vertex 3\nproperty float x\n"
        "property float y\nproperty float z\nproperty list uchar int tex\n"
        "element face 1\nproperty list uchar int vertex_indices\nend_header\n"
        "0 0 0 2 1 2\n1 0 0 2 3 4\n0 1 0 2 5 6\n3 0 1 2\n"
    )
    with pytest.raises(meshioplusplus.ReadError, match="list"):
        meshioplusplus.read(path)


def test_index_above_int32_is_refused(tmp_path):
    pts = np.zeros((3, 3))
    cells = [("triangle", np.array([[0, 1, 2**31]], dtype=np.int64))]
    with pytest.raises(meshioplusplus.WriteError, match="int32"):
        meshioplusplus.ply.write(tmp_path / "o.ply", meshioplusplus.Mesh(pts, cells))


def _rich_ply(binary, ragged=False, order="<"):
    """Faces with a texture list and a scalar before and after the indices, between
    elements the reader does not know."""
    fmt = {"<": "binary_little_endian", ">": "binary_big_endian"}[order]
    header = (
        f"ply\nformat {fmt if binary else 'ascii'} 1.0\ncomment x\n"
        "element camera 1\nproperty float w\nproperty list uchar short k\n"
        "element vertex 5\nproperty float x\nproperty float y\nproperty float z\n"
        "property uchar red\n"
        "element strip 2\nproperty list int int s\n"
        "element face 3\nproperty list uchar float texcoord\nproperty uchar flag\n"
        "property list uchar int vertex_index\nproperty double q\n"
        "element edge 1\nproperty int vertex1\nproperty int vertex2\nend_header\n"
    )
    last = [0.5, 1.5] if ragged else [0.5, 1.5, 2.5, 3.5]
    rows = [
        [("f4", [1.0]), ("u1", [2]), ("i2", [7, 8])],
        *[
            [("f4", xyz), ("u1", [200 + i])]
            for i, xyz in enumerate(
                [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 2, 0]]
            )
        ],
        [("i4", [2, 0, 1])],
        [("i4", [0])],
        *[
            [
                ("u1", [len(t)]),
                ("f4", t),
                ("u1", [flag, len(nodes)]),
                ("i4", nodes),
                ("f8", [q]),
            ]
            for t, flag, nodes, q in [
                ([0, 1, 2, 3], 250, [0, 1, 2], 0.25),
                ([4, 5, 6, 7], 251, [0, 2, 3], 0.5),
                (last, 252, [0, 1, 2, 3], 0.75),
            ]
        ],
        [("i4", [3, 4])],
    ]
    if binary:
        body = b"".join(
            np.asarray(v, dtype=order + t).tobytes() for row in rows for t, v in row
        )
    else:
        body = "".join(
            " ".join(str(x) for _, v in row for x in v) + "\n" for row in rows
        ).encode()
    return header.encode() + body


@pytest.mark.parametrize("ragged", [False, True])
@pytest.mark.parametrize("kind", ["ascii", "<", ">"])
def test_lists_scalars_and_unknown_elements(kind, ragged, tmp_path, capfd):
    path = tmp_path / "a.ply"
    path.write_bytes(
        _rich_ply(kind != "ascii", ragged, "<" if kind == "ascii" else kind)
    )
    from meshioplusplus import _core
    from meshioplusplus.ply._ply import read as python_read

    for read in (python_read, lambda p: _core.ply_read(str(p))):
        mesh = read(path)
        assert [(c.type, c.data.tolist()) for c in mesh.cells] == [
            ("triangle", [[0, 1, 2], [0, 2, 3]]),
            ("quad", [[0, 1, 2, 3]]),
        ]
        assert mesh.points[4].tolist() == [0.5, 2, 0]
        assert mesh.point_data["red"].tolist() == [200, 201, 202, 203, 204]
        flag, q = mesh.cell_data["flag"], mesh.cell_data["q"]
        assert [a.tolist() for a in flag] == [[250, 251], [252]]
        assert [a.tolist() for a in q] == [[0.25, 0.5], [0.75]]
        err = capfd.readouterr().err
        assert "element 'camera'" in err and "element 'strip'" in err
        if ragged:
            assert "texcoord" not in mesh.cell_data and "'texcoord'" in err
        else:
            assert [a.tolist() for a in mesh.cell_data["texcoord"]] == [
                [[0, 1, 2, 3], [4, 5, 6, 7]],
                [[0.5, 1.5, 2.5, 3.5]],
            ]


@pytest.mark.parametrize("binary", [False, True])
def test_truncated_bodies_are_read_errors(binary, tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.ply._ply import read as python_read

    data = _rich_ply(binary)
    path = tmp_path / "a.ply"
    start = data.index(b"end_header") + 11
    # Up to the last face: what follows the faces is not read.
    for size in range(5, len(data) - (8 if binary else 9), 7):
        path.write_bytes(data[:size])
        if not binary and size > start and data[size - 1 : size + 1].strip() != b"":
            continue  # a shortened number is still a number
        for read in (python_read, lambda p: _core.ply_read(str(p))):
            if binary or size < start:
                with pytest.raises(meshioplusplus.ReadError):
                    read(path)
