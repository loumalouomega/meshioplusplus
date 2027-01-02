import copy
import pathlib
import struct
from functools import partial

import numpy as np
import pytest

import meshioplusplus

from . import helpers


@pytest.fixture
def periodic_native_only(monkeypatch):
    from meshioplusplus import _fallback

    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    monkeypatch.setattr(_fallback, "_strict", True)


def gmsh_periodic():
    mesh = copy.deepcopy(helpers.quad_mesh)
    trns = [0] * 16  # just for io testing
    mesh.gmsh_periodic = [
        [0, (3, 1), None, [[2, 0]]],
        [0, (4, 6), None, [[3, 5]]],
        [1, (2, 1), trns, [[5, 0], [4, 1], [4, 2]]],
    ]
    return mesh


def periodic_fixture(version="4.1", binary=False, width=8):
    """Independent sparse-node file, including ordered duplicate periodic pairs."""
    if version == "4.0":
        data = gmsh40_fixture(binary, width)
    else:
        data = f"$MeshFormat\n{version} {int(binary)} {width}\n".encode()
        if binary:
            data += struct.pack("=i", 1) + b"\n"
        data += b"$EndMeshFormat\n$Nodes\n"
        tags = [30, 10, 40, 20]
        points = [[1, 0, 0], [0, 0, 0], [1, 1, 0], [0, 1, 0]]
        size = "I" if width == 4 else "Q"
        if version == "2.2":
            data += b"4\n"
            for tag, xyz in zip(tags, points):
                data += (
                    struct.pack("=i3d", tag, *xyz)
                    if binary
                    else (" ".join(map(str, [tag, *xyz])) + "\n").encode()
                )
        elif binary:
            data += struct.pack("=" + size * 4, 1, 4, 10, 40)
            data += struct.pack("=3i" + size, 2, 22, 0, 4)
            data += struct.pack("=" + size * 4, *tags)
            data += struct.pack("=12d", *np.ravel(points))
        else:
            data += b"1 4 10 40\n2 22 0 4\n30 10 40 20\n1 0 0\n0 0 0\n1 1 0\n0 1 0\n"
        data += b"\n$EndNodes\n$Elements\n"
        if version == "2.2":
            data += b"1\n"
            data += (
                struct.pack("=10i", 3, 1, 2, 1, 7, 22, 10, 30, 40, 20)
                if binary
                else b"1 3 2 7 22 10 30 40 20\n"
            )
        elif binary:
            data += struct.pack("=" + size * 4, 1, 1, 1, 1)
            data += struct.pack("=3i" + size, 2, 22, 3, 1)
            data += struct.pack("=" + size * 5, 1, 10, 30, 40, 20)
        else:
            data += b"1 1 1 1\n2 22 3 1\n1 10 30 40 20\n"
        data += b"\n$EndElements\n"
    affine = np.eye(4).ravel()
    affine[3] = 1
    pairs = [30, 10, 40, 20, 30, 10]
    data += b"$Periodic\n"
    if not binary or version == "2.2":
        data += b"2\n1 11 33\n"
        if version == "4.1":
            data += b"0\n"
        data += b"0\n1 12 33\n"
        data += b"16\n" if version == "4.1" else b"Affine "
        data += (" ".join(map(str, affine)) + "\n3\n30 10\n40 20\n30 10\n").encode()
    else:
        size = "I" if width == 4 else "Q"
        data += struct.pack("=" + (size if version == "4.1" else "i"), 2)
        data += struct.pack("=3i", 1, 11, 33)
        if version == "4.1":
            data += struct.pack("=" + size, 0)
        data += struct.pack("=" + size, 0)
        data += struct.pack("=3i", 1, 12, 33)
        data += struct.pack(
            "=" + size, 16 if version == "4.1" else 2 ** (width * 8) - 1
        )
        data += struct.pack("=16d", *affine)
        data += struct.pack("=" + size, 3)
        data += struct.pack("=" + (size if version == "4.1" else "i") * 6, *pairs)
    return data + b"\n$EndPeriodic\n"


def assert_periodic(mesh):
    assert len(mesh.gmsh_periodic) == 2
    first, link = mesh.gmsh_periodic
    assert first[0] == 1 and first[1] == (11, 33)
    assert first[2] is None or len(first[2]) == 0
    assert first[3].shape == (0, 2)
    assert link[0] == 1 and link[1] == (12, 33)
    affine = np.eye(4).ravel()
    affine[3] = 1
    np.testing.assert_array_equal(link[2], affine)
    np.testing.assert_array_equal(link[3], [[0, 1], [2, 3], [0, 1]])


@pytest.mark.parametrize("version", ["2.2", "4.0", "4.1"])
def test_native_periodic_selective_and_metadata(version, tmp_path):
    from meshioplusplus import _core

    path = tmp_path / "periodic.msh"
    path.write_bytes(periodic_fixture(version))
    mesh = _core.gmsh_read(str(path), points_only=True, arrays=[])
    assert mesh.point_data == {} and mesh.cell_data == {}
    assert mesh.cells  # points_only suppresses data, not connectivity.
    assert_periodic(mesh)
    metadata = meshioplusplus.read_metadata(path, file_format="gmsh")
    assert metadata["num_points"] == 4
    assert metadata["fell_back_to_full_read"]


@pytest.mark.parametrize("version", ["2.2", "4.0", "4.1"])
def test_native_periodic_time_step(version, tmp_path, periodic_native_only):
    from meshioplusplus.gmsh.main import write as reference_write

    path = tmp_path / "transient.msh"
    mesh = gmsh_periodic()
    reference_write(path, mesh, fmt_version=version, binary=False)
    with path.open("a") as f:
        for step in [0, 1]:
            f.write(
                f'$NodeData\n1\n"signal"\n1\n{step}\n3\n{step}\n1\n{len(mesh.points)}\n'
            )
            for i in range(len(mesh.points)):
                f.write(f"{i + 1} {step + 10}\n")
            f.write("$EndNodeData\n")
    back = meshioplusplus.read(path, file_format="gmsh", time_step=-1)
    assert back.point_data["signal"][0] == 11
    for a, b in zip(mesh.gmsh_periodic, back.gmsh_periodic):
        np.testing.assert_array_equal(a[3], b[3])


@pytest.mark.parametrize("version", ["2.2", "4.0", "4.1"])
@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("width", [4, 8])
def test_native_periodic_sparse_layouts(
    version, binary, width, tmp_path, periodic_native_only
):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as reference_read

    path = tmp_path / "periodic.msh"
    path.write_bytes(periodic_fixture(version, binary, width))
    assert_periodic(_core.gmsh_read(str(path)))
    assert_periodic(meshioplusplus.read(path, file_format="gmsh"))
    # The 4.0 reference uses host long; only its host-width binary is supported.
    if version != "4.0" or not binary or width == np.dtype("L").itemsize:
        assert_periodic(reference_read(path))


@pytest.mark.parametrize("version", ["2.2", "4.1"])
@pytest.mark.parametrize("binary", [False, True])
def test_native_periodic_cross_writers(version, binary, tmp_path, periodic_native_only):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as reference_read
    from meshioplusplus.gmsh.main import write as reference_write

    path = tmp_path / "source.msh"
    path.write_bytes(periodic_fixture(version))
    mesh = _core.gmsh_read(str(path))
    mesh.cell_data["gmsh:physical"] = [
        np.full(len(c.data), 7, dtype=np.int32) for c in mesh.cells
    ]
    for writer in [reference_write, meshioplusplus.gmsh.write]:
        output = tmp_path / "output.msh"
        writer(output, mesh, fmt_version=version, binary=binary)
        assert_periodic(_core.gmsh_read(str(output)))
        assert_periodic(reference_read(output))
    # Metadata owns its buffers independently of the source mesh lifetime.
    link = mesh.gmsh_periodic[1]
    del mesh
    np.testing.assert_array_equal(link[3][-1], [0, 1])


@pytest.mark.parametrize("binary", [False, True])
def test_native_periodic41_grouped_node_order(binary, tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as reference_read

    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        [("line", [[0, 2]]), ("line", [[1, 3]])],
        point_data={"gmsh:dim_tags": np.array([[1, 1], [1, 2], [1, 1], [1, 2]])},
        cell_data={
            "gmsh:geometrical": [np.array([1]), np.array([2])],
            "gmsh:physical": [np.array([7]), np.array([8])],
        },
        gmsh_periodic=[[1, (2, 1), np.eye(4).ravel(), np.array([[1, 0], [3, 2]])]],
    )
    path = tmp_path / "grouped.msh"
    _core.gmsh41_write(str(path), mesh, binary, None)
    for reader in [_core.gmsh_read, reference_read]:
        back = reader(str(path))
        # Writer groups nodes by entity. Rows change, but paired coordinates do not.
        pairs = back.gmsh_periodic[0][3]
        np.testing.assert_array_equal(
            back.points[pairs], mesh.points[mesh.gmsh_periodic[0][3]]
        )
    np.testing.assert_array_equal(mesh.gmsh_periodic[0][3], [[1, 0], [3, 2]])


@pytest.mark.parametrize("version", ["2.2", "4.0", "4.1"])
@pytest.mark.parametrize("binary", [False, True])
def test_reference_periodic_writer_native_read(version, binary, tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import write as reference_write

    mesh = gmsh_periodic()
    path = tmp_path / "reference.msh"
    reference_write(path, mesh, fmt_version=version, binary=binary)
    back = _core.gmsh_read(str(path))
    for a, b in zip(mesh.gmsh_periodic, back.gmsh_periodic):
        np.testing.assert_array_equal(a[3], b[3])


@pytest.mark.parametrize("pairs", [[[99, 0]], [[-1, 0]], [[0.5, 1]], [0, 1]])
@pytest.mark.parametrize("version", ["2.2", "4.1"])
def test_native_periodic_writer_rejects_bad_indices(pairs, version, tmp_path):
    from meshioplusplus import _core

    mesh = gmsh_periodic()
    mesh.gmsh_periodic[0][3] = pairs
    path = str(tmp_path / "invalid.msh")
    with pytest.raises((ValueError, meshioplusplus.WriteError)):
        if version == "2.2":
            _core.gmsh22_write(path, mesh, False)
        else:
            _core.gmsh41_write(path, mesh, False, None)


@pytest.mark.parametrize("version", ["2.2", "4.0", "4.1"])
def test_periodic_missing_terminator_and_duplicates(version, tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as reference_read

    data = periodic_fixture(version)
    section = data[data.index(b"$Periodic") :]
    path = tmp_path / "invalid.msh"
    for invalid in [data.replace(b"$EndPeriodic", b"$Other"), data + section]:
        path.write_bytes(invalid)
        for reader in [_core.gmsh_read, reference_read]:
            with pytest.raises(meshioplusplus.ReadError):
                reader(str(path))


@pytest.mark.parametrize("version", ["2.2", "4.0", "4.1"])
def test_public_periodic_writer_never_falls_back_to_invalid_metadata(version, tmp_path):
    mesh = gmsh_periodic()
    mesh.gmsh_periodic[0][3] = [[99, 0]]
    path = tmp_path / "unchanged.msh"
    path.write_text("unchanged")
    with pytest.raises(meshioplusplus.WriteError):
        meshioplusplus.gmsh.write(path, mesh, fmt_version=version)
    assert path.read_text() == "unchanged"


@pytest.mark.parametrize(
    "mesh",
    [
        # helpers.empty_mesh,
        helpers.line_mesh,
        helpers.tri_mesh,
        helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        # helpers.tri_quad_mesh,
        helpers.tet_mesh,
        helpers.tet10_mesh,
        helpers.hex_mesh,
        helpers.hex20_mesh,
        helpers.pyramid13_mesh,
        helpers.wedge15_mesh,
        helpers.pyramid14_mesh,
        helpers.wedge18_mesh,
        helpers.add_point_data(helpers.tri_mesh, 1),
        helpers.add_point_data(helpers.tri_mesh, 3),
        helpers.add_point_data(helpers.tri_mesh, 9),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (3,), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (9,), np.float64)]),
        helpers.add_field_data(helpers.tri_mesh, [1, 2], int),
        helpers.add_field_data(helpers.tet_mesh, [1, 3], int),
        helpers.add_field_data(helpers.hex_mesh, [1, 3], int),
        gmsh_periodic(),
    ],
)
@pytest.mark.parametrize("binary", [False, True])
def test_gmsh22(mesh, binary, tmp_path):
    writer = partial(meshioplusplus.gmsh.write, fmt_version="2.2", binary=binary)
    helpers.write_read(tmp_path, writer, meshioplusplus.gmsh.read, mesh, 1.0e-15)


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.tri_mesh,
        helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        # helpers.tri_quad_mesh,
        helpers.tet_mesh,
        helpers.tet10_mesh,
        helpers.hex_mesh,
        helpers.hex20_mesh,
        helpers.add_point_data(helpers.tri_mesh, 1),
        helpers.add_point_data(helpers.tri_mesh, 3),
        helpers.add_point_data(helpers.tri_mesh, 9),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (3,), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (9,), np.float64)]),
        helpers.add_field_data(helpers.tri_mesh, [1, 2], int),
        helpers.add_field_data(helpers.tet_mesh, [1, 3], int),
        helpers.add_field_data(helpers.hex_mesh, [1, 3], int),
    ],
)
@pytest.mark.parametrize("binary", [False, True])
def test_gmsh40(mesh, binary, tmp_path):
    writer = partial(meshioplusplus.gmsh.write, fmt_version="4.0", binary=binary)

    helpers.write_read(tmp_path, writer, meshioplusplus.gmsh.read, mesh, 1.0e-15)


def gmsh40_fixture(binary=False, count_bytes=8):
    """Independent 4.0 records with sparse tags and three entity blocks."""
    header = f"$MeshFormat\n4.0 {int(binary)} 8\n".encode()
    if binary:
        header += struct.pack("=i", 1) + b"\n"
    header += (
        b'$EndMeshFormat\n$PhysicalNames\n2\n1 8 "edge"\n'
        b'2 7 "plate"\n$EndPhysicalNames\n'
    )
    body = bytearray()

    def put(values, dtype):
        if binary:
            code = {
                "int": "i",
                "count": "I" if count_bytes == 4 else "Q",
                "double": "d",
            }[dtype]
            body.extend(struct.pack("=" + code * len(values), *values))
        else:
            body.extend((" ".join(map(str, values)) + "\n").encode())

    body.extend(b"$Entities\n")
    put([1, 2, 1, 0], "count")
    for tag in [5, 11, 33, 22]:
        put([tag], "int")
        put([0.0] * 6, "double")  # even point entities have six bbox doubles
        put([0 if tag == 5 else 1], "count")
        if tag != 5:
            put([7 if tag == 22 else 8], "int")
            put([0 if tag == 33 else 2], "count")
            if tag != 33:
                put([5, -6] if tag == 11 else [11, -33], "int")
    body.extend(b"\n$EndEntities\n$Nodes\n")
    put([2, 4], "count")
    nodes = [(30, [1, 0, 0]), (10, [0, 0, 0]), (40, [1, 1, 0]), (20, [0, 1, 0])]
    for block, (tag, dim) in enumerate([(11, 1), (22, 2)]):
        if binary:
            put([tag, dim, 0], "int")
            put([2], "count")
        else:
            put([tag, dim, 0, 2], "int")
        for node, xyz in nodes[block * 2 : block * 2 + 2]:
            if binary:
                put([node], "int")
                put(xyz, "double")
            else:
                put([node, *xyz], "int")
    body.extend(b"\n$EndNodes\n$Elements\n")
    put([3, 4], "count")
    for tag, dim, kind, rows in [
        (11, 1, 1, [[90, 10, 30]]),
        (22, 2, 2, [[80, 10, 30, 40], [60, 10, 40, 20]]),
        (33, 1, 1, [[50, 20, 10]]),
    ]:
        put([tag, dim, kind], "int")
        put([len(rows)], "count")
        for row in rows:
            put(row, "int")
    body.extend(b"\n$EndElements\n")
    return header + body


@pytest.mark.parametrize("binary,count_bytes", [(False, 8), (True, 8), (True, 4)])
def test_gmsh40_native_entities_and_flat_count_widths(
    binary, count_bytes, tmp_path, monkeypatch
):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as py_read

    path = tmp_path / "entities40.msh"
    path.write_bytes(gmsh40_fixture(binary, count_bytes))
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    mesh = meshioplusplus.gmsh.read(path)
    assert [c.type for c in mesh.cells] == ["line", "triangle", "line"]
    np.testing.assert_array_equal(mesh.cells[0].data, [[1, 0]])
    np.testing.assert_array_equal(mesh.cells[1].data, [[1, 0, 2], [1, 2, 3]])
    np.testing.assert_array_equal(mesh.cells[2].data, [[3, 1]])
    assert "gmsh:dim_tags" not in mesh.point_data
    assert "gmsh:bounding_entities" not in mesh.cell_sets
    assert sorted((r.name, r.dim, r.tag, list(r.entries)) for r in mesh.regions) == [
        ("edge", 1, 8, [0, 3]),
        ("plate", 2, 7, [1, 2]),
    ]
    # The reference's unsigned-long width is host-dependent. The core also
    # accepts files from 32-bit producers, including when running in WASM.
    if not binary or count_bytes == np.dtype("L").itemsize:
        # The legacy 4.0 reference keeps physical tags as data but does not
        # derive cell sets/regions. The native region mapping is checked above.
        _assert_same_mesh(mesh, py_read(path), compare_sets=False)
    _assert_same_mesh(mesh, _core.gmsh_read(str(path)))
    meta = meshioplusplus.read_metadata(path, "gmsh")
    assert meta["num_points"] == 4
    assert meta["fell_back_to_full_read"] is True
    _assert_same_mesh(mesh, meshioplusplus.read(path, file_format="gmsh"))


@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize(
    "mesh",
    [
        helpers.tet10_mesh,
        helpers.hex20_mesh,
        meshioplusplus.Mesh(
            np.arange(81, dtype=float).reshape(27, 3),
            [("hexahedron27", np.arange(27).reshape(1, 27))],
        ),
        helpers.wedge15_mesh,
        helpers.wedge18_mesh,
        helpers.pyramid13_mesh,
        helpers.pyramid14_mesh,
        helpers.add_point_data(helpers.tri_mesh, 3),
        helpers.add_cell_data(helpers.tri_mesh, [("stress", (3,), np.float64)]),
    ],
)
def test_gmsh40_reference_output_matches_core(mesh, binary, tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as py_read
    from meshioplusplus.gmsh.main import write as py_write

    path = tmp_path / "reference40.msh"
    py_write(path, mesh, fmt_version="4.0", binary=binary)
    _assert_same_mesh(_core.gmsh_read(str(path)), py_read(path))


@pytest.mark.parametrize("binary", [False, True])
def test_gmsh40_selective_and_transient_reads(binary, tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.gmsh.common import _write_data
    from meshioplusplus.gmsh.main import write as py_write

    path = tmp_path / "data40.msh"
    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    py_write(path, mesh, fmt_version="4.0", binary=binary)
    with path.open("ab") as stream:
        _write_data(stream, "NodeData", "later", np.arange(len(mesh.points)), binary)
    none = _core.gmsh_read(str(path), points_only=True)
    assert not none.point_data and not none.cell_data
    selected = _core.gmsh_read(str(path), arrays=["later"])
    assert sorted(selected.point_data) == ["later"]
    assert not selected.cell_data
    np.testing.assert_array_equal(
        selected.point_data["later"], np.arange(len(mesh.points))
    )
    with path.open("ab") as stream:
        stream.write(
            f'$NodeData\n1\n"a"\n1\n2.5\n3\n1\n1\n{len(mesh.points)}\n'.encode()
        )
        for i in range(len(mesh.points)):
            stream.write(
                struct.pack("=id", i + 1, 10.0 + i)
                if binary
                else f"{i + 1} {10 + i}\n".encode()
            )
        stream.write(b"\n$EndNodeData\n")
    later = meshioplusplus.gmsh.read(path, time_step=-1)
    np.testing.assert_array_equal(
        later.point_data["a"], 10 + np.arange(len(mesh.points))
    )
    assert "later" not in later.point_data
    with pytest.raises(meshioplusplus.ReadError):
        meshioplusplus.gmsh.read(path, time_step=2)


@pytest.mark.parametrize("count_bytes", [4, 8])
def test_gmsh40_truncated_binary_sections_raise(count_bytes, tmp_path):
    from meshioplusplus import _core

    data = gmsh40_fixture(True, count_bytes)
    path = tmp_path / "bad40.msh"
    for marker in [b"$EndEntities", b"$EndNodes", b"$EndElements"]:
        path.write_bytes(data[: data.index(marker) - 3])
        with pytest.raises(meshioplusplus.ReadError):
            _core.gmsh_read(str(path))


@pytest.mark.parametrize("count_bytes", [4, 8])
def test_gmsh40_bad_binary_header_raises(count_bytes, tmp_path):
    from meshioplusplus import _core

    path = tmp_path / "header40.msh"
    data = gmsh40_fixture(True, count_bytes)
    marker = len(b"$MeshFormat\n4.0 1 8\n")
    path.write_bytes(data[:marker] + struct.pack("=i", 2) + data[marker + 4 :])
    with pytest.raises(meshioplusplus.ReadError, match="endianness"):
        _core.gmsh_read(str(path))
    # the marker of the other byte order, on data that is not in it
    swapped = struct.pack("=i", 1)[::-1]
    path.write_bytes(data[:marker] + swapped + data[marker + 4 :])
    with pytest.raises(meshioplusplus.ReadError):
        _core.gmsh_read(str(path))
    path.write_bytes(data.replace(b"4.0 1 8", b"4.0 1 4", 1))
    with pytest.raises(meshioplusplus.ReadError, match="8-byte doubles"):
        _core.gmsh_read(str(path))


def test_gmsh40_partial_physical_tags_keep_block_alignment(tmp_path):
    from meshioplusplus import _core

    text = gmsh40_fixture().decode()
    # Third curve: no physical tag, even though the other entities are tagged.
    text = text.replace(
        "33\n0.0 0.0 0.0 0.0 0.0 0.0\n1\n8\n0\n", "33\n0.0 0.0 0.0 0.0 0.0 0.0\n0\n0\n"
    )
    path = tmp_path / "partial40.msh"
    path.write_text(text)
    mesh = _core.gmsh_read(str(path))
    assert [a.tolist() for a in mesh.cell_data["gmsh:physical"]] == [[8], [7, 7], [0]]
    assert sorted((r.name, list(r.entries)) for r in mesh.regions) == [
        ("edge", [0]),
        ("plate", [1, 2]),
    ]


# The fuzz readers shard's minimized input (tests/fuzz/regressions/gmsh): the
# C++ reader refuses it with ReadError; the Python reference reader must too,
# not with a bare ValueError from an integer header.
GMSH_REGRESSIONS = (
    pathlib.Path(__file__).resolve().parents[2] / "tests/fuzz/regressions/gmsh"
)


def test_gmsh_fuzz_regression_input_is_a_read_error():
    from meshioplusplus.gmsh import main as py_gmsh

    with pytest.raises(meshioplusplus.ReadError):
        py_gmsh.read(GMSH_REGRESSIONS / "cell-data-short-of-elements")


def test_gmsh40_short_cell_data_raises_read_error(tmp_path):
    from meshioplusplus.gmsh import main as py_gmsh

    # One value for the fixture's four elements, which names none of them.
    text = gmsh40_fixture().decode() + (
        '$ElementData\n1\n"u"\n1\n0\n3\n0\n1\n1\n7 2.5\n$EndElementData\n'
    )
    path = tmp_path / "short40.msh"
    path.write_text(text)
    with pytest.raises(meshioplusplus.ReadError, match="fewer values"):
        py_gmsh.read(path)


@pytest.mark.parametrize("binary,count_bytes", [(False, 8), (True, 4), (True, 8)])
def test_gmsh40_empty_mesh(binary, count_bytes, tmp_path):
    from meshioplusplus import _core

    path = tmp_path / "empty40.msh"
    data = f"$MeshFormat\n4.0 {int(binary)} 8\n".encode()
    if binary:
        data += struct.pack("=i", 1) + b"\n"
    data += b"$EndMeshFormat\n$Nodes\n"
    counts = b"0 0\n" if not binary else bytes(count_bytes * 2)
    data += counts + b"\n$EndNodes\n$Elements\n" + counts + b"\n$EndElements\n"
    path.write_bytes(data)
    mesh = _core.gmsh_read(str(path))
    assert mesh.points.shape == (0, 3)
    assert not mesh.cells
    assert not mesh.point_data and not mesh.cell_data


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.tri_mesh,
        helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        # helpers.tri_quad_mesh,
        helpers.tet_mesh,
        helpers.tet10_mesh,
        helpers.hex_mesh,
        helpers.hex20_mesh,
        helpers.add_point_data(helpers.tri_mesh, 1),
        helpers.add_point_data(helpers.tri_mesh, 3),
        helpers.add_point_data(helpers.tri_mesh, 9),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (3,), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (9,), np.float64)]),
        helpers.add_field_data(helpers.tri_mesh, [1, 2], int),
        helpers.add_field_data(helpers.tet_mesh, [1, 3], int),
        helpers.add_field_data(helpers.hex_mesh, [1, 3], int),
        gmsh_periodic(),
    ],
)
@pytest.mark.parametrize("binary", [False, True])
def test_gmsh41(mesh, binary, tmp_path):
    writer = partial(meshioplusplus.gmsh.write, fmt_version="4.1", binary=binary)
    helpers.write_read(tmp_path, writer, meshioplusplus.gmsh.read, mesh, 1.0e-15)


def _tet_hex_mesh():
    """A tetra block and a hexahedron block: two blocks of one dimension."""
    points = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [2.0, 0.0, 1.0],
    ]
    return meshioplusplus.Mesh(
        points,
        [
            ("tetra", [[1, 8, 2, 5], [2, 8, 9, 10]]),
            ("hexahedron", [[0, 1, 2, 3, 4, 5, 6, 7]]),
        ],
    )


def _line_tri_tet_mesh():
    """Blocks of three dimensions, so entities of different dimensions."""
    mesh = _tet_hex_mesh()
    mesh.cells = [
        meshioplusplus.CellBlock("line", [[0, 1], [1, 2]]),
        meshioplusplus.CellBlock("triangle", [[0, 1, 2], [0, 2, 3]]),
    ] + mesh.cells[:1]
    return mesh


_MIXED_41_MESHES = {
    "tri_quad": helpers.tri_quad_mesh,
    "quad_tri": helpers.quad_tri_mesh,
    "tet_hex": _tet_hex_mesh(),
    "line_tri_tet": _line_tri_tet_mesh(),
}


@pytest.mark.parametrize("name", sorted(_MIXED_41_MESHES))
@pytest.mark.parametrize("binary", [False, True])
def test_gmsh41_writes_a_mixed_mesh_without_dim_tags(name, binary, tmp_path):
    """The roadmap's 4.1 mixed-mesh gap: more than one cell block needs more
    than one entity, which the writer now allocates itself (one per block, tags
    unique within a dimension), so the mesh no longer needs ``gmsh:dim_tags``."""
    from meshioplusplus import _core

    mesh = copy.deepcopy(_MIXED_41_MESHES[name])
    assert "gmsh:dim_tags" not in mesh.point_data
    path = tmp_path / "mixed.msh"
    # Straight through the C++ core: the shim's fallback would raise from the
    # Python twin, which still needs gmsh:dim_tags (see the next test).
    _core.gmsh41_write(str(path), mesh, binary)
    if not binary:
        assert "$Entities" in path.read_text()

    back = meshioplusplus.gmsh.read(path)
    assert back.points.shape == mesh.points.shape
    assert [c.type for c in back.cells] == [c.type for c in mesh.cells]
    # The points come back grouped by entity, so compare each cell's own
    # coordinates rather than its indices.
    for c0, c1 in zip(mesh.cells, back.cells):
        np.testing.assert_allclose(
            back.points[np.asarray(c1.data)],
            mesh.points[np.asarray(c0.data)],
            atol=1.0e-15,
        )
    # One entity per block; no region was given, so no physical group appears.
    entities = [
        (c.dim, int(back.cell_data["gmsh:geometrical"][i][0]))
        for i, c in enumerate(back.cells)
    ]
    assert len(set(entities)) == len(entities)
    assert all(tag > 0 for _, tag in entities)
    assert "gmsh:physical" not in back.cell_data
    assert [r.name for r in back.regions if r.name != "gmsh:bounding_entities"] == []

    # The public writer takes the same route and gives the same bytes.
    other = tmp_path / "via_shim.msh"
    meshioplusplus.gmsh.write(
        other, copy.deepcopy(mesh), fmt_version="4.1", binary=binary
    )
    assert other.read_bytes() == path.read_bytes()


def test_gmsh41_mixed_mesh_entity_tags(tmp_path):
    from meshioplusplus import _core

    path = tmp_path / "tags.msh"
    # Three dimension-2 blocks (triangle, quad, triangle) take tags 1, 2, 3.
    _core.gmsh41_write(str(path), copy.deepcopy(helpers.tri_quad_mesh), False)
    back = _core.gmsh_read(str(path))
    assert [int(a[0]) for a in back.cell_data["gmsh:geometrical"]] == [1, 2, 3]
    # Dimension 1, 2 and 3 each start again at 1.
    _core.gmsh41_write(str(path), _line_tri_tet_mesh(), False)
    back = _core.gmsh_read(str(path))
    assert [int(a[0]) for a in back.cell_data["gmsh:geometrical"]] == [1, 1, 1]


def test_gmsh41_one_region_over_two_blocks_gets_two_entities(tmp_path):
    """A triangle block and a quad block of one region are two dimension-2
    entities; the region tag stays on the first, the others take free tags, and
    the region still holds all its cells."""
    from meshioplusplus import _core

    mesh = copy.deepcopy(helpers.tri_quad_mesh)
    mesh.regions = [meshioplusplus.Region("plate", "cell", [0, 1, 2, 3])]
    path = tmp_path / "region.msh"
    _core.gmsh41_write(str(path), mesh, False)
    back = _core.gmsh_read(str(path))
    assert [int(a[0]) for a in back.cell_data["gmsh:geometrical"]] == [1, 2, 3]
    plate = {r.name: r for r in back.regions}["plate"]
    assert list(plate.entries) == [0, 1, 2, 3]
    assert plate.dim == 2


@pytest.mark.parametrize("binary", [False, True])
def test_gmsh41_regions_sharing_a_block_get_an_entity_each(tmp_path, binary):
    """Roadmap 6.1.2: two regions that share one triangle block become two
    blocks, so each is an entity with its own physical group; both engines
    write the same entities, nodes and elements, and the regions read back
    with their cells (cell data split alongside)."""
    from meshioplusplus.gmsh import main as gmsh_main

    points = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    )
    tris = np.array([[0, 1, 2], [0, 2, 3], [1, 2, 0], [2, 3, 0]])
    mesh = meshioplusplus.Mesh(
        points,
        [("triangle", tris)],
        cell_data={"id": [np.array([10, 20, 30, 40])]},
    )
    mesh.regions = [
        meshioplusplus.Region("left", "cell", [1, 3]),
        meshioplusplus.Region("right", "cell", [0, 2]),
    ]
    core = tmp_path / "core.msh"
    py = tmp_path / "py.msh"
    meshioplusplus.write(str(core), mesh, file_format="gmsh", binary=binary)
    gmsh_main.write(str(py), mesh, "4.1", binary=binary)
    a, b = core.read_bytes(), py.read_bytes()
    # $ElementData differs between the engines in how it spells the time
    # value ("0" and "0.0"), as it did before; everything before it agrees.
    assert a[: a.index(b"$ElementData")] == b[: b.index(b"$ElementData")]
    for path in (core, py):
        back = meshioplusplus.read(str(path))
        assert [(c.type, len(c)) for c in back.cells] == [
            ("triangle", 2),
            ("triangle", 2),
        ]
        groups = {r.name: list(r.entries) for r in back.regions if r.kind == "cell"}
        # "right" (tag 2) holds the first cell, so its block comes first.
        assert groups["right"] == [0, 1]
        assert groups["left"] == [2, 3]
        assert [list(d) for d in back.cell_data["id"]] == [[10, 30], [20, 40]]


def test_gmsh41_python_twin_allocates_entities_for_a_mixed_mesh(tmp_path):
    """The pure-Python 4.1 writer gives every block of a mixed mesh its own
    entity, byte for byte as the C++ writer does (roadmap 3.4.12)."""
    from meshioplusplus.gmsh import _gmsh41

    mesh = copy.deepcopy(helpers.tri_quad_mesh)
    py = tmp_path / "py.msh"
    core = tmp_path / "core.msh"
    _gmsh41.write(py, mesh, binary=False)
    meshioplusplus.write(str(core), mesh, file_format="gmsh", binary=False)
    assert py.read_bytes() == core.read_bytes()


def test_gmsh41_mixed_mesh_loads_in_gmsh(tmp_path):
    """Only where the ``gmsh`` package is installed."""
    gmsh = pytest.importorskip("gmsh")
    from meshioplusplus import _core

    path = tmp_path / "mixed.msh"
    _core.gmsh41_write(str(path), _tet_hex_mesh(), False)
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(path))
        assert len(gmsh.model.getEntities(3)) == 2
        types, _, _ = gmsh.model.mesh.getElements(3)
        assert sorted(int(t) for t in types) == [4, 5]  # tetra, hexahedron
    finally:
        gmsh.finalize()


def test_generic_io(tmp_path):
    """A `.msh` written without a format and without gmsh tags is Fluent's
    (the first `.msh` candidate): it reads back as the same planar triangles,
    rebuilt from their faces, so compare them as point sets."""
    mesh = helpers.tri_mesh
    # With additional, insignificant suffix too:
    for path in (tmp_path / "test.msh", tmp_path / "test.0.msh"):
        meshioplusplus.write_points_cells(path, mesh.points, mesh.cells)
        out = meshioplusplus.read(path)
        dim = out.points.shape[1]
        assert (mesh.points[:, dim:] == 0).all()

        def triangles(m, pts):
            return sorted(
                tuple(sorted(map(tuple, pts[row].tolist())))
                for block in m.cells
                if block.type == "triangle"
                for row in block.data
            )

        assert triangles(out, out.points) == triangles(mesh, mesh.points[:, :dim])


@pytest.mark.parametrize(
    "filename, ref_sum, ref_num_cells",
    [("insulated-2.2.msh", 2.001762136876221, [21, 111])],
)
@pytest.mark.parametrize("binary", [False, True])
def test_reference_file(filename, ref_sum, ref_num_cells, binary, tmp_path):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "msh" / filename
    mesh = meshioplusplus.read(filename)
    tol = 1.0e-2
    s = mesh.points.sum()
    assert abs(s - ref_sum) < tol * ref_sum
    assert [c.type for c in mesh.cells] == ["line", "triangle"]
    assert [len(c.data) for c in mesh.cells] == ref_num_cells
    assert list(map(len, mesh.cell_data["gmsh:geometrical"])) == ref_num_cells
    assert list(map(len, mesh.cell_data["gmsh:physical"])) == ref_num_cells

    writer = partial(meshioplusplus.gmsh.write, fmt_version="2.2", binary=binary)
    helpers.write_read(tmp_path, writer, meshioplusplus.gmsh.read, mesh, 1.0e-15)


@pytest.mark.parametrize(
    "filename, ref_sum, ref_num_cells, ref_num_cells_in_cell_sets",
    [
        (
            "insulated-4.1.msh",
            2.001762136876221,
            {"line": 21, "triangle": 111},
            {"line": 27, "triangle": 120},
        )
    ],
    # Note that testing on number of cells in
    # cell_sets_dict will count both cells associated with physical tags, and
    # bounding entities.
)
@pytest.mark.parametrize("binary", [False, True])
def test_reference_file_with_entities(
    filename, ref_sum, ref_num_cells, ref_num_cells_in_cell_sets, binary, tmp_path
):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "msh" / filename

    mesh = meshioplusplus.read(filename)
    tol = 1.0e-2
    s = mesh.points.sum()
    assert abs(s - ref_sum) < tol * ref_sum
    assert {k: len(v) for k, v in mesh.cells_dict.items()} == ref_num_cells
    assert {
        k: len(v) for k, v in mesh.cell_data_dict["gmsh:physical"].items()
    } == ref_num_cells

    writer = partial(meshioplusplus.gmsh.write, fmt_version="4.1", binary=binary)

    num_cells = {k: 0 for k in ref_num_cells_in_cell_sets}
    for vv in mesh.cell_sets_dict.values():
        for k, v in vv.items():
            num_cells[k] += len(v)
    assert num_cells == ref_num_cells_in_cell_sets

    # $Entities is the only place 4.1 records physical-group membership, so the
    # regions it yields carry the group's real dimension and tag -- not the -1
    # placeholders a set-derived region has.
    assert sorted((r.name, r.dim, r.tag, len(r.entries)) for r in mesh.regions) == [
        ("convection", 1, 3, 21),
        ("insulation", 2, 2, 66),
        ("wire", 2, 1, 45),
    ]

    helpers.write_read(tmp_path, writer, meshioplusplus.gmsh.read, mesh, 1.0e-15)


_ENTITY_FILES = [
    "tests/python/meshes/msh/insulated-4.1.msh",
    "example/data/example.msh",
]


def _assert_same_mesh(a, b, compare_sets=True):
    np.testing.assert_allclose(a.points, b.points)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for ca, cb in zip(a.cells, b.cells):
        np.testing.assert_array_equal(ca.data, cb.data)
    assert sorted(a.point_data) == sorted(b.point_data)
    for k in a.point_data:
        np.testing.assert_array_equal(a.point_data[k], b.point_data[k])
    assert sorted(a.cell_data) == sorted(b.cell_data)
    for k in a.cell_data:
        for x, y in zip(a.cell_data[k], b.cell_data[k]):
            np.testing.assert_array_equal(x, y)
    assert sorted(a.field_data) == sorted(b.field_data)
    for k in a.field_data:
        np.testing.assert_array_equal(a.field_data[k], b.field_data[k])
    if not compare_sets:
        return
    assert sorted(a.cell_sets) == sorted(b.cell_sets)
    for k in a.cell_sets:
        for x, y in zip(a.cell_sets[k], b.cell_sets[k]):
            xa = np.asarray([] if x is None else x).ravel()
            ya = np.asarray([] if y is None else y).ravel()
            np.testing.assert_array_equal(xa, ya)


@pytest.mark.parametrize("filename", _ENTITY_FILES)
def test_cpp_matches_python_on_entities(filename):
    # Before $Entities landed in the C++ reader these files reached Python only
    # by way of the shim's blanket except -- so this is the gate that the two
    # readers now genuinely agree rather than one of them being unreachable.
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as py_read

    root = pathlib.Path(__file__).resolve().parents[2]
    path = str(root / filename)
    _assert_same_mesh(_core.gmsh_read(path), py_read(path))


@pytest.mark.parametrize("filename", _ENTITY_FILES)
@pytest.mark.parametrize("binary", [False, True])
def test_entities_survive_a_cpp_round_trip(filename, binary, tmp_path):
    from meshioplusplus import _core

    root = pathlib.Path(__file__).resolve().parents[2]
    mesh = _core.gmsh_read(str(root / filename))
    out = str(tmp_path / "rt.msh")
    _core.gmsh41_write(out, mesh, binary, mesh.cell_sets.get("gmsh:bounding_entities"))
    _assert_same_mesh(mesh, _core.gmsh_read(out))


def test_cpp_ascii_41_output_matches_the_python_writer(tmp_path):
    # Byte parity, not just equivalence: the entity records' spacing and line
    # discipline are easy to get subtly wrong and no read-back would notice.
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as py_read
    from meshioplusplus.gmsh.main import write as py_write

    root = pathlib.Path(__file__).resolve().parents[2]
    src = str(root / "tests/python/meshes/msh/insulated-4.1.msh")
    mesh = py_read(src)

    py_path = tmp_path / "py.msh"
    cpp_path = tmp_path / "cpp.msh"
    py_write(str(py_path), mesh, fmt_version="4.1", binary=False)
    _core.gmsh41_write(
        str(cpp_path),
        _core.gmsh_read(src),
        False,
        mesh.cell_sets.get("gmsh:bounding_entities"),
    )
    assert py_path.read_bytes() == cpp_path.read_bytes()


def test_writing_41_without_dim_tags_emits_no_entities(tmp_path):
    # No entity information to describe -> the legacy single-$Nodes-block
    # output, unchanged.
    from meshioplusplus import _core

    mesh = copy.deepcopy(helpers.tet_mesh)
    path = tmp_path / "plain.msh"
    _core.gmsh41_write(str(path), mesh, False)
    text = path.read_text()
    assert "$Entities" not in text
    # A single $Nodes block covering every point, as before.
    assert text.split("$Nodes\n")[1].splitlines()[0].split()[0] == "1"


def test_a_41_file_with_no_physical_groups_has_no_physical_cell_data():
    # example.msh tags no entity at all. Synthesizing an all-zero
    # gmsh:physical there would invent a group the file does not have.
    from meshioplusplus import _core

    root = pathlib.Path(__file__).resolve().parents[2]
    mesh = _core.gmsh_read(str(root / "example/data/example.msh"))
    assert "gmsh:physical" not in mesh.cell_data
    assert mesh.regions == []
    assert "gmsh:geometrical" in mesh.cell_data


def test_read_metadata_reports_both_steps_of_a_transient_file(tmp_path):
    """roadmap §1 tier B1: read_gmsh_metadata (4.1) reports the sorted union
    of every $NodeData/$ElementData section's time value, and ``time_step``
    on a real read picks exactly the one matching that resolved time --
    replacing the pre-v11.3.0 "first section per name wins" rule. A second
    step is appended by hand (ASCII text, no external tool)."""
    from meshioplusplus import _core

    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.point_data["u"] = np.array([10.0, 20.0, 30.0, 40.0])
    path = tmp_path / "transient.msh"
    _core.gmsh41_write(str(path), mesh, False)

    n = len(mesh.points)
    lines = [
        "$NodeData",
        "1",
        '"u"',
        "1",
        "2.5",
        "3",
        "1",
        "1",
        str(n),
    ]
    lines += [f"{i + 1} {11.0 + i * 10.0}" for i in range(n)]
    lines.append("$EndNodeData")
    with open(path, "a") as f:
        f.write("\n".join(lines) + "\n")

    meta = meshioplusplus.read_metadata(path, "gmsh")
    assert meta["fell_back_to_full_read"] is False
    assert meta["time_values"] == [0.0, 2.5]
    assert meta["point_data_names"].count("u") == 1

    mesh0 = meshioplusplus.gmsh.read(path, time_step=0)
    assert mesh0.point_data["u"][0] == 10.0
    mesh1 = meshioplusplus.gmsh.read(path, time_step=1)
    assert mesh1.point_data["u"][0] == 11.0
    mesh_last = meshioplusplus.gmsh.read(path, time_step=-1)
    assert mesh_last.point_data["u"][0] == 11.0

    with pytest.raises(meshioplusplus.ReadError):
        meshioplusplus.gmsh.read(path, time_step=5)


def test_malformed_time_value_raises_read_error_not_value_error(tmp_path):
    """A $NodeData section whose time value isn't a valid number used to
    reach std::stod directly, propagating as a bare ValueError instead of a
    proper ReadError -- part of the roadmap's locale item (std::stod's
    exceptions are the reason A4 gave these two call sites an explicit
    check rather than a blind swap to the non-throwing parse_double)."""
    from meshioplusplus import _core

    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.point_data["u"] = np.array([10.0, 20.0, 30.0, 40.0])
    path = tmp_path / "bad_time.msh"
    _core.gmsh41_write(str(path), mesh, False)

    n = len(mesh.points)
    lines = [
        "$NodeData",
        "1",
        '"u"',
        "1",
        "not-a-number",
        "3",
        "1",
        "1",
        str(n),
    ]
    lines += [f"{i + 1} {11.0 + i * 10.0}" for i in range(n)]
    lines.append("$EndNodeData")
    with open(path, "a") as f:
        f.write("\n".join(lines) + "\n")

    # Straight through the C++ core, not the meshioplusplus.gmsh.read() shim:
    # the shim's `except Exception: if time_step: raise` only re-raises for a
    # truthy time_step, and 0 (the default/first step) is falsy, so it would
    # otherwise swallow this and silently fall back to the Python reader --
    # a separate, already-tracked gap (roadmap §1's other reader-fallback
    # item), not what this test is about.
    with pytest.raises(meshioplusplus.ReadError, match="time value"):
        _core.gmsh_read(str(path), time_step=0)


def test_untagged_region_gets_an_allocated_tag_on_write(tmp_path):
    """Roadmap §1 tier B3 (v11.5.0): a Cell region with no gmsh tag of its
    own (as Abaqus/MED/MDPA produce) gets a freshly allocated one instead of
    being dropped from $PhysicalNames/gmsh:physical. Both engines
    do this (roadmap 3.4.4).
    """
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
        ],
        [("hexahedron", [[0, 1, 2, 3, 4, 5, 6, 7]])],
        regions=[meshioplusplus.Region("body", "cell", [0])],
    )
    path = tmp_path / "body.msh"
    meshioplusplus.write(path, mesh, file_format="gmsh22")
    back = meshioplusplus.read(path)
    cell_regions = {r.name: r for r in back.regions if r.kind == "cell"}
    assert "body" in cell_regions
    assert cell_regions["body"].tag >= 0, "an allocated tag must not round-trip as -1"
    assert list(cell_regions["body"].entries) == [0]


# --- roadmap §1 "gmsh pyramid14 (and wedge18) node ordering is not
# permuted" ---
#
# A write->read round trip cannot catch a wrong-but-consistently-inverse
# permutation pair, so this checks against gmsh's OWN edge/face tables
# independently: `_meshio_to_gmsh_order` tells us which meshio corner sits
# at each gmsh slot; gmsh's corners 0..k_corner-1 are unchanged from
# meshio's (confirmed against gmsh's own src/geo/MPyramid.h /
# src/geo/MPrism.h edge/face tables), so re-deriving each mid-edge/
# face-centre point from THOSE corners and comparing to what actually
# landed there is a check independent of meshio's own edge/face
# convention (which is what the fixture meshes in helpers.py were built
# from).


def _assert_gmsh_order_matches_gmsh_geometry(
    cell_type, points, num_corners, edges, faces
):
    from meshioplusplus.gmsh.common import _meshio_to_gmsh_order

    idx = np.arange(len(points)).reshape(1, -1)
    gmsh_conn = _meshio_to_gmsh_order(cell_type, idx)[0]
    gmsh_pts = points[gmsh_conn]

    for slot, (a, b) in enumerate(edges, start=num_corners):
        expected = (gmsh_pts[a] + gmsh_pts[b]) / 2.0
        np.testing.assert_allclose(
            gmsh_pts[slot],
            expected,
            atol=1e-12,
            err_msg=f"{cell_type}: gmsh mid-edge slot {slot} (edge {a},{b})",
        )
    edge_end = num_corners + len(edges)
    for slot, corners in enumerate(faces, start=edge_end):
        expected = gmsh_pts[list(corners)].mean(axis=0)
        np.testing.assert_allclose(
            gmsh_pts[slot],
            expected,
            atol=1e-12,
            err_msg=f"{cell_type}: gmsh face-centre slot {slot} (face {corners})",
        )


def test_pyramid14_gmsh_order_matches_gmsh_own_edge_and_face_tables():
    _assert_gmsh_order_matches_gmsh_geometry(
        "pyramid14",
        helpers.pyramid14_mesh.points,
        num_corners=5,
        edges=[(0, 1), (0, 3), (0, 4), (1, 2), (1, 4), (2, 3), (2, 4), (3, 4)],
        faces=[(0, 3, 2, 1)],
    )


def test_wedge18_gmsh_order_matches_gmsh_own_edge_and_face_tables():
    _assert_gmsh_order_matches_gmsh_geometry(
        "wedge18",
        helpers.wedge18_mesh.points,
        num_corners=6,
        edges=[
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 2),
            (1, 4),
            (2, 5),
            (3, 4),
            (3, 5),
            (4, 5),
        ],
        faces=[(0, 1, 4, 3), (0, 3, 5, 2), (1, 2, 5, 4)],
    )


def test_pyramid13_gmsh_order_matches_gmsh_own_edge_table():
    # The already-shipped pyramid13 table, as an in-repo positive control
    # for the helper above.
    _assert_gmsh_order_matches_gmsh_geometry(
        "pyramid13",
        helpers.pyramid13_mesh.points,
        num_corners=5,
        edges=[(0, 1), (0, 3), (0, 4), (1, 2), (1, 4), (2, 3), (2, 4), (3, 4)],
        faces=[],
    )


def test_wedge15_gmsh_order_matches_gmsh_own_edge_table():
    _assert_gmsh_order_matches_gmsh_geometry(
        "wedge15",
        helpers.wedge15_mesh.points,
        num_corners=6,
        edges=[
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 2),
            (1, 4),
            (2, 5),
            (3, 4),
            (3, 5),
            (4, 5),
        ],
        faces=[],
    )


@pytest.mark.parametrize("engine", ["core", "python"])
def test_indented_file_reads(engine):
    # FEconv's samples indent every line (tools/gen_feconv_quirk_fixtures.py);
    # the third element line is past the declared count and ignored.
    from meshioplusplus import _core
    from meshioplusplus.gmsh.main import read as py_read

    path = pathlib.Path(__file__).resolve().parent / "meshes" / "gmsh" / "indented.msh"
    mesh = _core.gmsh_read(str(path)) if engine == "core" else py_read(path)
    assert len(mesh.points) == 6
    assert [c.type for c in mesh.cells] == ["quad"]
    np.testing.assert_array_equal(mesh.cells[0].data, [[0, 1, 2, 3], [1, 4, 5, 2]])


@pytest.mark.parametrize("binary", [False, True])
def test_gmsh41_python_writes_a_mixed_mesh_like_the_core(binary, tmp_path):
    from meshioplusplus.gmsh import _gmsh41

    points = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [2, 2, 2]], dtype=float
    )
    mesh = meshioplusplus.Mesh(
        points,
        [
            ("tetra", np.array([[0, 1, 2, 4]])),
            ("triangle", np.array([[0, 1, 2]])),
            ("quad", np.array([[0, 1, 2, 3]])),
            ("line", np.array([[0, 1]])),
        ],
    )
    py = tmp_path / "py.msh"
    core = tmp_path / "core.msh"
    _gmsh41.write(str(py), mesh, binary=binary)
    meshioplusplus.write(str(core), mesh, file_format="gmsh", binary=binary)
    assert py.read_bytes() == core.read_bytes()
    back = meshioplusplus.read(str(py))
    assert [(b.type, len(b.data)) for b in back.cells] == [
        ("tetra", 1),
        ("triangle", 1),
        ("quad", 1),
        ("line", 1),
    ]


@pytest.mark.parametrize("version", ["2.2", "4.1"])
def test_python_writer_derives_physical_groups_from_regions(tmp_path, version):
    """Roadmap 3.4.4: the Python writer allocates (dim, tag) pairs for Cell
    regions exactly as the C++ writer does, so the two files read back alike."""
    from meshioplusplus.gmsh.main import write as py_write

    mesh = meshioplusplus.Mesh(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]],
        [
            ("triangle", [[0, 1, 2], [0, 2, 3]]),
            ("line", [[1, 4], [4, 2]]),
        ],
        regions=[
            meshioplusplus.Region("plate", "cell", [0, 1]),
            meshioplusplus.Region("edge", "cell", [2, 3]),
            meshioplusplus.Region("tagged", "cell", [3], dim=1, tag=9),
        ],
    )
    native = tmp_path / "native.msh"
    twin = tmp_path / "twin.msh"
    from meshioplusplus.gmsh import write as hybrid_write

    hybrid_write(native, mesh, fmt_version=version)
    py_write(twin, mesh, fmt_version=version)
    a, b = meshioplusplus.read(native), meshioplusplus.read(twin)
    key = lambda m: sorted(  # noqa: E731
        (r.name, r.dim, r.tag, list(r.entries)) for r in m.regions if r.kind == "cell"
    )
    assert key(a) == key(b)
    assert {n for n, *_ in key(b)} >= {"plate", "edge"}
    assert {k: list(v) for k, v in a.field_data.items()} == {
        k: list(v) for k, v in b.field_data.items()
    }


def _series_mesh(scale):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float)
    return meshioplusplus.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))],
        point_data={"T": scale * np.arange(4.0)},
        cell_data={"p": [scale * np.array([1.0, 2.0])]},
    )


@pytest.mark.parametrize("fmt_version", ["2.2", "4.1"])
@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("engine", ["core", "python"])
def test_series_writer_one_file_every_step(tmp_path, fmt_version, binary, engine):
    from meshioplusplus.gmsh import main as gmsh_main

    path = tmp_path / "series.msh"
    cls = (
        meshioplusplus.gmsh.SeriesWriter if engine == "core" else gmsh_main.SeriesWriter
    )
    with cls(str(path), fmt_version=fmt_version, binary=binary) as writer:
        for t in (0.0, 0.25, 1.0):
            writer.write(t, _series_mesh(1.0 + t))
    if fmt_version == "4.1":
        # 2.2 has no header-only metadata path, so its steps are only selectable
        meta = meshioplusplus.read_metadata(str(path), file_format="gmsh")
        assert meta["time_values"] == [0.0, 0.25, 1.0]
    for k, t in enumerate((0.0, 0.25, 1.0)):
        mesh = meshioplusplus.gmsh.read(str(path), time_step=k)
        np.testing.assert_allclose(mesh.point_data["T"], (1.0 + t) * np.arange(4.0))
        np.testing.assert_allclose(
            mesh.cell_data["p"][0], (1.0 + t) * np.array([1.0, 2.0])
        )


def test_series_writer_refuses_a_different_mesh(tmp_path):
    with meshioplusplus.gmsh.SeriesWriter(str(tmp_path / "s.msh")) as writer:
        writer.write(0.0, _series_mesh(1.0))
        other = meshioplusplus.Mesh(
            _series_mesh(1.0).points[:3], [("triangle", np.array([[0, 1, 2]]))]
        )
        with pytest.raises(meshioplusplus.WriteError):
            writer.write(1.0, other)


def _element_node_mesh():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float)
    return meshioplusplus.Mesh(
        pts,
        [
            ("triangle", np.array([[0, 1, 2], [1, 3, 2]])),
            ("line", np.array([[0, 1]])),
        ],
        cell_data={
            "gmsh:element_node:flux": [
                np.arange(12.0).reshape(2, 6),
                np.arange(4.0).reshape(1, 4),
            ]
        },
        field_data={"gmsh:element_node_components:flux": np.array([2])},
    )


@pytest.mark.parametrize("fmt_version", ["2.2", "4.1"])
@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("engine", ["core", "python"])
def test_element_node_data_round_trips(tmp_path, fmt_version, binary, engine):
    from meshioplusplus.gmsh import main as gmsh_main

    path = tmp_path / "en.msh"
    mesh = _element_node_mesh()
    if engine == "core":
        meshioplusplus.gmsh.write(
            str(path), mesh, fmt_version=fmt_version, binary=binary
        )
        back = meshioplusplus.gmsh.read(str(path))
    else:
        gmsh_main.write(str(path), mesh, fmt_version=fmt_version, binary=binary)
        back = gmsh_main.read(str(path))
    blocks = back.cell_data["gmsh:element_node:flux"]
    np.testing.assert_array_equal(blocks[0], np.arange(12.0).reshape(2, 6))
    np.testing.assert_array_equal(blocks[1], np.arange(4.0).reshape(1, 4))
    assert back.field_data["gmsh:element_node_components:flux"].tolist() == [2]
    # no ElementData section was made of it
    assert b"$ElementData" not in path.read_bytes()


def test_element_node_data_is_read_by_both_engines(tmp_path):
    from meshioplusplus.gmsh import main as gmsh_main

    path = tmp_path / "en.msh"
    gmsh_main.write(str(path), _element_node_mesh(), fmt_version="4.1", binary=False)
    core = meshioplusplus.gmsh.read(str(path))
    twin = gmsh_main.read(str(path))
    for a, b in zip(
        core.cell_data["gmsh:element_node:flux"],
        twin.cell_data["gmsh:element_node:flux"],
    ):
        np.testing.assert_array_equal(a, b)


_KEPT = """$MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 3 1 3
2 1 0 3
1
2
3
0 0 0
0 0 1
0 0 0
$EndNodes
$Elements
1 1 1 1
2 1 15 1
1 1
$EndElements
$GhostElements
1
1 1 2 2 3
$EndGhostElements
$InterpolationScheme
"scheme"
1
2 1 2
1
1 1
$EndInterpolationScheme
"""


def test_ghost_and_interpolation_sections_survive_a_round_trip(tmp_path):
    from meshioplusplus.gmsh import main as gmsh_main

    src = tmp_path / "kept.msh"
    src.write_text(
        _KEPT.replace(
            "$Nodes\n1 3 1 3\n2 1 0 3\n1\n2\n3\n0 0 0\n0 0 1\n0 0 0\n",
            "$Nodes\n1 1 1 1\n0 1 0 1\n1\n0 0 0\n",
        )
    )
    for read, write in (
        (meshioplusplus.gmsh.read, meshioplusplus.gmsh.write),
        (gmsh_main.read, gmsh_main.write),
    ):
        mesh = read(str(src))
        assert "gmsh:section:GhostElements" in mesh.field_data
        out = tmp_path / "out.msh"
        write(str(out), mesh, fmt_version="4.1", binary=False)
        text = out.read_text()
        assert "$GhostElements\n1\n1 1 2 2 3\n$EndGhostElements" in text
        assert '$InterpolationScheme\n"scheme"' in text


_GHOST_MSH = """$MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 4 1 4
2 1 0 4
1
2
3
4
0 0 0
1 0 0
1 1 0
0 1 0
$EndNodes
$Elements
1 3 10 12
2 1 2 3
10 1 2 3
11 2 3 4
12 1 3 4
$EndElements
$GhostElements
2
11 1 1 2
12 1 2 2 3
$EndGhostElements
"""


def test_ghost_elements_become_partition_ghost(tmp_path, monkeypatch):
    path = tmp_path / "g.msh"
    path.write_text(_GHOST_MSH)
    for strict in ("1", None):
        from meshioplusplus import _fallback

        monkeypatch.setattr(_fallback, "_strict", bool(strict))
        mesh = meshioplusplus.read(path, "gmsh")
        assert [list(b) for b in mesh.cell_data["partition:ghost"]] == [[0, 1, 1]]
        assert "gmsh:section:GhostElements" in mesh.field_data


# A MSH 4.1 file with parametric node blocks (Gmsh's Mesh.SaveParametric): a
# point (never parametric), a curve's interior node (one parameter, u) and a
# surface node (two, u v), built by hand in the layout Gmsh writes.
_PARAMETRIC_NODES = [
    # dim, entity, parametric, [(tag, x, y, z, params...)]
    (0, 1, 0, [(1, 0.0, 0.0, 0.0)]),
    (1, 1, 1, [(2, 0.5, 0.0, 0.0, 0.25)]),
    (2, 1, 1, [(3, 0.5, 0.5, 0.0, 0.5, 0.75)]),
]


def _parametric_msh(path, binary):
    import struct

    total = sum(len(b[3]) for b in _PARAMETRIC_NODES)
    out = [b"$MeshFormat\n", f"4.1 {int(binary)} 8\n".encode()]
    if binary:
        out.append(struct.pack("<i", 1) + b"\n")
    out.append(b"$EndMeshFormat\n$Nodes\n")
    if binary:
        out.append(struct.pack("<4Q", len(_PARAMETRIC_NODES), total, 1, total))
        for dim, entity, parametric, nodes in _PARAMETRIC_NODES:
            out.append(struct.pack("<3i", dim, entity, parametric))
            out.append(struct.pack("<Q", len(nodes)))
            out.append(b"".join(struct.pack("<Q", n[0]) for n in nodes))
            out.append(b"".join(struct.pack(f"<{len(n) - 1}d", *n[1:]) for n in nodes))
        out.append(b"\n")
    else:
        lines = [f"{len(_PARAMETRIC_NODES)} {total} 1 {total}"]
        for dim, entity, parametric, nodes in _PARAMETRIC_NODES:
            lines.append(f"{dim} {entity} {parametric} {len(nodes)}")
            lines += [str(n[0]) for n in nodes]
            lines += [" ".join(repr(v) for v in n[1:]) for n in nodes]
        out.append(("\n".join(lines) + "\n").encode())
    out.append(b"$EndNodes\n$Elements\n")
    if binary:
        out.append(struct.pack("<4Q", 1, 1, 1, 1))
        out.append(struct.pack("<3i", 2, 1, 2) + struct.pack("<Q", 1))
        out.append(struct.pack("<4Q", 1, 1, 2, 3) + b"\n")
    else:
        out.append(b"1 1 1 1\n2 1 2 1\n1 1 2 3\n")
    out.append(b"$EndElements\n")
    path.write_bytes(b"".join(out))
    return path


@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("engine", ["core", "python"])
def test_parametric_nodes_are_read(tmp_path, binary, engine):
    from meshioplusplus.gmsh import main as gmsh_main

    path = _parametric_msh(tmp_path / "p.msh", binary)
    if engine == "core":
        from meshioplusplus import _core

        if not hasattr(_core, "gmsh_read"):
            pytest.skip("no native gmsh reader")
        mesh = _core.gmsh_read(str(path))
    else:
        mesh = gmsh_main.read(path)
    np.testing.assert_array_equal(mesh.points, [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0]])
    nan = np.nan
    np.testing.assert_array_equal(
        mesh.point_data["gmsh:parametric"],
        [[nan, nan, nan], [0.25, nan, nan], [0.5, 0.75, nan]],
    )
    assert mesh.point_data["gmsh:dim_tags"].tolist() == [[0, 1], [1, 1], [2, 1]]
    assert [c.type for c in mesh.cells] == ["triangle"]


def test_element_node_data_emits_ip_layout(tmp_path):
    from meshioplusplus.gmsh import main as gmsh_main

    msh = (
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
        "$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n$EndNodes\n"
        "$Elements\n2\n"
        "1 2 2 10 1 1 2 3\n"
        "2 2 2 10 1 1 3 4\n"
        "$EndElements\n"
        '$ElementNodeData\n1\n"temp"\n1\n0.0\n3\n0\n1\n2\n'
        "1 3 10.0 20.0 30.0\n"
        "2 3 14.0 34.0 40.0\n"
        "$EndElementNodeData\n"
    )
    path = tmp_path / "en.msh"
    path.write_text(msh)
    for read in (meshioplusplus.gmsh.read, gmsh_main.read):
        mesh = read(str(path))
        key = "gmsh:element_node:temp"
        assert key in mesh.cell_data
        np.testing.assert_array_equal(
            mesh.field_data["meshio:ip:" + key], np.array([3, 1, 0], dtype=np.int64)
        )


@pytest.mark.parametrize("binary", [False, True])
def test_msh22_partition_and_ghost_tags(tmp_path, binary):
    import struct

    from meshioplusplus.gmsh import main as gmsh_main

    path = tmp_path / f"part22_{int(binary)}.msh"
    if not binary:
        path.write_text(
            "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
            "$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n$EndNodes\n"
            "$Elements\n2\n"
            "1 2 4 10 1 1 1 1 2 3\n"
            "2 2 5 10 1 2 2 -1 1 3 4\n"
            "$EndElements\n"
        )
    else:
        out = [b"$MeshFormat\n2.2 1 8\n", struct.pack("<i", 1), b"\n$EndMeshFormat\n"]
        out.append(b"$Nodes\n4\n")
        for idx, x, y, z in (
            (1, 0.0, 0.0, 0.0),
            (2, 1.0, 0.0, 0.0),
            (3, 1.0, 1.0, 0.0),
            (4, 0.0, 1.0, 0.0),
        ):
            out.append(struct.pack("<i3d", idx, x, y, z))
        out.append(b"\n$EndNodes\n$Elements\n2\n")
        # Two binary groups of triangles with different tag counts (4 and 5)
        out.append(struct.pack("<3i", 2, 1, 4))
        out.append(struct.pack("<8i", 1, 10, 1, 1, 1, 1, 2, 3))
        out.append(struct.pack("<3i", 2, 1, 5))
        out.append(struct.pack("<9i", 2, 10, 1, 2, 2, -1, 1, 3, 4))
        out.append(b"\n$EndElements\n")
        path.write_bytes(b"".join(out))

    for read in (meshioplusplus.gmsh.read, gmsh_main.read):
        mesh = read(str(path))
        assert [c.type for c in mesh.cells] == ["triangle"]
        assert len(mesh.cells[0].data) == 2
        assert mesh.cell_data["gmsh:physical"][0].tolist() == [10, 10]
        assert mesh.cell_data["gmsh:geometrical"][0].tolist() == [1, 1]
        assert mesh.cell_data["partition:part"][0].tolist() == [1, 2]
        assert mesh.cell_data["partition:ghost"][0].tolist() == [0, 1]


# -- format 4.2, what Gmsh 5 writes --------------------------------------------------------

#: Written by hand from the layout: embedded entities, polygons (two with a subdivision)
#: and a polyhedron, sparse tags that are not in the file's element order, and data
#: sections that cover part of the mesh.
MSH42 = """\
$MeshFormat
4.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 7 "left"
3 9 "solid"
$EndPhysicalNames
$Entities
1 1 3 1
5 0 0 0 0
4 0 0 0 1 0 0 0 1 5 1 0 5
1 0 0 0 2 1 0 1 7 1 4 2 0 5 1 4
2 0 0 0 2 1 0 0 0 0
3 0 0 0 2 1 0 0 0 0
1 0 0 0 1 1 1 1 9 2 1 -2 0
$EndEntities
$Nodes
2 9 1 30
2 1 0 6
1
2
3
4
5
6
0 0 0
1 0 0
2 0 0
0 1 0
1 1 0
2 1 0
3 1 0 3
10
20
30
0 0 1
1 0 1
0 1 1
$EndNodes
$Elements
2 3 4 12
2 3 2 2
12 1 2 5
4 1 5 4
1 4 1 1
7 1 2
$EndElements
$Edges
1
1 1 2
$EndEdges
$Polytopes
3 4 20 40
2 1 34 2
0 10 20
20 4 1 2 5 4 1 1 2 5
21 4 2 3 6 5 1 2 3 6
2 2 34 1
0 6
30 3 1 2 4 0
3 1 35 1
0 26
40 5 3 1 4 2 3 10 20 30 4 1 2 20 10 4 2 4 30 20 4 4 1 10 30 0
$EndPolytopes
$NodeData
1
"z"
1
0
3
0
1
2
2 2 1 30
1
1
0.5
1
30
7
$EndNodeData
$ElementData
1
"id"
1
0
3
0
1
5
1 5 4 40
5
4
12
20
21
40
4
12
20
21
40
$EndElementData
$ElementNodeData
1
"en"
1
0
3
0
1
2
2 2 4 20
2 3 1
4
4.1 4.2 4.3
34 4 1
20
20.1 20.2 20.3 20.4
$EndElementNodeData
"""


def _engines():
    from meshioplusplus import _core
    from meshioplusplus.gmsh import main

    return {"core": _core.gmsh_read, "python": main.read}


def _rows(block):
    if block.type.startswith("polyhedron"):
        return [[list(map(int, face)) for face in cell] for cell in block.data]
    return [list(map(int, row)) for row in block.data]


@pytest.mark.parametrize("engine", ["core", "python"])
def test_msh42_reads_polytopes_and_data_by_tag(tmp_path, engine):
    path = tmp_path / "a.msh"
    path.write_text(MSH42)
    mesh = _engines()[engine](str(path))
    assert [c.type for c in mesh.cells] == [
        "triangle",
        "line",
        "polygon",
        "polygon",
        "polyhedron",
    ]
    assert _rows(mesh.cells[2]) == [[0, 1, 4, 3], [1, 2, 5, 4]]
    assert _rows(mesh.cells[3]) == [[0, 1, 3]]
    assert _rows(mesh.cells[4]) == [
        [[0, 3, 1], [6, 7, 8], [0, 1, 7, 6], [1, 3, 8, 7], [3, 0, 6, 8]]
    ]
    nan = np.nan
    np.testing.assert_array_equal(
        np.concatenate(mesh.cell_data["id"]), [12, 4, nan, 20, 21, nan, 40]
    )
    np.testing.assert_array_equal(mesh.point_data["z"], [0.5] + [nan] * 7 + [7])
    np.testing.assert_array_equal(
        mesh.cell_data["gmsh:element_node:en"][0], [[nan] * 3, [4.1, 4.2, 4.3]]
    )
    np.testing.assert_array_equal(
        mesh.cell_data["gmsh:element_node:en"][2],
        [[20.1, 20.2, 20.3, 20.4], [nan] * 4],
    )
    assert [int(p[0]) for p in mesh.cell_data["gmsh:physical"]] == [0, 0, 7, 0, 9]
    assert list(mesh.cell_sets["gmsh:bounding_entities"][4]) == [1, -2]


def _polytope_mesh():
    """A hexahedron beside the polyhedron of a cube, and polygons under them."""
    z, y, x = np.meshgrid([0.0, 1], [0.0, 1], [0.0, 1, 2], indexing="ij")
    points = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    faces = [
        [1, 2, 5, 4],
        [7, 8, 11, 10],
        [1, 2, 8, 7],
        [4, 5, 11, 10],
        [1, 4, 10, 7],
        [2, 5, 11, 8],
    ]
    return meshioplusplus.Mesh(
        points,
        [
            ("polygon", [[0, 1, 4, 3], [1, 2, 4]]),
            ("hexahedron", [[0, 1, 4, 3, 6, 7, 10, 9]]),
            ("polyhedron", [[np.array(f) for f in faces]]),
        ],
        point_data={"u": points[:, 0].copy(), "v": points * 2},
        cell_data={"w": [np.array([1.0, 2]), np.array([3.0]), np.array([4.0])]},
    )


@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("writer", ["core", "python"])
@pytest.mark.parametrize("reader", ["core", "python"])
def test_msh42_round_trip(tmp_path, monkeypatch, binary, writer, reader):
    from meshioplusplus.gmsh import main

    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    path = tmp_path / "a.msh"
    mesh = _polytope_mesh()
    if writer == "core":
        meshioplusplus.write(path, mesh, file_format="gmsh", binary=binary)
    else:
        main.write(path, mesh, binary=binary)
    assert path.read_bytes().splitlines()[1] == f"4.2 {int(binary)} 8".encode()
    back = _engines()[reader](str(path))
    # Nodes come back grouped by entity, as in any 4.1 file with entities.
    order = [
        int(np.flatnonzero((mesh.points == p).all(axis=1))[0]) for p in back.points
    ]
    assert [c.type for c in back.cells] == [c.type for c in mesh.cells]
    for a, b in zip(back.cells, mesh.cells):

        def original(nodes):
            return (
                [original(n) for n in nodes]
                if np.ndim(nodes[0])
                else [order[n] for n in nodes]
            )

        assert [original(row) for row in _rows(a)] == _rows(b)
    np.testing.assert_array_equal(back.point_data["u"], mesh.point_data["u"][order])
    np.testing.assert_array_equal(back.point_data["v"], mesh.point_data["v"][order])
    assert [list(w) for w in back.cell_data["w"]] == [[1, 2], [3], [4]]


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize("data", [b"2\n5 50\n8 80\n", b"1\n5 50\n", b"2\n1 80\n2 50\n"])
def test_element_data_goes_by_tag(tmp_path, engine, data):
    """Gmsh writes its rows in tag order, which is not the order of a file with triangles
    and quads of one surface, and a view may cover part of the mesh. Rows numbered 1 to N
    beside other element tags go by position."""
    path = tmp_path / "a.msh"
    path.write_bytes(
        b"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n5\n1 0 0 0\n2 1 0 0\n3 1 1 0\n"
        b"4 0 1 0\n5 2 0 0\n$EndNodes\n$Elements\n2\n8 3 2 0 1 1 2 3 4\n5 2 2 0 1 2 5 3\n"
        b'$EndElements\n$ElementData\n1\n"u"\n1\n0\n3\n0\n1\n'
        + data
        + b"$EndElementData\n"
    )
    mesh = _engines()[engine](str(path))
    quad, triangle = (float(block[0]) for block in mesh.cell_data["u"])
    assert triangle == 50
    assert quad == 80 or (len(data) < 10 and np.isnan(quad))


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize("binary", [False, True])
def test_version_4_is_the_layout_the_file_has(tmp_path, engine, binary):
    """Gmsh's own 4.0 files say "4"."""
    path = tmp_path / "a.msh"
    path.write_bytes(gmsh40_fixture(binary).replace(b"4.0", b"4", 1))
    mesh = _engines()[engine](str(path))
    assert [c.type for c in mesh.cells] == ["line", "triangle", "line"]


@pytest.mark.parametrize("engine", ["core", "python"])
def test_msh42_partition_sections_are_kept_as_41(tmp_path, engine):
    path = tmp_path / "a.msh"
    path.write_text(
        "$MeshFormat\n4.2 0 8\n$EndMeshFormat\n"
        "$PartitionedEntities\n2\n1\n9 1\n1 1 0 0\n3 0 1 1 1 0 0 0 0 \n"
        "4 1 1 2 1 2 0 0 0 1 0 0 1 8 1 3 1 0 3 \n$EndPartitionedEntities\n"
        "$Nodes\n1 3 1 3\n1 4 0 3\n1\n2\n3\n0 0 0\n1 0 0\n2 0 0\n$EndNodes\n"
        "$Elements\n1 2 1 2\n1 4 1 2\n1 1 2\n2 2 3\n$EndElements\n"
        "$GhostElements\n2 3\n1 2 2\n2 1\n1 3 1\n2\n$EndGhostElements\n"
    )
    mesh = _engines()[engine](str(path))

    def text(name):
        return bytes(np.asarray(mesh.field_data[f"gmsh:section:{name}"], np.uint8))

    assert text("GhostElements") == b"2\n1 1 1 2\n2 1 2 2 3\n"
    assert text("PartitionedEntities") == (
        b"2\n1\n9 1\n1 1 0 0\n3 0 1 1 1 0 0 0 0 \n4 1 1 2 1 2 0 0 0 1 0 0 1 8 1 3 \n"
    )
    assert [list(g) for g in mesh.cell_data["partition:ghost"]] == [[1, 1]]


@pytest.mark.parametrize("binary", [False, True])
def test_gmsh_reads_the_42_file(tmp_path, binary):
    """Gmsh 5's own reading of the polytopes and their data, where it is installed."""
    gmsh = pytest.importorskip("gmsh")
    if int(gmsh.__version__.split(".")[0]) < 5:
        pytest.skip("format 4.2 needs Gmsh 5")
    path = tmp_path / "a.msh"
    meshioplusplus.write(path, _polytope_mesh(), file_format="gmsh", binary=binary)
    gmsh.initialize(["", "-v", "2"])
    try:
        gmsh.open(str(path))
        tags, nodes, sizes = gmsh.model.mesh.getPolygons()[:3]
        assert list(tags) == [1, 2]
        assert list(sizes) == [4, 3]
        assert len(nodes) == 7
        tags, faces = gmsh.model.mesh.getPolyhedra()[:2]
        assert list(tags) == [4]
        assert list(faces) == [6]
        for view in gmsh.view.getTags():
            kind, tags, data, _, _ = gmsh.view.getModelData(view, 0)
            if kind == "ElementData":
                assert list(tags) == [1, 2, 3, 4]
                assert [list(row) for row in data] == [[1], [2], [3], [4]]
    finally:
        gmsh.finalize()
