import pathlib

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
        helpers.tri_mesh_2d,
        helpers.quad_mesh,
        helpers.tri_quad_mesh,
        helpers.tet_mesh,
        helpers.hex_mesh,
        helpers.add_cell_data(helpers.tri_mesh, [("medit:ref", (), int)]),
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.medit.write, meshioplusplus.medit.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.mesh")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.mesh")
    # same for binary files
    helpers.generic_io(tmp_path / "test.meshb")
    helpers.generic_io(tmp_path / "test.0.meshb")


# same tests with ugrid format files converted with UGC from
# https://www.simcenter.msstate.edu/


@pytest.mark.parametrize(
    "filename, ref_num_points, ref_num_triangle, ref_num_quad, ref_num_wedge, ref_num_tet, ref_num_hex, ref_tag_counts",
    [
        (
            "sphere_mixed.1.meshb",
            3270,
            864,
            0,
            3024,
            9072,
            0,
            {1: 432, 2: 216, 3: 216},
        ),
        ("hch_strct.4.meshb", 306, 12, 178, 96, 0, 144, {1: 15, 2: 15, 3: 160}),
        ("hch_strct.4.be.meshb", 306, 12, 178, 96, 0, 144, {1: 15, 2: 15, 3: 160}),
        ("cube86.mesh", 39, 72, 0, 0, 86, 0, {1: 14, 2: 14, 3: 14, 4: 8, 5: 14, 6: 8}),
    ],
)
def test_reference_file(
    filename,
    ref_num_points,
    ref_num_triangle,
    ref_num_quad,
    ref_num_wedge,
    ref_num_tet,
    ref_num_hex,
    ref_tag_counts,
):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "medit" / filename

    mesh = meshioplusplus.read(filename)
    assert mesh.points.shape[0] == ref_num_points
    assert mesh.points.shape[1] == 3

    medit_meshio_id = {
        "triangle": None,
        "quad": None,
        "tetra": None,
        "pyramid": None,
        "wedge": None,
        "hexahedron": None,
    }

    for i, cell_block in enumerate(mesh.cells):
        if cell_block.type in medit_meshio_id:
            medit_meshio_id[cell_block.type] = i

    # validate element counts
    if ref_num_triangle > 0:
        c = mesh.cells[medit_meshio_id["triangle"]]
        assert c.data.shape == (ref_num_triangle, 3)
    else:
        assert medit_meshio_id["triangle"] is None

    if ref_num_quad > 0:
        c = mesh.cells[medit_meshio_id["quad"]]
        assert c.data.shape == (ref_num_quad, 4)
    else:
        assert medit_meshio_id["quad"] is None

    if ref_num_tet > 0:
        c = mesh.cells[medit_meshio_id["tetra"]]
        assert c.data.shape == (ref_num_tet, 4)
    else:
        assert medit_meshio_id["tetra"] is None

    if ref_num_wedge > 0:
        c = mesh.cells[medit_meshio_id["wedge"]]
        assert c.data.shape == (ref_num_wedge, 6)
    else:
        assert medit_meshio_id["wedge"] is None

    if ref_num_hex > 0:
        c = mesh.cells[medit_meshio_id["hexahedron"]]
        assert c.data.shape == (ref_num_hex, 8)
    else:
        assert medit_meshio_id["hexahedron"] is None

    # validate boundary tags

    # gather tags
    all_tags = []
    for k, c in enumerate(mesh.cells):
        if c.type not in ["triangle", "quad"]:
            continue
        all_tags.append(mesh.cell_data["medit:ref"][k])

    all_tags = np.concatenate(all_tags)

    # validate against known values
    unique, counts = np.unique(all_tags, return_counts=True)
    tags = dict(zip(unique, counts))
    assert tags.keys() == ref_tag_counts.keys()
    for key in tags.keys():
        assert tags[key] == ref_tag_counts[key]


# --- malformed-input / error-path coverage (Python reference reader) ---
# These drive the reader's explicit `raise ReadError` branches directly, since
# the C++ core (tried first by the shim) may accept some malformed files.
from meshioplusplus.medit._medit import read as _medit_py_read  # noqa: E402


def test_medit_vertices_before_version_raises(tmp_path):
    p = tmp_path / "bad.mesh"
    p.write_text("Dimension 3\nVertices\n1\n0 0 0 0\n")
    with pytest.raises(meshioplusplus.ReadError):
        _medit_py_read(str(p))


def test_medit_non_alpha_keyword_raises(tmp_path):
    p = tmp_path / "bad.mesh"
    p.write_text("123 456\n")
    with pytest.raises(meshioplusplus.ReadError):
        _medit_py_read(str(p))


@pytest.mark.parametrize("engine", ["core", "python"])
def test_missing_dimension_is_inferred(engine):
    # FEconv writes no `Dimension` keyword (tools/gen_feconv_quirk_fixtures.py).
    from meshioplusplus import _core

    path = (
        pathlib.Path(__file__).resolve().parent
        / "meshes"
        / "medit"
        / "no_dimension.mesh"
    )
    mesh = (
        _core.medit_read_ascii(str(path)) if engine == "core" else _medit_py_read(path)
    )
    assert mesh.points.shape == (5, 3)
    np.testing.assert_array_equal(mesh.points[4], [1, 1, 1])
    tetra = [c for c in mesh.cells if c.type == "tetra"]
    np.testing.assert_array_equal(tetra[0].data, [[0, 1, 2, 3], [1, 4, 2, 3]])
    np.testing.assert_array_equal(mesh.cell_data["medit:ref"][0], [1, 2])


def test_medit_file_ending_inside_vertices_raises(tmp_path):
    # No `Dimension` and nothing after the vertex count: the blank-line skip
    # used to spin for ever on readline()'s "" at EOF.
    p = tmp_path / "truncated.mesh"
    p.write_text("MeshVersionFormatted 2\nVertices\n3\n\n")
    with pytest.raises(meshioplusplus.ReadError, match="ends inside"):
        _medit_py_read(str(p))


_KEYWORD_FILE = """MeshVersionFormatted 2
Dimension 3

Vertices
4
0 0 0 1
1 0 0 1
0 1 0 1
0 0 1 1

Edges
3
1 2 1
2 3 1
3 1 1

Triangles
1
1 2 3 1

Corners
2
1
3

RequiredVertices
1
2

Ridges
2
1
3

RequiredEdges
1
2

RequiredTriangles
1
1

End
"""


@pytest.mark.parametrize("engine", ["core", "python"])
def test_keyword_id_lists_are_regions_and_come_back(engine, tmp_path):
    """Roadmap 3.3.9: Corners, Ridges and the Required* lists are kept."""
    from meshioplusplus import _core
    from meshioplusplus.medit import _medit

    path = tmp_path / "keywords.mesh"
    path.write_text(_KEYWORD_FILE)
    read = _core.medit_read_ascii if engine == "core" else _medit.read
    mesh = read(str(path))
    regions = {r.name: (r.kind, list(r.entries)) for r in mesh.regions}
    assert regions == {
        "medit:Corners": ("point", [0, 2]),
        "medit:RequiredVertices": ("point", [1]),
        "medit:Ridges": ("cell", [0, 2]),
        "medit:RequiredEdges": ("cell", [1]),
        "medit:RequiredTriangles": ("cell", [3]),
    }

    # Written back (by either engine), they are read back the same by both.
    out = tmp_path / "again.mesh"
    write = _core.medit_write_ascii if engine == "core" else _medit.write
    write(str(out), mesh)
    for reader in (_core.medit_read_ascii, _medit.read):
        again = reader(str(out))
        assert {r.name: list(r.entries) for r in again.regions} == {
            n: e for n, (_, e) in regions.items()
        }


# -- binary, both engines ------------------------------------------------------

import glob  # noqa: E402

from meshioplusplus import _core  # noqa: E402
from meshioplusplus.medit import _medit as py_medit  # noqa: E402

BINARY = sorted(
    glob.glob(str(pathlib.Path(__file__).parent / "meshes" / "medit" / "*.meshb"))
)


def _same(a, b):
    np.testing.assert_array_equal(a.points, b.points)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)
    np.testing.assert_array_equal(a.point_data["medit:ref"], b.point_data["medit:ref"])
    for x, y in zip(a.cell_data["medit:ref"], b.cell_data["medit:ref"]):
        np.testing.assert_array_equal(x, y)


@pytest.mark.parametrize("path", BINARY)
def test_binary_engines_read_and_write_the_same(tmp_path, path):
    core, twin = _core.medit_read_binary(path), py_medit.read(path)
    _same(core, twin)
    _core.medit_write_binary(str(tmp_path / "c.meshb"), core)
    py_medit.write_binary_file(str(tmp_path / "p.meshb"), core)
    assert (tmp_path / "c.meshb").read_bytes() == (tmp_path / "p.meshb").read_bytes()
    _same(meshioplusplus.read(tmp_path / "c.meshb"), core)


def _lists_mesh(refs):
    mesh = meshioplusplus.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]]),
        [
            ("triangle", np.array([[0, 1, 2], [0, 2, 3]])),
            ("line", np.array([[0, 1], [1, 2]])),
        ],
    )
    mesh.point_data["medit:ref"] = np.array([1, 2, 3, 4])
    mesh.cell_data["medit:ref"] = [np.array([5, 6]), np.array(refs)]
    mesh.regions = [
        meshioplusplus.Region("medit:Corners", "point", np.array([0, 2])),
        meshioplusplus.Region("medit:Ridges", "cell", np.array([2, 3])),
        meshioplusplus.Region("medit:RequiredTriangles", "cell", np.array([1])),
    ]
    return mesh


@pytest.mark.parametrize("refs", [[7, 8], [7, 2**40]])
def test_binary_id_lists_and_wide_integers(tmp_path, refs):
    mesh = _lists_mesh(refs)
    _core.medit_write_binary(str(tmp_path / "c.meshb"), mesh)
    py_medit.write_binary_file(str(tmp_path / "p.meshb"), mesh)
    data = (tmp_path / "c.meshb").read_bytes()
    assert data == (tmp_path / "p.meshb").read_bytes()
    assert int.from_bytes(data[4:8], "little") == (4 if refs[1] > 2**31 else 3)
    for read in (_core.medit_read_binary, py_medit.read):
        back = read(str(tmp_path / "c.meshb"))
        assert {r.name: r.entries.tolist() for r in back.regions} == {
            "medit:Corners": [0, 2],
            "medit:Ridges": [2, 3],
            "medit:RequiredTriangles": [1],
        }
        np.testing.assert_array_equal(back.cell_data["medit:ref"][1], refs)


def test_binary_refusals(tmp_path):
    raw = tmp_path / "ok.meshb"
    _core.medit_write_binary(str(raw), _lists_mesh([7, 8]))
    data = raw.read_bytes()
    for cut in (10, 40, 100):
        (tmp_path / "t.meshb").write_bytes(data[:cut])
        for read in (_core.medit_read_binary, py_medit.read):
            with pytest.raises(meshioplusplus.ReadError):
                read(str(tmp_path / "t.meshb"))
    (tmp_path / "bad.meshb").write_bytes(b"\x07\x00\x00\x00" + data[4:])
    for read in (_core.medit_read_binary, py_medit.read):
        with pytest.raises(meshioplusplus.ReadError, match="nvalid code"):
            read(str(tmp_path / "bad.meshb"))


# --- High-order elements (libMeshb's P2/P3 keywords) ----------------------------


def _high_order_mesh():
    rng = np.random.default_rng(3)
    cells = []
    for cell_type in (
        "triangle",
        "line3",
        "line4",
        "triangle6",
        "triangle10",
        "tetra10",
    ):
        n = meshioplusplus._common.num_nodes_per_cell[cell_type]
        cells.append((cell_type, np.array([np.arange(n), np.arange(2, n + 2)])))
    mesh = meshioplusplus.Mesh(rng.random((12, 3)), cells)
    mesh.point_data["medit:ref"] = np.arange(12) + 1
    mesh.cell_data["medit:ref"] = [np.array([2 * k + 1, 2 * k + 2]) for k in range(6)]
    return mesh


_WRITE = {
    ("core", "mesh"): _core.medit_write_ascii,
    ("core", "meshb"): _core.medit_write_binary,
    ("python", "mesh"): lambda p, m: py_medit.write(p, m),
    ("python", "meshb"): lambda p, m: py_medit.write(p, m),
}
_READ = {
    ("core", "mesh"): _core.medit_read_ascii,
    ("core", "meshb"): _core.medit_read_binary,
    ("python", "mesh"): py_medit.read,
    ("python", "meshb"): py_medit.read,
}


@pytest.mark.parametrize("ext", ["mesh", "meshb"])
@pytest.mark.parametrize("writer", ["core", "python"])
@pytest.mark.parametrize("reader", ["core", "python"])
def test_high_order_elements_round_trip(tmp_path, ext, writer, reader):
    mesh = _high_order_mesh()
    path = str(tmp_path / f"ho.{ext}")
    _WRITE[writer, ext](path, mesh)
    back = _READ[reader, ext](path)
    # The ASCII core writer groups sections by type; compare by type.
    got = {c.type: c.data for c in back.cells}
    assert sorted(got) == sorted(c.type for c in mesh.cells)
    for c in mesh.cells:
        np.testing.assert_array_equal(got[c.type], c.data)


def test_high_order_binary_is_byte_identical(tmp_path):
    mesh = _high_order_mesh()
    _core.medit_write_binary(str(tmp_path / "c.meshb"), mesh)
    py_medit.write_binary_file(str(tmp_path / "p.meshb"), mesh)
    assert (tmp_path / "c.meshb").read_bytes() == (tmp_path / "p.meshb").read_bytes()


@pytest.mark.parametrize("writer", ["core", "python"])
def test_the_writers_state_the_node_order(tmp_path, writer):
    path = str(tmp_path / "ho.mesh")
    _WRITE[writer, "mesh"](path, _high_order_mesh())
    text = pathlib.Path(path).read_text()
    assert (
        "TrianglesP3Ordering\n10\n3 0 0\n0 3 0\n0 0 3\n2 1 0\n1 2 0\n0 2 1\n0 1 2\n"
        "1 0 2\n2 0 1\n1 1 1\n"
    ) in text
    assert "EdgesP3Ordering\n4\n0\n3\n1\n2\n" in text
    assert text.count("TetrahedraP2Ordering") == 1
    # A linear mesh is written as before: no ordering at all.
    _WRITE[writer, "mesh"](path, helpers.tri_mesh)
    assert "Ordering" not in pathlib.Path(path).read_text()


_VERTS = "Vertices\n6\n" + "".join(f"{i} 0 0 1\n" for i in range(6))


def _p2_file(tmp_path, ordering):
    """One TrianglesP2 element whose file node order puts m01 first."""
    text = "MeshVersionFormatted 2\nDimension 3\n" + _VERTS
    # meshio order (v0 v1 v2 m01 m12 m20) = nodes 1 2 3 4 5 6; the file lists
    # m01 v0 v1 v2 m12 m20.
    text += "TrianglesP2\n1\n4 1 2 3 5 6 7\n"
    if ordering is not None:
        text += f"TrianglesP2Ordering\n{len(ordering)}\n"
        text += "".join(" ".join(map(str, t)) + "\n" for t in ordering)
    p = tmp_path / "p2.mesh"
    p.write_text(text + "End\n")
    return str(p)


@pytest.mark.parametrize("reader", ["core", "python"])
def test_a_file_s_node_order_is_honoured(tmp_path, reader):
    # The ordering section comes after the elements it orders.
    ordering = [(1, 1, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 1)]
    back = _READ[reader, "mesh"](_p2_file(tmp_path, ordering))
    np.testing.assert_array_equal(back.cells[0].data, [[0, 1, 2, 3, 4, 5]])
    # With no ordering, meshio's order (libMeshb's own TrianglesP2 order).
    back = _READ[reader, "mesh"](_p2_file(tmp_path, None))
    np.testing.assert_array_equal(back.cells[0].data, [[3, 0, 1, 2, 4, 5]])


@pytest.mark.parametrize("reader", ["core", "python"])
@pytest.mark.parametrize(
    "ordering",
    [
        [(1, 1, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 1, 0)],  # twice
        [(1, 1, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (3, 0, 0)],  # degree
        [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (0, 1, 1)],  # a node short
    ],
)
def test_a_bad_node_order_is_refused(tmp_path, reader, ordering):
    with pytest.raises(meshioplusplus.ReadError, match="TrianglesP2Ordering"):
        _READ[reader, "mesh"](_p2_file(tmp_path, ordering))


@pytest.mark.parametrize("reader", ["core", "python"])
def test_a_bad_binary_node_order_is_refused(tmp_path, reader):
    mesh = meshioplusplus.Mesh(
        np.random.default_rng(0).random((6, 3)), [("triangle6", np.arange(6)[None])]
    )
    path = tmp_path / "p2.meshb"
    _core.medit_write_binary(str(path), mesh)
    data = bytearray(path.read_bytes())
    # The ordering's first tuple (2, 0, 0) becomes (0, 2, 0), listed twice.
    at = data.find(np.array([2, 0, 0, 0, 2, 0], "<i4").tobytes())
    assert at > 0
    data[at : at + 12] = np.array([0, 2, 0], "<i4").tobytes()
    path.write_bytes(bytes(data))
    with pytest.raises(meshioplusplus.ReadError, match="TrianglesP2Ordering"):
        _READ[reader, "meshb"](str(path))


def test_the_core_ascii_writer_says_what_it_drops(tmp_path, capfd):
    mesh = meshioplusplus.Mesh(
        np.random.default_rng(0).random((8, 3)), [("quad8", np.arange(8)[None])]
    )
    _core.medit_write_ascii(str(tmp_path / "q.mesh"), mesh)
    assert "doesn't know quad8 cells" in capfd.readouterr().err


_NORMALS = """MeshVersionFormatted 2
Dimension 3

Vertices
3
0 0 0 1
1 0 0 1
0 1 0 1

Triangles
1
1 2 3 1

Normals
2
0 0 1
0 0 -1

NormalAtVertices
3
1 1
2 1
3 2

End
"""


def test_normals_round_trip(tmp_path):
    path = tmp_path / "n.mesh"
    path.write_text(_NORMALS)
    mesh = meshioplusplus.read(path)
    expected = np.array([[0, 0, 1], [0, 0, 1], [0, 0, -1]], dtype=float)
    assert np.array_equal(mesh.point_data["medit:normal"], expected)
    out = tmp_path / "o.mesh"
    meshioplusplus.write(out, mesh)
    back = meshioplusplus.read(out)
    assert np.array_equal(back.point_data["medit:normal"], expected)


def test_normals_core_and_python_agree(tmp_path):
    path = tmp_path / "n.mesh"
    path.write_text(_NORMALS)
    core = meshioplusplus.read(path)
    py = _medit_py_read(path)
    assert np.array_equal(
        core.point_data["medit:normal"], py.point_data["medit:normal"]
    )


_TANGENTS = """MeshVersionFormatted 2
Dimension 3

Vertices
3
0 0 0 1
1 0 0 1
0 1 0 1

Tangents
2
1 0 0
0 1 0

TangentAtVertices
2
1 1
3 2

Edges
1
1 2 1

End
"""


def test_tangents_round_trip(tmp_path):
    path = tmp_path / "t.mesh"
    path.write_text(_TANGENTS)
    mesh = meshioplusplus.read(path)
    nan = np.nan
    expected = np.array([[1, 0, 0], [nan, nan, nan], [0, 1, 0]], dtype=float)
    assert np.array_equal(mesh.point_data["medit:tangent"], expected, equal_nan=True)
    # The block after the tangents is still read: they are no longer skipped
    # by a token count that fell short of their rows.
    assert [b.type for b in mesh.cells] == ["line"]
    out = tmp_path / "o.mesh"
    meshioplusplus.write(out, mesh)
    back = meshioplusplus.read(out)
    assert np.array_equal(back.point_data["medit:tangent"], expected, equal_nan=True)


def test_tangents_core_and_python_agree(tmp_path):
    path = tmp_path / "t.mesh"
    path.write_text(_TANGENTS)
    core = _core.medit_read_ascii(str(path))
    py = _medit_py_read(path)
    assert np.array_equal(
        core.point_data["medit:tangent"],
        py.point_data["medit:tangent"],
        equal_nan=True,
    )
    assert [b.type for b in core.cells] == [b.type for b in py.cells]


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize(
    "keyword, bad_pair, message",
    [
        ("Tangents", "9 1", "TangentAtVertices names a vertex or tangent"),
        ("Tangents", "1 9", "TangentAtVertices names a vertex or tangent"),
        ("Normals", "9 1", "NormalAtVertices names a vertex or normal"),
    ],
)
def test_vertex_vectors_out_of_range_is_refused(
    tmp_path, engine, keyword, bad_pair, message
):
    at = "NormalAtVertices" if keyword == "Normals" else "TangentAtVertices"
    path = tmp_path / "bad.mesh"
    path.write_text(
        "MeshVersionFormatted 2\nDimension 3\n\nVertices\n2\n0 0 0 1\n1 0 0 1\n\n"
        f"{keyword}\n1\n0 0 1\n\n{at}\n1\n{bad_pair}\n\nEnd\n"
    )
    read = (
        (lambda p: _core.medit_read_ascii(str(p)))
        if engine == "core"
        else _medit_py_read
    )
    with pytest.raises(meshioplusplus.ReadError, match=message):
        read(path)


def test_tangents_and_normals_coexist(tmp_path):
    path = tmp_path / "nt.mesh"
    path.write_text(
        _TANGENTS.replace(
            "Edges\n1\n1 2 1\n",
            "Normals\n1\n0 0 1\n\nNormalAtVertices\n3\n1 1\n2 1\n3 1\n\nEdges\n1\n1 2 1\n",
        )
    )
    for mesh in (_core.medit_read_ascii(str(path)), _medit_py_read(path)):
        assert mesh.point_data["medit:normal"].shape == (3, 3)
        assert mesh.point_data["medit:tangent"].shape == (3, 3)
        assert not np.isnan(mesh.point_data["medit:normal"]).any()


def _meshb_with_vectors():
    """A version-2 ``.meshb`` laid out by hand from libMeshb's keyword table
    (``libmeshb8.h``: GmfNormalAtVertices 20, GmfTangents 59, GmfNormals 60,
    GmfTangentAtVertices 61; rows ``dr``, pairs ``ii``): 4-byte integers and
    positions, 8-byte reals, three vertices, normals on 1 and 3, a tangent on 2."""
    import struct

    out = bytearray(struct.pack("<iiiii", 1, 2, 3, 20, 3))

    def section(code, count, body):
        nxt = len(out) + 4 + 4 + 4 + len(body)
        out.extend(struct.pack("<iii", code, nxt, count))
        out.extend(body)

    verts = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    section(4, 3, b"".join(struct.pack("<dddi", *v, 1) for v in verts))
    section(60, 2, struct.pack("<dddddd", 0, 0, 1, 0.6, 0, 0.8))
    section(20, 2, struct.pack("<iiii", 1, 2, 3, 1))
    section(59, 1, struct.pack("<ddd", 1, 0, 0))
    section(61, 1, struct.pack("<ii", 2, 1))
    out.extend(struct.pack("<ii", 54, 0))
    return bytes(out)


@pytest.mark.parametrize("engine", ["core", "python"])
def test_meshb_vertex_vectors_are_read(tmp_path, engine):
    from meshioplusplus import _core
    from meshioplusplus.medit import _medit

    path = tmp_path / "v.meshb"
    path.write_bytes(_meshb_with_vectors())
    if engine == "core":
        mesh = _core.medit_read_binary(str(path))
    else:
        with open(path, "rb") as f:
            mesh = _medit.read_binary_buffer(f)
    nan = np.nan
    assert np.array_equal(
        mesh.point_data["medit:normal"],
        [[0.6, 0, 0.8], [nan, nan, nan], [0, 0, 1]],
        equal_nan=True,
    )
    assert np.array_equal(
        mesh.point_data["medit:tangent"],
        [[nan, nan, nan], [1, 0, 0], [nan, nan, nan]],
        equal_nan=True,
    )


def test_meshb_vertex_vectors_round_trip_and_engines_agree(tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.medit import _medit

    path = tmp_path / "nt.mesh"
    path.write_text(
        _TANGENTS.replace(
            "Edges\n1\n1 2 1\n",
            "Normals\n1\n0 0 1\n\nNormalAtVertices\n2\n1 1\n3 1\n\nEdges\n1\n1 2 1\n",
        )
    )
    mesh = _core.medit_read_ascii(str(path))
    c, p = tmp_path / "c.meshb", tmp_path / "p.meshb"
    _core.medit_write_binary(str(c), mesh)
    _medit.write_binary_file(str(p), mesh)
    assert c.read_bytes() == p.read_bytes()
    for back in (meshioplusplus.read(c), _medit_py_read(str(p))):
        for key in ("medit:normal", "medit:tangent"):
            assert np.array_equal(
                back.point_data[key], mesh.point_data[key], equal_nan=True
            )
        assert [b.type for b in back.cells] == ["line"]


def test_meshb_vertex_vectors_out_of_range_is_refused(tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.medit import _medit

    data = bytearray(_meshb_with_vectors())
    # The first NormalAtVertices pair names vertex 9.
    k = data.index(bytes([20, 0, 0, 0]), 20)
    data[k + 12 : k + 16] = (9).to_bytes(4, "little")
    path = tmp_path / "bad.meshb"
    path.write_bytes(bytes(data))
    with pytest.raises(meshioplusplus.ReadError, match="NormalAtVertices"):
        _core.medit_read_binary(str(path))
    with pytest.raises(meshioplusplus.ReadError, match="NormalAtVertices"):
        with open(path, "rb") as f:
            _medit.read_binary_buffer(f)
