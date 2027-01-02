"""
Tests for the OpenFOAM polyMesh reader.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus._data_average import _FACES
from meshioplusplus.openfoam._openfoam import (
    _build_boundary_cells,
    _build_boundary_polygons,
    _build_hexahedron,
    _build_polyhedra,
    _build_pyramid,
    _build_tetra,
    _build_volume_cells,
    _build_wedge,
    _cell_faces_csr,
    _data_start,
    _detect_format,
    _match_top,
    _node_adjacency,
    _outward_faces,
    _parse_boundary,
    _parse_faces_ascii,
    _parse_int_list_ascii,
    _parse_points_ascii,
    _read_binary_faces,
    _read_binary_labels,
    _read_binary_points,
    _read_faces,
    _read_foam_lines,
    _read_int_list,
    _read_points,
    _reconstruct_cell,
    _resolve_polymesh,
    _strip_comments,
    _triple,
    read,
)

# ---------------------------------------------------------------------------
# Shared header templates
# ---------------------------------------------------------------------------

ASCII_HEADER = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""

BINARY_HEADER = """FoamFile
{{
    version     2.0;
    format      binary;
    arch        "LSB;label={lab};scalar={sca}";
    class       {cls};
    object      {obj};
}}
"""


def _write_ascii_points(path: Path, points: np.ndarray) -> None:
    lines = [ASCII_HEADER.format(cls="vectorField", obj="points")]
    lines.append(f"{len(points)}")
    lines.append("(")
    for p in points:
        lines.append(f"({p[0]} {p[1]} {p[2]})")
    lines.append(")")
    path.write_text("\n".join(lines))


def _write_ascii_faces(path: Path, faces: list[list[int]]) -> None:
    lines = [ASCII_HEADER.format(cls="faceList", obj="faces")]
    lines.append(f"{len(faces)}")
    lines.append("(")
    for f in faces:
        lines.append(f"{len(f)}({' '.join(map(str, f))})")
    lines.append(")")
    path.write_text("\n".join(lines))


def _write_ascii_labels(path: Path, labels: list[int], obj: str = "owner") -> None:
    lines = [ASCII_HEADER.format(cls="labelList", obj=obj)]
    lines.append(f"{len(labels)}")
    lines.append("(")
    for v in labels:
        lines.append(str(v))
    lines.append(")")
    path.write_text("\n".join(lines))


def _write_ascii_boundary(path: Path, patches: dict) -> None:
    lines = [ASCII_HEADER.format(cls="polyBoundaryMesh", obj="boundary")]
    lines.append(f"{len(patches)}")
    lines.append("(")
    for name, info in patches.items():
        lines.append(f"    {name}")
        lines.append("    {")
        lines.append(f"        type        {info['type']};")
        lines.append(f"        nFaces      {info['nFaces']};")
        lines.append(f"        startFace   {info['startFace']};")
        lines.append("    }")
    lines.append(")")
    path.write_text("\n".join(lines))


@pytest.fixture
def hex_cube_data():
    """A single hexahedral cell bounded by 6 quad faces."""
    points = np.array(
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

    faces = [
        [0, 3, 2, 1],  # bottom  (z=0)
        [4, 5, 6, 7],  # top     (z=1)
        [0, 1, 5, 4],  # front   (y=0)
        [2, 3, 7, 6],  # back    (y=1)
        [1, 2, 6, 5],  # right   (x=1)
        [0, 4, 7, 3],  # left    (x=0)
    ]
    owner: list[int] = [0] * 6
    neighbour: list[int] = []
    boundary = {
        "bottom": {"type": "wall", "nFaces": 1, "startFace": 0},
        "top": {"type": "wall", "nFaces": 1, "startFace": 1},
        "sides": {"type": "wall", "nFaces": 4, "startFace": 2},
    }
    return points, faces, owner, neighbour, boundary


@pytest.fixture
def case_dir(tmp_path, hex_cube_data):
    """Minimal single-hex case written to a temporary directory."""
    points, faces, owner, neighbour, boundary = hex_cube_data
    poly = tmp_path / "constant" / "polyMesh"
    poly.mkdir(parents=True)
    _write_ascii_points(poly / "points", points)
    _write_ascii_faces(poly / "faces", faces)
    _write_ascii_labels(poly / "owner", owner, "owner")
    _write_ascii_boundary(poly / "boundary", boundary)
    # No neighbour file - all faces are boundary faces
    (tmp_path / "case.foam").write_text("")
    return tmp_path


@pytest.fixture
def multi_region_case_dir(tmp_path, hex_cube_data):
    """A two-region case: `constant/fluid/polyMesh` and `constant/solid/polyMesh`.

    Roadmap §1 tier B2 (v11.4.0): multi-region case selection.
    """
    points, faces, owner, neighbour, boundary = hex_cube_data
    for region in ("fluid", "solid"):
        poly = tmp_path / "constant" / region / "polyMesh"
        poly.mkdir(parents=True)
        _write_ascii_points(poly / "points", points)
        _write_ascii_faces(poly / "faces", faces)
        _write_ascii_labels(poly / "owner", owner, "owner")
        _write_ascii_boundary(poly / "boundary", boundary)
    (tmp_path / "constant" / "regionProperties").write_text(
        "FoamFile\n{\n}\nregions\n(\n);\n"
    )
    (tmp_path / "case.foam").write_text("")
    return tmp_path


class TestStripComments:
    def test_block_comment(self):
        assert _strip_comments("a /* foo */ b") == "a  b"

    def test_line_comment(self):
        assert _strip_comments("a // foo\nb").strip() == "a \nb"

    def test_multiline_block(self):
        assert _strip_comments("a /* foo\nbar */ c") == "a  c"

    def test_no_comments(self):
        assert _strip_comments("hello") == "hello"

    def test_adjacent_block_comments(self):
        assert _strip_comments("/*a*//*b*/x") == "x"

    def test_empty_string(self):
        assert _strip_comments("") == ""


class TestReadFoamLines:
    """Tests for the _read_foam_lines dispatcher."""

    def test_strips_comments_and_header(self, tmp_path):
        path = tmp_path / "f"
        path.write_text(
            ASCII_HEADER.format(cls="x", obj="y") + "\n// comment\n3\n(\na\nb\nc\n)\n"
        )
        lines = _read_foam_lines(path)
        # Header and comment must be gone; data lines must survive
        assert all("FoamFile" not in l for l in lines)
        assert all("//" not in l for l in lines)
        assert any("3" in l for l in lines)

    def test_returns_list_of_strings(self, tmp_path):
        path = tmp_path / "f"
        path.write_text(ASCII_HEADER.format(cls="x", obj="y") + "\n5\n")
        result = _read_foam_lines(path)
        assert isinstance(result, list)
        assert all(isinstance(l, str) for l in result)


class TestParsePointsAscii:
    def test_basic(self):
        lines = [
            "3",
            "(",
            "(0 0 0)",
            "(1.0 2.0 3.0)",
            "(-1 -2 -3.5e-1)",
            ")",
        ]
        pts = _parse_points_ascii(lines)
        assert pts.shape == (3, 3)
        np.testing.assert_allclose(pts[1], [1.0, 2.0, 3.0])
        np.testing.assert_allclose(pts[2], [-1, -2, -0.35])

    def test_empty(self):
        pts = _parse_points_ascii(["0", "(", ")"])
        assert pts.shape == (0,)

    def test_scientific_notation(self):
        lines = ["1", "(", "(1e2 -3.0e-1 0)", ")"]
        pts = _parse_points_ascii(lines)
        np.testing.assert_allclose(pts[0], [100.0, -0.3, 0.0])

    def test_malformed_line_skipped(self):
        # A line with only 2 numbers should be silently skipped
        lines = ["1", "(", "(1 2)", ")"]
        pts = _parse_points_ascii(lines)
        assert len(pts) == 0


class TestParseFacesAscii:
    def test_basic(self):
        lines = ["2", "(", "3(0 1 2)", "4(0 1 2 3)", ")"]
        faces = _parse_faces_ascii(lines)
        assert faces == [[0, 1, 2], [0, 1, 2, 3]]

    def test_with_spaces(self):
        lines = ["1", "(", "3 (10 20 30)", ")"]
        faces = _parse_faces_ascii(lines)
        assert faces == [[10, 20, 30]]

    def test_pentagon(self):
        lines = ["1", "(", "5(0 1 2 3 4)", ")"]
        faces = _parse_faces_ascii(lines)
        assert faces == [[0, 1, 2, 3, 4]]

    def test_empty_block(self):
        lines = ["0", "(", ")"]
        faces = _parse_faces_ascii(lines)
        assert faces == []


class TestParseIntListAscii:
    def test_basic(self):
        lines = ["3", "(", "0", "1", "2", ")"]
        arr = _parse_int_list_ascii(lines)
        np.testing.assert_array_equal(arr, [0, 1, 2])

    def test_multi_per_line(self):
        lines = ["4", "(", "0 1 2 3", ")"]
        arr = _parse_int_list_ascii(lines)
        np.testing.assert_array_equal(arr, [0, 1, 2, 3])

    def test_single_value(self):
        lines = ["1", "(", "42", ")"]
        arr = _parse_int_list_ascii(lines)
        np.testing.assert_array_equal(arr, [42])

    def test_empty(self):
        lines = ["0", "(", ")"]
        arr = _parse_int_list_ascii(lines)
        assert len(arr) == 0


class TestParseBoundary:
    def test_basic(self):
        lines = [
            "inlet",
            "{",
            "    type        patch;",
            "    nFaces      10;",
            "    startFace   100;",
            "}",
            "outlet",
            "{",
            "    type        patch;",
            "    nFaces      5;",
            "    startFace   110;",
            "}",
        ]
        patches = _parse_boundary(lines)
        assert "inlet" in patches
        assert "outlet" in patches
        assert patches["inlet"]["nFaces"] == 10
        assert patches["inlet"]["startFace"] == 100
        assert patches["inlet"]["type"] == "patch"
        assert patches["outlet"]["nFaces"] == 5

    def test_empty(self):
        assert _parse_boundary([]) == {}

    def test_wall_type(self):
        lines = [
            "wall1",
            "{",
            "    type wall;",
            "    nFaces 4;",
            "    startFace 20;",
            "}",
        ]
        patches = _parse_boundary(lines)
        assert patches["wall1"]["type"] == "wall"


class TestTriple:
    def test_positive(self):
        a = np.array([1.0, 0, 0])
        b = np.array([0, 1.0, 0])
        c = np.array([0, 0, 1.0])
        assert _triple(a, b, c) == pytest.approx(1.0)

    def test_negative(self):
        a = np.array([1.0, 0, 0])
        b = np.array([0, 0, 1.0])
        c = np.array([0, 1.0, 0])
        assert _triple(a, b, c) == pytest.approx(-1.0)

    def test_zero_for_coplanar(self):
        a = np.array([1.0, 0, 0])
        b = np.array([0, 1.0, 0])
        c = np.array([1.0, 1.0, 0])
        assert _triple(a, b, c) == pytest.approx(0.0)


class TestNodeAdjacency:
    def test_triangle(self):
        adj = _node_adjacency([[0, 1, 2]])
        assert adj[0] == {1, 2}
        assert adj[1] == {0, 2}
        assert adj[2] == {0, 1}

    def test_quad(self):
        adj = _node_adjacency([[0, 1, 2, 3]])
        assert 1 in adj[0] and 3 in adj[0]
        assert 0 in adj[1] and 2 in adj[1]

    def test_two_triangles_sharing_edge(self):
        adj = _node_adjacency([[0, 1, 2], [1, 2, 3]])
        assert 3 in adj[1]
        assert 3 in adj[2]


class TestCellFacesCsr:
    def test_internal_and_boundary(self):
        owner = np.array([0, 0, 1])
        neighbour = np.array([1])  # only the first face is internal
        cf = _cell_faces_csr(2, owner, neighbour)
        assert set(cf[0].tolist()) == {0, 1}
        assert set(cf[1].tolist()) == {0, 2}

    def test_with_negative_neighbour(self):
        # Face order within a cell is not meaningful; compare as sets.
        owner = np.array([0, 0, 1])
        neighbour = np.array([1, -1, -1])
        cf = _cell_faces_csr(2, owner, neighbour)
        assert set(cf[0].tolist()) == {0, 1}
        assert set(cf[1].tolist()) == {0, 2}

    def test_all_boundary(self):
        owner = np.array([0, 0, 0])
        neighbour = np.array([], dtype=int)
        cf = _cell_faces_csr(1, owner, neighbour)
        assert set(cf[0].tolist()) == {0, 1, 2}

    def test_two_cells_no_shared_face(self):
        owner = np.array([0, 0, 1, 1])
        neighbour = np.array([], dtype=int)
        cf = _cell_faces_csr(2, owner, neighbour)
        assert set(cf[0].tolist()) == {0, 1}
        assert set(cf[1].tolist()) == {2, 3}


class TestOutwardFaces:
    def test_owner_unchanged(self):
        faces = [[0, 1, 2], [3, 4, 5]]
        owner = np.array([0, 0])
        result = _outward_faces([0, 1], faces, owner, cell_id=0)
        assert result == [[0, 1, 2], [3, 4, 5]]

    def test_neighbour_reversed(self):
        faces = [[0, 1, 2]]
        owner = np.array([1])  # cell 0 is the neighbour
        result = _outward_faces([0], faces, owner, cell_id=0)
        assert result == [[2, 1, 0]]

    def test_mixed_owner_and_neighbour(self):
        faces = [[0, 1, 2], [3, 4, 5]]
        owner = np.array([0, 1])  # face 0 owned by cell 0, face 1 owned by cell 1
        result = _outward_faces([0, 1], faces, owner, cell_id=0)
        # face 0 : owner == 0 → unchanged
        assert result[0] == [0, 1, 2]
        # face 1 : owner == 1 != 0 → reversed
        assert result[1] == [5, 4, 3]


class TestMatchTop:
    def test_hex_match(self):
        oriented = [
            [0, 1, 2, 3],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ]
        top = _match_top([0, 1, 2, 3], oriented)
        assert top == [4, 5, 6, 7]

    def test_ambiguous_returns_none(self):
        top = _match_top([0, 1, 2, 3], [[0, 1, 2, 3]])
        assert top is None

    def test_wedge_match(self):
        oriented = [
            [0, 1, 2],  # bottom triangle
            [3, 4, 5],  # top triangle
            [0, 1, 4, 3],  # lateral quad
            [1, 2, 5, 4],  # lateral quad
            [2, 0, 3, 5],  # lateral quad
        ]
        top = _match_top([0, 1, 2], oriented)
        assert set(top) == {3, 4, 5}


class TestBuildTetra:
    def test_basic(self):
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
        oriented = [
            [0, 2, 1],
            [0, 1, 3],
            [1, 2, 3],
            [0, 3, 2],
        ]
        conn = _build_tetra(oriented, P)
        assert len(conn) == 4
        assert set(conn) == {0, 1, 2, 3}
        p = [P[i] for i in conn]
        assert _triple(p[1] - p[0], p[2] - p[0], p[3] - p[0]) >= 0

    def test_positive_volume(self):
        """Orientation must always yield positive triple product."""
        P = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]], dtype=float)
        oriented = [[0, 1, 2], [0, 3, 1], [1, 3, 2], [0, 2, 3]]
        conn = _build_tetra(oriented, P)
        p = [P[i] for i in conn]
        assert _triple(p[1] - p[0], p[2] - p[0], p[3] - p[0]) >= 0


class TestBuildPyramid:
    def test_basic(self):
        P = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0.5, 0.5, 1],
            ],
            dtype=float,
        )
        oriented = [
            [0, 3, 2, 1],  # square base (outward = -z)
            [0, 1, 4],
            [1, 2, 4],
            [2, 3, 4],
            [3, 0, 4],
        ]
        conn = _build_pyramid(oriented, P)
        assert len(conn) == 5
        assert set(conn) == {0, 1, 2, 3, 4}

    def test_apex_is_last(self):
        P = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0.5, 0.5, 1],
            ],
            dtype=float,
        )
        oriented = [
            [0, 3, 2, 1],
            [0, 1, 4],
            [1, 2, 4],
            [2, 3, 4],
            [3, 0, 4],
        ]
        conn = _build_pyramid(oriented, P)
        # Apex (node 4) must be last in meshio convention
        assert conn[-1] == 4


class TestBuildWedge:
    def test_basic(self):
        P = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [0.5, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [0.5, 1, 1],
            ],
            dtype=float,
        )
        oriented = [
            [0, 2, 1],  # bottom triangle
            [3, 4, 5],  # top triangle
            [0, 1, 4, 3],
            [1, 2, 5, 4],
            [2, 0, 3, 5],
        ]
        conn = _build_wedge(oriented, P)
        assert conn is not None
        assert len(conn) == 6
        assert set(conn) == {0, 1, 2, 3, 4, 5}

    def test_positive_volume(self):
        P = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [0.5, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [0.5, 1, 1],
            ],
            dtype=float,
        )
        oriented = [
            [0, 2, 1],
            [3, 4, 5],
            [0, 1, 4, 3],
            [1, 2, 5, 4],
            [2, 0, 3, 5],
        ]
        conn = _build_wedge(oriented, P)
        p = [P[i] for i in conn]
        # Positive signed volume
        assert _triple(p[1] - p[0], p[2] - p[0], p[3] - p[0]) >= 0


class TestBuildHexahedron:
    def test_basic(self, hex_cube_data):
        points, faces, *_ = hex_cube_data
        conn = _build_hexahedron(faces, points)
        assert conn is not None
        assert len(conn) == 8
        assert set(conn) == set(range(8))

    def test_positive_volume(self, hex_cube_data):
        points, faces, *_ = hex_cube_data
        conn = _build_hexahedron(faces, points)
        p = [points[i] for i in conn]
        assert _triple(p[1] - p[0], p[3] - p[0], p[4] - p[0]) >= 0

    def test_ambiguous_topology_returns_none(self):
        """Degenerate face list that cannot yield a valid top ring."""
        P = np.zeros((8, 3))
        ambiguous = [[0, 1, 2, 3]] * 6  # every face is identical
        result = _build_hexahedron(ambiguous, P)
        assert result is None


class TestReconstructCell:
    def test_hex(self, hex_cube_data):
        points, faces, *_ = hex_cube_data
        mtype, conn = _reconstruct_cell(faces, points)
        assert mtype == "hexahedron"
        assert len(conn) == 8
        assert set(conn) == set(range(8))

    def test_tetra(self):
        P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
        oriented = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]]
        mtype, conn = _reconstruct_cell(oriented, P)
        assert mtype == "tetra"
        assert len(conn) == 4

    def test_wedge(self):
        P = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [0.5, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [0.5, 1, 1],
            ],
            dtype=float,
        )
        oriented = [
            [0, 2, 1],
            [3, 4, 5],
            [0, 1, 4, 3],
            [1, 2, 5, 4],
            [2, 0, 3, 5],
        ]
        mtype, conn = _reconstruct_cell(oriented, P)
        assert mtype == "wedge"
        assert len(conn) == 6

    def test_pyramid(self):
        P = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0.5, 0.5, 1],
            ],
            dtype=float,
        )
        oriented = [
            [0, 3, 2, 1],
            [0, 1, 4],
            [1, 2, 4],
            [2, 3, 4],
            [3, 0, 4],
        ]
        mtype, conn = _reconstruct_cell(oriented, P)
        assert mtype == "pyramid"
        assert len(conn) == 5

    def test_polyhedron_general(self):
        oriented = [[0, 1, 2]] * 7
        P = np.zeros((3, 3))
        mtype, conn = _reconstruct_cell(oriented, P)
        assert mtype == "polyhedron"


class TestBuildBoundaryPolygons:
    def test_groups_by_size(self):
        faces = [[0, 1, 2, 3, 4], [5, 6, 7, 8, 9], [0, 1, 2, 3, 4, 5]]
        tags = [-1, -1, -2]
        cells, tag_arrays = _build_boundary_polygons(faces, tags)
        names = sorted(cb.type for cb in cells)
        assert "polygon5" in names
        assert "polygon6" in names

    def test_single_polygon_type(self):
        faces = [[0, 1, 2, 3, 4]] * 3
        tags = [-1, -1, -2]
        cells, tag_arrays = _build_boundary_polygons(faces, tags)
        assert len(cells) == 1
        assert cells[0].type == "polygon5"
        assert len(cells[0].data) == 3

    def test_tags_preserved(self):
        faces = [[0, 1, 2, 3, 4], [5, 6, 7, 8, 9]]
        tags = [-1, -2]
        _, tag_arrays = _build_boundary_polygons(faces, tags)
        all_tags = np.concatenate(tag_arrays)
        assert -1 in all_tags
        assert -2 in all_tags


class TestBuildPolyhedra:
    def test_grouping(self):
        tet_faces = [[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]]
        poly_cells = [tet_faces, tet_faces]
        cells = _build_polyhedra(poly_cells)
        assert len(cells) == 1
        assert cells[0].type == "polyhedron4"
        assert len(cells[0].data) == 2

    def test_mixed_sizes(self):
        tet_faces = [[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]]
        pyr_faces = [[0, 1, 2, 3], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]
        cells = _build_polyhedra([tet_faces, pyr_faces])
        types = {cb.type for cb in cells}
        assert "polyhedron4" in types
        assert "polyhedron5" in types


class TestBuildVolumeCells:
    def test_single_hex(self, hex_cube_data):
        points, faces, owner, neighbour, _ = hex_cube_data
        owner_arr = np.array(owner)
        neighbour_arr = np.array(neighbour, dtype=int)
        cells = _build_volume_cells(1, faces, owner_arr, neighbour_arr, points)
        hex_blocks = [cb for cb in cells if cb.type == "hexahedron"]
        assert len(hex_blocks) == 1
        assert len(hex_blocks[0].data) == 1

    def test_returns_cell_blocks(self, hex_cube_data):
        points, faces, owner, neighbour, _ = hex_cube_data
        cells = _build_volume_cells(
            1, faces, np.array(owner), np.array(neighbour, dtype=int), points
        )
        from meshioplusplus._mesh import CellBlock

        assert all(isinstance(cb, CellBlock) for cb in cells)

    def test_two_hexes(self):
        """Two hexahedral cells sharing one internal face."""
        points = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [1, 1, 1],
                [0, 1, 1],
                [2, 0, 0],
                [2, 1, 0],
                [2, 0, 1],
                [2, 1, 1],
            ],
            dtype=float,
        )
        faces = [
            [1, 2, 6, 5],  # internal
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [3, 7, 6, 2],
            [0, 4, 7, 3],
            [1, 8, 9, 2],
            [5, 6, 11, 10],
            [1, 5, 10, 8],
            [2, 9, 11, 6],
            [8, 10, 11, 9],
        ]
        owner = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1])
        neighbour = np.array([1])
        cells = _build_volume_cells(2, faces, owner, neighbour, points)
        n_hex = sum(len(cb.data) for cb in cells if cb.type == "hexahedron")
        assert n_hex == 2


class TestBuildBoundaryCells:
    def test_quads_only(self, hex_cube_data):
        points, faces, owner, neighbour, boundary = hex_cube_data
        cells, tags, patch_tags = _build_boundary_cells(boundary, faces)
        quad_blocks = [cb for cb in cells if cb.type == "quad"]
        assert len(quad_blocks) == 1
        assert len(quad_blocks[0].data) == 6

    def test_patch_tag_ids_negative(self, hex_cube_data):
        _, faces, *_, boundary = hex_cube_data
        _, _, patch_tags = _build_boundary_cells(boundary, faces)
        for fam_id in patch_tags:
            assert fam_id < 0

    def test_patch_names_present(self, hex_cube_data):
        _, faces, *_, boundary = hex_cube_data
        _, _, patch_tags = _build_boundary_cells(boundary, faces)
        all_names = [n for names in patch_tags.values() for n in names]
        assert "bottom" in all_names
        assert "top" in all_names
        assert "sides" in all_names

    def test_triangle_faces(self, tmp_path):
        """Boundary with triangle faces should produce a 'triangle' CellBlock."""
        faces = [
            [0, 1, 2],  # triangle boundary face
            [3, 4, 5],
        ]
        boundary = {"tri_patch": {"type": "wall", "nFaces": 2, "startFace": 0}}
        cells, tags, patch_tags = _build_boundary_cells(boundary, faces)
        tri_blocks = [cb for cb in cells if cb.type == "triangle"]
        assert len(tri_blocks) == 1
        assert len(tri_blocks[0].data) == 2

    def test_polygon_faces(self):
        """Boundary faces with 5+ nodes should produce polygonN CellBlocks."""
        faces = [[0, 1, 2, 3, 4], [5, 6, 7, 8, 9]]
        boundary = {"poly_patch": {"type": "wall", "nFaces": 2, "startFace": 0}}
        cells, tags, patch_tags = _build_boundary_cells(boundary, faces)
        poly_blocks = [cb for cb in cells if cb.type.startswith("polygon")]
        assert len(poly_blocks) == 1
        assert poly_blocks[0].type == "polygon5"

    def test_empty_boundary(self):
        cells, tags, patch_tags = _build_boundary_cells({}, [])
        assert cells == []
        assert tags == []
        assert patch_tags == {}


class TestDetectFormat:
    def test_ascii(self, tmp_path):
        path = tmp_path / "points"
        path.write_text(ASCII_HEADER.format(cls="vectorField", obj="points"))
        fmt, lb, sb = _detect_format(path)
        assert fmt == "ascii"

    def test_binary_with_arch(self, tmp_path):
        path = tmp_path / "points"
        path.write_text(
            BINARY_HEADER.format(lab=32, sca=64, cls="vectorField", obj="points")
        )
        fmt, lb, sb = _detect_format(path)
        assert fmt == "binary"
        assert lb == 4
        assert sb == 8

    def test_binary_label64(self, tmp_path):
        path = tmp_path / "points"
        path.write_text(
            BINARY_HEADER.format(lab=64, sca=64, cls="vectorField", obj="points")
        )
        fmt, lb, sb = _detect_format(path)
        assert lb == 8
        assert sb == 8

    def test_default_label_and_scalar_ascii(self, tmp_path):
        """ASCII file without arch line → defaults (8, 8)."""
        path = tmp_path / "points"
        path.write_text(ASCII_HEADER.format(cls="vectorField", obj="points"))
        fmt, lb, sb = _detect_format(path)
        assert lb == 8
        assert sb == 8


class TestBinaryReaders:
    def test_read_binary_points(self, tmp_path):
        pts = np.array([[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]], dtype="<f8")
        header = BINARY_HEADER.format(lab=32, sca=64, cls="vectorField", obj="points")
        path = tmp_path / "points"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n2\n(")
            f.write(pts.tobytes())
        read_pts = _read_binary_points(path, scalar_bytes=8)
        np.testing.assert_allclose(read_pts, pts)

    def test_read_binary_labels(self, tmp_path):
        labels = np.array([0, 1, 2, 3, 4], dtype="<i4")
        header = BINARY_HEADER.format(lab=32, sca=64, cls="labelList", obj="owner")
        path = tmp_path / "owner"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n5\n(")
            f.write(labels.tobytes())
        read_lab = _read_binary_labels(path, label_bytes=4)
        np.testing.assert_array_equal(read_lab, labels)

    def test_read_binary_faces(self, tmp_path):
        header = BINARY_HEADER.format(lab=32, sca=64, cls="faceList", obj="faces")
        faces_data = [[0, 1, 2], [0, 1, 2, 3]]
        path = tmp_path / "faces"
        # Real OpenFOAM faceList: each face is a labelList "M ( <binary> )".
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n2\n(\n")
            for face in faces_data:
                f.write(f"{len(face)}(".encode("ascii"))
                f.write(np.array(face, dtype="<i4").tobytes())
                f.write(b")\n")
            f.write(b")\n")
        read_faces = _read_binary_faces(path, label_bytes=4)
        assert read_faces.to_lists() == faces_data

    def test_read_binary_points_wrong_size(self, tmp_path):
        """Too few bytes in the file should raise ValueError."""
        header = BINARY_HEADER.format(lab=32, sca=64, cls="vectorField", obj="points")
        path = tmp_path / "points"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n10\n(")
            f.write(b"\x00" * 8)  # far too few bytes
        with pytest.raises(ValueError):
            _read_binary_points(path, scalar_bytes=8)

    def test_read_binary_labels_wrong_size(self, tmp_path):
        header = BINARY_HEADER.format(lab=32, sca=64, cls="labelList", obj="owner")
        path = tmp_path / "owner"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n100\n(")
            f.write(b"\x00" * 4)  # far too few bytes
        with pytest.raises(ValueError):
            _read_binary_labels(path, label_bytes=4)


class TestReadDispatchers:
    """Tests for _read_points, _read_faces, _read_int_list (format dispatchers)."""

    def test_read_points_ascii(self, tmp_path):
        pts = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]])
        path = tmp_path / "points"
        _write_ascii_points(path, pts)
        result = _read_points(path)
        np.testing.assert_allclose(result, pts)

    def test_read_points_binary(self, tmp_path):
        pts = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype="<f8")
        header = BINARY_HEADER.format(lab=32, sca=64, cls="vectorField", obj="points")
        path = tmp_path / "points"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n2\n(")
            f.write(pts.tobytes())
        result = _read_points(path)
        np.testing.assert_allclose(result, pts)

    def test_read_faces_ascii(self, tmp_path):
        faces = [[0, 1, 2], [0, 1, 2, 3]]
        path = tmp_path / "faces"
        _write_ascii_faces(path, faces)
        result = _read_faces(path)
        assert result.to_lists() == faces

    def test_read_faces_binary(self, tmp_path):
        header = BINARY_HEADER.format(lab=32, sca=64, cls="faceList", obj="faces")
        faces_data = [[0, 1, 2]]
        path = tmp_path / "faces"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n1\n(\n")
            f.write(b"3(")
            f.write(np.array([0, 1, 2], dtype="<i4").tobytes())
            f.write(b")\n)\n")
        result = _read_faces(path)
        assert result.to_lists() == faces_data

    def test_read_int_list_ascii(self, tmp_path):
        labels = [0, 1, 2, 3]
        path = tmp_path / "owner"
        _write_ascii_labels(path, labels, "owner")
        result = _read_int_list(path)
        np.testing.assert_array_equal(result, labels)

    def test_read_int_list_binary(self, tmp_path):
        labels = np.array([5, 6, 7], dtype="<i4")
        header = BINARY_HEADER.format(lab=32, sca=64, cls="labelList", obj="owner")
        path = tmp_path / "owner"
        with open(path, "wb") as f:
            f.write(header.encode("ascii"))
            f.write(b"\n3\n(")
            f.write(labels.tobytes())
        result = _read_int_list(path)
        np.testing.assert_array_equal(result, labels)


class TestResolvePolymesh:
    def test_from_foam_file(self, case_dir):
        foam = case_dir / "case.foam"
        poly = _resolve_polymesh(foam)
        assert poly.name == "polyMesh"
        assert poly.exists()

    def test_from_case_dir(self, case_dir):
        poly = _resolve_polymesh(case_dir)
        assert poly.name == "polyMesh"

    def test_from_polymesh_dir(self, case_dir):
        poly = _resolve_polymesh(case_dir / "constant" / "polyMesh")
        assert poly.name == "polyMesh"

    def test_not_found(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            _resolve_polymesh(tmp_path / "nonexistent.foam")

    def test_case_dir_without_constant(self, tmp_path):
        """A bare polyMesh dir inside the case root should also be found."""
        pm = tmp_path / "polyMesh"
        pm.mkdir()
        poly = _resolve_polymesh(tmp_path)
        assert poly.name == "polyMesh"


class TestReadFull:
    def test_read_hex_cube(self, case_dir):
        mesh = read(case_dir / "case.foam")
        assert mesh.points.shape == (8, 3)
        hex_blocks = [cb for cb in mesh.cells if cb.type == "hexahedron"]
        assert len(hex_blocks) == 1
        assert len(hex_blocks[0].data) == 1
        quad_blocks = [cb for cb in mesh.cells if cb.type == "quad"]
        assert len(quad_blocks) == 1
        assert len(quad_blocks[0].data) == 6
        assert hasattr(mesh, "cell_tags")
        assert len(mesh.cell_tags) == 3
        for fam_id in mesh.cell_tags:
            assert fam_id < 0

    def test_read_via_case_dir(self, case_dir):
        mesh = read(case_dir)
        assert mesh.points.shape == (8, 3)

    def test_missing_neighbour_ok(self, case_dir):
        poly = case_dir / "constant" / "polyMesh"
        assert not (poly / "neighbour").exists()
        mesh = read(case_dir / "case.foam")
        assert mesh is not None

    def test_mesh_has_point_tags(self, case_dir):
        mesh = read(case_dir / "case.foam")
        assert hasattr(mesh, "point_tags")
        assert isinstance(mesh.point_tags, dict)

    def test_cell_data_length_matches_cells(self, case_dir):
        mesh = read(case_dir / "case.foam")
        if "cell_tags" in mesh.cell_data:
            assert len(mesh.cell_data["cell_tags"]) == len(mesh.cells)


class TestPublicAPI:
    """The format must be reachable through the public ``meshioplusplus.read`` entry
    point. This is checked in a clean subprocess (only ``import meshioplusplus``) so
    it exercises the package __init__ registration, not the direct
    ``meshioplusplus.openfoam._openfoam`` import used elsewhere in this file.
    """

    def test_meshio_read_foam(self, case_dir):
        import subprocess
        import sys

        foam = case_dir / "case.foam"
        code = (
            "import meshioplusplus;"
            f"m = meshioplusplus.read(r'{foam}');"
            "assert len(m.points) == 8, m.points.shape;"
            "assert any(cb.type == 'hexahedron' for cb in m.cells)"
        )
        result = subprocess.run(
            [sys.executable, "-c", code],
            capture_output=True,
            text=True,
        )
        assert (
            result.returncode == 0
        ), f"meshioplusplus.read('*.foam') failed via public API:\n{result.stderr}"

    def test_openfoam_read_exposed(self):
        """meshioplusplus.openfoam.read must exist (package __init__ ran)."""
        import meshioplusplus

        assert hasattr(meshioplusplus.openfoam, "read")


class TestMultiRegion:
    """Roadmap §1 tier B2 (v11.4.0): multi-region case selection."""

    def test_no_region_set_raises_naming_the_regions(self, multi_region_case_dir):
        import meshioplusplus

        with pytest.raises(Exception) as exc_info:
            meshioplusplus.openfoam.read(multi_region_case_dir / "case.foam")
        assert "fluid" in str(exc_info.value)
        assert "solid" in str(exc_info.value)

    def test_region_selects_the_named_region(self, multi_region_case_dir):
        import meshioplusplus

        mesh = meshioplusplus.openfoam.read(
            multi_region_case_dir / "case.foam", region="fluid"
        )
        assert len(mesh.points) == 8
        assert any(cb.type == "hexahedron" for cb in mesh.cells)

    def test_unknown_region_raises_naming_it(self, multi_region_case_dir):
        import meshioplusplus

        with pytest.raises(Exception):
            meshioplusplus.openfoam.read(
                multi_region_case_dir / "case.foam", region="nope"
            )

    def test_direct_polymesh_path_needs_no_region_kwarg(self, multi_region_case_dir):
        import meshioplusplus

        mesh = meshioplusplus.openfoam.read(
            multi_region_case_dir / "constant" / "solid" / "polyMesh"
        )
        assert len(mesh.points) == 8


def _write_processor_addressing(poly, point_addr, cell_addr, face_addr, boundary_addr):
    """Write the four `*ProcAddressing` labelLists a decomposed case's polyMesh carries."""
    for name, vals in (
        ("pointProcAddressing", point_addr),
        ("cellProcAddressing", cell_addr),
        ("faceProcAddressing", face_addr),
        ("boundaryProcAddressing", boundary_addr),
    ):
        _write_ascii_labels(poly / name, vals, name)


class TestDecomposedCase:
    """Roadmap §1 tier B2 (v11.4.0): reconstructing a `processor*/` case.

    Reuses ``TestReadTwoCellMesh``'s two-hex-sharing-a-face geometry (cube A:
    x in [0,1], points 0-7; cube B: x in [1,2], sharing points 1,2,5,6 at
    x=1), split by hand into one cell per processor -- the shared face (id 0
    below) is the only one referenced by both processors' `faceProcAddressing`,
    with opposite signs; every other face gets its own unique id.
    """

    @pytest.fixture
    def decomposed_case_dir(self, tmp_path):
        g = [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
            [2, 0, 0],
            [2, 1, 0],
            [2, 0, 1],
            [2, 1, 1],
        ]
        # Cube A (processor0): its own 8 points, in global order already.
        pts_a = np.array([g[i] for i in range(8)], dtype=float)
        conn_a = [0, 1, 2, 3, 4, 5, 6, 7]
        # Cube B (processor1): shared face (global 1,2,6,5) + its own 4
        # (global 8,9,11,10), local order chosen so the hex is valid.
        b_global = [1, 2, 6, 5, 8, 9, 11, 10]
        pts_b = np.array([g[i] for i in b_global], dtype=float)
        conn_b = [0, 1, 2, 3, 4, 5, 6, 7]

        for proc, pts, conn in ((0, pts_a, conn_a), (1, pts_b, conn_b)):
            mesh = meshioplusplus.Mesh(pts, [("hexahedron", [conn])])
            meshioplusplus.write(
                tmp_path / f"processor{proc}" / "case.foam",
                mesh,
                file_format="openfoam",
            )

        poly_a = tmp_path / "processor0" / "constant" / "polyMesh"
        poly_b = tmp_path / "processor1" / "constant" / "polyMesh"

        # Each isolated cell has 6 boundary faces and no internal one; find
        # the shared (x=1) face by its own written point coordinates.
        def interface_face(poly):
            faces = _read_faces(poly / "faces")
            points = _read_points(poly / "points")
            for i, face in enumerate(faces):
                if all(abs(points[n][0] - 1.0) < 1e-9 for n in face):
                    return i
            raise AssertionError("no face at x=1 found")

        iface_a, iface_b = interface_face(poly_a), interface_face(poly_b)
        next_id = [1]  # global face id; 0 is reserved for the shared face

        def face_addr(n, iface, flip):
            # Values are the OpenFOAM 1-based signed encoding (global id + 1,
            # negated when flipped), never the raw global id itself.
            out = []
            for f in range(n):
                if f == iface:
                    out.append(-1 if flip else 1)  # global id 0
                else:
                    out.append(next_id[0] + 1)
                    next_id[0] += 1
            return out

        _write_processor_addressing(
            poly_a, list(range(8)), [0], face_addr(6, iface_a, flip=False), [0]
        )
        _write_processor_addressing(
            poly_b, b_global, [1], face_addr(6, iface_b, flip=True), [0]
        )
        return tmp_path

    def test_reconstructs_one_mesh_with_the_shared_face_restored(
        self, decomposed_case_dir
    ):
        mesh = meshioplusplus.openfoam.read(decomposed_case_dir)
        assert len(mesh.points) == 12
        n_hex = sum(len(cb.data) for cb in mesh.cells if cb.type == "hexahedron")
        n_quad = sum(len(cb.data) for cb in mesh.cells if cb.type == "quad")
        assert n_hex == 2
        assert n_quad == 10  # 6 + 6 boundary faces minus the 2 that became internal


class TestTimeDirectoryFields:
    """Roadmap §1 tier B2 (v11.4.0): internalField point/cell data."""

    @pytest.fixture
    def case_with_fields(self, case_dir):
        for time_dir, value in (("0", 1.0), ("1", 2.0)):
            td = case_dir / time_dir
            td.mkdir()
            (td / "p").write_text(
                "FoamFile\n{\n format ascii;\n class volScalarField;\n object p;\n}\n"
                f"internalField   uniform {value};\n"
            )
        return case_dir

    def test_uniform_cell_field_is_read_from_time_zero(self, case_with_fields):
        mesh = meshioplusplus.openfoam.read(case_with_fields / "case.foam")
        assert "p" in mesh.cell_data
        hexblock = next(i for i, cb in enumerate(mesh.cells) if cb.type == "hexahedron")
        assert np.allclose(mesh.cell_data["p"][hexblock], 1.0)

    def test_time_step_selects_the_directory(self, case_with_fields):
        mesh = meshioplusplus.openfoam.read(case_with_fields / "case.foam", time_step=1)
        hexblock = next(i for i, cb in enumerate(mesh.cells) if cb.type == "hexahedron")
        assert np.allclose(mesh.cell_data["p"][hexblock], 2.0)

    def test_reachable_through_the_generic_dispatcher(self, case_with_fields):
        mesh = meshioplusplus.read(case_with_fields / "case.foam", time_step=1)
        hexblock = next(i for i, cb in enumerate(mesh.cells) if cb.type == "hexahedron")
        assert np.allclose(mesh.cell_data["p"][hexblock], 2.0)

    def test_arrays_filter_excludes_an_unwanted_field(self, case_with_fields):
        (case_with_fields / "0" / "U").write_text(
            "FoamFile\n{\n format ascii;\n class volVectorField;\n object U;\n}\n"
            "internalField   uniform (1 0 0);\n"
        )
        mesh = meshioplusplus.openfoam.read(
            case_with_fields / "case.foam", arrays=["p"]
        )
        assert "p" in mesh.cell_data
        assert "U" not in mesh.cell_data

    def test_metadata_lists_the_time_values(self, case_with_fields):
        meta = meshioplusplus.read_metadata(case_with_fields / "case.foam")
        assert meta["time_values"] == [
            0.0,
            1.0,
        ]  # directory names "0"/"1", not p's own values


class TestReadTwoCellMesh:
    """Two hexahedral cells sharing one internal face."""

    @pytest.fixture
    def two_hex_case(self, tmp_path):
        points = np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [1, 1, 1],
                [0, 1, 1],
                [2, 0, 0],
                [2, 1, 0],
                [2, 0, 1],
                [2, 1, 1],
            ],
            dtype=float,
        )

        faces = [
            [1, 2, 6, 5],
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [3, 7, 6, 2],
            [0, 4, 7, 3],
            [1, 8, 9, 2],
            [5, 6, 11, 10],
            [1, 5, 10, 8],
            [2, 9, 11, 6],
            [8, 10, 11, 9],
        ]
        owner = [0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
        neighbour = [1]
        boundary = {"walls": {"type": "wall", "nFaces": 10, "startFace": 1}}

        poly = tmp_path / "constant" / "polyMesh"
        poly.mkdir(parents=True)
        _write_ascii_points(poly / "points", points)
        _write_ascii_faces(poly / "faces", faces)
        _write_ascii_labels(poly / "owner", owner, "owner")
        _write_ascii_labels(poly / "neighbour", neighbour, "neighbour")
        _write_ascii_boundary(poly / "boundary", boundary)
        (tmp_path / "case.foam").write_text("")
        return tmp_path

    def test_two_cells_detected(self, two_hex_case):
        mesh = read(two_hex_case / "case.foam")
        assert mesh.points.shape == (12, 3)
        n_vol = sum(
            len(cb.data)
            for cb in mesh.cells
            if cb.type in ("tetra", "pyramid", "wedge", "hexahedron")
            or cb.type.startswith("polyhedron")
        )
        assert n_vol == 2

    def test_correct_point_count(self, two_hex_case):
        mesh = read(two_hex_case / "case.foam")
        assert mesh.points.shape[1] == 3

    def test_boundary_faces_present(self, two_hex_case):
        mesh = read(two_hex_case / "case.foam")
        boundary_types = {"triangle", "quad"} | {
            cb.type for cb in mesh.cells if cb.type.startswith("polygon")
        }
        boundary_blocks = [cb for cb in mesh.cells if cb.type in boundary_types]
        assert len(boundary_blocks) > 0


class TestRobustness:
    def test_data_start_finds_count(self, tmp_path):
        content = (
            BINARY_HEADER.format(lab=32, sca=64, cls="x", obj="y") + "\n5\n(binary"
        )
        path = tmp_path / "f"
        path.write_text(content)
        n, pos = _data_start(path.read_bytes())
        assert n == 5

    def test_parse_boundary_empty(self):
        assert _parse_boundary([]) == {}

    def test_parse_points_malformed(self):
        lines = ["1", "(", "(1 2)", ")"]
        pts = _parse_points_ascii(lines)
        assert len(pts) == 0

    def test_cell_faces_csr_zero_cells(self):
        cf = _cell_faces_csr(0, np.array([], dtype=int), np.array([], dtype=int))
        assert len(cf) == 0

    def test_strip_comments_only_comment(self):
        assert _strip_comments("/* entire line */").strip() == ""

    def test_parse_faces_empty(self):
        faces = _parse_faces_ascii(["0", "(", ")"])
        assert faces == []

    def test_parse_int_list_empty(self):
        arr = _parse_int_list_ascii(["0", "(", ")"])
        assert len(arr) == 0

    def test_build_boundary_cells_out_of_range_face(self):
        """startFace + nFaces beyond faces list length must not crash."""
        faces = [[0, 1, 2, 3]]
        boundary = {"p": {"type": "wall", "nFaces": 10, "startFace": 0}}
        cells, tags, patch_tags = _build_boundary_cells(boundary, faces)
        # Only the one valid face should be included
        total = sum(len(cb.data) for cb in cells)
        assert total == 1


class TestWrite:
    """The polyMesh writer (C++ core only -- see openfoam/__init__.py)."""

    @staticmethod
    def _hex_grid(n):
        p = n + 1
        pts = np.array(
            [[i, j, k] for i in range(p) for j in range(p) for k in range(p)],
            dtype=float,
        )

        def nid(i, j, k):
            return (i * p + j) * p + k

        rows = [
            [
                nid(i, j, k),
                nid(i + 1, j, k),
                nid(i + 1, j + 1, k),
                nid(i, j + 1, k),
                nid(i, j, k + 1),
                nid(i + 1, j, k + 1),
                nid(i + 1, j + 1, k + 1),
                nid(i, j + 1, k + 1),
            ]
            for i in range(n)
            for j in range(n)
            for k in range(n)
        ]
        return meshioplusplus.Mesh(pts, [("hexahedron", np.array(rows))])

    def test_writes_all_five_files(self, tmp_path):
        case = tmp_path / "case.foam"
        meshioplusplus.openfoam.write(case, self._hex_grid(2))
        poly = tmp_path / "constant" / "polyMesh"
        for name in ("points", "faces", "owner", "neighbour", "boundary"):
            assert (poly / name).is_file(), f"{name} was not written"
        # The .foam marker is what makes the case openable.
        assert case.is_file()

    def test_extension_inference_reaches_the_writer(self, tmp_path):
        # `.foam` gained a registry entry in v9.20.0; before that `write` could
        # not infer the format at all.
        case = tmp_path / "case.foam"
        meshioplusplus.write(case, self._hex_grid(1))
        assert (tmp_path / "constant" / "polyMesh" / "points").is_file()

    def test_round_trip_preserves_cells_and_points(self, tmp_path):
        m = self._hex_grid(2)
        case = tmp_path / "case.foam"
        meshioplusplus.write(case, m)
        back = meshioplusplus.read(case)
        assert len(back.points) == 27
        nhex = sum(len(c.data) for c in back.cells if c.type == "hexahedron")
        assert nhex == 8

    def test_untagged_mesh_gets_default_faces(self, tmp_path):
        case = tmp_path / "case.foam"
        meshioplusplus.write(case, self._hex_grid(1))
        back = meshioplusplus.read(case)
        assert back.cell_tags == {-1: ["defaultFaces"]}
        assert back.openfoam_patch_types == {-1: "patch"}

    def test_patch_names_and_types_round_trip(self, tmp_path):
        # Read a real case, write it back, and check the boundary survives.
        src = tmp_path / "src"
        poly = src / "constant" / "polyMesh"
        poly.mkdir(parents=True)

        def hdr(cls, obj):
            return f"FoamFile\n{{\n format ascii;\n class {cls};\n object {obj};\n}}\n"

        (poly / "points").write_text(
            hdr("vectorField", "points") + "8\n(\n(0 0 0)\n(1 0 0)\n(1 1 0)\n(0 1 0)\n"
            "(0 0 1)\n(1 0 1)\n(1 1 1)\n(0 1 1)\n)\n"
        )
        (poly / "faces").write_text(
            hdr("faceList", "faces") + "6\n(\n4(0 3 2 1)\n4(4 5 6 7)\n4(0 1 5 4)\n"
            "4(2 3 7 6)\n4(1 2 6 5)\n4(0 4 7 3)\n)\n"
        )
        (poly / "owner").write_text(
            hdr("labelList", "owner") + "6\n(\n0\n0\n0\n0\n0\n0\n)\n"
        )
        (poly / "boundary").write_text(
            hdr("polyBoundaryMesh", "boundary")
            + "2\n(\nlower { type wall; nFaces 1; startFace 0; }\n"
            "rest { type symmetry; nFaces 5; startFace 1; }\n)\n"
        )

        mesh = meshioplusplus.openfoam.read(src)
        assert mesh.openfoam_patch_types == {-1: "wall", -2: "symmetry"}

        out = tmp_path / "out.foam"
        meshioplusplus.openfoam.write(out, mesh)
        back = meshioplusplus.openfoam.read(out)
        names = {v[0] for v in back.cell_tags.values()}
        assert names == {"lower", "rest"}
        assert set(back.openfoam_patch_types.values()) == {"wall", "symmetry"}

    def test_polyhedron_cell_is_writable(self, tmp_path):
        # No C++ writer accepted a polyhedron block before v9.19.0, and OpenFOAM
        # is the format they are native to.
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
        faces = [
            [
                [0, 3, 2, 1],
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [2, 3, 7, 6],
                [1, 2, 6, 5],
                [0, 4, 7, 3],
            ]
        ]
        m = meshioplusplus.Mesh(pts, [("polyhedron8", faces)])
        case = tmp_path / "case.foam"
        meshioplusplus.openfoam.write(case, m)
        back = meshioplusplus.openfoam.read(case)
        assert len(back.points) == 8
        # A single cube reconstructs as a hexahedron on the way back in.
        assert any(c.type == "hexahedron" for c in back.cells)

    def test_a_2d_only_mesh_is_refused_by_name(self, tmp_path):
        m = meshioplusplus.Mesh(
            np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float),
            [("quad", np.array([[0, 1, 2, 3]]))],
        )
        with pytest.raises(Exception, match="volume cells"):
            meshioplusplus.openfoam.write(tmp_path / "case.foam", m)


class TestBinaryWrite:
    """roadmap §1.1: OpenFOAM binary write (C++ core only)."""

    @staticmethod
    def _hex_grid(n):
        return TestWrite._hex_grid(n)

    @pytest.mark.parametrize(
        ("label_bits", "scalar_bits"), [(32, 64), (32, 32), (64, 64), (64, 32)]
    )
    def test_round_trips_bit_exactly(self, tmp_path, label_bits, scalar_bits):
        m = self._hex_grid(2)
        case = tmp_path / "case.foam"
        meshioplusplus.openfoam.write(
            case, m, binary=True, label_bits=label_bits, scalar_bits=scalar_bits
        )

        header = (tmp_path / "constant" / "polyMesh" / "points").read_bytes()
        assert b"format      binary;" in header
        assert f"label={label_bits}".encode() in header
        assert f"scalar={scalar_bits}".encode() in header

        back = meshioplusplus.openfoam.read(case)
        assert len(back.points) == 27
        assert np.allclose(back.points, m.points)
        nhex = sum(len(c.data) for c in back.cells if c.type == "hexahedron")
        assert nhex == 8

    def test_binary_and_ascii_write_read_to_identical_meshes(self, tmp_path):
        m = self._hex_grid(2)
        ascii_case = tmp_path / "ascii" / "case.foam"
        binary_case = tmp_path / "binary" / "case.foam"
        meshioplusplus.openfoam.write(ascii_case, m, binary=False)
        meshioplusplus.openfoam.write(binary_case, m, binary=True)

        a = meshioplusplus.openfoam.read(ascii_case)
        b = meshioplusplus.openfoam.read(binary_case)
        assert len(a.points) == len(b.points)
        assert np.allclose(a.points, b.points)
        assert len(a.cells) == len(b.cells)
        for ca, cb in zip(a.cells, b.cells):
            assert ca.type == cb.type
            assert np.array_equal(ca.data, cb.data)

    def test_binary_zones_round_trip_as_named_regions(self, tmp_path):
        m = self._hex_grid(2)
        m.regions.append(meshioplusplus.Region("core", "cell", np.array([0, 5])))
        case = tmp_path / "case.foam"
        meshioplusplus.openfoam.write(case, m, binary=True)
        poly = tmp_path / "constant" / "polyMesh"
        assert (poly / "cellZones").is_file()

        back = meshioplusplus.openfoam.read(case)
        core = next(r for r in back.regions if r.name == "core" and r.kind == "cell")
        assert list(core.entries) == [0, 5]

    def test_foamlib_reads_our_binary_points_and_owner(self, tmp_path):
        foamlib = pytest.importorskip("foamlib")
        m = self._hex_grid(2)
        case = tmp_path / "case.foam"
        meshioplusplus.openfoam.write(case, m, binary=True)
        poly = tmp_path / "constant" / "polyMesh"

        points = foamlib.FoamFile(poly / "points")[None]
        assert np.allclose(np.asarray(points), m.points)

        owner = foamlib.FoamFile(poly / "owner")[None]
        # 8 hexahedra on a 2x2x2 grid: 36 total faces, 12 internal.
        assert len(np.asarray(owner)) == 36


@pytest.mark.parametrize("binary", [False, True])
def test_write_emits_point_and_cell_data_as_time_zero_fields(binary, tmp_path):
    """Roadmap 3.3.3: the writer's time directory 0 holds the fields the reader
    reads back, ASCII and binary, so `read(write(m))` keeps the data."""
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.0]], dtype=float
    )
    mesh = meshioplusplus.Mesh(
        points,
        [("tetra", [[0, 1, 2, 3], [1, 2, 3, 4]])],
        point_data={"T": np.arange(5.0), "U": np.arange(15.0).reshape(5, 3)},
        cell_data={"p": [np.array([1.5, 2.5])], "S": [np.arange(12.0).reshape(2, 6)]},
    )
    case = tmp_path / "case"
    meshioplusplus.openfoam.write(case, mesh, binary=binary)
    assert sorted(p.name for p in (case / "0").iterdir()) == ["S", "T", "U", "p"]
    back = meshioplusplus.openfoam.read(case)
    np.testing.assert_array_equal(back.point_data["T"].ravel(), np.arange(5.0))
    np.testing.assert_array_equal(back.point_data["U"], mesh.point_data["U"])
    # The volume block comes first; the boundary-face block holds NaN.
    np.testing.assert_array_equal(back.cell_data["p"][0].ravel(), [1.5, 2.5])
    np.testing.assert_array_equal(back.cell_data["S"][0], mesh.cell_data["S"][0])


def test_write_skips_arrays_with_no_field_class(tmp_path):
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
    mesh = meshioplusplus.Mesh(
        points,
        [("tetra", [[0, 1, 2, 3]])],
        point_data={"five": np.zeros((4, 5)), "tensor": np.zeros((4, 6))},
        cell_data={"n": [np.array([2.0])]},
    )
    case = tmp_path / "case"
    meshioplusplus.openfoam.write(case, mesh)
    assert sorted(p.name for p in (case / "0").iterdir()) == ["n"]


# -- roadmap 3.3.3: transient series, regions, decomposed cases ----------------


def _grid(n=3):
    xs = np.arange(n + 1.0)
    points = np.array([[x, y, z] for z in xs for y in xs for x in xs])

    def idx(i, j, k):
        return i + (n + 1) * (j + (n + 1) * k)

    cells = [
        [
            idx(i, j, k),
            idx(i + 1, j, k),
            idx(i + 1, j + 1, k),
            idx(i, j + 1, k),
            idx(i, j, k + 1),
            idx(i + 1, j, k + 1),
            idx(i + 1, j + 1, k + 1),
            idx(i, j + 1, k + 1),
        ]
        for k in range(n)
        for j in range(n)
        for i in range(n)
    ]
    return meshioplusplus.Mesh(points, [("hexahedron", np.array(cells))])


def _cells_of(mesh):
    """The volume cells as sorted node coordinate sets: independent of numbering."""
    return sorted(
        tuple(sorted(map(tuple, mesh.points[c].round(9).tolist())))
        for c in mesh.cells[0].data
    )


def test_series_writes_one_polymesh_and_a_time_directory_per_step(tmp_path):
    mesh = _grid(2)
    steps = []
    for k, time in enumerate((0.0, 0.5, 1.00001)):
        step = meshioplusplus.Mesh(mesh.points, mesh.cells)
        step.cell_data["p"] = [np.arange(8.0) + k]
        step.point_data["T"] = np.arange(27.0) * (k + 1)
        steps.append((time, step))
    case = tmp_path / "case.foam"
    meshioplusplus.write_sequence(case, steps, file_format="openfoam")
    assert sorted(p.name for p in tmp_path.iterdir() if p.is_dir()) == [
        "0",
        "0.5",
        "1.00001",
        "constant",
    ]
    assert meshioplusplus.read_metadata(case)["time_values"] == [0.0, 0.5, 1.00001]
    back = meshioplusplus.read(case, time_step=1, arrays=["p", "T"])
    np.testing.assert_array_equal(back.point_data["T"].ravel(), np.arange(27.0) * 2)
    np.testing.assert_array_equal(back.cell_data["p"][0].ravel(), np.arange(8.0) + 1)
    # a step over a different mesh is refused, and so is a repeated time
    writer = meshioplusplus.openfoam.SeriesWriter(tmp_path / "bad" / "case.foam")
    writer.write(0.0, steps[0][1])
    with pytest.raises(Exception, match="differ"):
        writer.write(1.0, _grid(1))
    with pytest.raises(Exception, match="share the time"):
        writer.write(0.0, steps[0][1])


def test_region_writes_constant_region_polymesh_and_its_fields(tmp_path):
    mesh = _grid(2)
    mesh.cell_data["p"] = [np.arange(8.0)]
    case = tmp_path / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, region="fluid")
    other = _grid(1)
    other.cell_data["p"] = [np.array([5.0])]
    meshioplusplus.openfoam.write(case, other, region="solid")
    assert (tmp_path / "constant" / "fluid" / "polyMesh" / "points").exists()
    assert (tmp_path / "0" / "solid" / "p").exists()
    with pytest.raises(Exception, match="multi-region case.*fluid, solid"):
        meshioplusplus.openfoam.read(case)
    fluid = meshioplusplus.openfoam.read(case, region="fluid")
    solid = meshioplusplus.openfoam.read(case, region="solid")
    assert len(fluid.cells[0].data) == 8 and len(solid.cells[0].data) == 1
    np.testing.assert_array_equal(fluid.cell_data["p"][0].ravel(), np.arange(8.0))
    np.testing.assert_array_equal(solid.cell_data["p"][0].ravel(), [5.0])
    with pytest.raises(Exception, match="invalid region"):
        meshioplusplus.openfoam.write(case, mesh, region="../x")


@pytest.mark.parametrize("binary", [False, True])
def test_decomposed_case_reassembles_to_the_serial_mesh(tmp_path, binary):
    mesh = _grid(3)
    mesh.cell_data["partition:part"] = meshioplusplus.partition_labels(
        mesh, 3, method="sfc"
    )
    mesh.cell_data["p"] = [np.arange(27.0)]
    mesh.point_data["T"] = np.arange(64.0)
    case = tmp_path / "dec" / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, decomposed=True, binary=binary)
    for k in range(3):
        poly = case.parent / f"processor{k}" / "constant" / "polyMesh"
        assert {p.name for p in poly.iterdir()} >= {
            "points",
            "faces",
            "owner",
            "neighbour",
            "boundary",
            "pointProcAddressing",
            "cellProcAddressing",
            "faceProcAddressing",
            "boundaryProcAddressing",
        }
        assert "processor" in (poly / "boundary").read_text(errors="ignore")
    serial = tmp_path / "ser" / "case.foam"
    meshioplusplus.openfoam.write(serial, mesh, binary=binary)
    back = meshioplusplus.openfoam.read(case, arrays=["p", "T"])
    ref = meshioplusplus.openfoam.read(serial, arrays=["p", "T"])
    assert _cells_of(back) == _cells_of(ref)
    assert [c.type for c in back.cells] == [c.type for c in ref.cells]
    np.testing.assert_array_equal(back.cell_data["p"][0], ref.cell_data["p"][0])
    np.testing.assert_array_equal(back.point_data["T"], ref.point_data["T"])
    assert meshioplusplus.read_metadata(case)["time_values"] == [0.0]


def test_decomposed_case_needs_partition_labels(tmp_path):
    with pytest.raises(Exception, match="partition:part"):
        meshioplusplus.openfoam.write(tmp_path / "case.foam", _grid(2), decomposed=True)


# -- roadmap 3.3.3: boundary-patch values --------------------------------------


def _boundary_mesh(tmp_path, types=None):
    """A 2x2x2 grid with its 24 boundary faces split over two patches (x-min /
    x-max faces vs the rest), carrying a scalar, a vector and a symmTensor
    cell array whose boundary-face rows tell the faces apart."""
    src = tmp_path / "src" / "case.foam"
    meshioplusplus.openfoam.write(src, _grid(2))
    mesh = meshioplusplus.openfoam.read(src)
    quad = next(i for i, c in enumerate(mesh.cells) if c.type == "quad")
    nq = len(mesh.cells[quad].data)
    centre = mesh.points[mesh.cells[quad].data].mean(axis=1)
    tags = np.where(np.isclose(centre[:, 0], 0) | np.isclose(centre[:, 0], 2), -1, -2)
    mesh.cell_data["cell_tags"][quad] = tags.astype(np.int64)
    mesh.cell_tags = {-1: ["ends"], -2: ["sides"]}
    mesh.openfoam_patch_types = {-1: "wall", -2: "patch", **(types or {})}
    n = len(mesh.cells[0].data)
    rows = [np.arange(n, dtype=float), 100.0 + np.arange(nq)]
    mesh.cell_data["p"] = [r.copy() for r in rows]
    mesh.cell_data["U"] = [np.stack([r, 2 * r, 3 * r + 0.5], axis=1) for r in rows]
    mesh.cell_data["S"] = [np.stack([r + k for k in range(6)], axis=1) for r in rows]
    return mesh


def _face_values(mesh, name):
    """Boundary-face rows keyed by the face's centroid (independent of the
    row order the reader gives them)."""
    out = {}
    for i, block in enumerate(mesh.cells):
        if block.type not in ("triangle", "quad"):
            continue
        centre = mesh.points[block.data].mean(axis=1).round(9)
        values = np.asarray(mesh.cell_data[name][i]).reshape(len(centre), -1)
        for c, v in zip(centre, values):
            out[tuple(c)] = tuple(v)
    return out


@pytest.mark.parametrize("binary", [False, True])
def test_boundary_patch_values_round_trip(binary, tmp_path):
    """Roadmap 3.3.3: the boundary-face blocks of a cell array become per-patch
    boundaryField values and come back on those blocks."""
    mesh = _boundary_mesh(tmp_path)
    case = tmp_path / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, binary=binary)
    text = (tmp_path / "0" / "p").read_bytes()
    assert b"    ends\n    {\n        type            calculated;" in text
    assert b"    sides\n    {" in text
    assert text.index(b"    sides\n") < text.index(b'".*"')
    back = meshioplusplus.openfoam.read(case)
    for name in ("p", "U", "S"):
        assert _face_values(back, name) == _face_values(mesh, name)
        assert len(_face_values(back, name)) == 24
    np.testing.assert_array_equal(
        back.cell_data["p"][0], mesh.cell_data["p"][0].reshape(-1, 1)
    )


def test_boundary_patch_values_parse_with_foamlib(tmp_path):
    foamlib = pytest.importorskip("foamlib")
    mesh = _boundary_mesh(tmp_path)
    meshioplusplus.openfoam.write(tmp_path / "case.foam", mesh)
    field = foamlib.FoamFile(tmp_path / "0" / "p")
    boundary = field["boundaryField"]
    nends = 8  # x-min and x-max faces: 2 x 4
    assert np.asarray(boundary["ends"]["value"]).shape == (nends,)
    assert np.asarray(boundary["sides"]["value"]).shape == (16,)
    assert boundary["ends"]["type"] == "calculated"
    vec = foamlib.FoamFile(tmp_path / "0" / "U")["boundaryField"]["ends"]["value"]
    assert np.asarray(vec).shape == (nends, 3)
    # the values are the quads' own, matched to the written face order
    got = sorted(np.asarray(boundary["ends"]["value"]).tolist())
    ends = [v[0] for k, v in _face_values(mesh, "p").items() if k[0] in (0.0, 2.0)]
    assert got == sorted(ends)


def test_no_boundary_values_keeps_the_catch_all_only(tmp_path):
    mesh = _grid(2)
    mesh.cell_data["p"] = [np.arange(8.0)]
    meshioplusplus.openfoam.write(tmp_path / "a" / "case.foam", mesh)
    first = (tmp_path / "a" / "0" / "p").read_bytes()
    assert first.count(b"nonuniform") == 1  # internalField only
    # read it back (NaN on the boundary faces) and write it again: still no patch entries
    back = meshioplusplus.openfoam.read(tmp_path / "a" / "case.foam")
    assert np.isnan(back.cell_data["p"][1]).all()
    meshioplusplus.openfoam.write(tmp_path / "b" / "case.foam", back)
    assert (tmp_path / "b" / "0" / "p").read_bytes() == first


def test_constraint_patches_get_their_type_and_no_values(tmp_path):
    mesh = _boundary_mesh(tmp_path, types={-2: "symmetry"})
    meshioplusplus.openfoam.write(tmp_path / "case.foam", mesh)
    text = (tmp_path / "0" / "p").read_text()
    assert "    ends\n" in text
    # its own type and no value: OpenFOAM refuses `calculated` there
    sides = text[text.index("    sides\n") :]
    assert sides[: sides.index("}")].split()[2:] == ["type", "symmetry;"]


def test_partially_missing_boundary_values_write_no_patch_entry(tmp_path):
    mesh = _boundary_mesh(tmp_path)
    quad = next(i for i, c in enumerate(mesh.cells) if c.type == "quad")
    p = mesh.cell_data["p"][quad].copy()
    ends = mesh.cell_data["cell_tags"][quad] == -1
    p[np.flatnonzero(ends)[0]] = np.nan
    mesh.cell_data["p"][quad] = p
    meshioplusplus.openfoam.write(tmp_path / "case.foam", mesh)
    text = (tmp_path / "0" / "p").read_text()
    assert "    ends\n" not in text
    assert "    sides\n" in text


def test_boundary_patch_values_with_region_and_series(tmp_path):
    mesh = _boundary_mesh(tmp_path)
    case = tmp_path / "region" / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, region="fluid")
    assert b"    ends\n" in (case.parent / "0" / "fluid" / "p").read_bytes()
    back = meshioplusplus.openfoam.read(case, region="fluid")
    assert _face_values(back, "p") == _face_values(mesh, "p")

    later = _boundary_mesh(tmp_path)
    quad = next(i for i, c in enumerate(later.cells) if c.type == "quad")
    later.cell_data["p"][quad] = later.cell_data["p"][quad] + 1000.0
    series = tmp_path / "series" / "case.foam"
    meshioplusplus.write_sequence(
        series, [(0.0, mesh), (1.0, later)], file_format="openfoam"
    )
    step1 = meshioplusplus.read(series, time_step=1, arrays=["p"])
    assert _face_values(step1, "p") == _face_values(later, "p")
    step0 = meshioplusplus.read(series, time_step=0, arrays=["p"])
    assert _face_values(step0, "p") == _face_values(mesh, "p")


@pytest.mark.parametrize("binary", [False, True])
def test_boundary_patch_values_in_a_decomposed_case(binary, tmp_path):
    mesh = _boundary_mesh(tmp_path)
    nvol = len(mesh.cells[0].data)
    nquad = len(mesh.cells[1].data)
    part = meshioplusplus.partition_labels(_grid(2), 3, method="sfc")
    mesh.cell_data["partition:part"] = [
        np.asarray(part[0]),
        np.zeros(nquad, dtype=part[0].dtype),
    ]
    assert len(part[0]) == nvol
    case = tmp_path / "dec" / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, decomposed=True, binary=binary)
    for k in range(3):
        text = (case.parent / f"processor{k}" / "0" / "p").read_bytes()
        # a processor patch holds the values across it, under its own type
        assert b"procBoundary" in text and text.count(b" processor;") > 0
        assert b"    ends\n" in text or b"    sides\n" in text
    back = meshioplusplus.openfoam.read(case, arrays=["p", "U"])
    assert _face_values(back, "p") == _face_values(mesh, "p")
    assert _face_values(back, "U") == _face_values(mesh, "U")


def test_reader_takes_boundary_values_in_the_forms_openfoam_writes(tmp_path):
    """Inline short lists, `N{value}`, uniform values, patches without a value,
    nested dictionaries and the regex catch-all."""
    case = tmp_path / "case"
    meshioplusplus.openfoam.write(case, _grid(1))
    # one hex: six boundary faces on the writer's single defaultFaces patch;
    # rewrite the boundary file into three named patches
    poly = case / "constant" / "polyMesh"
    text = (poly / "boundary").read_text()
    head = text[: text.index("(") + 1]
    nstart = int(
        [ln for ln in text.splitlines() if "startFace" in ln][0].split()[1].strip(";")
    )
    (poly / "boundary").write_text(
        head + f"\n    low {{ type wall; nFaces 1; startFace {nstart}; }}\n"
        f"    mid {{ type patch; nFaces 2; startFace {nstart + 1}; }}\n"
        f"    high {{ type patch; nFaces 3; startFace {nstart + 3}; }}\n)\n"
    )
    zero = case / "0"
    zero.mkdir(exist_ok=True)
    (zero / "p").write_text(
        "FoamFile\n{\n format ascii;\n class volScalarField;\n object p;\n}\n"
        "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 42;\n"
        "boundaryField\n{\n"
        "    // comment { ( \n"
        "    low { type fixedValue; value uniform 7; }\n"
        "    mid { type mixed; valueFraction { type table; table ((0 1) (1 2)); }\n"
        "          refGradient nonuniform List<scalar> 2(9 9);\n"
        "          value nonuniform List<scalar> 2(1 2); }\n"
        "    high { type fixedValue; value nonuniform List<scalar> 3{4}; }\n"
        '    ".*" { type calculated; value uniform 0; }\n}\n'
    )
    (zero / "U").write_text(
        "FoamFile\n{\n format ascii;\n class volVectorField;\n object U;\n}\n"
        "internalField uniform (1 0 0);\n"
        "boundaryField\n{\n    low { type zeroGradient; }\n"
        "    mid { type fixedValue; value $internalField; }\n"
        "    high { type fixedValue; value nonuniform List<vector> 3((0 0 1)(0 0 2)(0 0 3)); }\n}\n"
    )
    mesh = meshioplusplus.openfoam.read(case)
    quad = next(i for i, c in enumerate(mesh.cells) if c.type == "quad")
    np.testing.assert_array_equal(mesh.cell_data["p"][quad].ravel(), [7, 1, 2, 4, 4, 4])
    u = mesh.cell_data["U"][quad]
    assert np.isnan(u[:3]).all()
    np.testing.assert_array_equal(u[3:], [[0, 0, 1], [0, 0, 2], [0, 0, 3]])


# -- roadmap 3.3.3: zones in a decomposed case ---------------------------------


def _zoned_grid(n=3, parts=3):
    mesh = _grid(n)
    mesh.cell_data["partition:part"] = meshioplusplus.partition_labels(
        mesh, parts, method="sfc"
    )
    ncells = len(mesh.cells[0].data)
    mesh.regions.append(meshioplusplus.Region("core", "cell", np.arange(2, ncells, 3)))
    mesh.regions.append(meshioplusplus.Region("none", "cell", np.array([], np.int64)))
    mesh.regions.append(meshioplusplus.Region("rim", "point", np.array([0, 5, 17, 40])))
    # a local facet of every other cell: the faces inside one processor, on a processor
    # boundary and on the outer boundary all land in the zone
    sides = [(c, f) for c in range(0, ncells, 2) for f in (0, 5)]
    mesh.regions.append(
        meshioplusplus.Region("baffle", "side", np.array(sides, dtype=np.int64))
    )
    return mesh


def _region_entries(mesh):
    out = {}
    for r in mesh.regions:
        entries = np.asarray(r.entries)
        rows = entries.tolist() if entries.ndim == 1 else map(tuple, entries.tolist())
        out[(r.name, r.kind)] = sorted(rows)
    return out


@pytest.mark.parametrize("binary", [False, True])
def test_zones_in_a_decomposed_case_come_back_as_in_the_serial_case(tmp_path, binary):
    mesh = _zoned_grid()
    case = tmp_path / "dec" / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, decomposed=True, binary=binary)
    serial = tmp_path / "ser" / "case.foam"
    meshioplusplus.openfoam.write(serial, mesh, binary=binary)
    for k in range(3):
        poly = case.parent / f"processor{k}" / "constant" / "polyMesh"
        assert {"cellZones", "faceZones", "pointZones"} <= {
            p.name for p in poly.iterdir()
        }
    got = _region_entries(meshioplusplus.openfoam.read(case))
    want = _region_entries(meshioplusplus.openfoam.read(serial))
    assert got == want
    assert got[("core", "cell")] == list(range(2, 27, 3))
    assert got[("none", "cell")] == []
    assert len(got[("baffle", "side")]) > 0


def _zone_labels(path, zone, key):
    """One zone's label list, read through foamlib."""
    foamlib = pytest.importorskip("foamlib")
    entry = dict(foamlib.FoamFile(path)[None])[zone]
    # foamlib 1.9 returns a list as (type, values); 1.10 returns the values.
    value = entry[key]
    return np.asarray(value[1] if isinstance(value, tuple) else value, dtype=int)


def test_decomposed_zones_use_processor_local_ids(tmp_path):
    foamlib = pytest.importorskip("foamlib")
    mesh = _zoned_grid()
    case = tmp_path / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, decomposed=True)
    parts = np.asarray(mesh.cell_data["partition:part"][0])
    seen = []
    for k in range(3):
        poly = tmp_path / f"processor{k}" / "constant" / "polyMesh"
        cell_addr = np.asarray(foamlib.FoamFile(poly / "cellProcAddressing")[None])
        labels = _zone_labels(poly / "cellZones", "core", "cellLabels")
        # local ids, naming this processor's own cells
        assert labels.max(initial=-1) < len(cell_addr)
        assert all(parts[c] == k for c in cell_addr[labels])
        seen.extend(cell_addr[labels].tolist())
        n_faces = len(np.asarray(foamlib.FoamFile(poly / "owner")[None]))
        faces = _zone_labels(poly / "faceZones", "baffle", "faceLabels")
        assert 0 < len(faces) and faces.max() < n_faces
        points = _zone_labels(poly / "pointZones", "rim", "pointLabels")
        n_points = len(np.asarray(foamlib.FoamFile(poly / "points")[None]))
        assert points.max(initial=-1) < n_points
    assert sorted(seen) == list(range(2, 27, 3))


def test_decomposed_zone_files_follow_the_regions(tmp_path):
    mesh = _zoned_grid()
    case = tmp_path / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, decomposed=True)
    plain = _grid(3)
    plain.cell_data["partition:part"] = mesh.cell_data["partition:part"]
    meshioplusplus.openfoam.write(case, plain, decomposed=True)
    for k in range(3):
        poly = tmp_path / f"processor{k}" / "constant" / "polyMesh"
        assert not (poly / "cellZones").exists()
    assert not meshioplusplus.openfoam.read(case).regions


# -- roadmap 3.3.3: constant/regionProperties ----------------------------------


def test_region_properties_is_written_only_when_asked(tmp_path):
    case = tmp_path / "case.foam"
    meshioplusplus.openfoam.write(case, _grid(1), region="fluid")
    assert not (tmp_path / "constant" / "regionProperties").exists()


def test_region_properties_round_trip_and_text(tmp_path):
    case = tmp_path / "case.foam"
    families = {"fluid": ["water", "air"], "solid": ["heater"]}
    meshioplusplus.openfoam.write_region_properties(case, families)
    text = (tmp_path / "constant" / "regionProperties").read_text()
    assert "class       dictionary;" in text
    assert "object      regionProperties;" in text
    assert "regions\n(\n    fluid (water air)\n    solid (heater)\n);" in text
    assert meshioplusplus.openfoam.read_region_properties(case) == families
    # a case directory names the same file; the order of the families is kept
    assert list(meshioplusplus.openfoam.read_region_properties(tmp_path)) == [
        "fluid",
        "solid",
    ]
    meshioplusplus.openfoam.write_region_properties(tmp_path, {"b": ["x"], "a": ["y"]})
    assert list(meshioplusplus.openfoam.read_region_properties(case)) == ["b", "a"]


def test_foamlib_reads_our_region_properties(tmp_path):
    foamlib = pytest.importorskip("foamlib")
    meshioplusplus.openfoam.write_region_properties(
        tmp_path, {"fluid": ["water", "air"], "solid": ["heater"]}
    )
    regions = foamlib.FoamFile(tmp_path / "constant" / "regionProperties")["regions"]
    assert list(regions) == ["fluid", ["water", "air"], "solid", ["heater"]]


def test_region_properties_reader_takes_what_a_solver_setup_holds(tmp_path):
    (tmp_path / "constant").mkdir()
    (tmp_path / "constant" / "regionProperties").write_text(
        "FoamFile { version 2.0; format ascii; class dictionary; "
        "object regionProperties; }\n"
        "// the regions\n"
        "regions\n(\n  fluid ( bottomAir topAir ) /* two */\n  solid (heater)\n);\n"
    )
    assert meshioplusplus.openfoam.read_region_properties(tmp_path) == {
        "fluid": ["bottomAir", "topAir"],
        "solid": ["heater"],
    }


@pytest.mark.parametrize(
    "regions",
    [
        {},
        {"fluid": []},
        {"fluid": ["a b"]},
        {"fluid": [".hidden"]},
        {"fluid": ["a/b"]},
        {"fluid": ["a;"]},
        {"": ["a"]},
        {"fluid": ["a"], "solid": ["a"]},
        {"fluid": ["a", "a"]},
    ],
)
def test_region_properties_refuses_what_a_solver_could_not_read(tmp_path, regions):
    with pytest.raises(Exception, match="OpenFOAM"):
        meshioplusplus.openfoam.write_region_properties(tmp_path, regions)
    assert not (tmp_path / "constant" / "regionProperties").exists()


def test_region_properties_reader_refuses_a_missing_or_malformed_file(tmp_path):
    with pytest.raises(Exception, match="no .*regionProperties"):
        meshioplusplus.openfoam.read_region_properties(tmp_path)
    (tmp_path / "constant").mkdir()
    for body in ("regions ( fluid water );", "regions ( fluid (water );", "x 1;"):
        (tmp_path / "constant" / "regionProperties").write_text(body)
        with pytest.raises(Exception, match="regionProperties"):
            meshioplusplus.openfoam.read_region_properties(tmp_path)


def test_write_region_family_builds_the_file_region_by_region(tmp_path):
    case = tmp_path / "case.foam"
    for region, family in (("water", "fluid"), ("air", "fluid"), ("heater", "solid")):
        meshioplusplus.openfoam.write(
            case, _grid(1), region=region, region_family=family
        )
    # writing a region again does not repeat it
    meshioplusplus.openfoam.write(case, _grid(1), region="air", region_family="fluid")
    assert meshioplusplus.openfoam.read_region_properties(case) == {
        "fluid": ["water", "air"],
        "solid": ["heater"],
    }
    with pytest.raises(ValueError, match="already listed under 'fluid'"):
        meshioplusplus.openfoam.write(
            case, _grid(1), region="air", region_family="solid"
        )
    with pytest.raises(ValueError, match="region_family needs region"):
        meshioplusplus.openfoam.write(case, _grid(1), region_family="fluid")
    # every region reads back through the regions the file names
    for names in meshioplusplus.openfoam.read_region_properties(case).values():
        for name in names:
            assert len(meshioplusplus.openfoam.read(case, region=name).points) == 8


def test_multi_region_error_names_the_regions_of_region_properties(tmp_path):
    meshioplusplus.openfoam.write_region_properties(tmp_path, {"fluid": ["a", "b"]})
    with pytest.raises(Exception, match="multi-region case.*a, b"):
        meshioplusplus.openfoam.read(tmp_path / "case.foam")


# ---------------------------------------------------------------------------
# Compressed cases (roadmap 2.3.5.1): `writeCompression on`
# ---------------------------------------------------------------------------


def _gzip_case(root):
    """Replace every case file under ``root`` by its ``.gz`` sibling."""
    import gzip

    for path in sorted(p for p in Path(root).rglob("*") if p.is_file()):
        if path.suffix == ".foam":
            continue
        path.with_name(path.name + ".gz").write_bytes(
            gzip.compress(path.read_bytes(), mtime=0)
        )
        path.unlink()


def _core_has_gzip():
    return bool(getattr(meshioplusplus._core, "__has_zlib__", False))


class TestCompressedCase:
    def test_python_reader_reads_a_gzipped_case(self, case_dir):
        plain = read(case_dir / "case.foam")
        _gzip_case(case_dir)
        assert (case_dir / "constant" / "polyMesh" / "points.gz").is_file()
        assert not (case_dir / "constant" / "polyMesh" / "points").exists()
        gz = read(case_dir / "case.foam")
        np.testing.assert_array_equal(gz.points, plain.points)
        assert [c.type for c in gz.cells] == [c.type for c in plain.cells]
        for a, b in zip(gz.cells, plain.cells):
            np.testing.assert_array_equal(a.data, b.data)

    def test_core_reads_a_gzipped_case(self, case_dir):
        if not hasattr(meshioplusplus._core, "openfoam_read") or not _core_has_gzip():
            pytest.skip("no compiled OpenFOAM reader with zlib")
        plain = meshioplusplus.read(case_dir / "case.foam")
        _gzip_case(case_dir)
        gz = meshioplusplus._core.openfoam_read(
            str(case_dir / "case.foam"), "", False, None, 0
        )
        np.testing.assert_array_equal(gz.points, plain.points)
        assert [c.type for c in gz.cells] == [c.type for c in plain.cells]

    def test_write_gzip_round_trips_and_clears_the_other_form(self, tmp_path):
        if not hasattr(meshioplusplus._core, "openfoam_write") or not _core_has_gzip():
            pytest.skip("no compiled OpenFOAM writer with zlib")
        mesh = TestWrite._hex_grid(2)
        mesh.cell_data["p"] = [np.arange(8, dtype=float)]
        case = tmp_path / "case.foam"
        meshioplusplus.openfoam.write(case, mesh, compression="gzip")
        poly = tmp_path / "constant" / "polyMesh"
        for name in ("points", "faces", "owner", "neighbour", "boundary"):
            assert (poly / f"{name}.gz").is_file(), name
            assert not (poly / name).exists(), name
        for engine in (read, meshioplusplus.read):
            back = engine(case)
            assert len(back.points) == 27
        back = meshioplusplus.read(case)
        # Block 0 holds the hexahedra; the boundary patches follow it.
        assert back.cells[0].type == "hexahedron"
        np.testing.assert_allclose(np.ravel(back.cell_data["p"][0]), np.arange(8))
        meshioplusplus.openfoam.write(case, mesh)
        assert (poly / "points").is_file()
        assert not list(tmp_path.rglob("*.gz"))

    def test_an_unknown_compression_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="compression"):
            meshioplusplus.openfoam.write(
                tmp_path / "case.foam", TestWrite._hex_grid(1), compression="xz"
            )


@pytest.mark.parametrize("binary", [False, True])
def test_topo_sets_round_trip_as_set_regions(tmp_path, binary):
    mesh = _grid(2)
    ncells = len(mesh.cells[0].data)
    mesh.regions.append(meshioplusplus.Region("set:inner", "cell", np.array([1, 3, 4])))
    mesh.regions.append(meshioplusplus.Region("set:rim", "point", np.array([0, 5, 7])))
    mesh.regions.append(
        meshioplusplus.Region(
            "set:baffle", "side", np.array([(c, 0) for c in range(ncells)], np.int64)
        )
    )
    mesh.regions.append(meshioplusplus.Region("zone", "cell", np.array([0, 2])))
    case = tmp_path / "case.foam"
    meshioplusplus.openfoam.write(case, mesh, binary=binary)
    sets = tmp_path / "constant" / "polyMesh" / "sets"
    assert sorted(p.name for p in sets.iterdir()) == ["baffle", "inner", "rim"]
    assert "class       cellSet;" in (sets / "inner").read_text(errors="ignore") or (
        "cellSet" in (sets / "inner").read_text(errors="ignore")
    )
    back = meshioplusplus.openfoam.read(case)
    got = _region_entries(back)
    assert got[("set:inner", "cell")] == [1, 3, 4]
    assert got[("set:rim", "point")] == [0, 5, 7]
    assert len(got[("set:baffle", "side")]) == ncells
    assert got[("zone", "cell")] == [0, 2]
    # a zone is still a zone
    assert (tmp_path / "constant" / "polyMesh" / "cellZones").is_file()


_FOAM_HEADER = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""


def test_a_lagrangian_cloud_is_read_as_vertex_cells(tmp_path):
    for time, shift in (("0.1", 0.0), ("0.2", 1.0)):
        cloud = tmp_path / time / "lagrangian" / "kinematicCloud"
        cloud.mkdir(parents=True)
        (cloud / "coordinates").write_text(
            _FOAM_HEADER.format(cls="vectorField", obj="coordinates")
            + f"3\n(\n({shift} 0 0)\n({shift + 1} 0 0)\n({shift + 2} 0 0)\n)\n"
        )
        (cloud / "d").write_text(
            _FOAM_HEADER.format(cls="scalarField", obj="d")
            + "3\n(\n1e-3\n2e-3\n3e-3\n)\n"
        )
        (cloud / "U").write_text(
            _FOAM_HEADER.format(cls="vectorField", obj="U")
            + "3\n(\n(0 0 1)\n(0 1 0)\n(1 0 0)\n)\n"
        )
    case = tmp_path / "case.foam"
    case.write_text("")
    last = meshioplusplus.openfoam.read(case, cloud="kinematicCloud", time_step=-1)
    assert [b.type for b in last.cells] == ["vertex"]
    assert last.points[0].tolist() == [1.0, 0.0, 0.0]
    assert last.point_data["d"].tolist() == [1e-3, 2e-3, 3e-3]
    assert last.point_data["U"].shape == (3, 3)
    first = meshioplusplus.openfoam.read(case, cloud="kinematicCloud")
    assert first.points[0].tolist() == [0.0, 0.0, 0.0]


def test_a_cloud_with_malformed_positions_is_refused(tmp_path):
    cloud = tmp_path / "0" / "lagrangian" / "c"
    cloud.mkdir(parents=True)
    (cloud / "positions").write_text("barycentric")
    with pytest.raises(meshioplusplus.ReadError):
        meshioplusplus.openfoam.read(tmp_path / "case.foam", cloud="c")


def test_barycentric_cloud_and_binary_fields(tmp_path):
    # Write a 1-hex OpenFOAM case ([0, 1]^3, cell centre = (0.5, 0.5, 0.5)).
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    )
    hex_mesh = meshioplusplus.Mesh(
        pts, [("hexahedron", np.array([[0, 1, 2, 3, 4, 5, 6, 7]], dtype=np.int64))]
    )
    meshioplusplus.openfoam.write(str(tmp_path), hex_mesh)

    # Particle 0 at pure cell centre (1, 0, 0, 0), particle 1 at midpoint of V0 and V1 (0.5, 0.5, 0, 0).
    cloud = tmp_path / "0.5" / "lagrangian" / "baryCloud"
    cloud.mkdir(parents=True)
    (cloud / "positions").write_text(
        _FOAM_HEADER.format(cls="Cloud<passiveParticle>", obj="positions")
        + "2\n(\n((1 0 0 0) 0)\n((0.5 0.5 0 0) 0)\n)\n"
    )
    (cloud / "tetFacei").write_text(
        _FOAM_HEADER.format(cls="labelField", obj="tetFacei") + "2\n(\n0\n0\n)\n"
    )
    (cloud / "tetPti").write_text(
        _FOAM_HEADER.format(cls="labelField", obj="tetPti") + "2\n(\n1\n1\n)\n"
    )
    # Binary scalarField and vectorField (double precision, 8-byte scalars).
    bin_hdr = (
        "FoamFile\n{{\n    version 2.0;\n    format binary;\n"
        "    class {cls};\n    object {obj};\n}}\n2("
    )
    (cloud / "T").write_bytes(
        bin_hdr.format(cls="scalarField", obj="T").encode("ascii")
        + np.array([300.0, 350.0], dtype="<f8").tobytes()
        + b")\n"
    )
    (cloud / "U").write_bytes(
        bin_hdr.format(cls="vectorField", obj="U").encode("ascii")
        + np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype="<f8").tobytes()
        + b")\n"
    )

    m = meshioplusplus.openfoam.read(tmp_path / "case.foam", cloud="baryCloud")
    assert [b.type for b in m.cells] == ["vertex"]
    np.testing.assert_allclose(m.points[0], [0.5, 0.5, 0.5], atol=1e-12)
    # Particle 1 is strictly inside the unit cube and distinct from the cell centre.
    assert np.all(m.points[1] >= 0.0) and np.all(m.points[1] <= 1.0)
    assert np.linalg.norm(m.points[1] - m.points[0]) > 0.2
    np.testing.assert_allclose(m.point_data["T"], [300.0, 350.0])
    np.testing.assert_allclose(m.point_data["U"], [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])


# --- cases written by OpenFOAM itself (tests/python/meshes/openfoam) ---------

FOAM_CASES = Path(__file__).resolve().parent / "meshes" / "openfoam"


def _assert_same_case(mesh, reference, atol=0.0):
    np.testing.assert_allclose(mesh.points, reference.points, rtol=0, atol=atol)
    assert [c.type for c in mesh.cells] == [c.type for c in reference.cells]
    for ours, theirs in zip(mesh.cells, reference.cells):
        np.testing.assert_array_equal(ours.data, theirs.data)
    assert mesh.cell_tags == reference.cell_tags


def _assert_same_data(mesh, reference, atol):
    for kind in ("point_data", "cell_data"):
        ours, theirs = getattr(mesh, kind), getattr(reference, kind)
        assert set(ours) == set(theirs)
        for name, values in theirs.items():
            pairs = [(ours[name], values)]
            if kind == "cell_data":
                pairs = zip(ours[name], values)
            for a, b in pairs:
                assert np.asarray(a).dtype == np.asarray(b).dtype
                np.testing.assert_allclose(a, b, rtol=0, atol=atol)


@pytest.mark.parametrize("form", ["gzip", "binary", "collated"])
def test_an_openfoam_run_reads_the_same_in_every_form(form, monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    reference = meshioplusplus.openfoam.read(FOAM_CASES / "esi_ascii", time_step=0)
    mesh = meshioplusplus.openfoam.read(FOAM_CASES / f"esi_{form}", time_step=0)
    _assert_same_case(mesh, reference, atol=1e-8)
    _assert_same_data(mesh, reference, atol=1e-7)
    assert _region_entries(mesh) == _region_entries(reference)
    # what blockMesh and topoSet reported
    regions = _region_entries(reference)
    assert regions[("left", "cell")] == list(range(8))
    assert regions[("right", "cell")] == list(range(8, 20))
    assert regions[("coreZone", "cell")] == [1, 5, 8, 9, 14, 15]
    assert regions[("set:core", "cell")] == [1, 5, 8, 9, 14, 15]
    assert regions[("set:corner", "point")] == [0, 1, 9, 10]
    assert len(regions[("inflowZone", "side")]) == 4
    assert regions[("set:inflow", "side")] == regions[("inflowZone", "side")]
    assert reference.cell_tags == {-1: ["inlet"], -2: ["outlet"], -3: ["walls"]}


@pytest.mark.parametrize(
    "case",
    [
        "esi_ascii",
        "esi_gzip",
        "esi_binary",
        "esi_one_cell",
        "esi_one_cell_binary",
        "foundation_ascii",
        "foundation_binary",
    ],
)
def test_both_engines_read_openfoams_own_mesh_files(case, monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    core = meshioplusplus.openfoam.read(FOAM_CASES / case)
    _assert_same_case(read(FOAM_CASES / case), core)
    hexahedra = 1 if "one_cell" in case else 20
    assert core.cells[0].type == "hexahedron"
    assert len(core.cells[0].data) == hexahedra
    corners = core.points[core.cells[0].data]
    edges = [corners[:, k] - corners[:, 0] for k in (1, 3, 4)]
    assert (np.einsum("ij,ij->i", np.cross(edges[0], edges[1]), edges[2]) > 0).all()
    volume = meshioplusplus.mass_properties(core)["total"]["measure"]
    assert volume == pytest.approx(1.0 if "one_cell" in case else 2.25, rel=1e-6)


@pytest.mark.parametrize("form", ["ascii", "binary"])
def test_the_foundations_openfoam_reads_like_opencfds(form, monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    reference = meshioplusplus.openfoam.read(FOAM_CASES / "esi_ascii")
    mesh = meshioplusplus.openfoam.read(FOAM_CASES / f"foundation_{form}")
    _assert_same_case(mesh, reference, atol=1e-8)
    assert _region_entries(mesh) == _region_entries(reference)


def test_a_case_of_one_cell_reads_its_one_line_lists(monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    ascii_, binary = (
        meshioplusplus.openfoam.read(FOAM_CASES / name)
        for name in ("esi_one_cell", "esi_one_cell_binary")
    )
    assert sorted(map(tuple, ascii_.points.tolist()))[-1] == (1.0, 1.0, 1.0)
    assert _region_entries(ascii_)[("set:core", "cell")] == [0]
    assert ascii_.cell_data["U"][0].shape == (1, 3)
    assert np.isfinite(ascii_.cell_data["p"][0]).all()
    _assert_same_case(binary, ascii_)
    _assert_same_data(binary, ascii_, atol=1e-7)
    assert _region_entries(binary) == _region_entries(ascii_)


def _cloud(case, **kwargs):
    return meshioplusplus.openfoam.read(case, cloud="kinematicCloud", **kwargs)


def test_openfoams_cloud_positions_are_the_ones_it_wrote(capfd):
    cloud = _cloud(FOAM_CASES / "esi_ascii")
    assert "OpenFOAM: cloud 'kinematicCloud': fields" in capfd.readouterr().err
    np.testing.assert_allclose(
        cloud.points,
        [
            [0.26772096, 0.49772364, 0.5],
            [0.76624286, 0.39777122, 0.25],
            [1.2145228, 0.79798769, 0.75],
            [1.7182164, 0.29869644, 0.6],
        ],
    )
    assert cloud.point_data["origId"].tolist() == [0, 1, 2, 3]
    assert cloud.point_data["origId"].dtype == np.int64
    assert cloud.point_data["active"].tolist() == [1, 1, 1, 1]  # `4{1}`
    assert cloud.point_data["U"].shape == (4, 3)
    # a list per particle has no place in an array of rows
    assert "collisionRecordsPairAccessed" not in cloud.point_data


@pytest.mark.parametrize("form", ["gzip", "binary"])
def test_openfoams_cloud_reads_the_same_in_every_form(form):
    reference = _cloud(FOAM_CASES / "esi_ascii")
    cloud = _cloud(FOAM_CASES / f"esi_{form}")
    # The binary run restarted from full-precision fields, the ASCII one from eight digits.
    np.testing.assert_allclose(cloud.points, reference.points, atol=1e-5)
    _assert_same_data(cloud, reference, atol=1e-4)


@pytest.mark.parametrize("form", ["ascii", "binary"])
def test_barycentric_coordinates_place_the_particles_where_positions_does(
    form, tmp_path
):
    source = FOAM_CASES / f"esi_{form}"
    reference = _cloud(source)
    shutil.copytree(source, tmp_path / "case")
    cloud = tmp_path / "case" / "0.04" / "lagrangian" / "kinematicCloud"
    (cloud / "positions").unlink()
    np.testing.assert_allclose(
        _cloud(tmp_path / "case").points, reference.points, atol=2e-8
    )
    # the Foundation's OpenFOAM keeps this form in `positions`
    (cloud / "coordinates").rename(cloud / "positions")
    np.testing.assert_allclose(
        _cloud(tmp_path / "case").points, reference.points, atol=2e-8
    )


def test_the_foundations_cloud_is_read():
    text, binary = (
        _cloud(FOAM_CASES / f"foundation_{form}") for form in ("ascii", "binary")
    )
    np.testing.assert_allclose(text.points, binary.points, atol=1e-5)
    _assert_same_data(text, binary, atol=1e-3)
    # injected at these heights, moving in x
    np.testing.assert_allclose(text.points[:, 2], [0.5, 0.25, 0.75, 0.6], atol=1e-6)


def test_a_damaged_compact_face_list_is_refused(tmp_path):
    shutil.copytree(FOAM_CASES / "esi_binary", tmp_path / "case")
    faces = tmp_path / "case" / "constant" / "polyMesh" / "faces"
    raw = faces.read_bytes()
    at = raw.index(b"85\n(") + 4
    for damaged in (
        raw[: at + 200],
        raw[:at] + np.int32(3).tobytes() + raw[at + 4 :],
        raw[: at + 4] + np.int32(2**30).tobytes() + raw[at + 8 :],
    ):
        faces.write_bytes(damaged)
        with pytest.raises(meshioplusplus.ReadError):
            meshioplusplus._core.openfoam_read(str(tmp_path / "case"))
        with pytest.raises(Exception):
            read(tmp_path / "case")


@pytest.mark.parametrize("binary", [False, True])
def test_written_zones_have_the_forms_openfoam_reads(tmp_path, binary):
    mesh = _grid(2)
    # the face between cells 0 and 1 from its owner's side, then its neighbour's
    sides = {}
    for facet in range(6):
        for cell in (0, 1):
            corners = mesh.cells[0].data[cell][list(_FACES["hexahedron"][facet])]
            sides.setdefault(tuple(sorted(corners)), []).append((cell, facet))
    owner, neighbour = next(v for v in sides.values() if len(v) == 2)
    mesh.regions = [
        meshioplusplus.Region("ahead", "side", np.array([owner])),
        meshioplusplus.Region("back", "side", np.array([neighbour])),
        meshioplusplus.Region("empty", "cell", np.empty(0, dtype=np.int64)),
        meshioplusplus.Region("set:few", "cell", np.array([1, 3])),
    ]
    meshioplusplus.openfoam.write(tmp_path / "case.foam", mesh, binary=binary)
    poly = tmp_path / "constant" / "polyMesh"
    zones = (poly / "faceZones").read_bytes()
    assert b"class       regIOobject;" in zones  # faceZoneList is refused
    assert zones.count(b"flipMap List<bool>") == 2
    if binary:
        assert b"cellLabels List<label> 0;" in (poly / "cellZones").read_bytes()
    # a set's entries are text whatever the file's format
    assert (poly / "sets" / "few").read_text().endswith("2\n(\n1\n3\n)\n")
    regions = _region_entries(meshioplusplus.openfoam.read(tmp_path / "case.foam"))
    assert [e[0] for e in regions[("ahead", "side")]] == [owner[0]]
    assert [e[0] for e in regions[("back", "side")]] == [neighbour[0]]
    assert regions[("empty", "cell")] == []
    assert regions[("set:few", "cell")] == [1, 3]


def test_a_decomposed_write_keeps_sets_and_gives_processor_patches_their_type(tmp_path):
    mesh = _grid(2)
    cells = len(mesh.cells[0].data)
    mesh.cell_data = {
        "T": [np.arange(cells, dtype=float)],
        "partition:part": [np.arange(cells) % 2],
    }
    mesh.regions = [
        meshioplusplus.Region("set:few", "cell", np.array([1, 3, 4])),
        meshioplusplus.Region("set:rim", "point", np.array([0, 5])),
    ]
    meshioplusplus.openfoam.write(tmp_path / "case.foam", mesh, decomposed=True)
    field = (tmp_path / "processor0" / "0" / "T").read_text()
    patch = field[field.index("procBoundary0to1") :]
    assert patch.split("type")[1].split(";")[0].strip() == "processor"
    back = meshioplusplus.openfoam.read(tmp_path / "case.foam")
    regions = _region_entries(back)
    assert regions[("set:few", "cell")] == [1, 3, 4]
    assert regions[("set:rim", "point")] == [0, 5]
    np.testing.assert_array_equal(back.cell_data["T"][0].ravel(), np.arange(cells))


def test_named_surfaces_of_another_format_become_patches(tmp_path):
    """Gmsh's physical surfaces are patches, and come back as groups of cells."""
    points = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1, 2)])
    hexes = [[0, 1, 4, 3, 6, 7, 10, 9], [1, 2, 5, 4, 7, 8, 11, 10]]
    mesh = meshioplusplus.Mesh(
        points.astype(float),
        [("hexahedron", hexes), ("quad", [[0, 6, 9, 3], [2, 5, 11, 8]])],
    )
    mesh.regions = [
        meshioplusplus.Region("water", "cell", [0, 1], dim=3, tag=1),
        meshioplusplus.Region("inlet", "cell", [2], dim=2, tag=2),
        meshioplusplus.Region("outlet", "cell", [3], dim=2, tag=3),
    ]
    meshioplusplus.write(tmp_path / "a.msh", mesh, file_format="gmsh")
    meshioplusplus.write(
        tmp_path / "case.foam", meshioplusplus.read(tmp_path / "a.msh")
    )
    text = (tmp_path / "constant" / "polyMesh" / "boundary").read_text()
    assert [n for n in ("inlet", "outlet", "defaultFaces") if f"{n}\n" in text] == [
        "inlet",
        "outlet",
        "defaultFaces",
    ]
    native = meshioplusplus.openfoam.read(tmp_path / "case.foam")
    from meshioplusplus.openfoam import _openfoam

    def patches(mesh):
        found = {r.name: r for r in mesh.regions if r.dim == 2}
        bases = np.cumsum([0] + [len(c.data) for c in mesh.cells])
        corners = {}
        for name, r in found.items():
            (k,) = r.entries
            b = int(np.searchsorted(bases, k, side="right")) - 1
            corners[name] = sorted(mesh.cells[b].data[k - bases[b]])
        return corners

    expected = {"inlet": [0, 3, 6, 9], "outlet": [2, 5, 8, 11]}
    assert patches(native) == expected
    assert patches(_openfoam.read(tmp_path / "case.foam")) == expected
    meshioplusplus.write(tmp_path / "b.msh", native, file_format="gmsh")
    names = {r.name: r.dim for r in meshioplusplus.read(tmp_path / "b.msh").regions}
    assert names["inlet"] == names["outlet"] == 2 and names["water"] == 3
