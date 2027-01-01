"""VTK cells with no meshio++ type of their own, in every reader of VTK cells.

A poly-vertex, a poly-line and a triangle strip are read as the vertices, lines
and triangles they are made of, each with its parent's cell data; an empty cell
is read as nothing. Both engines read every file.
"""

import io

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus._vtk_common import split_cells, vtk_cells_from_data
from meshioplusplus.vtk._main import read as vtk_python
from meshioplusplus.vtp._vtp import read as vtp_python

POINTS = [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0], [2, 0, 0], [2, 1, 0]]

# The sections of one PolyData, in VTK's order, and what they are read as.
VERTICES = [[4], [0, 5]]
LINES = [[0, 1], [0, 2, 4, 5]]
POLYGONS = [[0, 2, 3, 1], [2, 4, 3]]
STRIPS = [[0, 1, 2, 3, 4]]
CELLS = [
    ("vertex", [[4], [0], [5]], [0, 1, 1]),
    ("line", [[0, 1], [0, 2], [2, 4], [4, 5]], [2, 3, 3, 3]),
    ("quad", [[0, 2, 3, 1]], [4]),
    ("triangle", [[2, 4, 3], [0, 1, 2], [2, 1, 3], [2, 3, 4]], [5, 6, 6, 6]),
]


def _check(mesh, name="c"):
    assert [c.type for c in mesh.cells] == [c[0] for c in CELLS]
    for block, data, (_, nodes, rows) in zip(mesh.cells, mesh.cell_data[name], CELLS):
        assert np.asarray(block.data).tolist() == nodes
        assert np.asarray(data).reshape(-1).tolist() == rows


def _both(python, native, path, **kwargs):
    return [python(path, **kwargs), native(str(path), **kwargs)]


def _legacy(
    version, binary, order=("VERTICES", "LINES", "POLYGONS", "TRIANGLE_STRIPS")
):
    lists = dict(
        VERTICES=VERTICES, LINES=LINES, POLYGONS=POLYGONS, TRIANGLE_STRIPS=STRIPS
    )
    f = io.BytesIO()

    def put(values, dtype):
        if binary:
            f.write(np.asarray(values, dtype=">" + dtype).tobytes() + b"\n")
        else:
            f.write(" ".join(map(str, np.ravel(values))).encode() + b"\n")

    f.write(f"# vtk DataFile Version {version}\ntitle\n\n".encode())
    f.write(b"BINARY\n" if binary else b"ASCII\n")
    f.write(b"DATASET POLYDATA\nPOINTS 6 float\n")
    put(POINTS, "f4")
    for name in order:
        cells = lists[name]
        flat = sum(cells, [])
        if version == "5.1":
            offsets = np.cumsum([0] + [len(c) for c in cells])
            f.write(
                f"{name} {len(offsets)} {len(flat)}\nOFFSETS vtktypeint64\n".encode()
            )
            put(offsets, "i8")
            f.write(b"CONNECTIVITY vtktypeint64\n")
            put(flat, "i8")
        else:
            counted = sum(([len(c)] + c for c in cells), [])
            f.write(f"{name} {len(cells)} {len(counted)}\n".encode())
            put(counted, "i4")
    f.write(b"CELL_DATA 7\nSCALARS c int 1\nLOOKUP_TABLE default\n")
    put(range(7), "i4")
    f.write(b"POINT_DATA 6\nGLOBAL_IDS ids vtkIdType\n")
    put(range(10, 16), "i4")
    f.write(b"NORMALS n float\n")
    put([[0, 0, 1]] * 6, "f4")
    f.write(b"TEXTURE_COORDINATES uv 2 float\n")
    put([[0, 1]] * 6, "f4")
    return f.getvalue()


@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("version", ["3.0", "5.1"])
@pytest.mark.parametrize("reverse", [False, True])
def test_legacy_polydata(version, binary, reverse, tmp_path):
    path = tmp_path / "a.vtk"
    order = ["VERTICES", "LINES", "POLYGONS", "TRIANGLE_STRIPS"]
    # Cell data follow VTK's order of the sections, not the file's.
    path.write_bytes(_legacy(version, binary, order[::-1] if reverse else order))
    for mesh in _both(vtk_python, _core.vtk_read, path):
        _check(mesh)
        assert np.ravel(mesh.point_data["ids"]).tolist() == list(range(10, 16))
        assert mesh.point_data["n"].shape == (6, 3)
        assert mesh.point_data["uv"].shape == (6, 2)


@pytest.mark.parametrize(
    "text",
    [
        "DATASET POLYDATA\nPOINTS 3 float\n0 0 0 1 0 0 0 1 0\nPOLYGONS 1 3\n2 0 1\n",
        "DATASET POLYDATA\nPOINTS 3 float\n0 0 0 1 0 0 0 1 0\nPOLYGONS 2 4\n3 0 1 2\n",
        "DATASET POLYDATA\nPOINTS 3 float\n0 0 0 1 0 0 0 1 0\nPOLYGONS 1 4\n9 0 1 2\n",
        "DATASET POLYDATA\nPOINTS 3 float\n0 0 0 1 0 0 0 1 0\nPOLYGONS 1 4\n3 0 1\n",
        "FIELD FieldData 1\na 1 2 int\n1 2\n",
    ],
)
def test_malformed_legacy_files_are_read_errors(text, tmp_path):
    path = tmp_path / "a.vtk"
    path.write_text("# vtk DataFile Version 3.0\nt\nASCII\n" + text)
    for read in (vtk_python, lambda p: _core.vtk_read(str(p))):
        with pytest.raises(meshioplusplus.ReadError):
            read(path)


def test_legacy_values_beside_their_keyword(tmp_path):
    path = tmp_path / "a.vtk"
    path.write_text(
        "# vtk DataFile Version 3.0\nt\nASCII\nDATASET UNSTRUCTURED_GRID\n"
        "FIELD FieldData 2\nids 1 2 int\n7 8\n\nother 1 1 int\n9\n"
        "POINTS 3 float 0 0 0\n1 0 0 0 1 0\nCELLS 2 8 4 0 1 2 0\n2 0 1\n"
        "CELL_TYPES 2\n4 3\n"
    )
    for mesh in _both(vtk_python, _core.vtk_read, path):
        assert mesh.points.tolist() == [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
        assert [c.type for c in mesh.cells] == ["line"]
        assert mesh.cells[0].data.tolist() == [[0, 1], [1, 2], [2, 0], [0, 1]]
        assert np.ravel(mesh.field_data["ids"]).tolist() == [7, 8]
        assert np.ravel(mesh.field_data["other"]).tolist() == [9]


def _array(name, values, kind="Int64"):
    values = " ".join(map(str, np.ravel(values)))
    return f'<DataArray type="{kind}" Name="{name}" format="ascii">{values}</DataArray>'


def _vtp(pieces=1):
    body = ""
    for _ in range(pieces):
        body += (
            '<Piece NumberOfPoints="6" NumberOfVerts="2" NumberOfLines="2" '
            'NumberOfPolys="2" NumberOfStrips="1"><CellData>'
            + _array("c", range(7), "Int32")
            + '</CellData><Points><DataArray type="Float64" NumberOfComponents="3" '
            'format="ascii">'
            + " ".join(map(str, np.ravel(POINTS)))
            + "</DataArray></Points>"
        )
        for tag, cells in [
            ("Verts", VERTICES),
            ("Lines", LINES),
            ("Polys", POLYGONS),
            ("Strips", STRIPS),
        ]:
            ends = np.cumsum([len(c) for c in cells])
            body += (
                f"<{tag}>{_array('connectivity', sum(cells, []))}"
                f"{_array('offsets', ends)}</{tag}>"
            )
        body += "</Piece>"
    return (
        '<?xml version="1.0"?><VTKFile type="PolyData" version="0.1" '
        f'byte_order="LittleEndian"><PolyData>{body}</PolyData></VTKFile>'
    )


def test_vtp(tmp_path):
    path = tmp_path / "a.vtp"
    path.write_text(_vtp())
    for mesh in _both(vtp_python, _core.vtp_read, path):
        _check(mesh)
    path.write_text(_vtp(pieces=2))
    python, native = _both(vtp_python, _core.vtp_read, path)
    assert [(c.type, c.data.tolist()) for c in python.cells] == [
        (c.type, c.data.tolist()) for c in native.cells
    ]
    for a, b in zip(python.cell_data["c"], native.cell_data["c"]):
        assert np.array_equal(a, b)
    assert sum(len(c.data) for c in native.cells) == 24


def test_text_arrays_are_skipped(tmp_path, capfd):
    path = tmp_path / "a.vtp"
    text = _array("names", [97, 0] * 7, "String")
    path.write_text(_vtp().replace("<CellData>", "<CellData>" + text))
    for mesh in _both(vtp_python, _core.vtp_read, path):
        _check(mesh)
        assert list(mesh.cell_data) == ["c"]
    assert capfd.readouterr().err.count("'names' of type 'String'") == 2


def test_a_region_of_a_split_cell_names_its_first_part(tmp_path):
    path = tmp_path / "a.vtp"
    regions = (
        "<FieldData>"
        '<DataArray type="Int64" Name="region:cell:r" format="ascii" '
        'NumberOfTuples="2">3 5</DataArray></FieldData>'
    )
    path.write_text(_vtp().replace("<PolyData>", "<PolyData>" + regions))
    python, native = _both(vtp_python, _core.vtp_read, path)
    for mesh in (python, native):
        assert [(r.name, r.kind) for r in mesh.regions] == [("r", "cell")]
        assert np.ravel(mesh.regions[0].entries).tolist() == [4, 8]


def test_vtu(tmp_path):
    cells = VERTICES + LINES + POLYGONS + [[]] + STRIPS
    types = [1, 2, 3, 4, 9, 5, 0, 6]
    rows = [0, 1, 2, 3, 4, 5, 99, 6]
    path = tmp_path / "a.vtu"
    path.write_text(
        '<?xml version="1.0"?><VTKFile type="UnstructuredGrid" version="0.1" '
        'byte_order="LittleEndian"><UnstructuredGrid>'
        '<Piece NumberOfPoints="6" NumberOfCells="8"><CellData>'
        + _array("c", rows, "Int32")
        + '</CellData><Points><DataArray type="Float64" NumberOfComponents="3" '
        'format="ascii">'
        + " ".join(map(str, np.ravel(POINTS)))
        + "</DataArray></Points><Cells>"
        + _array("connectivity", sum(cells, []))
        + _array("offsets", np.cumsum([len(c) for c in cells]))
        + _array("types", types, "UInt8")
        + "</Cells></Piece></UnstructuredGrid></VTKFile>"
    )
    from meshioplusplus.vtu._vtu import read as vtu_python

    for mesh in _both(vtu_python, _core.vtu_read, path):
        _check(mesh)
    info = meshioplusplus.read_metadata(path)
    assert [(b["type"], b["num_cells"]) for b in info["cell_blocks"]] == [
        (c[0], len(c[1])) for c in CELLS
    ]


def test_split_cells_alone():
    assert split_cells([0, 1], [2], [3]) is None
    conn, ends, types, parent = split_cells(
        np.arange(4), np.array([1, 2, 2, 4]), np.array([4, 2, 0, 6])
    )
    # A poly-line of one node and a strip of two stand for no cell.
    assert conn.tolist() == [1] and ends.tolist() == [1]
    assert types.tolist() == [1] and parent.tolist() == [1]
    cells, data = vtk_cells_from_data(
        np.zeros(0, dtype=int), np.array([0]), np.array([0]), {"c": np.array([1.0])}
    )
    assert cells == [] and not any(map(len, data.values()))
