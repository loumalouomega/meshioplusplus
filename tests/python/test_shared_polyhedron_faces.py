"""``share_faces``: a face of two polyhedra stored once (roadmap 1.2.4).

VTK XML 2.5 (``.vtu``) and VTKHDF 2.9 let the second cell name the face as
``-(n + 1)``. Both engines write the same arrays, and VTK, when it is installed,
reads the same faces.
"""

import re

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _cli, _core
from meshioplusplus.vtkhdf import _vtkhdf
from meshioplusplus.vtu import _vtu

_CORE_HDF5 = getattr(_core, "__has_hdf5__", False)
_FORMATS = {
    "vtu-core": (".vtu", mio.vtu.write),
    "vtu-python": (".vtu", _vtu.write),
    "vtkhdf-core": (".vtkhdf", mio.vtkhdf.write),
    "vtkhdf-python": (".vtkhdf", _vtkhdf.write),
}


@pytest.fixture(params=list(_FORMATS))
def fmt(request):
    if request.param.startswith("vtkhdf"):
        pytest.importorskip("h5py")
        if request.param.endswith("core") and not _CORE_HDF5:
            pytest.skip("core built without HDF5")
    return _FORMATS[request.param]


def _cubes(n, mixed=False):
    """A row of ``n`` unit cubes as polyhedra, their faces turned outwards, each
    starting at a node that depends on the cell; ``mixed`` puts a tetrahedron
    between two polyhedral blocks."""
    points = np.array(
        [[x, y, z] for x in range(n + 1) for y in (0, 1) for z in (0, 1)], dtype=float
    )
    cells = []
    for c in range(n):
        a, b = 4 * c, 4 * (c + 1)
        faces = [
            [a, a + 1, a + 3, a + 2],
            [b, b + 2, b + 3, b + 1],
            [a, b, b + 1, a + 1],
            [a + 2, a + 3, b + 3, b + 2],
            [a, a + 2, b + 2, b],
            [a + 1, b + 1, b + 3, a + 3],
        ]
        cells.append([np.roll(f, c) for f in faces])
    if not mixed:
        return mio.Mesh(points, [("polyhedron8", cells)])
    return mio.Mesh(
        points,
        [
            ("polyhedron8", cells[:1]),
            ("tetra", np.array([[0, 2, 1, 4]])),
            ("polyhedron8", cells[1:]),
        ],
        cell_data={"id": [np.array([0]), np.array([9]), np.arange(1, n)]},
    )


def _oriented(mesh):
    """Every polyhedron's faces, each turned to start at its smallest node."""
    return [
        [tuple(np.roll(f, -int(np.argmin(f))).tolist()) for f in cell]
        for block in mesh.cells
        if block.type.startswith("polyhedron")
        for cell in block.data
    ]


@pytest.mark.parametrize("mixed", [False, True])
def test_a_common_face_is_written_once_and_reads_back(tmp_path, fmt, mixed):
    ext, write = fmt
    mesh = _cubes(4, mixed)
    path = tmp_path / f"shared{ext}"
    write(str(path), mesh, share_faces=True)
    if ext == ".vtu":
        write(str(tmp_path / "a.vtu"), mesh, binary=False, share_faces=True)
        text = (tmp_path / "a.vtu").read_text()
        body = re.search(r'Name="polyhedron_to_faces"[^>]*>([^<]*)<', text)[1]
        ids = np.array(body.split(), dtype=int)
        assert 'version="2.5"' in text and "faceoffsets" not in text
    else:
        import h5py

        with h5py.File(path) as f:
            assert f["VTKHDF"].attrs["Version"].tolist() == [2, 9]
            ids = f["VTKHDF/PolyhedronToFaces"][()]
            assert f["VTKHDF/NumberOfFaces"][()].tolist() == [4 * 6 - 3]
    # 24 faces, 3 of them the second side of one already there.
    assert (ids < 0).sum() == 3 and ids.max() == 20 and len(ids) == 24

    for read in (mio.read, _vtu.read if ext == ".vtu" else _vtkhdf.read):
        back = read(str(path))
        assert _oriented(back) == _oriented(mesh)
        assert [b.type for b in back.cells] == [b.type for b in mesh.cells]
        for name, blocks in mesh.cell_data.items():
            for a, b in zip(blocks, back.cell_data[name]):
                np.testing.assert_array_equal(a, b)


def _hdf5_contents(path):
    """Every object of an HDF5 file with its type, values and attributes."""
    import h5py

    out = {}

    def visit(name, node):
        data = node[()] if isinstance(node, h5py.Dataset) else None
        out[name] = (
            None if data is None else (data.dtype.str, data.shape, data.tobytes()),
            sorted((k, np.asarray(v).tolist()) for k, v in node.attrs.items()),
        )

    with h5py.File(path) as f:
        visit("/", f)
        f.visititems(visit)
    return out


def _same_output(a, b):
    """Two writes of one mesh. HDF5 stamps the time into its object headers, so
    its files are compared by content: the bytes differ across a second."""
    if a.suffix == ".vtkhdf":
        assert _hdf5_contents(a) == _hdf5_contents(b)
    else:
        assert a.read_bytes() == b.read_bytes()


def test_the_default_output_shares_nothing(tmp_path, fmt):
    ext, write = fmt
    mesh = _cubes(3)
    write(str(tmp_path / f"a{ext}"), mesh)
    write(str(tmp_path / f"b{ext}"), mesh, share_faces=False)
    _same_output(tmp_path / f"a{ext}", tmp_path / f"b{ext}")
    if ext == ".vtu":
        first = (tmp_path / f"a{ext}").read_bytes()
        assert b'version="0.1"' in first and b'Name="faceoffsets"' in first
    else:
        import h5py

        with h5py.File(tmp_path / f"a{ext}") as f:
            assert f["VTKHDF"].attrs["Version"].tolist() == [2, 5]
            assert f["VTKHDF/PolyhedronToFaces"][()].tolist() == list(range(18))


def test_a_mesh_without_polyhedra_ignores_the_option(tmp_path, fmt):
    ext, write = fmt
    tet = mio.Mesh(np.eye(4)[:, :3], [("tetra", np.array([[0, 1, 2, 3]]))])
    write(str(tmp_path / f"a{ext}"), tet)
    write(str(tmp_path / f"b{ext}"), tet, share_faces=True)
    _same_output(tmp_path / f"a{ext}", tmp_path / f"b{ext}")


def test_faces_that_only_share_nodes_stay_apart(tmp_path, fmt):
    """A crossed quad has the nodes of its neighbour's face, not its boundary."""
    ext, write = fmt
    mesh = _cubes(2)
    crossed = mesh.cells[0].data[1][0]
    crossed[[1, 2]] = crossed[[2, 1]]
    path = tmp_path / f"crossed{ext}"
    write(str(path), mesh, share_faces=True)
    assert _oriented(mio.read(path)) == _oriented(mesh)


def test_both_engines_write_the_same_face_table(tmp_path):
    mesh = _cubes(5, mixed=True)
    names = (
        "face_connectivity",
        "face_offsets",
        "polyhedron_to_faces",
        "polyhedron_offsets",
        "connectivity",
        "offsets",
        "types",
    )
    texts = []
    for i, write in enumerate((mio.vtu.write, _vtu.write)):
        path = tmp_path / f"{i}.vtu"
        write(str(path), mesh, binary=False, share_faces=True)
        texts.append(path.read_text())
    for name in names:
        a, b = (re.search(rf'Name="{name}"[^>]*>([^<]*)<', t)[1].split() for t in texts)
        assert a == b, name


def test_a_version_too_old_for_shared_faces_is_refused(tmp_path):
    pytest.importorskip("h5py")
    for write in (mio.vtkhdf.write, _vtkhdf.write):
        with pytest.raises(mio.WriteError, match=r"shared polyhedron face needs.*2\.9"):
            write(
                str(tmp_path / "x.vtkhdf"), _cubes(2), version=(2, 8), share_faces=True
            )


def _block(n):
    """``n`` cubed unit cubes as polyhedra: in a block nearly every face is shared
    (in a row of cubes one in six is, which does not pay for the extra array)."""
    box = mio.box((n, n, n))
    faces = np.array(
        [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6]]
        + [[3, 0, 4, 7]]
    )
    cells = [[cell[f] for f in faces] for cell in box.cells[0].data]
    return mio.Mesh(box.points, [("polyhedron8", cells)])


@pytest.mark.parametrize("appended", [False, True])
def test_the_file_is_smaller(tmp_path, appended):
    mesh = _block(8)
    sizes = []
    for share in (False, True):
        path = tmp_path / f"{share}.vtu"
        mio.vtu.write(
            str(path), mesh, compression=None, appended=appended, share_faces=share
        )
        sizes.append(path.stat().st_size)
    assert sizes[1] < 0.9 * sizes[0]


def test_convert_share_faces(tmp_path):
    source, out = str(tmp_path / "in.vtu"), str(tmp_path / "out.vtu")
    mio.write(source, _cubes(3))
    _cli.main(["convert", source, out, "--share-faces", "--ascii"])
    assert "polyhedron_to_faces" in open(out).read()
    assert _oriented(mio.read(out)) == _oriented(_cubes(3))
    with pytest.raises(ValueError, match="--share-faces: format 'vtk'"):
        _cli.main(["convert", source, str(tmp_path / "out.vtk"), "--share-faces"])


def _apart(n):
    """``n`` cubes with nodes of their own and a tetrahedron after the first."""
    row = _cubes(1)
    points = np.vstack([row.points + [3 * c, 0, 0] for c in range(n)])
    cubes = [[f + 8 * c for f in row.cells[0].data[0]] for c in range(n)]
    tetra = ("tetra", np.array([[0, 2, 1, 4]]))
    return mio.Mesh(
        points, [("polyhedron8", cubes[:1]), tetra, ("polyhedron8", cubes[1:])]
    )


def _vtk_faces(path):
    """The faces of a file's polyhedra, by VTK's own reader."""
    pytest.importorskip("vtkmodules")
    from vtkmodules.vtkCommonCore import vtkIdList
    from vtkmodules.vtkIOHDF import vtkHDFReader
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader

    reader = (
        vtkHDFReader if path.suffix == ".vtkhdf" else vtkXMLUnstructuredGridReader
    )()
    reader.SetFileName(str(path))
    reader.Update()
    assert reader.GetErrorCode() == 0
    grid = reader.GetOutput()
    out = []
    for c in range(grid.GetNumberOfCells()):
        if grid.GetCellType(c) != 42:
            continue
        ids = vtkIdList()
        grid.GetFaceStream(c, ids)
        stream = [ids.GetId(i) for i in range(ids.GetNumberOfIds())]
        faces, at = [], 1
        for _ in range(stream[0]):
            face = np.array(stream[at + 1 : at + 1 + stream[at]])
            faces.append(tuple(np.roll(face, -int(np.argmin(face))).tolist()))
            at += 1 + stream[at]
        out.append(faces)
    return out


def _vtk_at_least(major, minor):
    vtk = pytest.importorskip("vtkmodules.vtkCommonCore")
    version = tuple(map(int, vtk.vtkVersion.GetVTKVersion().split(".")[:2]))
    if version < (major, minor):
        pytest.skip(f"VTK older than {major}.{minor}")


@pytest.mark.parametrize("share", [False, True])
def test_vtk_reads_the_same_faces(tmp_path, fmt, share):
    # No face is common, so a VTK that knows the four arrays but not the signed
    # ids of a shared face (9.7) reads the file whichever way it is written.
    ext, write = fmt
    if share or ext == ".vtkhdf":
        _vtk_at_least(9, 6)
    path = tmp_path / f"v{ext}"
    write(str(path), _apart(3), share_faces=share)
    assert _vtk_faces(path) == _oriented(_apart(3))


def test_vtk_reads_shared_faces(tmp_path, fmt):
    model = pytest.importorskip("vtkmodules.vtkCommonDataModel")
    if not hasattr(model, "vtkPolyhedronCellArray"):
        # Such a VTK takes -(n + 1) for a face id and reads out of bounds.
        pytest.skip("VTK without signed face ids (VTK XML 2.5, VTKHDF 2.9)")
    ext, write = fmt
    path = tmp_path / f"v{ext}"
    write(str(path), _cubes(4, mixed=True), share_faces=True)
    assert _vtk_faces(path) == _oriented(_cubes(4, mixed=True))


# What VTK 9.7.3's vtkXMLUnstructuredGridWriter writes for _apart(1): the offsets
# are where each face and each cell ends, without the first 0.
_VTK_WRITTEN = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="2.3" byte_order="LittleEndian" header_type="UInt32">
<UnstructuredGrid><Piece NumberOfPoints="8" NumberOfCells="2">
<Points><DataArray type="Float32" NumberOfComponents="3" format="ascii">
0 0 0 0 0 1 0 1 0 0 1 1 1 0 0 1 0 1 1 1 0 1 1 1</DataArray></Points>
<Cells>
<DataArray type="Int64" Name="connectivity" format="ascii">0 2 1 4 0 1 2 3 4 5 6 7</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">4 12</DataArray>
<DataArray type="UInt8" Name="types" format="ascii">10 42</DataArray>
<DataArray type="Int64" Name="face_connectivity" format="ascii">
0 1 3 2 4 6 7 5 0 4 5 1 2 3 7 6 0 2 6 4 1 5 7 3</DataArray>
<DataArray type="Int64" Name="face_offsets" format="ascii">%s</DataArray>
<DataArray type="Int64" Name="polyhedron_to_faces" format="ascii">0 1 2 3 4 5</DataArray>
<DataArray type="Int64" Name="polyhedron_offsets" format="ascii">%s</DataArray>
</Cells></Piece></UnstructuredGrid></VTKFile>
"""


@pytest.mark.parametrize("read", [mio.vtu.read, _vtu.read])
@pytest.mark.parametrize("first", ["", "0 "])
def test_a_file_vtk_wrote(tmp_path, read, first):
    path = tmp_path / "vtk.vtu"
    path.write_text(_VTK_WRITTEN % (first + "4 8 12 16 20 24", first + "0 6"))
    mesh = read(str(path))
    assert [c.type for c in mesh.cells] == ["tetra", "polyhedron8"]
    assert _oriented(mesh) == _oriented(_cubes(1))


@pytest.mark.parametrize("read", [mio.vtu.read, _vtu.read])
def test_polyhedron_offsets_of_another_length_are_refused(tmp_path, read):
    path = tmp_path / "bad.vtu"
    path.write_text(_VTK_WRITTEN % ("4 8 12 16 20 24", "6"))
    with pytest.raises(mio.ReadError, match="NumberOfCells entries"):
        read(str(path))


@pytest.mark.parametrize("read", [mio.vtu.read, _vtu.read])
def test_a_file_vtk_writes_here(tmp_path, read):
    _vtk_at_least(9, 6)
    from vtkmodules.vtkIOXML import (
        vtkXMLUnstructuredGridReader,
        vtkXMLUnstructuredGridWriter,
    )

    mio.vtu.write(str(tmp_path / "in.vtu"), _cubes(3, mixed=True))
    reader = vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(tmp_path / "in.vtu"))
    writer = vtkXMLUnstructuredGridWriter()
    writer.SetInputConnection(reader.GetOutputPort())
    writer.SetFileName(str(tmp_path / "out.vtu"))
    assert writer.Write() == 1
    assert _oriented(read(str(tmp_path / "out.vtu"))) == _oriented(_cubes(3, True))
