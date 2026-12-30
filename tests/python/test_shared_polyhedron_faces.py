"""``share_faces``: a face of two polyhedra stored once (roadmap 1.2.4).

VTK XML 2.5 (``.vtu``) and VTKHDF 2.9 let the second cell name the face as
``-(n + 1)``. Both engines write the same arrays, and VTK, when it is installed,
finds the same volumes.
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


def test_the_default_output_shares_nothing(tmp_path, fmt):
    ext, write = fmt
    mesh = _cubes(3)
    write(str(tmp_path / f"a{ext}"), mesh)
    write(str(tmp_path / f"b{ext}"), mesh, share_faces=False)
    first = (tmp_path / f"a{ext}").read_bytes()
    assert first == (tmp_path / f"b{ext}").read_bytes()
    if ext == ".vtu":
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
    assert (tmp_path / f"a{ext}").read_bytes() == (tmp_path / f"b{ext}").read_bytes()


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


def _vtk_volumes(path):
    """Cell volumes of a file, by VTK's reader and VTK's cell-size filter."""
    pytest.importorskip("vtkmodules")
    from vtkmodules.util.numpy_support import vtk_to_numpy
    from vtkmodules.vtkFiltersVerdict import vtkCellSizeFilter
    from vtkmodules.vtkIOHDF import vtkHDFReader
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader

    reader = (
        vtkHDFReader if path.suffix == ".vtkhdf" else vtkXMLUnstructuredGridReader
    )()
    reader.SetFileName(str(path))
    size = vtkCellSizeFilter()
    size.SetInputConnection(reader.GetOutputPort())
    size.Update()
    assert reader.GetErrorCode() == 0
    return vtk_to_numpy(size.GetOutput().GetCellData().GetArray("Volume"))


def test_vtk_finds_the_same_volumes(tmp_path, fmt):
    vtk = pytest.importorskip("vtkmodules.vtkCommonCore")
    if tuple(map(int, vtk.vtkVersion.GetVTKVersion().split(".")[:2])) < (9, 6):
        pytest.skip("VTK older than the shared-face layouts")
    ext, write = fmt
    path = tmp_path / f"v{ext}"
    write(str(path), _cubes(4, mixed=True), share_faces=True)
    np.testing.assert_allclose(_vtk_volumes(path), [1, 1 / 6, 1, 1, 1])
