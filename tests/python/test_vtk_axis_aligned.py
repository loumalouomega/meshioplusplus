"""``VTK_PIXEL`` and ``VTK_VOXEL`` (what VTK makes of image data cast to an
unstructured grid), and the prisms and linear-quadratic cells, in every reader of
a VTK file."""

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core

POINTS = [[k & 1, (k >> 1) & 1, k >> 2] for k in range(8)]
CONN = list(range(8)) + [0, 1, 2, 3]
CELLS = {
    "hexahedron": [[0, 1, 3, 2, 4, 5, 7, 6]],
    "quad": [[0, 1, 3, 2]],
}


def _numbers(rows):
    return " ".join(str(v) for v in np.ravel(rows))


def _vtk42(path):
    path.write_text(
        "# vtk DataFile Version 4.2\nx\nASCII\nDATASET UNSTRUCTURED_GRID\n"
        f"POINTS 8 double\n{_numbers(POINTS)}\n"
        "CELLS 2 14\n8 0 1 2 3 4 5 6 7\n4 0 1 2 3\nCELL_TYPES 2\n11\n8\n"
    )


def _vtk51(path):
    path.write_text(
        "# vtk DataFile Version 5.1\nx\nASCII\nDATASET UNSTRUCTURED_GRID\n"
        f"POINTS 8 double\n{_numbers(POINTS)}\n"
        f"CELLS 3 12\nOFFSETS vtktypeint64\n0 8 12\nCONNECTIVITY vtktypeint64\n"
        f"{_numbers(CONN)}\nCELL_TYPES 2\n11\n8\n"
    )


def _vtu(path):
    def array(name, kind, values, extra=""):
        return (
            f'<DataArray type="{kind}" Name="{name}" format="ascii"{extra}>'
            f"{_numbers(values)}</DataArray>"
        )

    points = array("Points", "Float64", POINTS, ' NumberOfComponents="3"')
    path.write_text(
        '<?xml version="1.0"?><VTKFile type="UnstructuredGrid" version="0.1" '
        'byte_order="LittleEndian"><UnstructuredGrid>'
        '<Piece NumberOfPoints="8" NumberOfCells="2">'
        f"<Points>{points}</Points><Cells>{array('connectivity', 'Int64', CONN)}"
        f"{array('offsets', 'Int64', [8, 12])}{array('types', 'UInt8', [11, 8])}"
        "</Cells></Piece></UnstructuredGrid></VTKFile>"
    )


def _vtkhdf(path):
    h5py = pytest.importorskip("h5py")
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 0])
        g.attrs["Type"] = np.bytes_("UnstructuredGrid")
        g["NumberOfPoints"] = [8]
        g["NumberOfCells"] = [2]
        g["NumberOfConnectivityIds"] = [12]
        g["Points"] = np.array(POINTS, dtype=float)
        g["Connectivity"] = CONN
        g["Offsets"] = [0, 8, 12]
        g["Types"] = np.array([11, 8], dtype=np.uint8)


def _readers(ext):
    if ext == ".vtk":
        from meshioplusplus.vtk import _main

        return [_main.read, _core.vtk_read]
    if ext == ".vtu":
        from meshioplusplus.vtu import _vtu as module

        return [module.read, _core.vtu_read]
    from meshioplusplus.vtkhdf import _vtkhdf as module

    core = [_core.vtkhdf_read] if getattr(_core, "__has_hdf5__", False) else []
    return [module.read] + core


@pytest.mark.parametrize(
    "make, ext",
    [(_vtk42, ".vtk"), (_vtk51, ".vtk"), (_vtu, ".vtu"), (_vtkhdf, ".vtkhdf")],
)
def test_pixels_and_voxels(tmp_path, make, ext):
    path = tmp_path / f"a{ext}"
    make(path)
    for read in [meshioplusplus.read, *_readers(ext)]:
        mesh = read(str(path))
        got = {b.type: np.asarray(b.data).tolist() for b in mesh.cells}
        assert got == CELLS, read


@pytest.mark.parametrize("ext", [".vtk", ".vtu", ".vtkhdf"])
@pytest.mark.parametrize(
    "cell_type, count",
    [("penta_prism", 10), ("hexa_prism", 12), ("quad6", 6), ("wedge12", 12)],
)
def test_rare_cells_round_trip(tmp_path, ext, cell_type, count):
    if ext == ".vtkhdf":
        pytest.importorskip("h5py")
    points = np.random.default_rng(0).random((count, 3))
    mesh = meshioplusplus.Mesh(points, [(cell_type, np.arange(count)[None])])
    path = tmp_path / f"a{ext}"
    meshioplusplus.write(path, mesh)
    for read in [meshioplusplus.read, *_readers(ext)]:
        back = read(str(path))
        assert [b.type for b in back.cells] == [cell_type], read
        np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
