"""VTK XML files as VTK itself writes them, where they differ from our own writers'."""

import struct
import zlib

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core
from meshioplusplus.vti import _vti
from meshioplusplus.vtm import _vtm
from meshioplusplus.vtr import _vtr
from meshioplusplus.vts import _vts
from meshioplusplus.vtu import _vtu

ENGINES = pytest.mark.parametrize("engine", ["core", "python"])


def _read(engine, fmt, path):
    twin = {"vti": _vti, "vtm": _vtm, "vtr": _vtr, "vts": _vts, "vtu": _vtu}[fmt]
    return (getattr(_core, f"{fmt}_read") if engine == "core" else twin.read)(str(path))


def _array(name, values, kind="Float64", components=1):
    return (
        f'<DataArray type="{kind}" Name="{name}" NumberOfComponents="{components}" '
        f'format="ascii">{" ".join(map(str, values))}</DataArray>'
    )


def _grid_file(path, kind, extent, geometry, cell_values):
    attributes = ' Origin="1 2 3" Spacing="1 2 4"' if kind == "ImageData" else ""
    path.write_text(
        f'<VTKFile type="{kind}" version="1.0" byte_order="LittleEndian">'
        f'<{kind} WholeExtent="{extent}"{attributes}><Piece Extent="{extent}">'
        f'{geometry}<CellData>{_array("c", cell_values)}</CellData>'
        f"</Piece></{kind}></VTKFile>"
    )
    return path


@ENGINES
@pytest.mark.parametrize("fmt", ["vti", "vtr", "vts"])
def test_flat_grids_have_quads(tmp_path, engine, fmt):
    """A grid of one layer of points, which VTK reads as quads."""
    if fmt == "vti":
        kind, geometry = "ImageData", ""
    elif fmt == "vtr":
        kind = "RectilinearGrid"
        geometry = (
            f'<Coordinates>{_array("x_coordinates", [1, 2, 3])}'
            f'{_array("y_coordinates", [2])}{_array("z_coordinates", [3, 7])}'
            "</Coordinates>"
        )
    else:
        kind = "StructuredGrid"
        points = [v for z in (3, 7) for x in (1, 2, 3) for v in (x, 2, z)]
        geometry = f'<Points>{_array("Points", points, components=3)}</Points>'
    path = _grid_file(tmp_path / f"a.{fmt}", kind, "0 2 0 0 0 1", geometry, [5, 6])
    mesh = _read(engine, fmt, path)
    np.testing.assert_allclose(
        mesh.points[[0, 2, 5]], [[1, 2, 3], [3, 2, 3], [3, 2, 7]]
    )
    assert [c.type for c in mesh.cells] == ["quad"]
    np.testing.assert_array_equal(mesh.cells[0].data, [[0, 1, 4, 3], [1, 2, 5, 4]])
    np.testing.assert_array_equal(mesh.cell_data["c"][0], [5, 6])
    info = mio.read_metadata(path)
    assert [(b["type"], b["num_cells"]) for b in info["cell_blocks"]] == [("quad", 2)]


@ENGINES
def test_a_row_of_points_has_lines(tmp_path, engine):
    path = _grid_file(tmp_path / "a.vti", "ImageData", "0 0 0 2 0 0", "", [5, 6])
    mesh = _read(engine, "vti", path)
    assert mesh.cells[0].type == "line"
    np.testing.assert_array_equal(mesh.cells[0].data, [[0, 1], [1, 2]])


@ENGINES
def test_multiblock_files_of_structured_pieces(tmp_path, engine):
    _grid_file(tmp_path / "a.vti", "ImageData", "0 2 0 0 0 1", "", [5, 6])
    _grid_file(tmp_path / "b.vti", "ImageData", "0 1 0 1 0 1", "", [7])
    path = tmp_path / "m.vtm"
    path.write_text(
        '<VTKFile type="vtkMultiBlockDataSet" version="1.0"><vtkMultiBlockDataSet>'
        '<DataSet index="0" name="flat" file="a.vti"/>'
        '<DataSet index="1" name="solid" file="b.vti"/>'
        "</vtkMultiBlockDataSet></VTKFile>"
    )
    mesh = _read(engine, "vtm", path)
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("quad", 2),
        ("hexahedron", 1),
    ]
    assert {r.name: r.entries.tolist() for r in mesh.regions} == {
        "flat": [0, 1],
        "solid": [2],
    }
    assert mio.read_metadata(path)["num_points"] == 14


@ENGINES
@pytest.mark.parametrize("encoding", ["raw", "base64"])
@pytest.mark.parametrize("blocks", [1, 2])
def test_arrays_that_fill_their_last_block(tmp_path, engine, encoding, blocks):
    """VTK gives the size of the last block as 0 when the data fill it."""
    import base64

    def compressed(data):
        parts = [zlib.compress(data[i : i + 32768]) for i in range(0, len(data), 32768)]
        head = [len(parts), 32768, len(data) % 32768, *map(len, parts)]
        head = struct.pack(f"<{len(head)}I", *head)
        if encoding == "raw":
            return head + b"".join(parts)
        return base64.b64encode(head) + base64.b64encode(b"".join(parts))

    n = blocks * 4096
    values = np.arange(n, dtype="<f8") + 0.25
    points = np.zeros((n, 3), dtype="<f8")
    points[:, 0] = np.arange(n)
    payload, offsets = b"", []
    for array in (
        points,
        values,
        np.arange(n, dtype="<i8"),
        np.arange(1, n + 1, dtype="<i8"),
        np.ones(n, dtype="u1"),
    ):
        offsets.append(len(payload))
        payload += compressed(array.tobytes())

    def header(name, kind, index, components=1):
        return (
            f'<DataArray type="{kind}" Name="{name}" NumberOfComponents="{components}" '
            f'format="appended" offset="{offsets[index]}"/>'
        )

    text = (
        '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian" '
        'header_type="UInt32" compressor="vtkZLibDataCompressor"><UnstructuredGrid>'
        f'<Piece NumberOfPoints="{n}" NumberOfCells="{n}">'
        f'<PointData>{header("a", "Float64", 1)}</PointData>'
        f'<Points>{header("Points", "Float64", 0, 3)}</Points>'
        f'<Cells>{header("connectivity", "Int64", 2)}{header("offsets", "Int64", 3)}'
        f'{header("types", "UInt8", 4)}</Cells></Piece></UnstructuredGrid>'
        f'<AppendedData encoding="{encoding}">_'
    )
    path = tmp_path / "a.vtu"
    path.write_bytes(text.encode() + payload + b"</AppendedData></VTKFile>")
    mesh = _read(engine, "vtu", path)
    np.testing.assert_array_equal(mesh.point_data["a"], values)
    np.testing.assert_array_equal(mesh.points, points)
    np.testing.assert_array_equal(mesh.cells[0].data[:, 0], np.arange(n))
