import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _pvtk_structured as ps


def _grid(nx, ny, nz):
    x, y, z = np.meshgrid(
        np.arange(nx, dtype=float),
        np.arange(ny, dtype=float),
        np.arange(nz, dtype=float),
        indexing="ij",
    )
    pts = np.stack([x, y, z], -1).reshape(-1, 3)
    return pts


@pytest.mark.parametrize("kind", ["pvti", "pvtr", "pvts"])
def test_roundtrip_whole_lattice(tmp_path, kind):
    n = (4, 3, 2)
    pts = _grid(*n)
    if kind == "pvti":
        pytest.importorskip("numpy")
    # a lattice mesh in i-fastest order
    pts = np.stack([pts[:, 0], pts[:, 1], pts[:, 2]], -1)
    order = np.lexsort((pts[:, 0], pts[:, 1], pts[:, 2]))
    pts = pts[order]
    cell_type, conn = ps.lattice_cells(*n)
    mesh = mio.Mesh(pts, [(cell_type, conn)], point_data={"u": pts[:, 0].copy()})
    path = tmp_path / f"g.{kind}"
    ps.write(path, mesh, kind)
    out = mio.read(path)
    assert out.points.shape == pts.shape
    assert np.allclose(out.points, pts)
    assert np.allclose(out.point_data["u"], pts[:, 0])
    assert len(out.cells[0].data) == len(conn)


def test_two_pieces_share_a_plane(tmp_path):
    n = (5, 2, 2)
    pts = _grid(*n)
    order = np.lexsort((pts[:, 0], pts[:, 1], pts[:, 2]))
    pts = pts[order].reshape(2, 2, 5, 3)  # k, j, i
    extents = [(0, 2), (2, 4)]  # i ranges, sharing the i == 2 plane
    sources = []
    for number, (a, b) in enumerate(extents):
        sub = pts[:, :, a : b + 1].reshape(-1, 3)
        cell_type, conn = ps.lattice_cells(b - a + 1, 2, 2)
        mesh = mio.Mesh(sub, [(cell_type, conn)], point_data={"u": sub[:, 0].copy()})
        piece = tmp_path / f"p{number}.vts"
        ps.write(tmp_path / f"tmp{number}.pvts", mesh, "pvts")
        (tmp_path / f"tmp{number}" / f"tmp{number}_0000.vts").replace(piece)
        sources.append((f"p{number}.vts", f"{a} {b} 0 1 0 1"))
    body = "".join(f'<Piece Extent="{e}" Source="{s}"/>' for s, e in sources)
    (tmp_path / "w.pvts").write_text(
        '<?xml version="1.0"?><VTKFile type="PStructuredGrid" version="1.0">'
        f'<PStructuredGrid WholeExtent="0 4 0 1 0 1">{body}</PStructuredGrid></VTKFile>'
    )
    out = mio.read(tmp_path / "w.pvts")
    assert len(out.points) == 20
    assert np.allclose(np.sort(out.points[:, 0]), np.sort(_grid(*n)[:, 0]))
    assert len(out.cells[0].data) == 4
    assert {r.name for r in out.regions} == {"piece_0", "piece_1"}
    one = mio.pvts.read(tmp_path / "w.pvts", piece=1)
    assert len(one.points) == 12


def _engines():
    from meshioplusplus import _core

    out = [pytest.param(lambda p, kind, **kw: ps.read(p, kind, **kw), id="python")]
    if hasattr(_core, "pvts_read"):
        out.append(
            pytest.param(
                lambda p, kind, **kw: getattr(_core, f"{kind}_read")(str(p), **kw),
                id="core",
            )
        )
    return out


def _vtk_written(tmp_path, kind, pieces=3):
    """A 5 x 4 x 3 grid with point and cell data, cut into ``pieces`` pieces along
    ``i`` by VTK; also returns VTK's own parallel reader's reading of the index."""
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

    dims = (5, 4, 3)
    xs, ys, zs = (np.linspace(0, 1, d) ** 2 for d in dims)
    if kind == "pvti":
        grid = vtk.vtkImageData()
        grid.SetDimensions(*dims)
        grid.SetOrigin(0.5, -1.0, 2.0)
        grid.SetSpacing(0.25, 0.5, 1.5)
        extract, serial, piece_ext = (
            vtk.vtkExtractVOI(),
            vtk.vtkXMLImageDataWriter(),
            "vti",
        )
        reader = vtk.vtkXMLPImageDataReader()
    elif kind == "pvtr":
        grid = vtk.vtkRectilinearGrid()
        grid.SetDimensions(*dims)
        for setter, values in zip(
            (grid.SetXCoordinates, grid.SetYCoordinates, grid.SetZCoordinates),
            (xs, ys, zs),
        ):
            setter(numpy_to_vtk(values))
        extract = vtk.vtkExtractRectilinearGrid()
        serial, piece_ext = vtk.vtkXMLRectilinearGridWriter(), "vtr"
        reader = vtk.vtkXMLPRectilinearGridReader()
    else:
        grid = vtk.vtkStructuredGrid()
        grid.SetDimensions(*dims)
        k, j, i = np.meshgrid(*(np.arange(d) for d in dims[::-1]), indexing="ij")
        pts = np.stack([xs[i] + 0.1 * j, ys[j], zs[k] + 0.05 * i], -1).reshape(-1, 3)
        vpts = vtk.vtkPoints()
        vpts.SetData(numpy_to_vtk(pts, deep=True))
        grid.SetPoints(vpts)
        extract, serial, piece_ext = (
            vtk.vtkExtractGrid(),
            vtk.vtkXMLStructuredGridWriter(),
            "vts",
        )
        reader = vtk.vtkXMLPStructuredGridReader()
    npts = grid.GetNumberOfPoints()
    ncells = grid.GetNumberOfCells()
    u = numpy_to_vtk(np.arange(npts, dtype=np.float64) * 0.5, deep=True)
    u.SetName("u")
    grid.GetPointData().AddArray(u)
    c = numpy_to_vtk(np.arange(ncells, dtype=np.int32) * 3, deep=True)
    c.SetName("c")
    grid.GetCellData().AddArray(c)
    # Pieces along i, sharing the planes between them, cut by VTK's own extract
    # filter and written by its serial writer; the index names their extents.
    cuts = np.linspace(0, dims[0] - 1, pieces + 1).round().astype(int)
    entries = []
    for number in range(pieces):
        extent = (cuts[number], cuts[number + 1], 0, dims[1] - 1, 0, dims[2] - 1)
        extract.SetInputData(grid)
        extract.SetVOI(*extent)
        extract.Update()
        piece = extract.GetOutput()
        name = f"g_{number}.{piece_ext}"
        serial.SetFileName(str(tmp_path / name))
        serial.SetInputData(piece)
        serial.SetDataModeToAscii()
        assert serial.Write() == 1
        entries.append(
            f'<Piece Extent="{" ".join(map(str, extent))}" Source="{name}"/>'
        )
    root = {"pvti": "PImageData", "pvtr": "PRectilinearGrid", "pvts": "PStructuredGrid"}
    extra = ' Origin="0.5 -1 2" Spacing="0.25 0.5 1.5"' if kind == "pvti" else ""
    whole = f"0 {dims[0] - 1} 0 {dims[1] - 1} 0 {dims[2] - 1}"
    point_decl = (
        ""
        if kind != "pvts"
        else ('<PPoints><PDataArray type="Float64" NumberOfComponents="3"/></PPoints>')
    )
    if kind == "pvtr":
        point_decl = (
            "<PCoordinates>"
            + "".join(
                f'<PDataArray type="Float64" Name="{a}"/>'
                for a in ("x_coordinates", "y_coordinates", "z_coordinates")
            )
            + "</PCoordinates>"
        )
    path = tmp_path / f"g.{kind}"
    path.write_text(
        f'<?xml version="1.0"?><VTKFile type="{root[kind]}" version="0.1">'
        f'<{root[kind]} WholeExtent="{whole}" GhostLevel="0"{extra}>'
        '<PPointData><PDataArray type="Float64" Name="u"/></PPointData>'
        '<PCellData><PDataArray type="Int32" Name="c"/></PCellData>'
        f'{point_decl}{"".join(entries)}</{root[kind]}></VTKFile>'
    )
    reader.SetFileName(str(path))
    reader.Update()
    out = reader.GetOutput()
    ref = {
        "points": np.array([out.GetPoint(k) for k in range(out.GetNumberOfPoints())]),
        "u": vtk_to_numpy(out.GetPointData().GetArray("u")),
        "c": vtk_to_numpy(out.GetCellData().GetArray("c")),
        "cells": out.GetNumberOfCells(),
    }
    return path, ref


@pytest.mark.parametrize("engine", _engines())
@pytest.mark.parametrize("kind", ["pvti", "pvtr", "pvts"])
def test_vtk_written_index_reads_as_vtk_reads_it(tmp_path, engine, kind):
    path, ref = _vtk_written(tmp_path, kind)
    mesh = engine(path, kind)
    np.testing.assert_allclose(mesh.points, ref["points"], atol=1e-12)
    np.testing.assert_allclose(mesh.point_data["u"], ref["u"])
    assert len(mesh.cells[0].data) == ref["cells"]
    np.testing.assert_array_equal(mesh.cell_data["c"][0], ref["c"])
    assert len([r for r in mesh.regions if r.name.startswith("piece_")]) == 3


@pytest.mark.parametrize("kind", ["pvti", "pvtr", "pvts"])
def test_engines_agree_and_select_one_piece(tmp_path, kind):
    engines = _engines()
    if len(engines) < 2:
        pytest.skip("the core has no structured parallel reader")
    path, _ = _vtk_written(tmp_path, kind)
    py_read, core_read = (e.values[0] for e in engines)
    a, b = py_read(path, kind), core_read(path, kind)
    np.testing.assert_array_equal(a.points, b.points)
    np.testing.assert_array_equal(a.cells[0].data, b.cells[0].data)
    assert a.cells[0].type == b.cells[0].type
    assert sorted((r.name, r.tag, tuple(r.entries)) for r in a.regions) == sorted(
        (r.name, r.tag, tuple(r.entries)) for r in b.regions
    )
    for piece in (1, -1):
        one_a = py_read(path, kind, piece=piece)
        one_b = core_read(path, kind, piece=piece)
        np.testing.assert_array_equal(one_a.points, one_b.points)


@pytest.mark.parametrize("engine", _engines())
def test_a_gap_and_a_bad_extent_are_refused(tmp_path, engine):
    path, _ = _vtk_written(tmp_path, "pvts", pieces=2)
    text = path.read_text()
    import re

    pieces = re.findall(r"<Piece [^>]*/>", text)
    path.write_text(text.replace(pieces[1], ""))
    with pytest.raises(mio.ReadError, match="cover"):
        engine(path, "pvts")
    path.write_text(text.replace('WholeExtent="0 4', 'WholeExtent="0 x'))
    with pytest.raises(mio.ReadError, match="six integers"):
        engine(path, "pvts")
