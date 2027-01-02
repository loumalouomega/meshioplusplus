"""PLOT3D (roadmap 2.4.2): every variant generated here, read in both engines."""

import pathlib
import struct

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _fallback
from meshioplusplus._fortran_records import fortran_record
from meshioplusplus.plot3d import _plot3d

_VTK_FILES = pathlib.Path(__file__).resolve().parent / "meshes" / "plot3d_vtk"


def _blocks(dim=3):
    """Two small blocks: 3x2x2 and 2x2x2 (3-D) or 3x2 and 2x2 (2-D)."""
    shapes = [(3, 2, 2), (2, 2, 2)] if dim == 3 else [(3, 2, 1), (2, 2, 1)]
    out = []
    for b, (ni, nj, nk) in enumerate(shapes):
        k, j, i = np.meshgrid(
            np.arange(nk), np.arange(nj), np.arange(ni), indexing="ij"
        )
        xyz = np.stack(
            [i.ravel() + 10.0 * b, j.ravel() * 0.5, k.ravel() * 0.25], axis=1
        ).astype(float)
        out.append(((ni, nj, nk), xyz))
    return out


def _encode(blocks, *, dim=3, w=8, iblank=False, multi=True, enc="fortran", big=False):
    o = ">" if big else "<"
    rf = o + ("f4" if w == 4 else "f8")
    dims = [d[:dim] for d, _ in blocks]
    coords = []
    for d, xyz in blocks:
        n = len(xyz)
        payload = xyz[:, :dim].T.astype(rf).tobytes()
        blank = (np.arange(n) % 2).astype(o + "i4")
        if iblank:
            payload += blank.tobytes()
        coords.append((xyz[:, :dim].T.ravel(), blank if iblank else None, payload))
    if enc == "ascii":
        words = ([str(len(blocks))] if multi else []) + [
            str(v) for d in dims for v in d
        ]
        for vals, blank, _ in coords:
            words += [repr(float(v)) for v in vals]
            if blank is not None:
                words += [str(int(v)) for v in blank]
        return (" ".join(words) + "\n").encode()
    header = [struct.pack(o + "i", len(blocks))] if multi else []
    header.append(np.asarray(dims, dtype=o + "i4").tobytes())
    if enc == "raw":
        return b"".join(header) + b"".join(c[2] for c in coords)
    layout = (4, o)
    return b"".join(fortran_record(h, layout) for h in header) + b"".join(
        fortran_record(c[2], layout) for c in coords
    )


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    if request.param == "core":
        monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
        monkeypatch.setattr(_fallback, "_strict", True)
        return mio.plot3d.read
    return _plot3d.read


def _check(mesh, blocks, dim, iblank):
    expected = np.concatenate([xyz for _, xyz in blocks])
    if dim == 2:
        expected[:, 2] = 0.0
    assert np.allclose(mesh.points, expected)
    dims = np.asarray(mesh.field_data["plot3d:dims"])
    assert dims.tolist() == [list(d) for d, _ in blocks]
    want_type = "hexahedron" if dim == 3 else "quad"
    assert [c.type for c in mesh.cells] == [want_type] * len(blocks)
    assert [r.name for r in mesh.regions] == [f"block_{b}" for b in range(len(blocks))]
    if iblank:
        assert np.asarray(mesh.point_data["plot3d:iblank"]).tolist() == sum(
            [list(np.arange(len(x)) % 2) for _, x in blocks], []
        )
    else:
        assert "plot3d:iblank" not in mesh.point_data


@pytest.mark.parametrize("enc", ["fortran", "raw", "ascii"])
@pytest.mark.parametrize("dim", [3, 2])
@pytest.mark.parametrize("w", [4, 8])
@pytest.mark.parametrize("iblank", [False, True])
def test_variants(tmp_path, engine, enc, dim, w, iblank):
    if enc == "ascii" and w == 4:
        pytest.skip("ASCII has no precision")
    blocks = _blocks(dim)
    path = tmp_path / "g.x"
    path.write_bytes(_encode(blocks, dim=dim, w=w, iblank=iblank, enc=enc))
    _check(engine(path), blocks, dim, iblank)


@pytest.mark.parametrize("enc", ["fortran", "raw"])
def test_big_endian_and_single_block(tmp_path, engine, enc):
    blocks = _blocks(3)[:1]
    path = tmp_path / "g.p3d"
    path.write_bytes(_encode(blocks, multi=False, big=True, enc=enc))
    _check(engine(path), blocks, 3, False)


def test_options_pick_or_refuse_a_reading(tmp_path, engine):
    blocks = _blocks(3)[:1]
    path = tmp_path / "g.x"
    path.write_bytes(_encode(blocks, multi=False, enc="raw", w=8))
    _check(engine(path, precision="double", multiblock=False), blocks, 3, False)
    with pytest.raises(mio.ReadError, match="plot3d"):
        engine(path, precision="single", multiblock=False, iblank=False)


def test_garbage_is_refused(tmp_path, engine):
    path = tmp_path / "g.x"
    path.write_bytes(b"\x01\x02\x03")
    with pytest.raises(mio.ReadError, match="not a PLOT3D grid"):
        engine(path)


def test_solution_and_function_files(tmp_path, engine):
    blocks = _blocks(3)
    grid = tmp_path / "g.x"
    grid.write_bytes(_encode(blocks))
    layout = (4, "<")
    q = [fortran_record(struct.pack("<i", 2), layout)]
    q.append(
        fortran_record(np.asarray([d for d, _ in blocks], "<i4").tobytes(), layout)
    )
    f = [fortran_record(struct.pack("<i", 2), layout)]
    f.append(
        fortran_record(
            np.asarray([list(d) + [2] for d, _ in blocks], "<i4").tobytes(), layout
        )
    )
    rho, energy = [], []
    for b, (d, xyz) in enumerate(blocks):
        n = len(xyz)
        values = np.arange(5 * n, dtype=float).reshape(5, n) + 100 * b
        rho.append(values[0])
        energy.append(values[4])
        q.append(
            fortran_record(
                np.array([0.5, 2.0, 1e6, 3.0]).astype("<f8").tobytes(), layout
            )
        )
        q.append(fortran_record(values.astype("<f8").tobytes(), layout))
        f.append(
            fortran_record((np.ones((2, n)) * (b + 1)).astype("<f8").tobytes(), layout)
        )
    (tmp_path / "g.q").write_bytes(b"".join(q))
    (tmp_path / "g.f").write_bytes(b"".join(f))
    mesh = engine(grid, solution=tmp_path / "g.q", function=tmp_path / "g.f")
    assert np.allclose(mesh.point_data["density"], np.concatenate(rho))
    assert np.allclose(mesh.point_data["energy"], np.concatenate(energy))
    assert np.asarray(mesh.point_data["momentum"]).shape == (len(mesh.points), 3)
    assert np.allclose(
        mesh.field_data["plot3d:q_reference"], [[0.5, 2.0, 1e6, 3.0]] * 2
    )
    assert np.asarray(mesh.point_data["plot3d:f"]).shape == (len(mesh.points), 2)


def test_write_is_byte_equal_to_the_unformatted_form(tmp_path):
    blocks = _blocks(3)
    src = tmp_path / "g.x"
    src.write_bytes(_encode(blocks, iblank=True))
    mesh = mio.read(src)
    for writer, name in ((mio.plot3d.write, "core.x"), (_plot3d.write, "py.x")):
        out = tmp_path / name
        writer(out, mesh)
        assert out.read_bytes() == src.read_bytes()


def test_a_mesh_that_is_not_blocks_is_refused(tmp_path):
    mesh = mio.Mesh(np.zeros((3, 3)), [("triangle", np.array([[0, 1, 2]]))])
    for writer in (mio.plot3d.write, _plot3d.write):
        with pytest.raises(mio.WriteError, match="plot3d:dims"):
            writer(tmp_path / "x.x", mesh)


# --- files other programs wrote ---------------------------------------------------

_PAIRS = [
    ("multi-bin.xyz", "multi-bin-oflow.q", [[8, 12, 12]] * 2),
    ("multi-bin-2D.xyz", "multi-bin-2D.q", [[11, 17, 1]] * 2),
]


@pytest.mark.parametrize("grid, solution, dims", _PAIRS)
def test_blunt_fin(engine, grid, solution, dims):
    mesh = engine(_VTK_FILES / grid, solution=_VTK_FILES / solution)
    assert np.asarray(mesh.field_data["plot3d:dims"]).tolist() == dims
    np.testing.assert_allclose(mesh.points.min(axis=0), [-7.81575, 0, 0], atol=1e-5)
    # Mach number, angle of attack, Reynolds number and time of the run.
    reference = np.asarray(mesh.field_data["plot3d:q_reference"])
    np.testing.assert_allclose(reference, [[2.95, 0.0, 2.1e6, 1.3911]] * 2, rtol=1e-6)
    # The state is physical only with its five columns in order: no point gains more
    # density than bringing the free stream to rest does, and the pressure is positive.
    density = mesh.point_data["density"]
    speed = np.linalg.norm(mesh.point_data["momentum"], axis=1) / density
    pressure = 0.4 * (mesh.point_data["energy"] - 0.5 * density * speed**2)
    assert 0 < density.min() and density.max() < (1 + 0.2 * 2.95**2) ** 2.5
    assert 0 < pressure.min()
    assert speed.max() < (2.95**2 + 5) ** 0.5  # expansion into a vacuum
    overflow = mesh.field_data.get("plot3d:overflow_reference")
    if "oflow" in solution:
        assert np.asarray(overflow).shape == (2, 12)
    else:
        assert overflow is None


@pytest.mark.parametrize("grid, solution, dims", _PAIRS)
def test_blunt_fin_as_vtk_reads_it(engine, grid, solution, dims):
    vtk = pytest.importorskip("vtkmodules.vtkIOParallel")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkMultiBlockPLOT3DReader()
    reader.SetXYZFileName(str(_VTK_FILES / grid))
    reader.SetQFileName(str(_VTK_FILES / solution))
    reader.AutoDetectFormatOn()
    reader.Update()
    blocks = [reader.GetOutput().GetBlock(b) for b in range(len(dims))]
    mesh = engine(_VTK_FILES / grid, solution=_VTK_FILES / solution)

    def joined(get):
        return np.concatenate([vtk_to_numpy(get(b)) for b in blocks])

    np.testing.assert_array_equal(
        mesh.points, joined(lambda b: b.GetPoints().GetData())
    )
    for ours, theirs in [
        ("density", "Density"),
        ("momentum", "Momentum"),
        ("energy", "StagnationEnergy"),
    ]:
        np.testing.assert_allclose(
            mesh.point_data[ours],
            joined(lambda b, name=theirs: b.GetPointData().GetArray(name)),
            rtol=1e-7,
        )


def test_vtk_opens_a_written_grid(tmp_path):
    vtk = pytest.importorskip("vtkmodules.vtkIOParallel")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    mesh = mio.plot3d.read(_VTK_FILES / "multi-bin.xyz")
    out = tmp_path / "out.x"
    mio.write(out, mesh)
    reader = vtk.vtkMultiBlockPLOT3DReader()
    reader.SetXYZFileName(str(out))
    reader.AutoDetectFormatOn()
    reader.Update()
    points = [
        vtk_to_numpy(reader.GetOutput().GetBlock(b).GetPoints().GetData())
        for b in range(2)
    ]
    np.testing.assert_allclose(np.concatenate(points), mesh.points, rtol=1e-7)
    np.testing.assert_array_equal(mio.plot3d.read(out).points, mesh.points)


def _overflow_solution(blocks, nq, nqc, w=8):
    """OVERFLOW's ``.q``: ``nq`` and ``nqc`` end the dimensions; each block has its
    references, with the integer ``igam`` after the seventh, then ``nq`` arrays."""
    layout, real = (4, "<"), "<f4" if w == 4 else "<f8"
    header = np.array([n for d, _ in blocks for n in d] + [nq, nqc], "<i4")
    out = [struct.pack("<i", len(blocks)), header.tobytes()]
    nref = 13 + max(2, nqc)
    for b, (_, xyz) in enumerate(blocks):
        ref = (np.arange(nref) + 100.0 * b).astype(real)
        out.append(ref[:7].tobytes() + struct.pack("<i", 1) + ref[7:].tobytes())
        values = np.arange(nq * len(xyz), dtype=real) + 1000 * b
        out.append(values.tobytes())
    return b"".join(fortran_record(r, layout) for r in out)


@pytest.mark.parametrize("w", [4, 8])
@pytest.mark.parametrize("nq, nqc", [(5, 0), (6, 0), (7, 0), (8, 0), (9, 3), (10, 2)])
def test_overflow_solution(tmp_path, engine, nq, nqc, w):
    blocks = _blocks(3)
    (tmp_path / "g.x").write_bytes(_encode(blocks))
    (tmp_path / "g.q").write_bytes(_overflow_solution(blocks, nq, nqc, w))
    mesh = engine(tmp_path / "g.x", solution=tmp_path / "g.q")
    values = np.concatenate(
        [
            np.arange(nq * len(xyz), dtype=float).reshape(nq, -1) + 1000 * b
            for b, (_, xyz) in enumerate(blocks)
        ],
        axis=1,
    )
    data = mesh.point_data
    np.testing.assert_array_equal(data["density"], values[0])
    np.testing.assert_array_equal(data["momentum"], values[1:4].T)
    np.testing.assert_array_equal(data["energy"], values[4])
    rest = values[5:]
    for name, count in [
        ("gamma", min(nq - 5, 1)),
        ("plot3d:species", nqc),
        ("plot3d:turbulence", max(nq - 6 - nqc, 0)),
    ]:
        assert (name in data) == (count > 0)
        if count:
            want = rest[0] if count == 1 else rest[:count].T
            np.testing.assert_array_equal(data[name], want)
            rest = rest[count:]
    reference = np.asarray(mesh.field_data["plot3d:q_reference"])
    np.testing.assert_array_equal(reference, [[0, 1, 2, 3], [100, 101, 102, 103]])
    more = np.asarray(mesh.field_data["plot3d:overflow_reference"])
    first = [4, 5, 6, 1, *range(7, 13 + max(2, nqc))]
    np.testing.assert_array_equal(more[0], first)


def test_vtk_names_the_same_overflow_variables(tmp_path):
    vtk = pytest.importorskip("vtkmodules.vtkIOParallel")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    blocks = _blocks(3)
    (tmp_path / "g.x").write_bytes(_encode(blocks))
    (tmp_path / "g.q").write_bytes(_overflow_solution(blocks, 10, 2))
    mesh = mio.plot3d.read(tmp_path / "g.x", solution=tmp_path / "g.q")
    reader = vtk.vtkMultiBlockPLOT3DReader()
    reader.SetXYZFileName(str(tmp_path / "g.x"))
    reader.SetQFileName(str(tmp_path / "g.q"))
    reader.AutoDetectFormatOn()
    reader.Update()
    theirs = reader.GetOutput().GetBlock(0).GetPointData()
    count = len(blocks[0][1])
    species = mesh.point_data["plot3d:species"]
    turbulence = mesh.point_data["plot3d:turbulence"]
    for ours, name in [
        (mesh.point_data["gamma"], "Gamma"),
        (species[:, 0], "Species Density #1"),
        (species[:, 1], "Species Density #2"),
        (turbulence[:, 0], "Turb Field Quant #1"),
        (turbulence[:, 1], "Turb Field Quant #2"),
    ]:
        np.testing.assert_array_equal(
            ours[:count], vtk_to_numpy(theirs.GetArray(name)), err_msg=name
        )


def test_zero_padding_after_a_raw_solution(tmp_path, engine):
    """NASA's ``bluntfinq.bin`` ends in 484 zero bytes; anything else there refuses."""
    blocks = _blocks(3)
    (tmp_path / "g.x").write_bytes(_encode(blocks, enc="raw", w=4, big=True))
    body = [struct.pack(">i", 2), np.array([d for d, _ in blocks], ">i4").tobytes()]
    for _, xyz in blocks:
        body.append(np.arange(4 + 5 * len(xyz), dtype=">f4").tobytes())
    path = tmp_path / "g.q"
    path.write_bytes(b"".join(body) + bytes(484))
    mesh = engine(tmp_path / "g.x", solution=path)
    np.testing.assert_array_equal(mesh.point_data["density"][:3], [4, 5, 6])
    path.write_bytes(b"".join(body) + bytes(483) + b"\x01")
    with pytest.raises(mio.ReadError, match="not a PLOT3D or OVERFLOW solution"):
        engine(tmp_path / "g.x", solution=path)
