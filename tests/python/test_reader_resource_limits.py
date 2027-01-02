"""What a hostile or damaged file may make a reader allocate or open (roadmap 12.4).

Every file here is a few kilobytes that stand for far more: a compressed stream of
zeros, an HDF5 dataset no chunk of which was written, a virtual dataset over nothing, a
link to a file elsewhere. Both engines must answer with ``ReadError``.
"""

import base64
import bz2
import gzip
import importlib
import io
import lzma
import re
import struct
import zipfile
import zlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import ReadError, WriteError, _compressed, _read_limits

from . import conformance_spec, helpers

try:
    import h5py
except ImportError:
    h5py = None

_core = pytest.importorskip("meshioplusplus._core")

ZEROS = bytes(80 << 20)  # past the 64 MiB the tests allow


@pytest.fixture
def cap(monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "64")


def _zip(data, name="a.vtk"):
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(name, data)
    return out.getvalue()


BOMBS = {
    ".gz": lambda d: gzip.compress(d, 9),
    ".bz2": bz2.compress,
    ".xz": lzma.compress,
    ".zip": _zip,
}


def _bomb(suffix, data=ZEROS):
    if suffix == ".zst":
        zstandard = pytest.importorskip("zstandard")
        return zstandard.ZstdCompressor().compress(data)
    return BOMBS[suffix](data)


SUFFIXES = [".gz", ".bz2", ".xz", ".zst", ".zip"]


@pytest.mark.parametrize("suffix", SUFFIXES)
def test_a_compressed_bomb_is_refused(suffix, cap, tmp_path):
    data = _bomb(suffix)
    assert len(data) < 1 << 20
    path = tmp_path / f"a.vtk{suffix}"
    path.write_bytes(data)
    with pytest.raises(ReadError, match="64 MiB allowed"):
        meshioplusplus.read(path)
    with pytest.raises(ReadError, match="64 MiB allowed"):
        _compressed.decompress(suffix, data)
    if _core.compression_available(suffix):
        with pytest.raises(ReadError, match="64 MiB allowed"):
            _core.decompress(suffix, data)


@pytest.mark.parametrize("suffix", SUFFIXES)
def test_the_same_stream_decompresses_without_the_cap(suffix):
    data = _bomb(suffix)
    assert _compressed.decompress(suffix, data) == ZEROS
    if _core.compression_available(suffix):
        assert _core.decompress(suffix, data) == ZEROS


@pytest.mark.parametrize("suffix", [".gz", ".bz2", ".xz", ".zst"])
def test_every_member_is_read_and_counted(suffix, monkeypatch):
    piece = np.random.default_rng(0).bytes(40 << 10) + bytes(700 << 10)
    data = _bomb(suffix, piece) * 2
    assert _compressed.decompress(suffix, data) == piece * 2
    monkeypatch.setenv("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "1")
    with pytest.raises(ReadError, match="1 MiB allowed"):
        _compressed.decompress(suffix, data)
    if _core.compression_available(suffix):
        with pytest.raises(ReadError, match="1 MiB allowed"):
            _core.decompress(suffix, data)


@pytest.mark.parametrize("suffix", [".gz", ".bz2", ".xz", ".zst", ".zip"])
def test_a_truncated_stream_is_a_read_error(suffix):
    data = _bomb(suffix, np.random.default_rng(0).bytes(1 << 16))
    for cut in (len(data) // 2, len(data) - 1):
        with pytest.raises(ReadError):
            _compressed.decompress(suffix, data[:cut])


def test_the_limit(monkeypatch):
    monkeypatch.delenv("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", raising=False)
    assert _read_limits.expansion_limit(10) == 256 << 20
    assert _read_limits.expansion_limit(1 << 20) == 1100 << 20
    monkeypatch.setenv("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "3")
    assert _read_limits.expansion_limit(1 << 40) == 3 << 20
    monkeypatch.setenv("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "0")
    assert _read_limits.expansion_limit(0) >= 1 << 63


# --- the containers a format compresses itself ------------------------------------


def _vtu_bomb(codec):
    block = 1 << 20
    pack = {
        "vtkZLibDataCompressor": zlib.compress,
        "vtkLZMADataCompressor": lzma.compress,
    }
    if codec == "vtkZSTDDataCompressor":
        zstandard = pytest.importorskip("zstandard")
        one = zstandard.ZstdCompressor().compress(bytes(block))
    else:
        one = pack[codec](bytes(block))
    n = 80
    header = struct.pack(f"<{3 + n}Q", n, block, block, *[len(one)] * n)
    text = base64.b64encode(header).decode() + base64.b64encode(one * n).decode()
    points = n * block // 24
    return f"""<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian"
 header_type="UInt64" compressor="{codec}"><UnstructuredGrid>
<Piece NumberOfPoints="{points}" NumberOfCells="0"><Points>
<DataArray type="Float64" NumberOfComponents="3" format="binary">{text}</DataArray>
</Points><Cells>
<DataArray type="Int64" Name="connectivity" format="ascii"></DataArray>
<DataArray type="Int64" Name="offsets" format="ascii"></DataArray>
<DataArray type="UInt8" Name="types" format="ascii"></DataArray>
</Cells></Piece></UnstructuredGrid></VTKFile>"""


@pytest.mark.parametrize(
    "codec",
    ["vtkZLibDataCompressor", "vtkLZMADataCompressor", "vtkZSTDDataCompressor"],
)
def test_a_vtu_bomb_is_refused(codec, cap, tmp_path):
    from meshioplusplus.vtu import _vtu

    path = tmp_path / "a.vtu"
    path.write_text(_vtu_bomb(codec))
    with pytest.raises(ReadError, match="64 MiB allowed"):
        meshioplusplus.read(path)
    with pytest.raises(ReadError, match="64 MiB allowed"):
        _vtu.read(str(path))


def test_the_other_containers_refuse_a_bomb(cap, tmp_path):
    from meshioplusplus.gifti import _gifti
    from meshioplusplus.libmesh import _libmesh
    from meshioplusplus.netgen import _netgen
    from meshioplusplus.threemf import _threemf

    text = base64.b64encode(zlib.compress(ZEROS)).decode()
    gii = tmp_path / "a.gii"
    gii.write_text(
        f"""<?xml version="1.0"?><GIFTI Version="1.0" NumberOfDataArrays="1">
<DataArray Intent="NIFTI_INTENT_POINTSET" DataType="NIFTI_TYPE_FLOAT32" Dimensionality="2"
 Dim0="{len(ZEROS) // 12}" Dim1="3" Encoding="GZipBase64Binary" Endian="LittleEndian"
 ArrayIndexingOrder="RowMajorOrder"><Data>{text}</Data></DataArray></GIFTI>"""
    )
    vol = tmp_path / "a.vol.gz"
    vol.write_bytes(gzip.compress(ZEROS))
    xda = tmp_path / "a.xda.gz"
    xda.write_bytes(gzip.compress(ZEROS))
    package = tmp_path / "a.3mf"
    package.write_bytes(_zip(ZEROS, "3D/3dmodel.model"))
    twins = ((gii, _gifti), (vol, _netgen), (xda, _libmesh), (package, _threemf))
    for path, twin in twins:
        with pytest.raises(ReadError, match="64 MiB allowed"):
            twin.read(str(path))
        with pytest.raises(ReadError):
            meshioplusplus.read(path)


# --- XML ---------------------------------------------------------------------------


@pytest.mark.parametrize("ext", ["vtu", "xdmf", "gii", "vtp", "xml"])
def test_xml_entities_are_not_expanded_or_opened(ext, tmp_path):
    secret = tmp_path / "secret.txt"
    secret.write_text("0 0 0 1 0 0 0 1 0")
    body = {
        "vtu": '<VTKFile type="UnstructuredGrid">&e;</VTKFile>',
        "vtp": '<VTKFile type="PolyData">&e;</VTKFile>',
        "xdmf": '<Xdmf Version="3.0"><Domain><Grid>&e;</Grid></Domain></Xdmf>',
        "gii": "<GIFTI>&e;</GIFTI>",
        "xml": "<dolfin><mesh>&e;</mesh></dolfin>",
    }[ext]
    laughs = '<!ENTITY a "' + "ha" * 50 + '">'
    prev = "a"
    for name in "bcdfghijk":
        laughs += f'<!ENTITY {name} "' + f"&{prev};" * 10 + '">'
        prev = name
    laughs += f'<!ENTITY e "&{prev};">'
    for dtd in (f'<!ENTITY e SYSTEM "file://{secret}">', laughs):
        path = tmp_path / f"a.{ext}"
        path.write_text(f'<?xml version="1.0"?><!DOCTYPE r [{dtd}]>{body}')
        with pytest.raises(Exception) as info:
            meshioplusplus.read(path)
        assert not isinstance(info.value, (MemoryError, RecursionError))


# --- HDF5 --------------------------------------------------------------------------

needs_h5py = pytest.mark.skipif(h5py is None, reason="needs h5py")


def _h5_twins():
    from meshioplusplus.cgns import _cgns
    from meshioplusplus.h5m import _h5m
    from meshioplusplus.hmf import _hmf
    from meshioplusplus.med import _med
    from meshioplusplus.vtkhdf import _vtkhdf

    return {
        "cgns": (_cgns, ".cgns"),
        "h5m": (_h5m, ".h5m"),
        "hmf": (_hmf, ".hmf"),
        "med": (_med, ".med"),
        "vtkhdf": (_vtkhdf, ".vtkhdf"),
    }


H5_FORMATS = ["cgns", "h5m", "hmf", "med", "vtkhdf"]


def _largest(path):
    """The largest dataset of a file: its path, which every reader needs."""
    found = []
    with h5py.File(path, "r") as f:
        f.visititems(
            lambda n, o: (
                found.append((o.size, n))
                if isinstance(o, h5py.Dataset) and o.dtype.kind == "f"
                else None
            )
        )
    return max(found)[1]


def _written(fmt, tmp_path):
    path = tmp_path / ("a" + _h5_twins()[fmt][1])
    meshioplusplus.write(path, helpers.tet_mesh, file_format=fmt)
    return path


def _replace(path, name, make):
    """Puts what ``make(parent, leaf, dtype)`` creates in the place of a dataset, with
    the attributes it had."""
    with h5py.File(path, "r+") as f:
        old = f[name]
        attrs, dtype = dict(old.attrs), old.dtype
        parent, leaf = old.parent, name.rsplit("/", 1)[-1]
        del f[name]
        new = make(parent, leaf, dtype)
        if new is not None:
            for k, v in attrs.items():
                new.attrs[k] = v


def _claim_rows(fmt, path, rows):
    """VTKHDF reads as many rows as its counts say, whatever the dataset holds."""
    if fmt == "vtkhdf":
        with h5py.File(path, "r+") as f:
            f["VTKHDF/NumberOfPoints"][...] = rows


def _refused(fmt, path, match):
    twin = _h5_twins()[fmt][0]
    with pytest.raises(ReadError, match=match):
        meshioplusplus.read(path, file_format=fmt)
    with pytest.raises(ReadError, match=match):
        twin.read(str(path))


@needs_h5py
@pytest.mark.parametrize("fmt", H5_FORMATS)
def test_a_dataset_never_written_is_refused(fmt, tmp_path):
    path = _written(fmt, tmp_path)
    _replace(
        path,
        _largest(path),
        lambda g, n, t: g.create_dataset(n, (1 << 40, 3), t, chunks=(1 << 10, 3)),
    )
    _claim_rows(fmt, path, 1 << 40)
    assert path.stat().st_size < 1 << 20
    _refused(fmt, path, "256 MiB allowed")


@needs_h5py
@pytest.mark.parametrize("fmt", H5_FORMATS)
def test_a_link_out_of_the_directory_is_refused(fmt, tmp_path, monkeypatch):
    inside = tmp_path / "in"
    inside.mkdir()
    path = _written(fmt, inside)
    name = _largest(path)
    with h5py.File(path, "r") as src:
        for where in (tmp_path / "out.h5", inside / "beside.h5"):
            with h5py.File(where, "w") as f:
                src.copy(name, f, "d")
    want = meshioplusplus.read(path, file_format=fmt)

    def link(target):
        _replace(
            path,
            name,
            lambda g, n, t: g.__setitem__(n, h5py.ExternalLink(target, "/d")),
        )

    link("beside.h5")
    # The attributes travel with the dataset, so the file reads as it did.
    got = meshioplusplus.read(path, file_format=fmt)
    np.testing.assert_array_equal(got.points, want.points)
    np.testing.assert_array_equal(
        _h5_twins()[fmt][0].read(str(path)).points, want.points
    )

    for target in ("../out.h5", str(tmp_path / "out.h5")):
        with h5py.File(path, "r+") as f:
            del f[name]
            f[name] = h5py.ExternalLink(target, "/d")
        _refused(fmt, path, "outside its own directory")
        with monkeypatch.context() as m:
            m.setenv("MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS", "1")
            got = meshioplusplus.read(path, file_format=fmt)
            np.testing.assert_array_equal(got.points, want.points)


@needs_h5py
@pytest.mark.parametrize("fmt", H5_FORMATS)
def test_a_virtual_dataset_is_bounded_and_kept_inside(fmt, tmp_path):
    path = _written(fmt, tmp_path)
    name = _largest(path)

    def virtual(target, rows):
        def make(g, n, t):
            layout = h5py.VirtualLayout((rows, 3), t)
            layout[:4] = h5py.VirtualSource(target, "d", (4, 3))
            return g.create_virtual_dataset(n, layout)

        return make

    _replace(path, name, virtual("missing.h5", 1 << 40))
    _claim_rows(fmt, path, 1 << 40)
    _refused(fmt, path, "256 MiB allowed")
    _replace(path, name, virtual("../out.h5", 4))
    _claim_rows(fmt, path, 4)
    _refused(fmt, path, "outside its own directory")


@needs_h5py
@pytest.mark.parametrize("fmt", H5_FORMATS)
def test_values_stored_in_a_file_elsewhere_are_refused(fmt, tmp_path):
    path = _written(fmt, tmp_path)
    _replace(
        path,
        _largest(path),
        lambda g, n, t: g.create_dataset(
            n, (4, 3), t, external=[("/etc/passwd", 0, 96)]
        ),
    )
    _refused(fmt, path, "outside its own directory")


@needs_h5py
def test_an_exodus_dimension_or_link_past_the_file_is_refused(tmp_path):
    nc4 = pytest.importorskip("netCDF4")
    from meshioplusplus.exodus import _exodus

    path = tmp_path / "a.e"
    with nc4.Dataset(path, "w", format="NETCDF4") as nc:
        nc.title, nc.version = "t", np.float32(5.1)
        nc.createDimension("num_nodes", 1 << 40)
        nc.createDimension("num_dim", 3)
        nc.createVariable("coordx", "f8", ("num_nodes",), chunksizes=(1024,))
    assert path.stat().st_size < 1 << 20
    for read in (meshioplusplus.read, lambda p: _exodus.read(str(p))):
        with pytest.raises(ReadError, match="256 MiB allowed"):
            read(path)

    path = tmp_path / "b.e"
    meshioplusplus.write(path, helpers.tet_mesh)
    if not h5py.is_hdf5(path):
        pytest.skip("this build writes classic netCDF")
    with h5py.File(path, "r+") as f:
        f["elsewhere"] = h5py.ExternalLink("/etc/passwd", "/d")
    for read in (meshioplusplus.read, lambda p: _exodus.read(str(p))):
        with pytest.raises(ReadError, match="outside its own directory"):
            read(path)


# --- counts in a header ------------------------------------------------------------

#: Text formats whose header counts, or ids, size an allocation; the module of the twin.
COUNTED = {
    "ansys": "_ansys",
    "flac3d": "_flac3d",
    "freefem": "_freefem",
    "gmsh": "main",
    "ip": "_ip",
    "libmesh": "_libmesh",
    "medit": "_medit",
    "mfem": "_mfem",
    "netgen": "_netgen",
    "off": "_off",
    "ply": "_ply",
    "tetgen": "_tetgen",
    "ugrid": "_ugrid",
    "vtk": "_main",
    "z88": "_z88",
}


@pytest.mark.parametrize("fmt", COUNTED)
def test_a_count_past_the_file_is_not_allocated(fmt, tmp_path, monkeypatch):
    """Every integer near the top of an ASCII file, one at a time, made 10**14: petabytes
    if any reader believed it."""
    path = conformance_spec._target(tmp_path, fmt)
    for kwargs in ({"binary": False}, {}):
        for mesh in (helpers.tet_mesh, helpers.tri_mesh):
            try:
                meshioplusplus.write(path, mesh, file_format=fmt, **kwargs)
                break
            except (TypeError, WriteError, KeyError):
                path.unlink(missing_ok=True)
        if path.is_file():
            break
    data = path.read_bytes()
    twin = importlib.import_module(f"meshioplusplus.{fmt}.{COUNTED[fmt]}")
    spots = list(re.finditer(rb"(?<![\w.+-])\d+(?![\w.])", data[:1500]))[:40]
    assert spots
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    for spot in spots:
        path.write_bytes(data[: spot.start()] + b"9" * 14 + data[spot.end() :])
        for read in (
            lambda p: meshioplusplus.read(p, file_format=fmt),
            lambda p: twin.read(str(p)),
        ):
            try:
                read(path)
            except MemoryError as exc:
                raise AssertionError(f"{fmt}: byte {spot.start()}: {exc}") from exc
            except Exception:
                # Which error a damaged file gives is the format's own tests' concern.
                pass


def test_fromfile_and_read_bytes_check_the_count(tmp_path):
    path = tmp_path / "a.bin"
    values = np.arange(5, dtype="<f8")
    path.write_bytes(values.tobytes())
    with open(path, "rb") as f:
        np.testing.assert_array_equal(_read_limits.fromfile(f, "<f8", 5), values)
        f.seek(0)
        with pytest.raises(ReadError, match="declares 6 values"):
            _read_limits.fromfile(f, "<f8", 6)
        with pytest.raises(ReadError, match="declares -2"):
            _read_limits.fromfile(f, "<f8", -2)
        assert len(_read_limits.read_bytes(f, 1 << 50)) == 40
    assert _read_limits.read_bytes(io.BytesIO(b"abc"), 2) == b"ab"
    assert _read_limits.check_count(3, io.StringIO("1 2 3"), "values") == 3
    with pytest.raises(ReadError):
        _read_limits.check_count(6, io.StringIO("1 2 3"), "values")


@pytest.mark.parametrize("far", [0, 1 << 40])
def test_numbering_is_the_same_for_dense_and_sparse_ids(far):
    ids = np.array([7, 3, 11, 3, far + 12])
    position = _read_limits.Numbering(ids)
    asked = np.array([[3, 7], [far + 12, 4], [-1, far + 13]])
    np.testing.assert_array_equal(position(asked), [[3, 0], [4, -1], [-1, -1]])
    assert (_read_limits.Numbering([])(asked) == -1).all()


def test_a_pcd_size_past_what_lzf_reaches_is_refused():
    from meshioplusplus.pcd import _lzf

    zeros = _lzf.compress(bytes(1 << 16))
    assert _lzf.decompress(zeros, 1 << 16) == bytes(1 << 16)
    with pytest.raises(ReadError, match="more than the LZF stream"):
        _lzf.decompress(zeros, 1 << 32)
