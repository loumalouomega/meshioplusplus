"""Smoke test of the base wheel alone (wheels.yml's CIBW_TEST_COMMAND;
standalone, no pytest): it carries no OpenCASCADE, so STEP reading raises an
error naming the add-on, ``fit_cad`` falls back to the native backend, the
shared core and its CMake package are in the wheel, the core runs the platform's parallel backend, CutCells cuts on every platform, and (Linux and macOS) the
native HDF5, netCDF, cgnslib and codec paths are active without their symbols
leaking, beside h5py and netCDF4 in the same process."""

import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

import meshioplusplus as mp
from meshioplusplus import _core
from meshioplusplus._fit_cad import has_occt

# A backend that falls back to "seq" unnoticed ships a single-threaded wheel.
backend = "openmp" if sys.platform == "win32" else "threads"
assert (
    _core.__parallel_backend__ == backend
), f"the wheel was built {_core.__parallel_backend__}, not {backend}"

assert (
    not has_occt() and not _core.__has_occt__
), "the base wheel must carry no OpenCASCADE"

path = os.path.join(tempfile.mkdtemp(), "cube.step")
points = np.array(
    [[x, y, z] for z in (0.0, 1.0) for y in (0.0, 1.0) for x in (0.0, 1.0)]
)
quads = np.array(
    [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [1, 3, 7, 5], [3, 2, 6, 7], [2, 0, 4, 6]]
)
mp.write(path, mp.Mesh(points, [("quad", quads)]))
try:
    mp.read(path)
except NotImplementedError as exc:
    assert "meshioplusplus-occt" in str(exc), exc
else:
    raise AssertionError("STEP reading must need the add-on")

cmake_dir = mp.get_cmake_dir()
assert os.path.isfile(os.path.join(cmake_dir, "meshioplusplusConfig.cmake")), cmake_dir
assert os.path.isfile(
    os.path.join(os.path.dirname(mp.__file__), "py.typed")
), "py.typed marker missing from wheel"

# --- CutCells (cut_level_set, cut_quadrature): every platform's wheel ------------
assert mp.cut_has_cutcells(), "the wheel was built without CutCells"
plane = [((0.3, 0.0, 0.0), (1.0, 0.0, 0.0))]
_, report = mp.cut_level_set(mp.box((2, 2, 2)), planes=plane, return_report=True)
assert abs(report["measure"] - 0.3) < 1e-12, report

# A wheel stores no symbolic links: a versioned library would be packed once per
# name, which cost 40 MB in every Linux and macOS wheel up to v23.1.1.
_lib_dir = os.path.join(os.path.dirname(mp.__file__), "lib")
_cores = [
    f
    for f in os.listdir(_lib_dir)
    if "meshioplusplus_core" in f and (".so" in f or f.endswith((".dylib", ".dll")))
]
assert len(_cores) == 1, f"the wheel carries the core more than once: {_cores}"

# The include directory of the wheel's pkg-config file, relative to its own place.
_pc = os.path.join(_lib_dir, "pkgconfig", "meshioplusplus-cxx.pc")
with open(_pc, encoding="utf-8") as _f:
    _include = re.search(r"^includedir=\$\{prefix\}/(.*)$", _f.read(), re.M).group(1)
_header = os.path.join(_lib_dir, "..", _include.strip(), "meshioplusplus", "mesh.hpp")
assert os.path.isfile(_header), f"{_pc} names a missing include directory"

# --- the permissive libraries (roadmap 4.7.2): Linux and macOS wheels ------------
# The released Windows wheel keeps HDF5, netCDF and the codecs on h5py, netCDF4 and
# the stdlib; the weekly job that builds them with MSVC sets the variable.
if sys.platform != "win32" or os.environ.get("MIO_WHEEL_NATIVE_LIBS"):
    for flag in (
        "__has_hdf5__",
        "__has_netcdf__",
        "__has_cgnslib__",
        "__has_zstd__",
        "__has_lz4__",
        "__has_meshopt__",
        "__has_draco__",
        "__has_bzip2__",
        *(() if sys.platform == "win32" else ("__has_kahip__",)),
    ):
        assert getattr(_core, flag, False), f"the wheel was built without {flag}"

    # None of those libraries' symbols may leave the shared core: h5py and netCDF4
    # bring their own HDF5 into this process, and an exported H5* would interpose
    # on it. (macOS binds each symbol to its image, so only ELF can leak.)
    if sys.platform.startswith("linux") and shutil.which("nm"):
        lib_dir = os.path.join(os.path.dirname(mp.__file__), "lib")
        core_lib = next(
            os.path.join(lib_dir, f)
            for f in sorted(os.listdir(lib_dir))
            if f.startswith("libmeshioplusplus_core") and f.endswith(".so")
        )
        from wheel_elf_check import check_no_static_libstdcxx

        exported = check_no_static_libstdcxx(core_lib)
        leaked = sorted(
            {
                line.split()[-1]
                for line in exported.splitlines()
                if re.match(
                    r"(H5|nc_|NC_|cg_|cgi_|ZSTD_|LZ4_|BZ2_|kaffpa|meshopt_|_ZN5draco|_ZNK5draco)",
                    line.split()[-1],
                )
            }
        )
        assert not leaked, f"the core exports its dependencies' symbols: {leaked[:10]}"

    # The wheels are the only builds with cgnslib that most people run, and until
    # v24.0.0 they read .cgns through it, without its regions.
    cgns = os.path.join(tempfile.mkdtemp(), "regions.cgns")
    boxed = mp.box((1, 1, 1))
    boxed.regions = [mp.Region("inlet", "cell", np.array([0]), dim=3)]
    mp.write(cgns, boxed)
    assert [r.name for r in mp.read(cgns).regions] == ["inlet"], mp.read(cgns).regions

    # h5py (its own HDF5) and the native core (the static one) in one process, on
    # the same file: each reads what the other wrote. STRICT_CORE makes a fallback
    # to the h5py implementation an error, so this proves the native path.
    tri = mp.Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    try:
        import h5py
    except ImportError:  # pragma: no cover - the wheel tests install it
        h5py = None
    if h5py is not None:
        os.environ["MESHIOPLUSPLUS_STRICT_CORE"] = "1"
        hmf = os.path.join(tempfile.mkdtemp(), "interop.hmf")
        mp.write(hmf, tri)  # the core's HDF5
        with h5py.File(hmf, "r") as f:  # h5py's HDF5, same process, same file
            assert len(list(f.keys())) > 0
        back = mp.read(hmf)  # the core reads it again after h5py opened it
        assert back.points.shape == (3, 3)
        with h5py.File(hmf, "r+") as f:  # h5py writes, the core reads
            f.attrs["written_by_h5py"] = 1
        assert mp.read(hmf).points.shape == (3, 3)
        del os.environ["MESHIOPLUSPLUS_STRICT_CORE"]
    try:
        import netCDF4
    except ImportError:  # pragma: no cover
        netCDF4 = None
    if netCDF4 is not None:
        exo = os.path.join(tempfile.mkdtemp(), "interop.exo")
        mp.write(exo, tri)  # the core's netCDF over its HDF5
        with netCDF4.Dataset(exo) as ds:  # netCDF4's own copies of both
            assert "num_nodes" in ds.dimensions
        assert mp.read(exo).points.shape == (3, 3)

# Inline-XML XDMF read in a fresh process where NumPy loads system libstdc++.so.6
# first: exercises std::istringstream numeric extraction (xdmf_parse_dims) without
# needing HDF5 (issue #306).
xdmf_path = os.path.join(tempfile.mkdtemp(), "tri.xdmf")
with open(xdmf_path, "w", encoding="utf-8") as fh:
    fh.write(
        '<Xdmf Version="3.0"><Domain><Grid Name="Grid">'
        '<Geometry GeometryType="XYZ">'
        '<DataItem DataType="Float" Dimensions="3 3" Format="XML">'
        "0 0 0 1 0 0 0 1 0</DataItem></Geometry>"
        '<Topology TopologyType="Triangle" NumberOfElements="1">'
        '<DataItem DataType="Int" Dimensions="1 3" Format="XML">'
        "0 1 2</DataItem></Topology>"
        "</Grid></Domain></Xdmf>\n"
    )
env = os.environ.copy()
env["MESHIOPLUSPLUS_STRICT_CORE"] = "1"
subprocess.run(
    [
        sys.executable,
        "-c",
        "import numpy, meshioplusplus as mp; "
        f"m = mp.read({xdmf_path!r}); "
        "assert m.points.shape == (3, 3) and len(m.cells) == 1",
    ],
    env=env,
    check=True,
)

print("base wheel smoke OK:", mp.__version__)
