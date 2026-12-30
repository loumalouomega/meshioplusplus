"""Thread stress test of an installed wheel (wheels.yml's CIBW_TEST_COMMAND and
the free-threaded legs of ci.yml; standalone, no pytest): eight threads read,
write and operate at once and must agree with a serial run bit for bit. On a
free-threaded CPython the GIL must be off before and after, so the extension and
the package have not turned it back on. h5py and netCDF4 are not imported here:
their wheels may not support free threading, and importing one that does not
turns the GIL on for the whole process."""

import hashlib
import os
import sys
import sysconfig
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import meshioplusplus as mp

THREADS = 8
ROUNDS = 3
EXTENSIONS = ("vtu", "vtk", "stl", "ply", "msh", "inp", "obj", "bdf")

free_threaded = bool(sysconfig.get_config_var("Py_GIL_DISABLED"))


def check_gil(when):
    if free_threaded:
        assert not sys._is_gil_enabled(), f"the GIL is on {when}"


def digest(mesh):
    out = hashlib.sha256()
    for array in (mesh.points, *(block.data for block in mesh.cells)):
        out.update(np.ascontiguousarray(array).tobytes())
    for data in (mesh.point_data, mesh.cell_data):
        for name in sorted(data):
            arrays = data[name] if isinstance(data[name], list) else [data[name]]
            for array in arrays:
                out.update(np.ascontiguousarray(array).tobytes())
    return out.hexdigest()


def job(args):
    """One mesh written, read back and worked on; the digest of each result."""
    folder, seed, extension = args
    mesh = mp.grid((6, 5, 4), spacing=(1.0, 0.5, 0.25))
    mesh.point_data["u"] = np.random.default_rng(seed).random(len(mesh.points))
    skin = mp.convert_cells(mp.extract_surface(mesh), "simplexify")
    source = skin if extension in ("stl", "ply", "obj") else mesh
    path = os.path.join(folder, f"{seed}_{extension}_{os.urandom(4).hex()}.{extension}")
    mp.write(path, source)
    back = mp.read(path)
    return [
        digest(result)
        for result in (
            back,
            mp.clean(back),
            mp.extract_surface(mesh),
            mp.compute_normals(skin),
            mp.refine(mesh),
        )
    ]


check_gil("after the import")
with tempfile.TemporaryDirectory() as folder:
    jobs = [(folder, i, ext) for i in range(ROUNDS) for ext in EXTENSIONS]
    serial = [job(j) for j in jobs]
    # Every job twice, so that two threads also do the same work at once.
    with ThreadPoolExecutor(THREADS) as pool:
        threaded = list(pool.map(job, jobs + jobs))
assert threaded == serial + serial, "threads and a serial run disagree"
check_gil("after the work")
print(
    f"{len(threaded)} jobs on {THREADS} threads agree with a serial run"
    + (", with the GIL off" if free_threaded else "")
)
