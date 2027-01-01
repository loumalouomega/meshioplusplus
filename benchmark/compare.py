"""Time meshio++ beside other libraries, one fresh process per measurement.

The comparison the paper reports (``paper/experiments/README.md`` is its
protocol)::

    python benchmark/compare.py io --sizes S,M --out io.csv
    python benchmark/compare.py ops --sizes S --out ops.csv
    python benchmark/compare.py scaling --sizes M --threads 1,2,4 --out scaling.csv
    python benchmark/compare.py machine --out machine.json

``io`` times reading one file, written by meshio++ and the same for every
library, and writing the same mesh; ``ops`` times operations more than one of
them has; ``scaling`` times meshio++'s over thread counts and digests each result,
which must not depend on them. Each library is used through its documented entry point (``ADAPTERS``);
one that is not installed, or that has no such format or operation, has no row,
and never fails the run. The libraries are optional: ``requirements/paper.txt``
holds the versions the paper compares.

A measurement is a child process of its own, which loads its input, runs the
operation once (the warm-up, whose added peak resident memory is recorded) and
then ``--repeats`` times. Rows carry the median and both quartiles.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import pathlib
import platform
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# Points per edge of the tetrahedral cube (6 (n-1)^3 cells) and of the cube the
# closed surface is made from (12 (n-1)^2 triangles).
VOLUME_SIZES = {"S": 16, "M": 56, "L": 120}
SURFACE_SIZES = {"S": 30, "M": 290, "L": 914}

# row name -> (input, file name, options of the write that makes the file)
FORMATS = {
    "vtu": ("volume", "mesh.vtu", {"binary": True}),
    "vtk": ("volume", "mesh.vtk", {"binary": True}),
    "gmsh": ("volume", "mesh.msh", {"binary": True, "file_format": "gmsh"}),
    "abaqus": ("volume", "mesh.inp", {"file_format": "abaqus"}),
    "nastran": ("volume", "mesh.bdf", {"file_format": "nastran"}),
    "stl": ("surface", "mesh.stl", {"binary": True}),
    "ply": ("surface", "mesh.ply", {"binary": True}),
    "obj": ("surface", "mesh.obj", {}),
}
OPERATIONS = {
    "extract_surface": "volume",
    "normals": "surface",
    "smooth": "surface",
    "decimate": "surface",
    "distance": "surface",
}
SMOOTH_ITERATIONS = 10
DECIMATE_TO = 0.5
QUERY_POINTS = 10000

# A measurement that needs more than this share of the memory, or more than this many
# seconds, is given up and named, like one a library does not provide.
MEMORY_SHARE = 0.75
TIME_LIMIT = 1800


def bumpy_sphere(n):
    """A closed triangle surface, the unit cube's grid blown up to a dented ball."""
    u, v = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(n), indexing="ij"))
    corner = np.arange((n - 1) * n).reshape(n - 1, n)[:, :-1].ravel()
    quads = np.stack([corner, corner + n, corner + n + 1, corner + 1], axis=1)
    points, cells = [], []
    for axis in range(3):
        for side in (0, n - 1):
            grid = np.empty((n * n, 3), dtype=np.int64)
            grid[:, axis] = side
            grid[:, (axis + 1) % 3] = u
            grid[:, (axis + 2) % 3] = v
            faces = quads if side else quads[:, ::-1]
            cells.append(faces + len(points) * n * n)
            points.append(grid)
    points, index = np.unique(np.concatenate(points), axis=0, return_inverse=True)
    quads = index.ravel()[np.concatenate(cells)]
    triangles = np.concatenate([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    points = 2.0 * points / (n - 1) - 1.0
    points /= np.linalg.norm(points, axis=1)[:, None]
    bumps = 1.0 + 0.1 * np.prod(np.sin(5.0 * points), axis=1)
    return points * bumps[:, None], [("triangle", triangles)]


def make_input(kind, size):
    """``(points, [(cell type, connectivity)])`` of a tier."""
    if kind == "surface":
        return bumpy_sphere(SURFACE_SIZES[size])
    from inputs import synthetic_tet_grid

    return synthetic_tet_grid(VOLUME_SIZES[size])


def query_points():
    return np.random.default_rng(0).uniform(-1.2, 1.2, (QUERY_POINTS, 3))


# --- the libraries -------------------------------------------------------------
# One class per library: `mesh` builds its own object from arrays (not timed),
# `read`, `write` and `operation` return a function that is timed, or None where
# the library has nothing to time.


class Meshioplusplus:
    """meshio++ through its public functions: the C++ core."""

    def __init__(self):
        import meshioplusplus
        from meshioplusplus import _core  # noqa: F401

        self.lib = meshioplusplus
        self.version = meshioplusplus.__version__

    def mesh(self, points, cells):
        return self.lib.Mesh(points, cells)

    def read(self, name, path):
        fmt = FORMATS[name][2].get("file_format")
        return lambda: self.lib.read(path, file_format=fmt)

    def write(self, name, path, mesh):
        options = FORMATS[name][2]
        return lambda: self.lib.write(path, mesh, **options)

    def operation(self, name, mesh):
        lib = self.lib
        if name == "extract_surface":
            return lambda: lib.extract_surface(mesh)
        if name == "normals":
            return lambda: lib.compute_normals(mesh)
        if name == "smooth":
            return lambda: lib.smooth(
                mesh,
                method="laplacian",
                iterations=SMOOTH_ITERATIONS,
                preserve_features=False,
                guard_inversion=False,
            )
        if name == "decimate":
            return lambda: lib.decimate(mesh, ratio=DECIMATE_TO)
        query = lib.Mesh(query_points(), [])
        return lambda: lib.distance_to_surface(query, mesh)


class MeshioplusplusPython(Meshioplusplus):
    """meshio++'s Python reference implementation of each format, core unused."""

    def _twin(self, name, function):
        import importlib

        package = FORMATS[name][2].get("file_format", name)
        module = importlib.import_module("meshioplusplus." + package)
        return getattr(module, function, None)

    def read(self, name, path):
        twin = self._twin(name, "_py_read")
        return twin and (lambda: twin(path))

    def write(self, name, path, mesh):
        twin = self._twin(name, "_py_write")
        options = {k: v for k, v in FORMATS[name][2].items() if k != "file_format"}
        if name == "gmsh":
            options["fmt_version"] = "4.1"
        return twin and (lambda: twin(path, mesh, **options))

    def operation(self, name, mesh):
        return None


class Meshio:
    """The library meshio++ began from."""

    def __init__(self):
        import meshio

        self.lib = meshio
        self.version = meshio.__version__

    def mesh(self, points, cells):
        return self.lib.Mesh(points, cells)

    def read(self, name, path):
        fmt = FORMATS[name][2].get("file_format")
        return lambda: self.lib.read(path, file_format=fmt)

    def write(self, name, path, mesh):
        options = FORMATS[name][2]
        return lambda: self.lib.write(path, mesh, **options)

    def operation(self, name, mesh):
        return None


class Pyvista:
    """VTK, through PyVista's ``read``, ``save`` and filters."""

    READS = ("vtu", "vtk", "stl", "ply", "obj")

    def __init__(self):
        import pyvista
        import vtk

        self.lib = pyvista
        self.version = f"{pyvista.__version__} (VTK {vtk.VTK_VERSION})"

    def mesh(self, points, cells):
        ((kind, data),) = cells
        if kind == "triangle":
            return self.lib.PolyData.from_regular_faces(points, data)
        return self.lib.UnstructuredGrid({self.lib.CellType.TETRA: data}, points)

    def read(self, name, path):
        return (lambda: self.lib.read(path)) if name in self.READS else None

    def write(self, name, path, mesh):
        return (lambda: mesh.save(path)) if name in self.READS else None

    def operation(self, name, mesh):
        if name == "extract_surface":
            return lambda: mesh.extract_surface(algorithm="dataset_surface")
        if name == "normals":
            return lambda: mesh.compute_normals(
                cell_normals=False, split_vertices=False, consistent_normals=False
            )
        if name == "smooth":
            return lambda: mesh.smooth(n_iter=SMOOTH_ITERATIONS)
        if name == "decimate":
            return lambda: mesh.decimate(1.0 - DECIMATE_TO)
        query = self.lib.PolyData(query_points())
        return lambda: query.compute_implicit_distance(mesh)


class Trimesh:
    """trimesh, for triangle surfaces."""

    READS = ("stl", "ply", "obj")

    def __init__(self):
        import trimesh

        self.lib = trimesh
        self.version = trimesh.__version__

    def mesh(self, points, cells):
        ((kind, data),) = cells
        if kind != "triangle":
            return None
        return self.lib.Trimesh(points, data, process=False)

    def read(self, name, path):
        return (lambda: self.lib.load_mesh(path)) if name in self.READS else None

    def write(self, name, path, mesh):
        return (lambda: mesh.export(path)) if name in self.READS else None

    def operation(self, name, mesh):
        if mesh is None:
            return None

        def fresh():
            # Results are cached on the object: every run gets a new one.
            return self.lib.Trimesh(mesh.vertices, mesh.faces, process=False)

        if name == "normals":
            return lambda: fresh().vertex_normals
        if name == "smooth":
            from trimesh import smoothing

            return lambda: smoothing.filter_laplacian(
                fresh(), iterations=SMOOTH_ITERATIONS, volume_constraint=False
            )
        if name == "decimate":
            return lambda: fresh().simplify_quadric_decimation(1.0 - DECIMATE_TO)
        if name == "distance":
            from trimesh import proximity

            points = query_points()
            return lambda: proximity.signed_distance(fresh(), points)
        return None


ADAPTERS = {
    "meshio++": Meshioplusplus,
    "meshio++ (Python)": MeshioplusplusPython,
    "meshio": Meshio,
    "PyVista/VTK": Pyvista,
    "trimesh": Trimesh,
}


# --- one measurement -------------------------------------------------------------


def quartiles(values):
    if len(values) < 2:
        return values[0], values[0]
    low, _, high = statistics.quantiles(values, n=4, method="inclusive")
    return low, high


def digest(result):
    """SHA-256 of what a meshio++ operation returned: a mesh, or arrays."""
    sha = hashlib.sha256()
    arrays = [result.points, *(block.data for block in result.cells)]
    for values in (result.point_data, result.cell_data):
        for name in sorted(values):
            data = values[name]
            arrays += data if isinstance(data, list) else [data]
    for array in arrays:
        array = np.ascontiguousarray(array)
        sha.update(f"{array.dtype.str}{array.shape}".encode())
        sha.update(array.tobytes())
    return sha.hexdigest()


def limit_memory():
    """Turn a run that would exhaust the machine into a ``MemoryError``."""
    try:
        import resource

        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ImportError, ValueError, OSError):
        return
    limit = int(MEMORY_SHARE * total)
    resource.setrlimit(resource.RLIMIT_DATA, (limit, limit))


def child(job):
    """Measure one job and print its result; runs in a process of its own."""
    from bench import _peak_mb, _reset_peak

    limit_memory()
    try:
        library = ADAPTERS[job["library"]]()
    except ImportError as exc:
        return {"skipped": f"not installed: {exc}"}
    if job["what"] == "read":
        timed = library.read(job["row"], job["path"])
    else:
        with np.load(job["input"]) as data:
            arrays = {key: data[key] for key in data.files}
        mesh = library.mesh(arrays.pop("points"), list(arrays.items()))
        if job["what"] == "write":
            timed = library.write(job["row"], job["path"], mesh)
        else:
            timed = library.operation(job["row"], mesh)
    if timed is None:
        return {"skipped": "not provided"}
    before = _reset_peak()
    try:
        result = timed()
    except Exception as exc:  # a library that cannot do this row: reported
        return {"skipped": f"{type(exc).__name__}: {exc}"}
    peak = _peak_mb() - before
    if not job.get("digest"):
        result = None  # noqa: F841 - freed before the timed runs
    times = []
    for _ in range(job["repeats"]):
        start = time.perf_counter()
        timed()
        times.append(time.perf_counter() - start)
    low, high = quartiles(times)
    extra = {"digest": digest(result)} if job.get("digest") else {}
    return {
        **extra,
        "version": library.version,
        "median_s": f"{statistics.median(times):.6g}",
        "q1_s": f"{low:.6g}",
        "q3_s": f"{high:.6g}",
        "runs": len(times),
        "peak_mb": f"{peak:.1f}",
    }


def measure(job):
    environment = dict(os.environ)
    if "threads" in job:
        environment["OMP_NUM_THREADS"] = str(job["threads"])
    try:
        out = subprocess.run(
            [sys.executable, __file__, "_child", json.dumps(job)],
            env=environment,
            capture_output=True,
            text=True,
            timeout=TIME_LIMIT,
        )
    except subprocess.TimeoutExpired:
        return {"skipped": f"gave up after {TIME_LIMIT} s"}
    lines = out.stdout.strip().splitlines()
    if out.returncode or not lines:
        reason = (out.stderr.strip().splitlines() or ["no output"])[-1]
        return {"skipped": f"exit {out.returncode}: {reason}"}
    return json.loads(lines[-1])


def rows_of(jobs, base):
    """A CSV row per job that gave numbers; the others are named and skipped."""
    for job in jobs:
        result = measure(job)
        if "skipped" in result:
            print(
                f"  {base['size']} {job['row']} {job['what']} {job['library']}: "
                f"{result['skipped']}"
            )
            continue
        row = dict(base, row=job["row"], what=job["what"], library=job["library"])
        row["threads"] = job.get("threads", "")
        row.update(result)
        if job["what"] != "operation":
            row["file_bytes"] = os.path.getsize(job["path"])
        print(
            f"  {base['size']} {job['row']} {job['what']} {job['library']}: "
            f"{1e3 * float(row['median_s']):.1f} ms, +{row['peak_mb']} MB"
        )
        yield row


def save_input(kind, size, folder):
    points, cells = make_input(kind, size)
    path = os.path.join(folder, kind + ".npz")
    np.savez(path, points=points, **dict(cells))
    return path, points, cells


def check_digests(records):
    """Fail unless each operation's result is the same on every thread count."""
    seen = {}
    for row in records:
        seen.setdefault((row["size"], row["row"]), set()).add(row["digest"])
    different = sorted(key for key, digests in seen.items() if len(digests) > 1)
    if different:
        raise SystemExit(f"results depend on the thread count: {different}")


def run(command, sizes, rows, libraries, repeats, threads=()):
    """Every row of `io`, `ops` or `scaling`."""
    table = FORMATS if command == "io" else OPERATIONS
    records = []
    for size in sizes:
        with tempfile.TemporaryDirectory() as folder:
            inputs = {}
            for name in rows or table:
                kind = table[name][0] if command == "io" else table[name]
                if kind not in inputs:
                    inputs[kind] = save_input(kind, size, folder)
                source, points, cells = inputs[kind]
                base = {"size": size, "cells": len(cells[0][1]), "points": len(points)}
                job = {"row": name, "input": source, "repeats": repeats}
                jobs = []
                if command == "scaling":
                    jobs = [
                        dict(
                            job,
                            what="operation",
                            library="meshio++",
                            threads=count,
                            digest=True,
                        )
                        for count in threads
                    ]
                elif command == "ops":
                    jobs = [
                        dict(job, what="operation", library=library)
                        for library in libraries
                    ]
                else:
                    import meshioplusplus

                    _, filename, options = FORMATS[name]
                    shared = os.path.join(folder, filename)
                    meshioplusplus.write(
                        shared, meshioplusplus.Mesh(points, cells), **options
                    )
                    for number, library in enumerate(libraries):
                        own = os.path.join(folder, str(number))
                        os.makedirs(own, exist_ok=True)
                        own = os.path.join(own, filename)
                        jobs.append(
                            dict(job, what="read", library=library, path=shared)
                        )
                        jobs.append(dict(job, what="write", library=library, path=own))
                records += rows_of(jobs, base)
    if command == "scaling":
        check_digests(records)
    return records


FIELDS = (
    "size row what library version threads cells points median_s q1_s q3_s runs peak_mb "
    "file_bytes digest"
).split()


def write_rows(records, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, FIELDS, restval="", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def machine():
    """What the numbers were measured on, without anything that names the host."""

    def first(path, key):
        try:
            with open(path, encoding="utf-8") as handle:
                for line in handle:
                    if line.startswith(key):
                        return line.split(":", 1)[1].strip()
        except OSError:
            pass
        return "unknown"

    versions = {}
    for name, adapter in ADAPTERS.items():
        try:
            versions[name] = adapter().version
        except ImportError:
            versions[name] = "not installed"
    from meshioplusplus import _core

    return {
        "cpu": first("/proc/cpuinfo", "model name"),
        "logical_cpus": os.cpu_count(),
        "memory": first("/proc/meminfo", "MemTotal"),
        "system": f"{platform.system()} {platform.machine()}",
        "libc": " ".join(platform.libc_ver()),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "file_cache": "warm",
        "versions": versions,
        "parallel_backend": _core.__parallel_backend__,
    }


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["_child"]:
        print(json.dumps(child(json.loads(argv[1]))))
        return 0
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=("io", "ops", "scaling", "machine"))
    parser.add_argument("--sizes", default="S", help="comma-separated: S, M, L")
    parser.add_argument("--rows", default="", help="comma-separated subset")
    parser.add_argument("--libraries", default="", help="comma-separated subset")
    parser.add_argument("--threads", default="1,2,4", help="thread counts to scale")
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    if args.command == "machine":
        with open(args.out, "w", encoding="utf-8") as handle:
            json.dump(machine(), handle, indent=2)
            handle.write("\n")
        return 0
    sizes = [s for s in args.sizes.split(",") if s]
    rows = [r for r in args.rows.split(",") if r]
    threads = [int(t) for t in args.threads.split(",")]
    libraries = [x for x in args.libraries.split(",") if x] or list(ADAPTERS)
    table = FORMATS if args.command == "io" else OPERATIONS
    for value, known in ((sizes, VOLUME_SIZES), (rows, table), (libraries, ADAPTERS)):
        unknown = sorted(set(value) - set(known))
        if unknown:
            parser.error(f"unknown: {', '.join(unknown)}")
    records = run(args.command, sizes, rows, libraries, args.repeats, threads)
    write_rows(records, args.out)
    print(f"wrote {len(records)} rows to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
