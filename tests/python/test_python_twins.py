"""The Python twin of every format against the C++ core.

A public ``read``/``write`` asks the core first, so a broken twin shows only
where there is no core: the AVS-UCD twin could not read a file with cell data,
and the UGRID one could not write one. Here each engine reads what the other
wrote, for every format that has both.

An option that never reaches the core goes unnoticed the same way
(``lsdyna_d3plot.write(double=True)`` wrote single precision, ``mdpa.write``
ignored ``float_fmt``): one changes the core's file where it changes the twin's.
"""

import importlib
import inspect

import numpy as np
import pytest

import meshioplusplus

from . import conformance_spec as spec

# Formats that do not take the canonical mesh: lattices, one block of one shape, or
# a library this build may lack. Their own tests compare the engines.
OTHER_MESHES = {
    "amrex",
    "egrid",
    "grdecl",
    "mfm",
    "nek5000",
    "plot3d",
    "selafin",
    "threemf",
    "vti",
    "vtr",
    "vts",
}
# The twin's `read` gives the mesh alone; the fields are `read_fields`'.
NO_FIELDS = {"openfoam"}
# Written by the twin whatever the engine (the core has one number format), in a
# layout of its own.
OWN_LAYOUT = {("gmsh", "float_fmt")}
# Options both engines refuse.
REFUSED = {("mdpa", "binary")}


def _formats():
    out = []
    for name, row in spec.SPEC.items():
        if name in OTHER_MESHES or "cells" not in row:
            continue
        try:
            package = importlib.import_module(f"meshioplusplus.{name}")
        except ImportError:
            continue
        if all(hasattr(package, a) for a in ("_py_read", "_py_write", "read", "write")):
            out.append(name)
    return out


FORMATS = _formats()


def _mesh(name):
    row = spec.SPEC[name]["cells"]
    types = tuple(kind for kind, kept in row.items() if kept != "missing")
    return spec.canonical_mesh(types)


def _written(name, writer, folder, **options):
    """The file, or a skip where this build or this environment cannot write it."""
    folder.mkdir()
    path = spec._target(folder, name)
    mesh = _mesh(name)
    try:
        writer(str(path), mesh, **options)
    except meshioplusplus.WriteError:
        mesh.points = mesh.points[:, :2]  # a planar format
        writer(str(path), mesh, **options)
    except (ImportError, NotImplementedError) as exc:
        pytest.skip(str(exc))
    return path


def _same_data(name, ours, theirs):
    assert sorted(ours) == sorted(theirs), name
    for key, values in ours.items():
        others = theirs[key]
        if not isinstance(values, list):
            values, others = [values], [others]
        assert len(values) == len(others), key
        for a, b in zip(values, others):
            if isinstance(a, dict):  # MDPA nests its cell data by cell type
                _same_data(name, a, b)
                continue
            assert np.shape(a) == np.shape(b), key
            assert np.allclose(a, b, rtol=1e-6, atol=1e-9, equal_nan=True), key


@pytest.mark.parametrize("writer", ["core", "python"])
@pytest.mark.parametrize("name", FORMATS)
def test_both_engines_read_what_either_wrote(name, writer, tmp_path):
    if name == "zarr":  # its twin is written over zarr-python, an optional extra
        pytest.importorskip("zarr")
    package = importlib.import_module(f"meshioplusplus.{name}")
    write = package.write if writer == "core" else package._py_write
    path = _written(name, write, tmp_path / writer)
    try:
        ours = package.read(str(path))
    except meshioplusplus.ReadError as exc:
        if "this build has no" in str(exc):
            pytest.skip(str(exc))
        raise
    theirs = package._py_read(str(path))
    assert np.allclose(ours.points, theirs.points, rtol=1e-6, atol=1e-9)
    assert [b.type for b in ours.cells] == [b.type for b in theirs.cells]
    for a, b in zip(ours.cells, theirs.cells):
        assert len(a.data) == len(b.data)
        assert all(np.array_equal(p, q) for p, q in zip(a.data, b.data))
    if name not in NO_FIELDS:
        _same_data(name, ours.point_data, theirs.point_data)
        _same_data(name, ours.cell_data, theirs.cell_data)


def _options():
    for name in FORMATS:
        package = importlib.import_module(f"meshioplusplus.{name}")
        public = inspect.signature(package.write).parameters
        twin = inspect.signature(package._py_write).parameters
        for key, parameter in public.items():
            if key not in twin or (name, key) in OWN_LAYOUT | REFUSED:
                continue
            if isinstance(parameter.default, bool):
                yield name, key, not parameter.default
            elif key == "float_fmt":
                yield name, key, ".3e"


def _bytes(path):
    return {p.name: p.read_bytes() for p in path.parent.rglob("*") if p.is_file()}


@pytest.mark.parametrize("name, key, value", list(_options()))
def test_an_option_of_the_writer_reaches_the_core(name, key, value, tmp_path):
    package = importlib.import_module(f"meshioplusplus.{name}")
    changed = []
    for side, write in (("core", package.write), ("python", package._py_write)):
        plain = _written(name, write, tmp_path / f"{side}-plain")
        given = _written(name, write, tmp_path / f"{side}-given", **{key: value})
        changed.append(_bytes(plain) != _bytes(given))
    assert changed[0] == changed[1]
