"""CGNS families onto `/` region paths (roadmap 8.5): BC and zone
``FamilyName``s, family trees (``Family_t`` children of a ``Family_t``, CPEX
0043) and empty families as ``meshio:tree``.

``families_cgnslib.cgns`` was written by cgnslib 3.4 itself
(tests/python/meshes/cgns/README.md), which has base-level families only; the
nested cases are derived from it with h5py.
"""

import pathlib
import shutil

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus.cgns import _cgns

h5py = pytest.importorskip("h5py")

FIXTURE = pathlib.Path(__file__).parent / "meshes" / "cgns" / "families_cgnslib.cgns"


def _lfs(path):
    if path.stat().st_size < 1024 and path.read_bytes().startswith(b"version https"):
        pytest.skip(f"{path.name} is a Git LFS pointer")
    return path


def _engines():
    out = [pytest.param(_cgns.read, id="python")]
    if getattr(mio._core, "__has_hdf5__", False):
        out.insert(
            0, pytest.param(lambda p: mio.read(p, file_format="cgns"), id="core")
        )
    return out


def _writers():
    out = [pytest.param(_cgns.write, id="python")]
    if getattr(mio._core, "__has_hdf5__", False):
        out.insert(0, pytest.param(lambda p, m: mio.write(p, m, "cgns"), id="core"))
    return out


def _regions(mesh):
    return {(r.name, r.kind): np.asarray(r.entries).tolist() for r in mesh.regions}


def _tree(mesh):
    return list(mesh.field_data.get("meshio:tree", []))


def _c1(group, name, text):
    node = group[name]
    del node[" data"]
    node.create_dataset(" data", data=np.frombuffer(text.encode(), dtype=np.int8))


def _nest_walls(f):
    """Move the `Walls` family under a new `Boundaries` family."""
    base = f["Base"]
    outer = base.create_group("Boundaries")
    for key, value in base["Walls"].attrs.items():
        outer.attrs[key] = value
    outer.attrs["name"] = np.bytes_("Boundaries".ljust(33, "\0"))
    base.move("Walls", "Boundaries/Walls")


def _edit(tmp_path, *changes):
    out = tmp_path / "edited.cgns"
    shutil.copy(_lfs(FIXTURE), out)
    with h5py.File(out, "r+") as f:
        for change in changes:
            change(f)
    return out


@pytest.mark.parametrize("read", _engines())
def test_bc_and_zone_families_are_regions(read):
    mesh = read(_lfs(FIXTURE))
    # The zone is in Fluid; Floor (faces 3, 4) and Ceiling (face 5) in Walls,
    # merged; Inlet (face 6) in Inflow. Cells 0, 1 are the hexahedra.
    assert _regions(mesh) == {
        ("Fluid", "cell"): [0, 1, 2, 3, 4, 5],
        ("Walls", "cell"): [2, 3, 4],
        ("Inflow", "cell"): [5],
    }
    assert _tree(mesh) == ["Unused"]


@pytest.mark.parametrize("read", _engines())
@pytest.mark.parametrize(
    "family", ["Walls", "/Base/Boundaries/Walls", "Boundaries/Walls"]
)
def test_a_nested_family_is_a_path(read, tmp_path, family):
    def name_it(f):
        for bc in ("Floor", "Ceiling"):
            _c1(f["Base/Blocks/ZoneBC/" + bc], "FamilyName", family)

    mesh = read(_edit(tmp_path, _nest_walls, name_it))
    regions = _regions(mesh)
    assert regions[("Boundaries/Walls", "cell")] == [2, 3, 4]
    assert ("Walls", "cell") not in regions
    # Boundaries holds Walls, so only Unused is an empty node.
    assert _tree(mesh) == ["Unused"]


@pytest.mark.parametrize("read", _engines())
def test_an_ambiguous_leaf_keeps_its_name(read, tmp_path):
    def second_walls(f):
        other = f["Base"].create_group("Other")
        for key, value in f["Base/Boundaries"].attrs.items():
            other.attrs[key] = value
        f.copy(f["Base/Boundaries/Walls"], other, "Walls")

    mesh = read(_edit(tmp_path, _nest_walls, second_walls))
    assert ("Walls", "cell") in _regions(mesh)
    assert _tree(mesh) == ["Boundaries/Walls", "Other/Walls", "Unused"]


@pytest.mark.parametrize("read", _engines())
@pytest.mark.parametrize("write", _writers())
def test_a_nested_family_round_trips(read, write, tmp_path):
    mesh = read(_edit(tmp_path, _nest_walls))
    out = tmp_path / "back.cgns"
    write(out, mesh)
    with h5py.File(out, "r") as f:
        assert (
            f["Base/Boundaries"].attrs["label"].tobytes().rstrip(b"\0") == b"Family_t"
        )
        assert f["Base/Boundaries/Walls"].attrs["label"].tobytes().rstrip(b"\0") == (
            b"Family_t"
        )
        family = f["Base/Zone1/ZoneBC/Walls/FamilyName/ data"][()].tobytes()
        assert family == b"/Base/Boundaries/Walls"
    back = read(out)
    assert _regions(back)[("Boundaries/Walls", "cell")] == [2, 3, 4]


def test_engines_agree(tmp_path):
    if not getattr(mio._core, "__has_hdf5__", False):
        pytest.skip("C++ core built without HDF5")
    path = _edit(tmp_path, _nest_walls)
    core = mio.read(path, file_format="cgns")
    python = _cgns.read(path)
    assert _regions(core) == _regions(python)
    assert _tree(core) == _tree(python)


@pytest.mark.parametrize("read", _engines())
@pytest.mark.parametrize("write", _writers())
def test_an_empty_family_round_trips(read, write, tmp_path):
    mesh = read(_lfs(FIXTURE))
    mesh.field_data["meshio:tree"] = ["Unused", "Spare/Inner"]
    out = tmp_path / "back.cgns"
    write(out, mesh)
    back = read(out)
    assert _tree(back) == ["Spare/Inner", "Unused"]
    assert "meshio:tree" not in [n for n in h5py.File(out, "r")["Base/Zone1"]]
