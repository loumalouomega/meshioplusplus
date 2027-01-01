"""STEP AP242 without a CAD kernel: the triangles a file stores and its
callouts, read by both engines from files OpenCASCADE wrote
(``tests/python/meshes/step_ap242``), the ``faces="tessellated"`` writer, whose two
engines write the same bytes, and a scan checked against a model's callouts by
``measure``. The C++ behaviour is pinned in ``tests/cpp/test_step_ap242.cpp``."""

import json
import pathlib
import re

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _fallback, _provenance, step
from meshioplusplus._exceptions import ReadError, WriteError
from meshioplusplus._fit_cad import has_occt
from meshioplusplus.step import _part21, _tessellated

from .analytic_surfaces import box_skin, cylinder

try:
    from meshioplusplus import _core
except ImportError:  # pragma: no cover - a pure-Python build
    _core = None

HERE = pathlib.Path(__file__).parent / "meshes" / "step_ap242"
FILES = ["plate_pmi.step", "plate_assembly.step", "plate_shell.step"]
needs_core = pytest.mark.skipif(_core is None, reason="needs the compiled core")


@pytest.fixture(autouse=True)
def _strict(monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "0")
    _fallback.set_strict_core(True)
    yield
    _fallback.set_strict_core(None)


def _pmi(mesh):
    return json.loads(bytes(mesh.field_data["step:pmi"]).decode())


def _volume(mesh):
    p = mesh.points[mesh.cells[0].data]
    return np.einsum("ij,ij->", p[:, 0], np.cross(p[:, 1], p[:, 2])) / 6.0


#: The plate's volume with the 28-gon OpenCASCADE made of its hole: the exact
#: one is 40 * 30 * 10 - 36 pi * 10 = 10869.
PLATE = pytest.approx(10869.0, rel=2e-3)


def _read_py(name):
    return _tessellated.read(HERE / name)


def _read_core(name):
    return step.read(HERE / name, geometry="tessellated")


@pytest.mark.parametrize(
    "read", [pytest.param(_read_core, marks=needs_core), _read_py], ids=["core", "py"]
)
def test_the_files_of_opencascade_read_without_it(read):
    mesh = read("plate_pmi.step")
    assert [c.type for c in mesh.cells] == ["triangle"]
    assert _volume(mesh) == PLATE
    assert np.allclose(mesh.points.min(0), 0) and np.allclose(
        mesh.points.max(0), [40, 30, 10]
    )
    assert len(np.unique(mesh.cell_data["step:face"][0])) == 7
    assert mesh.field_data["meshio:length_unit"][0] == 1e-3
    shell = read("plate_shell.step")
    assert _volume(shell) == PLATE
    # Two instances, the second turned by 90 degrees and moved by (100, 0, 50).
    pair = read("plate_assembly.step")
    assert [r.name for r in pair.regions] == ["plate", "plate_2"]
    second = pair.points[np.unique(pair.cells[0].data[pair.regions[1].entries])]
    assert np.allclose(second.min(0), [70, 0, 50])
    assert np.allclose(second.max(0), [100, 40, 60])
    assert _volume(pair) == pytest.approx(2 * _volume(mesh))


@needs_core
@pytest.mark.parametrize("name", FILES)
def test_the_core_and_the_reference_read_the_same(name):
    a, b = _read_core(name), _read_py(name)
    assert np.array_equal(a.points, b.points)
    assert np.array_equal(a.cells[0].data, b.cells[0].data)
    assert set(a.cell_data) == set(b.cell_data)
    for key in a.cell_data:
        assert np.array_equal(a.cell_data[key][0], b.cell_data[key][0]), key
    assert sorted((r.name, r.tag, r.entries.tolist()) for r in a.regions) == sorted(
        (r.name, r.tag, r.entries.tolist()) for r in b.regions
    )
    assert set(a.field_data) == set(b.field_data)
    for key in a.field_data:
        assert np.array_equal(a.field_data[key], b.field_data[key]), key


def test_the_callouts_are_the_ones_written():
    pmi = _pmi(_read_py("plate_pmi.step"))
    assert [d["name"] for d in pmi["datums"]] == ["A", "B"]
    tolerances = {t["type"]: t for t in pmi["tolerances"]}
    assert {k: t["limit"] for k, t in tolerances.items()} == {
        "flatness": 0.05,
        "cylindricity": 0.03,
        "perpendicularity": 0.1,
        "parallelism": 0.08,
        "position": 0.2,
    }
    assert tolerances["position"]["datums"] == ["A", "B"]
    assert tolerances["position"]["modifiers"] == ["maximum_material_requirement"]
    diameter, distance = pmi["dimensions"]
    assert (diameter["type"], diameter["nominal"]) == ("diameter", 12)
    assert (diameter["lower"], diameter["upper"]) == (-0.05, 0.1)
    assert (distance["type"], distance["nominal"]) == ("distance", 10)
    # The regions are the faces the callouts are on.
    mesh = _read_py("plate_pmi.step")
    cells = {r.name: r.entries for r in mesh.regions}
    bottom = mesh.points[mesh.cells[0].data[cells["pmi:A"]]]
    assert np.all(bottom[..., 2] == 0)
    hole = mesh.points[mesh.cells[0].data[cells[tolerances["position"]["region"]]]]
    radius = np.hypot(hole[..., 0] - 20, hole[..., 1] - 15)
    assert np.allclose(radius, 6)


@needs_core
def test_a_scan_is_checked_against_the_callouts():
    model = step.read(HERE / "plate_pmi.step", geometry="tessellated")
    _, report = mio.measure(model, {"pmi": True})
    assert report["num_fail"] == 0
    assert len(report["dimensions"]) + len(report["tolerances"]) == 7
    # A scan: finer, unnamed, noisy, with its hole moved by 0.12.
    fine = mio.subdivide(mio.subdivide(mio.Mesh(model.points, model.cells)))
    points = fine.points.copy()
    hole = np.abs(np.hypot(points[:, 0] - 20, points[:, 1] - 15) - 6) < 0.3
    points[hole, 0] += 0.12
    points += np.random.default_rng(1).normal(0, 0.004, points.shape)
    scan = mio.Mesh(points, fine.cells)
    spec = {"pmi": {"reference": str(HERE / "plate_pmi.step"), "max_distance": 0.5}}
    named, report = mio.measure(scan, spec)
    assert "pmi:A" in {r.name for r in named.regions}
    checks = {c["name"]: c for c in report["dimensions"] + report["tolerances"]}
    assert len(checks) == 7 and not report["skipped"]
    assert [n for n, c in checks.items() if not c["pass"]] == ["position_1"]
    assert checks["position_1"]["value"] == pytest.approx(0.24, abs=0.02)
    assert checks["diameter_1"]["lower"] == -0.05


CASES = {
    "box": lambda: box_skin(2),
    "cylinder": lambda: cylinder(),
    "tet": lambda: mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]]),
        [("tetra", np.array([[0, 1, 2, 3]]))],
    ),
    "inward": lambda: mio.Mesh(
        box_skin(1).points, [("quad", box_skin(1).cells[0].data[:, ::-1].copy())]
    ),
    "open": lambda: mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.1]]) / 7,
        [
            ("triangle", np.array([[0, 1, 2], [1, 3, 2]])),
            ("line", np.array([[0, 1]])),
        ],
        cell_data={"segment:patch": [np.array([4, 1]), np.array([0])]},
    ),
    "assembly": lambda: _read_py("plate_assembly.step"),
}


@needs_core
@pytest.mark.parametrize("name", sorted(CASES))
def test_the_core_and_the_reference_write_the_same_bytes(tmp_path, name):
    mesh = CASES[name]()
    out = []
    for engine in ("core", "py"):
        (tmp_path / engine).mkdir()
        path = tmp_path / engine / "part.step"
        if engine == "core":
            step.write(path, mesh, faces="tessellated")
        else:
            _provenance.begin_write()
            _tessellated.write(path, mesh)
        out.append(path.read_bytes())
    assert out[0] == out[1]


def test_written_triangles_read_back(tmp_path):
    mesh = _read_py("plate_pmi.step")
    path = tmp_path / "plate.step"
    step.write(path, mesh, faces="tessellated")
    back = _tessellated.read(path)
    assert _volume(back) == pytest.approx(_volume(mesh), rel=1e-12)
    assert len(np.unique(back.cell_data["cad:index"][0])) == 7
    assert [r.name for r in back.regions] == ["solid1"]
    # An open surface is a shell, which faces="planar" refuses.
    step.write(path, CASES["open"](), faces="tessellated")
    assert [r.name for r in _tessellated.read(path).regions] == ["shell1"]
    with pytest.raises(WriteError):
        step.write(path, CASES["open"](), faces="facet")


@pytest.mark.parametrize(
    "old, new",
    [
        ("COORDINATES_LIST('',", "COORDINATES_LIST('',$,"),
        ("0.,0.,", ".,.,"),
        ("((2,1,3)", "((99999999999999999999,1,3)"),
        ("TRIANGULATED_FACE('',#", "TRIANGULATED_FACE('',"),
    ],
)
def test_a_malformed_file_is_a_read_error(tmp_path, old, new):
    text = (HERE / "plate_shell.step").read_text()
    text = re.sub(r"\s*\n\s*", "", text)
    assert old in text
    path = tmp_path / "bad.step"
    path.write_text(text.replace(old, new))
    with pytest.raises(ReadError):
        _tessellated.read(path)
    if _core is not None:
        with pytest.raises(ReadError):
            step.read(path, geometry="tessellated")


def test_geometry_picks_what_is_read(tmp_path):
    with pytest.raises(ValueError, match="tessellated"):
        step.read(HERE / "plate_shell.step", geometry="mesh")
    brep = tmp_path / "box.step"
    step.write(brep, box_skin(1), faces="facet")
    with pytest.raises(ReadError, match="stores no triangles"):
        step.read(brep, geometry="tessellated")
    if has_occt():
        mesh = step.read(HERE / "plate_pmi.step", geometry="brep")
        assert len(mesh.info["brep"]["faces"]) == 7
        assert {r.name for r in mesh.regions} >= {"pmi:A", "pmi:B"}
        assert _pmi(mesh) == _pmi(_read_py("plate_pmi.step"))
    else:
        with pytest.raises(NotImplementedError, match="OpenCASCADE"):
            step.read(HERE / "plate_pmi.step", geometry="brep")
        assert _volume(mio.read(HERE / "plate_pmi.step")) == PLATE


@needs_core
def test_the_cli_takes_the_geometry(tmp_path):
    from meshioplusplus._cli import main

    out = tmp_path / "plate.vtu"
    source = str(HERE / "plate_pmi.step")
    main(["convert", "--cad-geometry", "tessellated", source, str(out)])
    assert _volume(mio.read(out)) == PLATE


def test_a_run_of_comments_is_skipped_without_backtracking():
    # took exponential time while a comment could match past its own "*/"
    bad = "/*" + "*//*" * 40
    assert _part21._TOKEN.match(bad) is None
    assert _part21._TOKEN.match("/* a ** b */ /**/ #7")["ref"] == "7"
