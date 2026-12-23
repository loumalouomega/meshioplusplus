"""diagnose: each repair fixture's report, the gate, both command lines and the
pipeline step. ``tests/cpp/test_diagnose.cpp`` tests the core directly."""

import json
import os
import pathlib
import subprocess

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli import main as cli_main

from . import repair_meshes as rm

pytest.importorskip("meshioplusplus._core")

SURFACE = "num_points num_edges num_cells num_components euler_characteristic".split()

#: fixture: (verdict, points, edges, cells, components, Euler, the defects)
EXPECTED = {
    "t01": ("clean", 8, 18, 12, 1, 2, {}),
    "t02": (
        "repairable",
        36,
        36,
        12,
        12,
        12,
        {
            "num_duplicate_points": 28,
            "num_boundary_edges": 36,
            "num_boundary_loops": 12,
        },
    ),
    "t04": (
        "repairable",
        8,
        17,
        10,
        1,
        1,
        {"num_boundary_edges": 4, "num_boundary_loops": 1},
    ),
    "t06": ("repairable", 8, 18, 12, 1, 2, {"num_inconsistent_edges": 3}),
    "t07": ("repairable", 8, 18, 12, 1, 2, {"num_inside_out_components": 1}),
    "t09": ("repairable", 15, 36, 24, 2, 3, {"num_non_manifold_vertices": 1}),
    "t10a": (
        "repairable",
        5,
        7,
        3,
        3,
        1,
        {
            "num_non_manifold_edges": 1,
            "num_non_manifold_vertices": 2,
            "num_boundary_edges": 6,
            "num_boundary_loops": 3,
        },
    ),
    "t10b": (
        "repairable",
        6,
        11,
        8,
        2,
        3,
        {"num_non_manifold_edges": 1, "num_non_manifold_vertices": 2},
    ),
    "t14": ("clean", 288, 864, 576, 1, 0, {}),
    "t15": (
        "repairable",
        25,
        56,
        32,
        1,
        1,
        {"num_boundary_edges": 16, "num_boundary_loops": 1},
    ),
}

#: The counts that are no defect of a surface.
NOT_DEFECTS = {
    "num_points",
    "num_edges",
    "num_cells",
    "num_components",
}


@pytest.mark.parametrize("name", EXPECTED)
def test_surface_counts(name):
    verdict, *shape, defects = EXPECTED[name]
    report = mio.diagnose(rm.ALL[name]())
    surface = report["surface"]
    assert report["verdict"] == verdict
    assert report["volume"] is None
    assert [surface[key] for key in SURFACE] == shape
    found = {
        key: value
        for key, value in surface.items()
        if key.startswith("num_") and key not in NOT_DEFECTS and value
    }
    assert found == defects


def test_report_layout():
    report = mio.diagnose(rm.mixed())
    assert list(report) == [
        "surface",
        "volume",
        "quality",
        "verdict",
        "examples",
        "skipped",
        "warnings",
    ]
    assert report["verdict"] == "clean"
    assert report["surface"]["is_watertight"] is True
    assert report["surface"]["genus"] == 0
    assert report["surface"]["signed_volume"] == pytest.approx(1.0, abs=1e-15)
    assert report["volume"]["num_cells"] == 12
    assert report["volume"]["num_inverted_cells"] == {"tetra": 0}
    assert report["volume"]["min_scaled_jacobian"]["tetra"] > 0
    assert report["quality"]["num_cells"] == 28


def test_quality_section_is_compute_quality():
    mesh = rm.mixed()
    expected = mio.compute_quality(mesh)
    got = mio.diagnose(mesh)["quality"]
    assert got["num_cells"] == expected["num_cells"]
    assert got["num_inverted"] == expected["num_inverted"]
    assert set(got["metrics"]) == set(expected["metrics"])
    for name, metric in got["metrics"].items():
        for key in ("min", "max", "mean"):
            value = expected["metrics"][name][key]
            if np.isnan(value):  # no cell has the metric
                assert metric[key] is None
            else:
                assert metric[key] == pytest.approx(value)
    assert mio.diagnose(mesh, quality=False)["quality"] is None


def test_tolerance_absolute_or_relative():
    def duplicates(**kwargs):
        report = mio.diagnose(rm.jittered_soup(), check_intersections=False, **kwargs)
        return report["surface"]["num_duplicate_points"]

    assert duplicates() == 28
    assert duplicates(tolerance=1e-12) == 0
    assert duplicates(tolerance=1e-9, relative=False) == 28
    # The same verdict as the operation that welds.
    _, cleaned = mio.clean(rm.jittered_soup(), weld=True, atol=1e-9, return_report=True)
    assert cleaned["points_welded"] == 28


def test_nesting_decides_which_way_is_out():
    wrong = mio.diagnose(rm.nested_spheres())
    assert wrong["surface"]["num_inside_out_components"] == 1
    assert wrong["verdict"] == "repairable"
    assert mio.diagnose(rm.nested_spheres(cavity_inward=True))["verdict"] == "clean"


def test_intersections_t_junctions_needles_and_caps():
    crossing = mio.diagnose(rm.overlapping_cubes())
    pairs = crossing["surface"]["num_self_intersecting_pairs"]
    _, found = mio.find_intersections(rm.overlapping_cubes(), return_report=True)
    assert pairs == found["num_pairs"] > 0
    assert crossing["examples"]["self_intersecting_pairs"] == found["pairs"].tolist()
    assert crossing["verdict"] == "repairable"
    skipped = mio.diagnose(rm.overlapping_cubes(), check_intersections=False)
    assert skipped["surface"]["num_self_intersecting_pairs"] is None
    assert [entry["what"] for entry in skipped["skipped"]] == ["self_intersections"]

    junction = mio.diagnose(rm.t_junction())
    assert junction["surface"]["num_t_junctions"] == 1
    assert junction["examples"]["t_junctions"] == [3]

    slivers = mio.diagnose(rm.needle_and_cap())
    assert slivers["examples"]["needles"] == [4]
    assert slivers["examples"]["caps"] == [0]
    assert slivers["verdict"] == "repairable"  # for its open border alone


@pytest.mark.parametrize("cell_type", rm.SOLID_TYPES)
def test_mirrored_solids(cell_type):
    assert mio.diagnose(rm.solid(cell_type, mirrored=False))["verdict"] == "clean"
    report = mio.diagnose(rm.solid(cell_type))
    assert report["surface"] is None
    assert report["volume"]["num_inverted_cells"] == {cell_type: 1}
    assert report["volume"]["num_tangled_cells"] == 0
    assert report["volume"]["min_scaled_jacobian"][cell_type] < 0
    assert report["verdict"] == "repairable"
    # What it calls repairable is: turning the cell mends it.
    assert mio.diagnose(mio.flip_normals(rm.solid(cell_type)))["verdict"] == "clean"


def test_tangled_cell_is_not_mendable():
    report = mio.diagnose(rm.tangled_hexahedron())
    assert report["volume"]["num_tangled_cells"] == 1
    assert report["verdict"] == "defective"


@pytest.mark.parametrize("name", ["t02", "t04", "t06", "t07", "t09"])
def test_repairable_meshes_repair_to_clean(name):
    mended = mio.repair(rm.ALL[name](), weld_tolerance=1e-9)
    assert mio.diagnose(mended)["verdict"] == "clean"


@pytest.mark.parametrize("name", rm.ALL)
def test_the_mesh_is_left_alone(name):
    mesh, twin = rm.ALL[name](), rm.ALL[name]()
    mio.diagnose(mesh)
    assert mesh.points.tobytes() == twin.points.tobytes()
    for block, same in zip(mesh.cells, twin.cells):
        assert block.type == same.type
        assert np.array_equal(block.data, same.data)


def test_max_listed_caps_lists_not_counts():
    report = mio.diagnose(rm.cube_soup(), max_listed=2)
    assert report["surface"]["num_boundary_edges"] == 36
    assert report["examples"]["boundary_edges"] == [[0, 1], [0, 2]]
    assert report["surface"]["component_sizes"] == [1, 1]


def test_polygons_and_polyhedra():
    faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6]]
    mesh = mio.Mesh(rm.CUBE_POINTS, [("polygon", np.array(faces + [[3, 0, 4, 7]]))])
    report = mio.diagnose(mesh)
    assert report["surface"]["num_edges"] == 12
    assert report["surface"]["is_watertight"] is True


@pytest.mark.parametrize(
    "kwargs",
    [
        {"tolerance": -1.0},
        {"tolerance": float("nan")},
        {"needle_ratio": 2.0},
        {"cap_angle": 10.0},
        {"max_listed": -1},
    ],
)
def test_rejects_bad_options(kwargs):
    with pytest.raises(ValueError, match="diagnose"):
        mio.diagnose(rm.cube(), **kwargs)


def test_rejects_unusable_meshes():
    bad = rm.CUBE_TRIANGLES.copy()
    bad[0, 0] = 99
    with pytest.raises(ValueError):
        mio.diagnose(rm.triangles(rm.CUBE_POINTS, bad))
    points = rm.CUBE_POINTS.copy()
    points[0, 0] = np.inf
    with pytest.raises(ValueError):
        mio.diagnose(rm.triangles(points, rm.CUBE_TRIANGLES))


# --------------------------------------------------------------------------- #
# the command lines                                                            #
# --------------------------------------------------------------------------- #


def _native():
    """The newest native CLI in the tree (or ``MESHIOPLUSPLUS_NATIVE_CLI``)."""
    given = os.environ.get("MESHIOPLUSPLUS_NATIVE_CLI")
    if given:
        return given
    build = pathlib.Path(__file__).resolve().parents[2] / "build"
    found = [p for p in build.glob("*/meshioplusplus") if os.access(p, os.X_OK)]
    found = [p for p in found if p.is_file()]
    return str(max(found, key=os.path.getmtime)) if found else None


@pytest.fixture
def files(tmp_path):
    out = {}
    for name in ("t01", "t04", "t12", "t13", "t18"):
        out[name] = str(tmp_path / f"{name}.vtu")
        mio.write(out[name], rm.ALL[name]())
    out["stl"] = str(tmp_path / "t04.stl")
    mio.write(out["stl"], rm.open_box())
    out["missing"] = str(tmp_path / "missing.vtu")
    return out


CASES = [
    (["t01"], 0),
    (["t18"], 0),
    (["t04"], 1),
    (["stl", "--max-listed", "3"], 1),
    (["t13", "--no-quality"], 1),
    (["t13", "--no-intersections"], 0),
    (["t04", "--fail-on", "num_non_manifold_edges"], 0),
    (["t04", "--fail-on", "num_caps, num_boundary_loops"], 1),
    (["t12", "--fail-on", "num_needles"], 1),
    (["t12", "--fail-on", "num_needles", "--needle-ratio", "0"], 0),
    (["t12", "--fail-on", "num_caps", "--cap-angle", "180"], 0),
    (["t01", "--tolerance", "2", "--absolute"], 1),
    (["t01", "--tolerance", "-1"], 2),
    (["t01", "--fail-on", "num_nothing"], 2),
    (["t13", "--no-intersections", "--fail-on", "num_self_intersecting_pairs"], 2),
    (["missing"], 2),
]


@pytest.mark.parametrize("args, status", CASES, ids=[" ".join(c[0]) for c in CASES])
def test_command_lines_agree(files, capsys, args, status):
    argv = ["diagnose", files[args[0]], *args[1:]]
    outputs = []
    for extra in ([], ["--json"]):
        assert cli_main(argv + extra) == status
        outputs.append(capsys.readouterr().out)
    if status != 2:
        assert outputs[0].split("\n")[0] == json.loads(outputs[1])["verdict"]
    native = _native()
    if native is None:
        pytest.skip("no native CLI in the tree")
    for extra, expected in zip(([], ["--json"]), outputs):
        run = subprocess.run([native, *argv, *extra], capture_output=True, text=True)
        assert run.returncode == status, run.stderr
        assert run.stdout == expected


# --------------------------------------------------------------------------- #
# the pipeline step                                                            #
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("engine", ["python", "core"])
def test_pipeline_step_gates_and_reports(tmp_path, engine):
    from meshioplusplus import _core

    source = str(tmp_path / "in.vtu")
    # Uncompressed: a core without zlib cannot read what the Python writer deflates.
    mio.write(source, rm.open_box(), compression=None)

    def run(**step):
        document = {
            "Version": 1,
            "Input": {"Path": source},
            "Operations": [dict(step, Op="Diagnose")],
            "Output": {"Path": str(tmp_path / "out.vtu")},
        }
        if engine == "core":
            return _core.run_pipeline_json(json.dumps(document))["steps"][0]
        return mio.run_pipeline(document)["steps"][0]

    if engine == "core" and not hasattr(_core, "run_pipeline_json"):
        pytest.skip("a core without the JSON pipeline")
    with pytest.raises(RuntimeError, match="Diagnose failed\nrepairable"):
        run()
    with pytest.raises(RuntimeError, match="num_boundary_edges: 4"):
        run(FailOn=["num_boundary_edges"])
    step = run(FailOn=["num_non_manifold_edges", "num_self_intersecting_pairs"])
    assert (step["Verdict"], step["NumFailed"]) == (1.0, 0.0)
    step = run(Require=False)
    assert (step["Verdict"], step["NumFailed"]) == (1.0, 1.0)
    with pytest.raises(ValueError, match="num_nothing"):
        run(FailOn=["num_nothing"])
    out = mio.read(tmp_path / "out.vtu")
    assert np.array_equal(out.cells[0].data, rm.open_box().cells[0].data)
