"""The settings.json pipeline: the pure-Python runner (`run_pipeline`), its
parity with the C++ engine (`_core.run_pipeline_file`), the transcribed op/key
vocabulary table, both CLI verbs' flags, and the strict schema errors.
"""

import copy
import json
import pathlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus._pipeline import _EXCLUDED_OPS, _OP_TABLE
from meshioplusplus._regions import Region

from . import helpers


@pytest.fixture
def settings_env(tmp_path):
    """A tet mesh with a point_data field on disk, plus in/out paths."""
    mesh = copy.deepcopy(helpers.tet_mesh)
    mesh.point_data["temperature"] = np.linspace(0.0, 1.0, len(mesh.points))
    in_path = tmp_path / "in.vtu"
    # Uncompressed: the Python VTU shim's own default is "zlib", which its
    # pure-Python fallback can always honour (the stdlib zlib module is
    # unconditional) even when the C++ core is built without it -- so a
    # zlib-less build's C++ pipeline engine could not read this fixture back.
    # These tests are about pipeline operations, not codec support.
    meshioplusplus.write(str(in_path), mesh, compression=None)
    return {
        "in": str(in_path),
        "out": str(tmp_path / "out.vtu"),
        "tmp": tmp_path,
    }


def make_settings(env, operations):
    return {
        "Version": 1,
        "Input": {"Path": env["in"]},
        "Operations": operations,
        "Output": {"Path": env["out"]},
    }


# --------------------------------------------------------------------------- #
# The vocabulary table is a transcription -- pin it against the C++ owner.    #
# --------------------------------------------------------------------------- #
def test_op_table_matches_core():
    if not hasattr(_core, "pipeline_op_table"):
        pytest.skip("_core predates the pipeline")
    core_table = _core.pipeline_op_table()
    assert {k: list(v) for k, v in _OP_TABLE.items()} == core_table


def test_excluded_ops_error_by_name():
    for op, message in _EXCLUDED_OPS.items():
        with pytest.raises(ValueError, match="CLI verb"):
            meshioplusplus.run_pipeline(
                {
                    "Input": {"Path": "a"},
                    "Output": {"Path": "b"},
                    "Operations": [{"Op": op}],
                }
            )
        assert "CLI verb" in message


# --------------------------------------------------------------------------- #
# The runner itself                                                           #
# --------------------------------------------------------------------------- #
def test_run_pipeline_chains_and_reports(settings_env):
    report = meshioplusplus.run_pipeline(
        make_settings(
            settings_env,
            [
                {"Op": "Transform", "RotateAxis": [0, 0, 1], "RotateDegrees": 45},
                {"Op": "Gradient", "Array": "temperature"},
                {"Op": "Quality"},
                {"Op": "Clean"},
            ],
        )
    )
    assert [s["op"] for s in report["steps"]] == [
        "Transform",
        "Gradient",
        "Quality",
        "Clean",
    ]
    assert report["steps"][3]["PointsWelded"] == 0
    out = meshioplusplus.read(settings_env["out"])
    assert "temperature:gradient" in out.cell_data
    assert "quality:scaled_jacobian" in out.cell_data


def test_interface_operations_in_single_mesh_pipeline(tmp_path):
    mesh = meshioplusplus.Mesh(
        np.array(
            [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]],
            dtype=float,
        ),
        [
            (
                "tetra",
                np.array([[0, 1, 2, 3], [0, 2, 1, 4]], dtype=np.int64),
            )
        ],
        regions=[
            Region("upper", "cell", [0], dim=3),
            Region("lower", "cell", [1], dim=3),
            Region("cut", "side", [[0, 3]]),
        ],
    )
    input_path = tmp_path / "parts.vtu"
    meshioplusplus.write(input_path, mesh, compression=None)

    cases = [
        ({"Op": "RegionAdjacency", "Regions": ["upper", "lower"]}, "NumFacets", 1),
        (
            {"Op": "FindInterface", "RegionA": "upper", "RegionB": "lower"},
            "NumPairs",
            1,
        ),
        (
            {"Op": "SplitInterface", "Region": "cut", "AddCohesive": True},
            "NumCohesiveCells",
            1,
        ),
    ]
    for index, (operation, count_name, expected) in enumerate(cases):
        settings = {
            "Version": 1,
            "Input": {"Path": str(input_path)},
            "Operations": [operation],
            "Output": {"Path": str(tmp_path / f"out_{index}.vtu")},
        }
        report = meshioplusplus.run_pipeline(settings)
        assert report["steps"][0][count_name] == expected
        if hasattr(_core, "run_pipeline_json"):
            settings["Output"]["Path"] = str(tmp_path / f"out_cpp_{index}.vtu")
            cpp_report = _core.run_pipeline_json(json.dumps(settings))
            assert cpp_report["steps"][0][count_name] == expected
            py_mesh = meshioplusplus.read(str(tmp_path / f"out_{index}.vtu"))
            cpp_mesh = meshioplusplus.read(settings["Output"]["Path"])
            assert meshioplusplus.meshes_equal(py_mesh, cpp_mesh)


def test_refine_record_hierarchy_step(settings_env):
    """RecordHierarchy round-trips through a pipeline document -- both the
    pure-Python runner and (when available) the C++ engine, since the op is
    dispatched generically off the same _OP_TABLE/pipeline_op_table pair
    test_op_table_matches_core pins."""
    settings = make_settings(settings_env, [{"Op": "Refine", "RecordHierarchy": True}])
    meshioplusplus.run_pipeline(settings)
    out = meshioplusplus.read(settings_env["out"])
    assert "refine:cell_id" in out.cell_data
    assert "refine:parent_id" in out.cell_data
    assert "refine:entity" in out.point_data  # the multigrid-stencil fix

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert "refine:cell_id" in out_cpp.cell_data
        assert "refine:parent_id" in out_cpp.cell_data


def test_subdivide_pipeline_step(settings_env):
    """Subdivide dispatches generically off the same _OP_TABLE/
    pipeline_op_table pair test_op_table_matches_core pins. Since subdivide
    has no numpy fallback, both the Python runner and the C++ engine call the
    same underlying `_core.subdivide` -- so, unlike EstimateError, the two
    engines' output is bit-for-bit comparable, not merely within tolerance."""
    settings = make_settings(
        settings_env, [{"Op": "Subdivide", "RecordParentIds": True}]
    )
    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "Subdivide"
    out = meshioplusplus.read(settings_env["out"])
    # helpers.tet_mesh has two tetra cells, 4 faces each -> 8 children.
    assert len(out.cells[0].data) == 8
    assert "subdivide:parent_cell" in out.cell_data

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)


def test_tessellate_pipeline_step(settings_env):
    """Tessellate dispatches off the same _OP_TABLE/pipeline_op_table pair;
    elevating the tet fixture first gives it curved cells to subdivide. Both
    engines run the core's tessellate, so their meshes and reports agree."""
    settings = make_settings(
        settings_env,
        [
            {"Op": "ConvertCells", "Mode": "elevate"},
            {"Op": "Tessellate", "Levels": 1, "RecordStencil": True},
        ],
    )
    report = meshioplusplus.run_pipeline(settings)
    step = report["steps"][1]
    assert step["op"] == "Tessellate"
    # helpers.tet_mesh's two tetra10 cells -> 8 tetra children each
    assert step["NumCurvedSourceCells"] == 2
    assert step["NumPassThroughSourceCells"] == 0
    assert step["NumCells"] == 16
    assert step["NumFacetsWithBadCount"] == 0
    out = meshioplusplus.read(settings_env["out"])
    assert step["NumPoints"] == len(out.points)
    assert [b.type for b in out.cells] == ["tetra"]
    assert "tessellate:stencil" in out.point_data
    assert "temperature" in out.point_data

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)
        assert cpp_report["steps"] == report["steps"]

    bad = make_settings(settings_env, [{"Op": "Tessellate", "Levels": -1}])
    with pytest.raises(Exception, match="levels must be >= 0"):
        meshioplusplus.run_pipeline(bad)
    if hasattr(_core, "run_pipeline_json"):
        with pytest.raises(Exception, match="levels must be >= 0"):
            _core.run_pipeline_json(json.dumps(bad))


def test_agglomerate_pipeline_step(settings_env):
    """Agglomerate dispatches generically off the same _OP_TABLE/
    pipeline_op_table pair, and like Subdivide has no numpy fallback, so both
    engines call the same underlying `_core.agglomerate`."""
    settings = make_settings(
        settings_env, [{"Op": "Agglomerate", "TargetGroupSize": 2}]
    )
    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "Agglomerate"
    out = meshioplusplus.read(settings_env["out"])
    # helpers.tet_mesh has two face-adjacent tetra cells -> one merged cell.
    assert len(out.cells[0].data) == 1

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)


def test_tet_to_poly_and_poly_to_tet_pipeline_steps(settings_env):
    """TetToPoly and PolyToTet dispatch off the same _OP_TABLE/
    pipeline_op_table pair and, like Agglomerate, have no numpy fallback, so
    both engines call the same `_core.tet_to_poly`/`_core.poly_to_tet`."""
    settings = make_settings(
        settings_env,
        [{"Op": "TetToPoly", "RecordVertexIds": True}, {"Op": "PolyToTet"}],
    )
    report = meshioplusplus.run_pipeline(settings)
    assert [s["op"] for s in report["steps"]] == ["TetToPoly", "PolyToTet"]
    assert report["steps"][0]["NumSplitVertices"] == 0
    assert report["steps"][1]["NumExactTets"] == 0
    out = meshioplusplus.read(settings_env["out"])
    # helpers.tet_mesh's five vertices give five dual cells, each fanned back.
    assert report["steps"][1]["NumFannedCells"] == 5
    assert out.cells[0].type == "tetra"

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)


def test_decimate_volume_pipeline_step(settings_env):
    """DecimateVolume dispatches generically off the same _OP_TABLE/
    pipeline_op_table pair, and like Subdivide/Agglomerate has no numpy
    fallback, so both engines call the same underlying
    `_core.decimate_volume`."""
    settings = make_settings(
        settings_env,
        [{"Op": "DecimateVolume", "TargetCells": 1, "PreserveFeatures": False}],
    )
    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "DecimateVolume"
    out = meshioplusplus.read(settings_env["out"])
    # helpers.tet_mesh has two face-adjacent tetra cells -> collapses to one.
    assert len(out.cells[0].data) <= 1

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)


def test_optimize_volume_pipeline_step(settings_env):
    """OptimizeVolume dispatches generically off the same _OP_TABLE/
    pipeline_op_table pair and, like Subdivide/Agglomerate/DecimateVolume, has
    no numpy fallback, so both engines call the same underlying
    `_core.optimize_volume` and must produce byte-identical output."""
    settings = make_settings(
        settings_env, [{"Op": "OptimizeVolume", "MaxIterations": 3}]
    )
    report = meshioplusplus.run_pipeline(settings)
    step = report["steps"][0]
    assert step["op"] == "OptimizeVolume"
    for k in ("NumFlips", "NumTets", "MinQualityBefore", "MinQualityAfter"):
        assert k in step
    out = meshioplusplus.read(settings_env["out"])

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        _core.run_pipeline_json(json.dumps(settings))
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)


def test_estimate_error_pipeline_step(settings_env):
    """EstimateError dispatches generically off the same _OP_TABLE/
    pipeline_op_table pair test_op_table_matches_core pins. Unlike
    test_refine_record_hierarchy_step this does NOT assert cross-engine
    equality of the produced arrays -- estimate_error's own
    test_cpp_matches_python (test_error.py) already established that the two
    engines only agree to within a numeric tolerance (the same,
    already-accepted precedent data_average's own measure weighting has), not
    bit-for-bit, so this only checks that both engines run and attach the
    right arrays."""
    settings = make_settings(
        settings_env,
        [
            {
                "Op": "EstimateError",
                "Array": "temperature",
                "Marking": "absolute",
                "MarkingValue": 1e-9,
            }
        ],
    )
    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "EstimateError"
    assert "GlobalError" in report["steps"][0]
    out = meshioplusplus.read(settings_env["out"])
    assert "error:zz" in out.cell_data
    assert "error:marked" in out.cell_data

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        assert cpp_report["steps"][0]["op"] == "EstimateError"
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert "error:zz" in out_cpp.cell_data
        assert "error:marked" in out_cpp.cell_data


def test_error_size_pipeline_step(settings_env):
    """ErrorSize (roadmap 6.10.2) after EstimateError: the indicator becomes a
    per-point size array in both engines, which agree to rounding (the
    indicator itself only agrees to a tolerance, see
    test_estimate_error_pipeline_step)."""
    settings = make_settings(
        settings_env,
        [
            {"Op": "EstimateError", "Array": "temperature"},
            {"Op": "ErrorSize", "TargetError": 1e-3, "MinSize": 0.05, "Output": "h"},
        ],
    )
    report = meshioplusplus.run_pipeline(settings)
    step = report["steps"][1]
    assert step["op"] == "ErrorSize"
    for key in ("NumCells", "NumSkipped", "NumClamped", "MinSize", "MaxSize"):
        assert key in step
    out = meshioplusplus.read(settings_env["out"])
    assert "h" in out.point_data
    finite = np.isfinite(out.point_data["h"])
    assert np.all(out.point_data["h"][finite] >= 0.05)

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        cpp_step = cpp_report["steps"][1]
        assert cpp_step["op"] == "ErrorSize"
        assert cpp_step["NumCells"] == step["NumCells"]
        assert cpp_step["MinSize"] == pytest.approx(step["MinSize"], rel=1e-6)
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        np.testing.assert_allclose(
            out_cpp.point_data["h"], out.point_data["h"], rtol=1e-6, equal_nan=True
        )

    # A missing TargetError is refused by name.
    bad = make_settings(settings_env, [{"Op": "ErrorSize"}])
    with pytest.raises(ValueError, match="target_error"):
        meshioplusplus.run_pipeline(bad)


def test_hessian_pipeline_step(settings_env):
    """Hessian dispatches generically off the same _OP_TABLE/
    pipeline_op_table pair test_op_table_matches_core pins. Unlike
    EstimateError, its Python fallback (`_hessian_py`) composes the public
    `gradient()` function directly -- which itself prefers `_core.gradient`
    when available -- so with `_core` installed both pipeline engines
    literally call the same underlying gradient() twice, and the two
    engines' output is bit-for-bit comparable, not merely within
    tolerance (test_hessian.py::test_cpp_matches_python established this)."""
    settings = make_settings(settings_env, [{"Op": "Hessian", "Array": "temperature"}])
    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "Hessian"
    assert "NumSkipped" in report["steps"][0]
    out = meshioplusplus.read(settings_env["out"])
    assert "temperature:hessian" in out.cell_data

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(settings_env["tmp"] / "out_cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        assert cpp_report["steps"][0]["op"] == "Hessian"
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(out, out_cpp)


def test_remesh_pipeline_step(tmp_path):
    """Remesh is the one step whose output has no correspondence to the
    input (new points, new connectivity), unlike every other step
    _OP_TABLE/pipeline_op_table dispatch. It needs its own surface fixture
    since settings_env's tet mesh is out of remesh's scope."""
    octa = meshioplusplus.Mesh(
        np.array(
            [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]],
            dtype=float,
        ),
        [
            (
                "triangle",
                np.array(
                    [
                        [0, 2, 4],
                        [2, 1, 4],
                        [1, 3, 4],
                        [3, 0, 4],
                        [2, 0, 5],
                        [1, 2, 5],
                        [3, 1, 5],
                        [0, 3, 5],
                    ],
                    dtype=np.int64,
                ),
            )
        ],
    )
    in_path = tmp_path / "octa.vtu"
    # Uncompressed for the same reason settings_env is: a zlib-less C++ build
    # cannot read back what the Python shim's zlib-default fallback wrote.
    meshioplusplus.write(str(in_path), octa, compression=None)
    out_path = tmp_path / "out.vtu"
    settings = {
        "Version": 1,
        "Input": {"Path": str(in_path)},
        "Operations": [{"Op": "Remesh", "NumClusters": 30, "Metric": "quadric"}],
        "Output": {"Path": str(out_path)},
    }

    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "Remesh"
    assert report["steps"][0]["NumClusters"] == 30
    out = meshioplusplus.read(str(out_path))
    assert out.points.shape[0] == 30

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(tmp_path / "out_cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        assert cpp_report["steps"][0]["op"] == "Remesh"
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert out_cpp.points.shape[0] == 30

    # MaxAnisotropy joins Gradation/PreserveBoundary in the same step key
    # list -- reachable through the identical dispatch, no new pipeline code.
    aniso_out_path = tmp_path / "out_aniso.vtu"
    aniso_settings = {
        "Version": 1,
        "Input": {"Path": str(in_path)},
        "Operations": [
            {
                "Op": "Remesh",
                "NumClusters": 30,
                "Metric": "anisotropic",
                "MaxAnisotropy": 3.0,
            }
        ],
        "Output": {"Path": str(aniso_out_path)},
    }
    aniso_report = meshioplusplus.run_pipeline(aniso_settings)
    assert aniso_report["steps"][0]["op"] == "Remesh"
    assert aniso_report["steps"][0]["NumClusters"] == 30
    aniso_out = meshioplusplus.read(str(aniso_out_path))
    assert aniso_out.points.shape[0] == 30

    if hasattr(_core, "run_pipeline_json"):
        aniso_settings["Output"]["Path"] = str(tmp_path / "out_aniso_cpp.vtu")
        aniso_cpp_report = _core.run_pipeline_json(json.dumps(aniso_settings))
        assert aniso_cpp_report["steps"][0]["op"] == "Remesh"
        aniso_out_cpp = meshioplusplus.read(aniso_settings["Output"]["Path"])
        np.testing.assert_array_equal(aniso_out.points, aniso_out_cpp.points)


@pytest.mark.skipif(_core is None, reason="remesh_volume has no pure-Python fallback")
def test_remesh_volume_pipeline_step(tmp_path):
    """RemeshVolume is Remesh's volumetric sibling and shares its
    no-correspondence-with-the-input output contract; same surface fixture
    as test_remesh_pipeline_step, since it accepts either a volume or a
    closed surface."""
    octa = meshioplusplus.Mesh(
        np.array(
            [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]],
            dtype=float,
        ),
        [
            (
                "triangle",
                np.array(
                    [
                        [0, 2, 4],
                        [2, 1, 4],
                        [1, 3, 4],
                        [3, 0, 4],
                        [2, 0, 5],
                        [1, 2, 5],
                        [3, 1, 5],
                        [0, 3, 5],
                    ],
                    dtype=np.int64,
                ),
            )
        ],
    )
    in_path = tmp_path / "octa.vtu"
    # Uncompressed for the same reason settings_env is: a zlib-less C++ build
    # cannot read back what the Python shim's zlib-default fallback wrote.
    meshioplusplus.write(str(in_path), octa, compression=None)
    out_path = tmp_path / "out.vtu"
    settings = {
        "Version": 1,
        "Input": {"Path": str(in_path)},
        "Operations": [
            {"Op": "RemeshVolume", "CellSize": 0.4, "WatertightCheck": "off"}
        ],
        "Output": {"Path": str(out_path)},
    }

    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["op"] == "RemeshVolume"
    assert report["steps"][0]["NumTets"] > 0
    out = meshioplusplus.read(str(out_path))
    assert out.points.shape[0] > 0
    assert out.cells[0].type == "tetra"

    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(tmp_path / "out_cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        assert cpp_report["steps"][0]["op"] == "RemeshVolume"
        out_cpp = meshioplusplus.read(settings["Output"]["Path"])
        assert out_cpp.cells[0].type == "tetra"


def test_run_pipeline_accepts_path_text_and_dict(settings_env, tmp_path):
    settings = make_settings(settings_env, [{"Op": "Quality"}])
    # dict
    meshioplusplus.run_pipeline(settings)
    # JSON text
    meshioplusplus.run_pipeline(json.dumps(settings))
    # file path (str and PathLike)
    path = tmp_path / "settings.json"
    path.write_text(json.dumps(settings))
    meshioplusplus.run_pipeline(str(path))
    meshioplusplus.run_pipeline(path)


def test_path_overrides(settings_env, tmp_path):
    settings = make_settings(settings_env, [])
    other_out = tmp_path / "other.vtu"
    meshioplusplus.run_pipeline(settings, output_path=str(other_out))
    assert other_out.exists()
    # The override wins over a bogus path in the document too.
    settings["Input"]["Path"] = "/no/such/input.vtu"
    meshioplusplus.run_pipeline(
        settings, input_path=settings_env["in"], output_path=str(other_out)
    )


def test_isosurface_and_slice_ops(settings_env):
    report = meshioplusplus.run_pipeline(
        make_settings(
            settings_env,
            [{"Op": "Isosurface", "Array": "temperature", "Isovalue": 0.5}],
        )
    )
    assert report["steps"][0]["ContourCells"] >= 1
    report = meshioplusplus.run_pipeline(
        make_settings(
            settings_env,
            [{"Op": "Slice", "Point": [0, 0, 100], "Normal": [0, 0, 1]}],
        )
    )
    assert report["steps"][0]["SectionFaces"] == 0
    assert any("section is empty" in w for w in report["warnings"])


def test_section_is_an_alias_of_slice(settings_env):
    report = meshioplusplus.run_pipeline(
        make_settings(
            settings_env,
            [{"Op": "Section", "Point": [0, 0, 0.25], "Normal": [0, 0, 1]}],
        )
    )
    assert report["steps"][0]["op"] == "Section"
    assert report["steps"][0]["SectionFaces"] > 0


def test_partition_attaches_labels(settings_env):
    meshioplusplus.run_pipeline(
        make_settings(settings_env, [{"Op": "Partition", "Nparts": 2}])
    )
    out = meshioplusplus.read(settings_env["out"])
    assert "partition:part" in out.cell_data


def test_data_ops(settings_env):
    meshioplusplus.run_pipeline(
        make_settings(
            settings_env,
            [
                {"Op": "DataCalc", "Expr": "t2 = temperature * 2"},
                {"Op": "DataRename", "Point": ["t2:doubled"]},
                {"Op": "DataCondition", "Mode": "normalize", "Names": ["doubled"]},
                {"Op": "ToCell", "Names": ["doubled"]},
            ],
        )
    )
    out = meshioplusplus.read(settings_env["out"])
    assert "doubled" in out.point_data
    assert "doubled" in out.cell_data


def test_tensor_invariants_pipeline_step(settings_env):
    mesh = meshioplusplus.read(settings_env["in"])
    n = len(mesh.points)
    mesh.point_data["stress"] = np.tile([1.0, 2.0, 3.0, 0.5, 0.6, 0.7], (n, 1))
    meshioplusplus.write(settings_env["in"], mesh, compression=None)
    meshioplusplus.run_pipeline(
        make_settings(
            settings_env,
            [
                {
                    "Op": "TensorInvariants",
                    "Names": ["stress"],
                    "Outputs": "mises,hydrostatic",
                }
            ],
        )
    )
    out = meshioplusplus.read(settings_env["out"])
    assert "stress_mises" in out.point_data
    assert "stress_hydrostatic" in out.point_data
    assert "stress_principal" not in out.point_data


def test_output_encoding_and_codec(settings_env):
    settings = make_settings(settings_env, [])
    settings["Output"]["Encoding"] = "binary"
    settings["Output"]["Codec"] = "zlib"
    meshioplusplus.run_pipeline(settings)
    assert pathlib.Path(settings_env["out"]).exists()
    # A codec on a format with no block codec is an error, never ignored.
    settings["Output"]["Path"] = str(settings_env["tmp"] / "out.msh")
    settings["Output"]["Codec"] = "zstd"
    with pytest.raises(ValueError):
        meshioplusplus.run_pipeline(settings)


def test_output_raw_appended_encoding(settings_env):
    settings = make_settings(settings_env, [])
    settings["Output"]["Encoding"] = "raw_appended"
    meshioplusplus.run_pipeline(settings)
    data = pathlib.Path(settings_env["out"]).read_bytes()
    assert b'<AppendedData encoding="raw">' in data
    assert len(meshioplusplus.read(settings_env["out"]).points) == len(
        helpers.tet_mesh.points
    )
    settings["Output"]["Path"] = str(settings_env["tmp"] / "out.vtk")
    with pytest.raises(ValueError):
        meshioplusplus.run_pipeline(settings)


def test_transform_requires_exactly_one_source(settings_env):
    with pytest.raises(ValueError, match="exactly one"):
        meshioplusplus.run_pipeline(
            make_settings(
                settings_env,
                [{"Op": "Transform", "Translate": [1, 0, 0], "Scale": 2}],
            )
        )
    with pytest.raises(ValueError, match="exactly one"):
        meshioplusplus.run_pipeline(make_settings(settings_env, [{"Op": "Transform"}]))


@pytest.mark.parametrize("scale", [2, 2.0, [2], [2, 2, 2]])
def test_transform_scale_takes_a_bare_number_or_an_array(settings_env, scale):
    # The C++ engine refused a bare number while the Python engine took it.
    meshioplusplus.run_pipeline(
        make_settings(settings_env, [{"Op": "Transform", "Scale": scale}])
    )
    out = meshioplusplus.read(settings_env["out"])
    np.testing.assert_allclose(out.points, 2.0 * helpers.tet_mesh.points)


# --------------------------------------------------------------------------- #
# Strict schema errors, always naming the offender                            #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "mutate, match",
    [
        (lambda s: s.update(Bogus=1), "unknown key 'Bogus'"),
        (lambda s: s.update(Version=99), "Version"),
        (lambda s: s.pop("Input"), "Input is required"),
        (lambda s: s["Output"].pop("Path"), "Output.Path is required"),
        (
            lambda s: s.update(Operations=[{"Op": "Nope"}]),
            "unknown operation 'Nope'",
        ),
        (
            lambda s: s.update(Operations=[{"Op": "Clean", "Foo": 1}]),
            "unknown parameter 'Foo'",
        ),
        (
            lambda s: s.update(Operations=[{"Op": "Clean", "Atol": "tight"}]),
            "'Atol' must be a number",
        ),
        (
            lambda s: s.update(Operations=[{"Op": "Clean", "Weld": 1}]),
            "'Weld' must be a boolean",
        ),
        (lambda s: s["Output"].update(Codec="brotli"), "Codec"),
        (lambda s: s["Input"].update(Options={"Mmap": "maybe"}), "Mmap"),
    ],
)
def test_schema_errors(settings_env, mutate, match):
    settings = make_settings(settings_env, [])
    mutate(settings)
    with pytest.raises(ValueError, match=match):
        meshioplusplus.run_pipeline(settings)


def test_lenient_is_a_named_warning_in_the_python_runner(settings_env):
    settings = make_settings(settings_env, [])
    settings["Input"]["Options"] = {"Lenient": True}
    report = meshioplusplus.run_pipeline(settings)
    assert any("Lenient" in w for w in report["warnings"])


# --------------------------------------------------------------------------- #
# C++ engine parity                                                           #
# --------------------------------------------------------------------------- #
needs_core_json = pytest.mark.skipif(
    not getattr(_core, "__has_json__", False),
    reason="_core built without MESHIOPLUSPLUS_WITH_JSON",
)
# The two tests below drive _core's own read/write, so the registry-default
# binary+zlib VTU writer must be compiled in too (Windows CI builds _core
# with native paths, including zlib, off) -- not just the JSON parser.
needs_core_json_and_zlib = pytest.mark.skipif(
    not (
        getattr(_core, "__has_json__", False) and getattr(_core, "__has_zlib__", False)
    ),
    reason="_core built without MESHIOPLUSPLUS_WITH_JSON or MESHIOPLUSPLUS_WITH_ZLIB",
)


@needs_core_json_and_zlib
def test_cpp_matches_python(settings_env, tmp_path):
    operations = [
        {"Op": "ConvertCells", "Mode": "simplexify"},
        {"Op": "Quality"},
        {"Op": "Gradient", "Array": "temperature"},
        {"Op": "Clean"},
    ]
    settings = make_settings(settings_env, operations)
    py_report = meshioplusplus.run_pipeline(settings)
    py_mesh = meshioplusplus.read(settings_env["out"])

    cpp_out = tmp_path / "cpp_out.vtu"
    settings["Output"]["Path"] = str(cpp_out)
    settings_path = tmp_path / "settings.json"
    settings_path.write_text(json.dumps(settings))
    cpp_report = _core.run_pipeline_file(str(settings_path))
    cpp_mesh = meshioplusplus.read(str(cpp_out))

    assert meshioplusplus.meshes_equal(py_mesh, cpp_mesh)
    assert py_report["steps"] == cpp_report["steps"]
    assert py_report["warnings"] == cpp_report["warnings"]


@needs_core_json_and_zlib
def test_core_run_pipeline_json(settings_env):
    settings = make_settings(settings_env, [{"Op": "Quality"}])
    report = _core.run_pipeline_json(json.dumps(settings))
    assert report["steps"] == [{"op": "Quality"}]
    assert (
        "quality:scaled_jacobian" in meshioplusplus.read(settings_env["out"]).cell_data
    )


def test_core_throws_by_name_when_compiled_out(settings_env):
    if getattr(_core, "__has_json__", True):
        pytest.skip("_core carries the JSON parser")
    with pytest.raises(Exception, match="MESHIOPLUSPLUS_WITH_JSON"):
        _core.run_pipeline_json("{}")


# --------------------------------------------------------------------------- #
# The CLI verb                                                                #
# --------------------------------------------------------------------------- #
def test_cli_pipeline_verb(settings_env, tmp_path, capsys):
    from meshioplusplus._cli import main

    settings_path = tmp_path / "settings.json"
    settings_path.write_text(
        json.dumps(make_settings(settings_env, [{"Op": "Quality"}]))
    )
    assert main(["pipeline", str(settings_path)]) == 0
    out = capsys.readouterr().out
    assert "step 1: Quality" in out

    other = tmp_path / "cli_out.vtu"
    assert main(["pipeline", str(settings_path), "--output", str(other), "--json"]) == 0
    assert other.exists()
    assert json.loads(capsys.readouterr().out)["steps"] == [{"op": "Quality"}]


def test_check_conformity_step_gates_and_reports(tmp_path):
    """``CheckConformity`` stops a non-conforming mesh, or reports and flags it."""
    pts = np.array(
        [[0, 0], [1, 0], [1, 1], [0, 1], [2, 0], [2, 0.5], [2, 1], [1, 0.5]],
        dtype=float,
    )
    quads = np.array([[0, 1, 2, 3], [1, 4, 5, 7], [7, 5, 6, 2]])
    src = tmp_path / "t.vtu"
    # Uncompressed for the same reason settings_env is: a zlib-less C++ build
    # cannot read back what the Python shim's zlib-default fallback wrote.
    meshioplusplus.write(
        src, meshioplusplus.Mesh(pts, [("quad", quads)]), compression=None
    )

    def settings(step, out):
        return {
            "Version": 1,
            "Input": {"Path": str(src)},
            "Operations": [dict(step, Op="CheckConformity")],
            "Output": {"Path": str(tmp_path / out)},
        }

    with pytest.raises(RuntimeError, match="1 T-junction"):
        meshioplusplus.run_pipeline(settings({}, "gate.vtu"))
    doc = settings({"Require": False, "AttachFlags": True}, "py.vtu")
    report = meshioplusplus.run_pipeline(doc)
    assert report["steps"][0]["NumTJunctions"] == 1.0
    assert report["steps"][0]["NumPartialOverlaps"] == 2.0
    py_mesh = meshioplusplus.read(tmp_path / "py.vtu")
    assert "conformity:hanging" in py_mesh.point_data
    if hasattr(_core, "run_pipeline_json"):
        with pytest.raises(RuntimeError, match="1 T-junction"):
            _core.run_pipeline_json(json.dumps(settings({}, "gate_cpp.vtu")))
        doc["Output"]["Path"] = str(tmp_path / "cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(doc))
        assert cpp_report["steps"][0]["NumTJunctions"] == 1.0
        cpp_mesh = meshioplusplus.read(doc["Output"]["Path"])
        assert meshioplusplus.meshes_equal(py_mesh, cpp_mesh)


def test_check_tetrahedra_step_gates_and_reports(tmp_path):
    """``CheckTetrahedra`` stops an invalid mesh, or reports, in both engines."""
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.2, 0.2, 0.5]], dtype=float
    )
    tets = np.array([[0, 1, 2, 3], [0, 1, 2, 4]])  # the apexes share a side: overlap
    src = tmp_path / "t.vtu"
    meshioplusplus.write(
        src, meshioplusplus.Mesh(pts, [("tetra", tets)]), compression=None
    )

    def settings(step, out):
        return {
            "Version": 1,
            "Input": {"Path": str(src)},
            "Operations": [dict(step, Op="CheckTetrahedra")],
            "Output": {"Path": str(tmp_path / out)},
        }

    with pytest.raises(RuntimeError, match="1 overlapping"):
        meshioplusplus.run_pipeline(settings({}, "gate.vtu"))
    report = meshioplusplus.run_pipeline(settings({"Require": False}, "py.vtu"))
    step = report["steps"][0]
    assert step["NumTetrahedra"] == 2.0 and step["NumOverlaps"] == 1.0
    assert step["NumInverted"] == 0.0 and step["NumDegenerate"] == 0.0
    if hasattr(_core, "run_pipeline_json"):
        with pytest.raises(RuntimeError, match="1 overlapping"):
            _core.run_pipeline_json(json.dumps(settings({}, "gate_cpp.vtu")))
        cpp_report = _core.run_pipeline_json(
            json.dumps(settings({"Require": False}, "cpp.vtu"))
        )
        assert cpp_report["steps"][0]["NumOverlaps"] == 1.0
        assert meshioplusplus.meshes_equal(
            meshioplusplus.read(tmp_path / "py.vtu"),
            meshioplusplus.read(tmp_path / "cpp.vtu"),
        )


def test_voxelize_step_takes_a_plane(tmp_path):
    """A two-entry ``Resolution`` is 2-D pixels in both engines, in ``Plane``."""
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1]], dtype=float)
    loop = meshioplusplus.Mesh(
        pts, [("line", np.array([[0, 1], [1, 2], [2, 3], [3, 0]]))]
    )
    src = tmp_path / "loop.vtu"
    # Uncompressed for the same reason settings_env is: a zlib-less C++ build
    # cannot read back what the Python shim's zlib-default fallback wrote.
    meshioplusplus.write(src, loop, compression=None)
    settings = {
        "Version": 1,
        "Input": {"Path": str(src)},
        "Operations": [
            {"Op": "Voxelize", "Resolution": [4, 4], "Fill": "inside", "Plane": "xz"}
        ],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    report = meshioplusplus.run_pipeline(settings)
    assert report["steps"][0]["NumOccupied"] == 16.0
    py_mesh = meshioplusplus.read(tmp_path / "py.vtu")
    assert py_mesh.cells[0].type == "quad"
    if hasattr(_core, "run_pipeline_json"):
        settings["Output"]["Path"] = str(tmp_path / "cpp.vtu")
        cpp_report = _core.run_pipeline_json(json.dumps(settings))
        assert cpp_report["steps"][0]["NumOccupied"] == 16.0
        cpp_mesh = meshioplusplus.read(settings["Output"]["Path"])
        assert meshioplusplus.meshes_equal(py_mesh, cpp_mesh)


def test_octree_step_replaces_the_geometry(tmp_path):
    """``Octree`` is ``Voxelize``'s adaptive sibling in the single-mesh chain."""
    surface = meshioplusplus.convert_cells(
        meshioplusplus.extract_surface(meshioplusplus.grid([2, 2, 2])),
        mode="simplexify",
    )
    src = tmp_path / "in.vtu"
    out = tmp_path / "out.vtu"
    meshioplusplus.write(src, surface)
    report = meshioplusplus.run_pipeline(
        {
            "Version": 1,
            "Input": {"Path": str(src)},
            "Operations": [{"Op": "Octree", "MaxLevel": 2, "Fill": "surface"}],
            "Output": {"Path": str(out)},
        }
    )
    assert report["steps"][0]["op"] == "Octree"
    tree = meshioplusplus.read(out)
    assert tree.cells[0].type == "hexahedron"
    assert report["steps"][0]["NumLeaves"] == float(len(tree.cells[0].data))

    report = meshioplusplus.run_pipeline(
        {
            "Version": 1,
            "Input": {"Path": str(src)},
            "Operations": [
                {
                    "Op": "Octree",
                    "MaxLevel": 2,
                    "Transition": "templates",
                    "Plane": "xy",
                }
            ],
            "Output": {"Path": str(out)},
        }
    )
    assert report["steps"][0]["NumHanging"] == 0.0


def test_compute_sdf_step_replaces_the_geometry(tmp_path):
    """``ComputeSdf`` is ``Voxelize``'s sibling in the single-mesh chain.

    Both take a mesh in and hand a *different* mesh back rather than
    transforming the input's geometry, which is exactly the shape a chain wants.
    """
    surface = meshioplusplus.convert_cells(
        meshioplusplus.extract_surface(meshioplusplus.grid([2, 2, 2])),
        mode="simplexify",
    )
    src = tmp_path / "in.vtu"
    out = tmp_path / "out.vtu"
    meshioplusplus.write(src, surface)
    report = meshioplusplus.run_pipeline(
        {
            "Version": 1,
            "Input": {"Path": str(src)},
            "Operations": [{"Op": "ComputeSdf", "Resolution": [4, 4, 4]}],
            "Output": {"Path": str(out)},
        }
    )
    assert report["steps"][0]["op"] == "ComputeSdf"
    assert report["steps"][0]["MaxDepth"] == 0
    back = meshioplusplus.read(out)
    assert back.cells[0].type == "hexahedron"
    assert len(back.cells[0].data) == 64
    assert "sdf:distance" in back.point_data


def test_crop_step_takes_a_data_predicate(tmp_path):
    mesh = meshioplusplus.grid([4, 4, 4])
    mesh.cell_data["t"] = [np.arange(64, dtype=np.float64)]
    src = tmp_path / "in.vtu"
    out = tmp_path / "out.vtu"
    meshioplusplus.write(src, mesh)
    report = meshioplusplus.run_pipeline(
        {
            "Version": 1,
            "Input": {"Path": str(src)},
            "Operations": [{"Op": "Crop", "Where": "t", "Compare": "<", "Value": 10.0}],
            "Output": {"Path": str(out)},
        }
    )
    assert report["steps"][0]["CellsKept"] == 10.0

    # `Mode` means nothing for a per-cell predicate, so it is refused rather
    # than ignored.
    with pytest.raises(ValueError, match="Mode"):
        meshioplusplus.run_pipeline(
            {
                "Version": 1,
                "Input": {"Path": str(src)},
                "Operations": [
                    {"Op": "Crop", "Where": "t", "Value": 10.0, "Mode": "any"}
                ],
                "Output": {"Path": str(out)},
            }
        )


# --------------------------------------------------------------------------- #
# Snapshot: a side output, in both engines                                    #
# --------------------------------------------------------------------------- #
def test_snapshot_step_writes_the_same_bytes_in_both_engines(settings_env):
    if not hasattr(_core, "run_pipeline_json"):
        pytest.skip("_core predates the pipeline")
    tmp = settings_env["tmp"]
    ops = [
        {
            "Op": "Snapshot",
            "Path": str(tmp / "WHO.png"),
            "Width": 64,
            "Height": 48,
            "Supersample": 2,
            "Edges": "all",
            "ColorBy": "temperature",
            "Colorbar": True,
            "Background": "#ffffff",
        },
        {
            "Op": "Snapshot",
            "Path": str(tmp / "WHO.txt"),
            "Cols": 20,
            "Rows": 6,
            "ColorDepth": "mono",
        },
    ]
    for who in ("py", "cpp"):
        settings = make_settings(settings_env, copy.deepcopy(ops))
        for op in settings["Operations"]:
            op["Path"] = op["Path"].replace("WHO", who)
        if who == "py":
            meshioplusplus.run_pipeline(settings)
        else:
            _core.run_pipeline_json(json.dumps(settings))
    for ext in ("png", "txt"):
        assert (tmp / f"py.{ext}").read_bytes() == (tmp / f"cpp.{ext}").read_bytes()
    assert (tmp / "py.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_snapshot_step_cutaway_matches_between_engines_and_validates(settings_env):
    if not hasattr(_core, "run_pipeline_json"):
        pytest.skip("_core predates the pipeline")
    tmp = settings_env["tmp"]
    op = {
        "Op": "Snapshot",
        "Path": str(tmp / "WHO.png"),
        "Width": 48,
        "Height": 40,
        "View": "-x",
        "Cutaway": [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 1.0],
        "CutawayTint": "#102030",
    }
    for who in ("py", "cpp"):
        settings = make_settings(settings_env, [copy.deepcopy(op)])
        settings["Operations"][0]["Path"] = op["Path"].replace("WHO", who)
        if who == "py":
            meshioplusplus.run_pipeline(settings)
        else:
            _core.run_pipeline_json(json.dumps(settings))
    assert (tmp / "py.png").read_bytes() == (tmp / "cpp.png").read_bytes()
    plain = dict(op, Path=str(tmp / "plain.png"))
    del plain["Cutaway"], plain["CutawayTint"]
    meshioplusplus.run_pipeline(make_settings(settings_env, [plain]))
    assert (tmp / "py.png").read_bytes() != (tmp / "plain.png").read_bytes()
    for bad in ([1, 2, 3], list(range(18))):
        with pytest.raises(ValueError, match="Cutaway"):
            meshioplusplus.run_pipeline(
                make_settings(
                    settings_env, [dict(op, Path=str(tmp / "x.png"), Cutaway=bad)]
                )
            )


def test_snapshot_step_passes_the_mesh_through_and_names_its_errors(settings_env):
    tmp = settings_env["tmp"]
    ops = [{"Op": "Snapshot", "Path": str(tmp / "a.png")}]
    meshioplusplus.run_pipeline(make_settings(settings_env, ops))
    out = meshioplusplus.read(settings_env["out"])
    assert out.points.shape == helpers.tet_mesh.points.shape
    with pytest.raises(ValueError, match="'Path' is required"):
        meshioplusplus.run_pipeline(make_settings(settings_env, [{"Op": "Snapshot"}]))
    with pytest.raises(ValueError, match="must be one of"):
        meshioplusplus.run_pipeline(
            make_settings(
                settings_env,
                [{"Op": "Snapshot", "Path": str(tmp / "b.png"), "Shading": "plastic"}],
            )
        )


def test_snapshot_step_streamlines_match_between_engines_and_validate(settings_env):
    if not hasattr(_core, "run_pipeline_json"):
        pytest.skip("_core predates the pipeline")
    tmp = settings_env["tmp"]
    mesh = meshioplusplus.read(settings_env["in"])
    mesh.point_data["flow"] = np.stack(
        [-mesh.points[:, 1], mesh.points[:, 0], 0.2 + 0 * mesh.points[:, 0]], axis=1
    )
    meshioplusplus.write(settings_env["in"], mesh, compression=None)
    op = {
        "Op": "Snapshot",
        "Path": str(tmp / "WHO.png"),
        "Width": 64,
        "Height": 48,
        "View": "-x",
        "Cutaway": [0.5, 0.0, 0.0, -1.0, 0.0, 0.0],
        "Streamlines": "flow",
        "StreamSeeds": 12,
        "StreamLength": 0.8,
        "StreamColor": "#ff00ff",
    }
    for who in ("py", "cpp"):
        settings = make_settings(settings_env, [copy.deepcopy(op)])
        settings["Operations"][0]["Path"] = op["Path"].replace("WHO", who)
        if who == "py":
            meshioplusplus.run_pipeline(settings)
        else:
            _core.run_pipeline_json(json.dumps(settings))
    assert (tmp / "py.png").read_bytes() == (tmp / "cpp.png").read_bytes()
    plain = dict(op, Path=str(tmp / "plain.png"))
    del plain["Streamlines"]
    meshioplusplus.run_pipeline(make_settings(settings_env, [plain]))
    assert (tmp / "py.png").read_bytes() != (tmp / "plain.png").read_bytes()
    with pytest.raises(ValueError, match="streamline array 'nope'"):
        meshioplusplus.run_pipeline(
            make_settings(
                settings_env, [dict(op, Path=str(tmp / "x.png"), Streamlines="nope")]
            )
        )


def test_snapshot_step_theme_matches_between_engines(settings_env):
    if not hasattr(_core, "run_pipeline_json"):
        pytest.skip("_core predates the pipeline")
    tmp = settings_env["tmp"]
    op = {
        "Op": "Snapshot",
        "Path": str(tmp / "WHO.png"),
        "Width": 80,
        "Height": 60,
        "Theme": "synthwave",
        "GridFloor": True,
        "Bloom": True,
        "Scanlines": True,
        "ColorBy": "temperature",
    }
    for who in ("py", "cpp"):
        settings = make_settings(settings_env, [copy.deepcopy(op)])
        settings["Operations"][0]["Path"] = op["Path"].replace("WHO", who)
        if who == "py":
            meshioplusplus.run_pipeline(settings)
        else:
            _core.run_pipeline_json(json.dumps(settings))
    assert (tmp / "py.png").read_bytes() == (tmp / "cpp.png").read_bytes()
    with pytest.raises(ValueError, match="Theme"):
        meshioplusplus.run_pipeline(
            make_settings(
                settings_env, [dict(op, Path=str(tmp / "x.png"), Theme="vapor")]
            )
        )


_GENERATE_STEPS = [
    {"Op": "Generate", "Shape": "rectangle", "Dims": [3, 2], "CellType": "triangle"},
    {
        "Op": "Generate",
        "Shape": "box",
        "Dims": [2, 2, 2],
        "CellType": "tetra",
        "Order": 2,
    },
    {
        "Op": "Generate",
        "Shape": "disk",
        "N": 3,
        "Radius": 2.0,
        "Center": [1.0, 0.0, 0.0],
    },
    {"Op": "Generate", "Shape": "uv_sphere", "Nu": 8, "Nv": 4, "CellType": "quad"},
    {"Op": "Generate", "Shape": "icosa_sphere", "Subdivisions": 1, "Order": 2},
    {"Op": "Generate", "Shape": "cylinder", "Nxy": 2, "Nz": 2, "CellType": "wedge"},
    {"Op": "Generate", "Shape": "reference_triangle", "N": 3, "Order": 2},
    {"Op": "Generate", "Shape": "ngon", "Sides": 5, "Rings": 2},
    {"Op": "Generate", "Shape": "annulus", "Ntheta": 8, "Nr": 2, "Angle": 2.0},
    {"Op": "Generate", "Shape": "lshape", "N": 2, "CellType": "triangle"},
    {"Op": "Generate", "Shape": "plate_with_hole", "Nt": 3, "Nr": 2, "Order": 2},
    {"Op": "Generate", "Shape": "honeycomb", "Dims": [3, 2], "Edge": 1.5},
    {"Op": "Generate", "Shape": "reference_cells", "Types": ["tetra", "wedge"]},
    {"Op": "Generate", "Shape": "line", "N": 4, "End": [0.0, 2.0, 0.0], "Order": 3},
    {"Op": "Generate", "Shape": "circle", "N": 6, "Order": 2},
    {"Op": "Generate", "Shape": "helix", "N": 12, "Pitch": 0.5, "Turns": 1.5},
    {"Op": "Generate", "Shape": "sphere_points", "N": 20, "Radius": 2.0},
    {"Op": "Generate", "Shape": "box_points", "N": 10, "Seed": 3},
    {"Op": "Generate", "Shape": "tetra_sphere", "Subdivisions": 1},
    {"Op": "Generate", "Shape": "octa_sphere", "Subdivisions": 1, "Order": 2},
    {"Op": "Generate", "Shape": "cube_sphere", "N": 2, "Order": 2, "Complete": True},
    {"Op": "Generate", "Shape": "geo_sphere", "N": 3},
    {"Op": "Generate", "Shape": "torus", "Nu": 6, "Nv": 4, "MinorRadius": 0.3},
    {"Op": "Generate", "Shape": "moebius", "Nu": 8, "Nv": 2, "NumTwists": 1},
    {"Op": "Generate", "Shape": "tube", "Ntheta": 6, "Nz": 2, "CellType": "triangle"},
    {"Op": "Generate", "Shape": "cone", "Ntheta": 6, "Nz": 2},
    {"Op": "Generate", "Shape": "capsule", "Ntheta": 6, "Nz": 1, "Ncap": 2},
    {"Op": "Generate", "Shape": "box_surface", "Dims": [1, 2, 3]},
    {"Op": "Generate", "Shape": "platonic", "Name": "dodecahedron"},
    {"Op": "Generate", "Shape": "ball", "N": 1, "CellType": "tetra"},
    {"Op": "Generate", "Shape": "spherical_shell", "N": 2, "Nr": 1, "Ratio": 1.5},
    {"Op": "Generate", "Shape": "pipe", "Ntheta": 6, "Nr": 1, "Nz": 2, "Order": 2},
    {"Op": "Generate", "Shape": "fichera", "N": 1, "Size": 1.0},
    {"Op": "Generate", "Shape": "solid_torus", "N": 2, "Nu": 5},
]


@pytest.mark.parametrize("step", _GENERATE_STEPS, ids=lambda s: s["Shape"])
def test_generate_step_builds_a_mesh_without_an_input(tmp_path, step):
    """``Generate`` as the first step needs no ``Input``, in both engines."""
    py_out, cpp_out = tmp_path / "py.vtu", tmp_path / "cpp.vtu"
    settings = {"Version": 1, "Operations": [step], "Output": {"Path": str(py_out)}}
    py_report = meshioplusplus.run_pipeline(settings)
    assert py_report["steps"][0]["op"] == "Generate"
    built = meshioplusplus.read(py_out)
    assert py_report["steps"][0]["NumPoints"] == float(len(built.points))

    settings["Output"]["Path"] = str(cpp_out)
    cpp_report = _core.run_pipeline_json(json.dumps(settings))
    assert cpp_report["steps"][0]["NumPoints"] == py_report["steps"][0]["NumPoints"]
    assert cpp_report["steps"][0]["NumCells"] == py_report["steps"][0]["NumCells"]
    assert meshioplusplus.meshes_equal(built, meshioplusplus.read(cpp_out), atol=1e-12)


def test_generate_step_replaces_the_geometry_of_an_input(settings_env):
    settings = make_settings(
        settings_env,
        [{"Op": "Generate", "Shape": "box", "Dims": [2, 1, 1]}, {"Op": "Quality"}],
    )
    meshioplusplus.run_pipeline(settings)
    out = meshioplusplus.read(settings_env["out"])
    assert out.cells[0].type == "hexahedron" and len(out.cells[0].data) == 2


def test_generate_step_errors_by_name(tmp_path):
    out = {"Path": str(tmp_path / "out.vtu")}
    bad = {
        "Version": 1,
        "Operations": [{"Op": "Generate", "Shape": "blob"}],
        "Output": out,
    }
    for run in (
        meshioplusplus.run_pipeline,
        lambda s: _core.run_pipeline_json(json.dumps(s)),
    ):
        with pytest.raises(ValueError, match="Shape"):
            run(bad)
        with pytest.raises(ValueError, match="unknown parameter|Generate"):
            run(
                {
                    "Version": 1,
                    "Operations": [{"Op": "Generate", "Shape": "box", "Bogus": 1}],
                    "Output": out,
                }
            )
    # Input stays required unless Generate comes first.
    with pytest.raises(ValueError, match="Input"):
        meshioplusplus.run_pipeline(
            {"Version": 1, "Operations": [{"Op": "Quality"}], "Output": out}
        )


def _cad_sphere_doc(operations, out):
    model = pathlib.Path(__file__).parent / "meshes" / "cad_json" / "sphere.cad.json"
    return {
        "Version": 1,
        "Input": {"Path": str(model)},
        "Operations": [{"Op": "MeshCadSurface", "TargetSize": 0.3}, *operations],
        "Output": {"Path": str(out)},
    }


def _engines():
    engines = [("py", meshioplusplus.run_pipeline)]
    if hasattr(_core, "run_pipeline_json"):
        engines.append(("cpp", lambda d: _core.run_pipeline_json(json.dumps(d))))
    return engines


def test_boundary_layer_collapse_and_front_pipeline_keys(tmp_path):
    """Roadmap 6.9.1: Collapse, NormalSmoothIterations and FrontCheck reach
    the step in both engines, which agree on the two new counters."""
    if not hasattr(_core, "boundary_layer"):
        pytest.skip("core predates boundary_layer")
    op = {
        "Op": "BoundaryLayer",
        "FirstHeight": 0.01,
        "NumLayers": 2,
        "Collapse": "layers",
        "NormalSmoothIterations": 2,
        "FrontCheck": False,
    }
    steps = []
    for name, run in _engines():
        report = run(_cad_sphere_doc([op], tmp_path / f"{name}.vtu"))
        step = report["steps"][-1]
        assert step["NumCells"] > 0 and step["NumFrontCrossings"] == 0, name
        assert "NumFewerLayers" in step
        steps.append(step)
    assert all(s == steps[0] for s in steps)
    for _, run in _engines():
        with pytest.raises(ValueError, match="Collapse"):
            run(_cad_sphere_doc([dict(op, Collapse="rows")], tmp_path / "bad.vtu"))


def test_tetrahedralize_pipeline_step(tmp_path):
    """Roadmap 6.7: Tetrahedralize after MeshCadSurface, in both engines,
    which agree on every counter, through the native octree backend and,
    with Netgen, its skin kept (or both name the missing backend)."""
    if not hasattr(_core, "tetrahedralize"):
        pytest.skip("core predates tetrahedralize")
    op = {"Op": "Tetrahedralize", "MaxSize": 0.3, "Grading": 0.3, "OptimizeSteps": 3}
    for _, run in _engines():
        with pytest.raises(ValueError, match="Backend"):
            run(_cad_sphere_doc([dict(op, Backend="")], tmp_path / "bad.vtu"))
        # Any other name is a named mesher (roadmap 7.7.2); an unknown one is
        # refused naming it.
        with pytest.raises(NotImplementedError, match="no-such-mesher"):
            run(
                _cad_sphere_doc(
                    [dict(op, Backend="no-such-mesher")], tmp_path / "bad.vtu"
                )
            )
    for backend, kept in (("octree", 0.0), ("native", 1.0)):
        filled = []
        for name, run in _engines():
            step = run(
                _cad_sphere_doc(
                    [dict(op, Backend=backend)], tmp_path / f"{backend}{name}.vtu"
                )
            )["steps"][-1]
            assert step["BoundaryPreserved"] == kept, (backend, name)
            assert step["NumTetrahedra"] > 0, (backend, name)
            filled.append(step)
        assert all(s == filled[0] for s in filled)
    if not meshioplusplus.has_netgen():
        for _, run in _engines():
            with pytest.raises(NotImplementedError, match="MESHIOPLUSPLUS_WITH_NETGEN"):
                run(
                    _cad_sphere_doc([dict(op, Backend="netgen")], tmp_path / "none.vtu")
                )
        return
    steps = []
    for name, run in _engines():
        path = tmp_path / f"{name}.vtu"
        report = run(_cad_sphere_doc([op], path))
        step = report["steps"][-1]
        assert step["op"] == "Tetrahedralize"
        assert step["NumRegions"] == 1 and step["BoundaryPreserved"] == 1.0, name
        assert step["NumTetrahedra"] > 0 and 4.0 < step["Volume"] < 4 / 3 * np.pi
        for key in (
            "NumPoints",
            "NumNewPoints",
            "NumBoundaryTriangles",
            "HausdorffToSurface",
            "MinDihedralDeg",
            "MaxDihedralDeg",
        ):
            assert key in step
        assert {c.type for c in meshioplusplus.read(path).cells} == {
            "tetra",
            "triangle",
        }
        steps.append(step)
    assert all(s == steps[0] for s in steps)


_SWEEP_STEPS = [
    [
        {"Op": "Generate", "Shape": "rectangle", "Dims": [3, 2]},
        {"Op": "Extrude", "Direction": [0, 0, 1], "NumLayers": 4},
    ],
    [
        {
            "Op": "Generate",
            "Shape": "rectangle",
            "Dims": [2, 2],
            "CellType": "triangle",
        },
        {"Op": "Extrude", "Offsets": [0.25, 1.0], "RecordLayers": True},
    ],
    [
        {"Op": "Generate", "Shape": "rectangle", "Dims": [3, 2]},
        {"Op": "Revolve", "Angle": 270, "NumLayers": 6, "Axis": [0, 1, 0]},
    ],
    [
        {"Op": "Generate", "Shape": "box", "Dims": [2, 2, 2], "CellType": "tetra"},
        {"Op": "Mirror", "Normal": [1, 0, 0], "KeepOriginal": True},
    ],
]


@pytest.mark.parametrize("steps", _SWEEP_STEPS, ids=lambda s: s[1]["Op"])
def test_sweep_and_mirror_steps_agree_in_both_engines(tmp_path, steps):
    """``Extrude``, ``Revolve`` and ``Mirror`` (roadmap 3.1.2, 3.1.3, 3.2.5):
    the same mesh and counters from the Python and the C++ engine."""
    if not hasattr(_core, "extrude"):
        pytest.skip("core predates extrude")
    py_out, cpp_out = tmp_path / "py.vtu", tmp_path / "cpp.vtu"
    settings = {"Version": 1, "Operations": steps, "Output": {"Path": str(py_out)}}
    py_report = meshioplusplus.run_pipeline(settings)
    settings["Output"]["Path"] = str(cpp_out)
    cpp_report = _core.run_pipeline_json(json.dumps(settings))
    assert py_report["steps"][1] == cpp_report["steps"][1]
    built = meshioplusplus.read(py_out)
    assert meshioplusplus.meshes_equal(built, meshioplusplus.read(cpp_out))
    assert meshioplusplus.check_quality(built)["num_inverted"] == 0


def test_extruding_a_generated_rectangle_is_the_generated_box(tmp_path):
    def run(steps, name):
        out = tmp_path / name
        meshioplusplus.run_pipeline(
            {"Version": 1, "Operations": steps, "Output": {"Path": str(out)}}
        )
        return meshioplusplus.read(out)

    swept = run(
        [
            {"Op": "Generate", "Shape": "rectangle", "Dims": [3, 2]},
            {"Op": "Extrude", "NumLayers": 4},
        ],
        "swept.vtu",
    )
    box = run([{"Op": "Generate", "Shape": "box", "Dims": [3, 2, 4]}], "box.vtu")
    np.testing.assert_array_equal(swept.points, box.points)
    np.testing.assert_array_equal(swept.cells[0].data, box.cells[0].data)


def test_sweep_steps_refuse_unknown_keys(tmp_path):
    for op in ("Extrude", "Revolve", "Mirror"):
        bad = {
            "Version": 1,
            "Operations": [
                {"Op": "Generate", "Shape": "rectangle"},
                {"Op": op, "Bogus": 1},
            ],
            "Output": {"Path": str(tmp_path / "x.vtu")},
        }
        with pytest.raises(ValueError, match="Bogus"):
            meshioplusplus.run_pipeline(bad)


def test_find_intersections_and_thickness_steps_agree_in_both_engines(tmp_path):
    """``FindIntersections`` and ``Thickness`` (roadmap 3.1.2, 3.1.4): the same
    counters and arrays from the Python and the C++ engine, the gates firing."""
    if not hasattr(_core, "find_intersections"):
        pytest.skip("core predates find_intersections")
    other = tmp_path / "other.vtu"
    # Uncompressed for the same reason settings_env is: a zlib-less C++ build
    # cannot read back what the Python shim's zlib-default fallback wrote.
    other_mesh = meshioplusplus.icosa_sphere(1.0, 2, center=(1.0, 0, 0))
    meshioplusplus.write(other, other_mesh, compression=None)
    steps = [
        {"Op": "Generate", "Shape": "icosa_sphere", "Subdivisions": 2},
        {"Op": "FindIntersections", "AttachFlags": True},
        {"Op": "FindIntersections", "Other": str(other), "Require": False},
        {"Op": "Thickness", "Min": 1.0},
        {"Op": "Thickness", "Other": str(other), "Direction": "inward"},
    ]
    py_out, cpp_out = tmp_path / "py.vtu", tmp_path / "cpp.vtu"
    settings = {"Version": 1, "Operations": steps, "Output": {"Path": str(py_out)}}
    py_report = meshioplusplus.run_pipeline(settings)
    settings["Output"]["Path"] = str(cpp_out)
    cpp_report = _core.run_pipeline_json(json.dumps(settings))
    for k in range(1, 5):
        assert py_report["steps"][k] == pytest.approx(cpp_report["steps"][k])
    assert py_report["steps"][1]["NumPairs"] == 0
    assert py_report["steps"][2]["NumPairs"] > 0
    built = meshioplusplus.read(py_out)
    assert meshioplusplus.meshes_equal(built, meshioplusplus.read(cpp_out))
    assert {"intersections:count", "thickness:distance"} <= set(built.cell_data)
    for gate in (
        {"Op": "FindIntersections", "Other": str(other)},
        {"Op": "Thickness", "Min": 3.0},
    ):
        bad = {
            "Version": 1,
            "Operations": [steps[0], gate],
            "Output": {"Path": str(tmp_path / "x.vtu")},
        }
        with pytest.raises(RuntimeError, match="failed"):
            meshioplusplus.run_pipeline(bad)
        with pytest.raises(RuntimeError, match="failed"):
            _core.run_pipeline_json(json.dumps(bad))


def test_deviation_step_agrees_in_both_engines(tmp_path):
    """``Deviation`` (roadmap 7.4): the same statistics and array from the Python
    and the C++ engine, against a surface and a fitted primitive, the gate firing."""
    if not hasattr(_core, "deviation"):
        pytest.skip("core predates deviation")
    ref = tmp_path / "ref.vtu"
    meshioplusplus.write(ref, meshioplusplus.icosa_sphere(1.0, 3), compression=None)
    fitted = tmp_path / "fitted.vtu"
    meshioplusplus.write(
        fitted,
        meshioplusplus.fit_primitives(
            meshioplusplus.icosa_sphere(1.0, 3), patch_data=""
        ),
        compression=None,
    )
    steps = [
        {"Op": "Generate", "Shape": "icosa_sphere", "Radius": 1.01, "Subdivisions": 3},
        {"Op": "Deviation", "Reference": str(ref), "Tolerance": 0.02, "MinShare": 1.0},
        {"Op": "Deviation", "Reference": str(fitted), "Patch": 0},
        {"Op": "DeviationRegions", "Tolerance": 0.005},
    ]
    py_out, cpp_out = tmp_path / "py.vtu", tmp_path / "cpp.vtu"
    settings = {"Version": 1, "Operations": steps, "Output": {"Path": str(py_out)}}
    py_report = meshioplusplus.run_pipeline(settings)
    settings["Output"]["Path"] = str(cpp_out)
    cpp_report = _core.run_pipeline_json(json.dumps(settings))
    for k in (1, 2, 3):
        assert py_report["steps"][k] == pytest.approx(
            cpp_report["steps"][k], nan_ok=True
        )
    assert py_report["steps"][3]["NumExcess"] == 1
    assert py_report["steps"][1]["Mean"] == pytest.approx(0.01, abs=1e-9)
    assert py_report["steps"][2]["Mean"] == pytest.approx(0.01, abs=1e-6)
    built = meshioplusplus.read(py_out)
    assert meshioplusplus.meshes_equal(built, meshioplusplus.read(cpp_out))
    assert "deviation:distance" in built.point_data
    bad = {
        "Version": 1,
        "Operations": [
            steps[0],
            {
                "Op": "Deviation",
                "Reference": str(ref),
                "Tolerance": 0.005,
                "MinShare": 0.5,
            },
        ],
        "Output": {"Path": str(tmp_path / "x.vtu")},
    }
    with pytest.raises(RuntimeError, match="failed"):
        meshioplusplus.run_pipeline(bad)
    with pytest.raises(RuntimeError, match="failed"):
        _core.run_pipeline_json(json.dumps(bad))


def test_bake_texture_pipeline(tmp_path):
    """BakeTexture runs identically in Python and C++ pipeline engines."""
    if not hasattr(_core, "bake_texture"):
        pytest.skip("core predates bake_texture")
    mesh = meshioplusplus.icosa_sphere(1.0, 1)
    mesh.point_data["height"] = mesh.points[:, 2].copy()
    in_path = tmp_path / "in.vtu"
    meshioplusplus.write(in_path, mesh, compression=None)
    py_out = tmp_path / "py.vtu"
    cpp_out = tmp_path / "cpp.vtu"

    def make_cfg(out_path):
        return {
            "Version": 1,
            "Input": {"Path": str(in_path)},
            "Operations": [
                {"Op": "Parameterize"},
                {
                    "Op": "BakeTexture",
                    "Array": "height",
                    "Width": 64,
                    "Height": 64,
                    "Cmap": "turbo",
                },
            ],
            "Output": {"Path": str(out_path)},
        }

    py_report = meshioplusplus.run_pipeline(make_cfg(py_out))
    assert py_report["steps"][1]["CoveredPixels"] > 0
    assert py_report["steps"][1]["VMin"] < py_report["steps"][1]["VMax"]
    out_py = meshioplusplus.read(py_out)
    assert "texture:png" in out_py.field_data
    assert bytes(out_py.field_data["texture:png"]).startswith(b"\x89PNG\r\n\x1a\n")

    try:
        cpp_report = _core.run_pipeline_json(json.dumps(make_cfg(cpp_out)))
    except RuntimeError as exc:
        if "no JSON parser" in str(exc):
            return
        raise
    assert py_report["steps"][1] == pytest.approx(cpp_report["steps"][1])
    out_cpp = meshioplusplus.read(cpp_out)
    assert "texture:png" in out_cpp.field_data
    assert np.array_equal(
        out_py.field_data["texture:png"], out_cpp.field_data["texture:png"]
    )
