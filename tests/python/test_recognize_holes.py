"""recognize_holes (roadmap 17.5.1, 17.5.2)."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core
from meshioplusplus._fit_cad import has_occt

from .hole_plates import GRID, fitted, plate, ring

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "recognize_holes"), reason="needs the C++ core"
)


def recognized(mesh, solid=None, **options):
    return mp.recognize_holes(mesh, solid, return_report=True, **options)


def test_kinds_and_cell_data():
    skin = fitted(plate([(15, 20, 3.0), (40, 20, 2.0, 3.0)], [(28, 30, 3.0, 4.0)]))
    out, rep = recognized(skin, units="mm")
    assert [h["kind"] for h in rep["holes"]] == ["through", "blind"]
    assert [h["reason"] for h in rep["holes"]] == ["", ""]
    assert rep["num_classified"] == 2 and rep["num_bosses"] == 1
    assert rep["units"] == "mm" and rep["patterns"] == []
    blind = rep["holes"][1]
    np.testing.assert_allclose(blind["centre"], [40, 20, 5], atol=1e-6)
    np.testing.assert_allclose(blind["axis"], [0, 0, -1], atol=1e-6)
    assert blind["diameter"] == pytest.approx(4.0)
    assert blind["steps"] == [{"diameter": blind["diameter"], "depth": blind["depth"]}]
    assert blind["support"] == "unknown" and blind["faces"] == []
    ids = out.cell_data["hole:id"][0]
    assert set(ids) == {-1, 0, 1}
    assert set(out.cell_data["hole:kind"][0][ids == 1]) == {2}
    # Data only: the skin itself is untouched.
    np.testing.assert_array_equal(out.points, skin.points)
    np.testing.assert_array_equal(out.cells[0].data, skin.cells[0].data)
    assert mp.recognize_holes(skin).cell_data.keys() == out.cell_data.keys()


def test_grid_circle_and_the_ambiguous_square():
    grid = recognized(fitted(plate(GRID)))[1]["patterns"]
    assert [p["model"] for p in grid] == ["grid"]
    assert list(grid[0]["grid"]["count"]) == [3, 2] and grid[0]["circle"] is None
    np.testing.assert_allclose(grid[0]["grid"]["pitch"], [20, 16], atol=1e-5)
    assert len(grid[0]["members"]) == 6
    circle = recognized(fitted(plate(ring(6))))[1]["patterns"]
    assert [p["model"] for p in circle] == ["circle"]
    assert circle[0]["circle"]["count"] == 6 and circle[0]["grid"] is None
    assert circle[0]["circle"]["radius"] == pytest.approx(14.0, abs=1e-5)
    square = recognized(fitted(plate(ring(4))))[1]["patterns"]
    assert [p["model"] for p in square] == ["ambiguous"]
    assert square[0]["grid"] and square[0]["circle"]


def test_a_hole_out_of_place_is_reported_and_none_is_invented():
    holes = [list(h) for h in GRID]
    holes[4][0] += 0.2
    skin = fitted(plate(holes))
    (near,) = recognized(skin, tolerance=0.3)[1]["patterns"]
    assert len(near["members"]) == 6 and near["missing"] == []
    _, rep = recognized(skin, tolerance=0.1)
    (far,) = rep["patterns"]
    assert len(far["members"]) == 5 and len(far["missing"]) == 1
    (outlier,) = far["outliers"]
    assert outlier["distance"] == pytest.approx(0.2, abs=1e-4)
    assert rep["holes"][outlier["hole"]]["pattern"] == -1
    assert len(rep["holes"]) == 6


def test_the_native_solid_names_the_faces():
    skin = fitted(plate(GRID))
    solid = mp.fit_cad(skin, backend="native")
    _, alone = recognized(solid)
    _, pair = recognized(skin, solid)
    assert pair["num_classified"] == 6
    assert all(len(h["faces"]) >= 1 for h in pair["holes"])
    assert [h["faces"] for h in alone["holes"]] == [h["faces"] for h in pair["holes"]]


@pytest.mark.skipif(not has_occt(), reason="needs OpenCASCADE")
def test_the_occt_solid_needs_the_skin():
    skin = fitted(plate(GRID))
    solid = mp.fit_cad(skin, backend="occt")
    _, rep = recognized(skin, solid)
    assert rep["num_classified"] == 6 and rep["patterns"][0]["model"] == "grid"
    assert all(h["faces"] for h in rep["holes"])
    with pytest.raises(ValueError, match="fit:patch"):
        mp.recognize_holes(solid)


def test_bad_input():
    skin = plate(GRID[:1])
    with pytest.raises(ValueError, match="fit_primitives"):
        mp.recognize_holes(skin)
    with pytest.raises(ValueError, match="angle_tolerance"):
        mp.recognize_holes(fitted(skin), angle_tolerance=80)
    with pytest.raises(ValueError, match="fit_cad"):
        mp.recognize_holes(fitted(skin), skin)


def test_both_pipeline_engines(tmp_path):
    src = tmp_path / "skin.vtu"
    mp.write(src, fitted(plate(GRID)), compression=None)
    settings = {
        "Version": 1,
        "Input": {"Path": str(src)},
        "Operations": [{"Op": "RecognizeHoles", "Units": "mm"}],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    step = mp.run_pipeline(settings)["steps"][0]
    assert (step["NumHoles"], step["NumPatterns"]) == (6.0, 1.0)
    settings["Output"]["Path"] = str(tmp_path / "cpp.vtu")
    step = _core.run_pipeline_json(json.dumps(settings))["steps"][0]
    assert (step["NumHoles"], step["NumPatterns"]) == (6.0, 1.0)
    a, b = mp.read(tmp_path / "py.vtu"), mp.read(tmp_path / "cpp.vtu")
    for name in ("hole:id", "hole:kind", "hole:pattern"):
        np.testing.assert_array_equal(a.cell_data[name][0], b.cell_data[name][0])


def test_the_cli_and_the_mcp_tool(tmp_path, capsys):
    from meshioplusplus._cli import main
    from meshioplusplus.mcp import _tools

    src, dst = str(tmp_path / "skin.vtu"), str(tmp_path / "out.vtu")
    mp.write(src, fitted(plate(GRID)))
    main(["recognize-holes", src, dst, "--json"])
    rep = json.loads(capsys.readouterr().out)
    assert rep["patterns"][0]["grid"]["count"] == [3, 2]
    assert "hole:pattern" in mp.read(dst).cell_data
    main(["recognize-holes", src])
    text = capsys.readouterr().out
    assert "6 hole(s), 6 classified" in text and "3 x 2 at 20 x 16" in text
    tool = _tools.tool_recognize_holes(src, output_path=dst, units="mm")
    assert tool["patterns"][0]["model"] == "grid" and tool["units"] == "mm"
    json.dumps(tool)
