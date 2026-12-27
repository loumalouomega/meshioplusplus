"""Two nearby bores: curvature, gap and painted sizing rules (roadmap 20.19)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _circle(cx, cy, r, n=40):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.column_stack([cx + r * np.cos(t), cy + r * np.sin(t)])


def _plate():
    """Two bores 0.4 apart in a round plate of radius 8."""
    outer = _circle(0, 0, 8, 64)
    holes = [_circle(-2.2, 0, 2), _circle(2.2, 0, 2)]
    return mio.triangulate_polygon_2d(outer, holes, 1.0)


def _session(background=1.5):
    s = Session()
    s.add(_plate(), "plate")
    s.sizes_setup(background)
    s.sizes_curvature(angle=15)
    s.sizes_gap(elements=4, max_gap=1.0)
    return s


def test_gap_wins_in_the_ligament_and_curvature_on_the_outer_arc():
    s = _session(background=3.0)
    ligament = s.sizes_explain([0.0, 0.0])
    assert ligament["controlled_by"] == "gap"
    assert np.isclose(ligament["size"], 0.1 + 0.3 * 0.2, atol=0.05)
    outer = s.sizes_explain([0.0, 8.0])
    assert outer["controlled_by"] == "curvature"
    assert np.isclose(outer["size"], 2 * 8 * np.sin(np.radians(7.5)), rtol=0.05)


def test_moving_a_source_and_reproducing_the_recipe(tmp_path):
    s = _session()
    s.sizes_add({"kind": "point", "point": [0, 5], "size": 0.2, "name": "probe"})
    before = s.sizes_samples([0, 4], [0, 6], 5)
    s.sizes_move(2, [3, 0])
    after = s.sizes_samples([0, 4], [0, 6], 5)
    assert before[2] < after[2]
    assert s.sizes_explain([3, 5])["controlled_by"] == "probe"
    path = s.sizes_export(tmp_path / "recipe.json")
    fresh = Session()
    fresh.sizes_import(path)
    assert fresh.sizes_samples([0, 4], [0, 6], 5) == after


def test_field_estimate_paint_growth_and_providers():
    s = _session()
    report = s.sizes_apply()
    assert report["change"] is None and report["cells"] > 100
    s.sizes_paint(0.2, cells=[0, 1, 2])
    again = s.sizes_apply()
    assert again["change"] > 0 and again["memory"] > report["memory"]
    s.sizes_setup(1.5, growth=0.1)
    sizes, _ = s.sizes_field()
    mesh = s.document().mesh
    edges = np.array(
        [(t[i], t[(i + 1) % 3]) for t in mesh.cells[0].data for i in range(3)]
    )
    pts = np.asarray(mesh.points)
    length = np.linalg.norm(pts[edges[:, 0]] - pts[edges[:, 1]], axis=1)
    assert np.all(np.abs(np.diff(sizes[edges])[:, 0]) <= 0.1 * length + 1e-9)
    mmg = s.sizes_provider("mmg")
    assert mmg["unsupported"] == []
    netgen = s.sizes_provider("netgen")
    assert "cloud" in netgen["unsupported"][0]
    assert s.sizes_provider("native")["unsupported"]
    with pytest.raises(ValueError):
        s.sizes_provider("gmsh")


def test_modes():
    s = Session()
    s.add(_plate(), "plate")
    for mode, expected in (("max", 0.5), ("priority", 0.3), ("min", 0.3)):
        s.sizes_setup(1.0, mode=mode)
        s.__dict__["_size_design"]["rules"] = []
        s.sizes_add(
            {"kind": "box", "lo": [-9, -9], "hi": [9, 9], "size": 0.5, "growth": 0}
        )
        s.sizes_add(
            {
                "kind": "box",
                "lo": [-9, -9],
                "hi": [9, 9],
                "size": 0.3,
                "growth": 0,
                "priority": 2,
            }
        )
        assert np.isclose(s.sizes_explain([0, 0])["size"], expected)
    s.sizes_setup(1.0, mode="smooth")
    assert s.sizes_explain([0, 0])["size"] <= 0.3


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_plate(), "plate")
    dock = win.sizing_dock
    dock.background.setValue(1.5)
    dock.setup()
    dock.curvature()
    dock.spec.setText("point 0 5 0")
    dock.add()
    assert dock.rules.rowCount() == 2
    dock.where.setText("0 5 0")
    assert dock.explain()["controlled_by"] == "point"
    assert dock.apply()["cells"] > 0
    dock.provider.setCurrentText("native")
    assert dock.translate()["unsupported"]
    dock.export(tmp_path / "s.json")
    qtbot.waitUntil(lambda: (tmp_path / "s.json").exists())
