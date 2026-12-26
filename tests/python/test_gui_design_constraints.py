"""Constraint-driven design sketch (roadmap 20.13)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402

# a rectangle 0-3 with the hole centre (4) and rim points (5, 6, 7)
POINTS = [[0, 0], [4, 0], [4, 2], [0, 2], [2, 1], [2.5, 1], [2, 1.5], [1.5, 1]]
CONSTRAINTS = """fix 0
horizontal 0 1
vertical 1 2
horizontal 3 2
vertical 0 3
distance 0 1 w
distance 1 2 h
midpoint 4 0 2
radius 5 6 7 r
distance 4 5 r
distance 4 6 r
distance 4 7 r
horizontal 4 5
vertical 4 6
horizontal 7 4
ref distance 4 1
"""
PARAMS = "w = 4\nh = w / 2\nr = h / 4"


def _rectangle():
    s = Session()
    report = s.design_define(POINTS, CONSTRAINTS, PARAMS)
    assert report["converged"] and report["dof"] == 0
    return s


def _centred(s):
    p = np.array(s.design_points())
    assert np.allclose(p[4], (p[0] + p[2]) / 2)
    return p


def test_width_through_an_expression_keeps_the_hole_centred():
    s = _rectangle()
    assert s.design_set_parameter("w", "2*3+1")["converged"]
    p = _centred(s)
    assert np.isclose(p[1, 0] - p[0, 0], 7) and np.isclose(p[2, 1], 3.5)
    assert np.isclose(np.linalg.norm(p[5] - p[4]), 3.5 / 4)
    dims = s.design_dimensions()
    ref = [d for d in dims if not d["driving"]]
    assert ref[0]["value"] is None and np.isclose(
        ref[0]["measured"], np.linalg.norm(p[4] - p[1])
    )


def test_contradiction_highlights_without_losing_the_shape():
    s = _rectangle()
    before = np.array(s.design_points())
    s._design().lines.append({"text": "distance 0 2 100", "suppressed": False})
    report = s.design_set_parameter("w", "4")
    assert not report["converged"]
    assert len(s._design().lines) - 1 in report["suppress_to_resolve"]
    assert np.allclose(s.design_points(), before)
    preview = s.design_preview(suppress=len(s._design().lines) - 1)
    assert np.allclose(preview, before)
    assert s.design_suppress(len(s._design().lines) - 1)["converged"]


def test_freedom_and_drag_of_an_underconstrained_sketch():
    s = Session()
    report = s.design_define(
        [[0, 0], [3, 0]], "fix 0\ndistance 0 1 3", ""
    )
    assert report["dof"] == 1 and report["point_dof"] == [0, 1]
    pts = s.design_drag(1, 0, 5)
    assert np.allclose(np.linalg.norm(np.subtract(pts[1], pts[0])), 3)
    assert pts[1][1] > 2.5
    with pytest.raises(ValueError, match="cannot move"):
        s.design_drag(0, 1, 1)


def test_configurations_preview_and_switch():
    s = _rectangle()
    s.design_register_consumer("feature", "pocket", ["w"])
    s.design_register_consumer("set", "load face", ["r"])
    s.design_register_consumer("recipe", "coarse", ["h"])
    s.design_add_configuration("wide", {"w": "8"})
    report = s.design_preview_configuration("wide")
    assert report["changed"] == ["h", "r", "w"]
    assert report["affected"]["feature"] == ["pocket"]
    assert report["affected"]["set"] == ["load face"]
    assert report["affected"]["recipe"] == ["coarse"]
    assert np.isclose(s.design_points()[1][0], 4)
    assert s.design_switch_configuration("wide")["active"] == "wide"
    assert np.isclose(_centred(s)[1, 0], 8)
    with pytest.raises(KeyError):
        s.design_add_configuration("bad", {"zz": "1"})


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    dock = win.design_dock
    dock.define()
    assert dock.dimensions.rowCount() == 2
    dock.dimensions.selectRow(0)
    dock.expression.setText("w+2")
    dock.set_dimension()
    assert np.isclose(win.session.design_points()[1][0], 6)
    dock.overrides.setText("w=10")
    dock.config.setText("big")
    dock.add_configuration()
    assert dock.preview_switch()["changed"] == ["h", "w"]
    dock.switch()
    assert np.isclose(win.session.design_points()[1][0], 12)
