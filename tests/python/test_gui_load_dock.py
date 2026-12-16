"""Time functions and load combinations."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import load_text as lt  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def test_parse_functions():
    f = lt.parse_function("table", "0:0 1:10, 2:0")
    assert f(0.5) == 5.0 and f(5) == 0.0
    assert lt.parse_function("ramp", "start=0 end=2 value=4")(1) == 2.0
    assert lt.parse_function("step", "at=1")(0.5) == 0.0
    assert lt.parse_function("sine", "frequency=1 amplitude=2")(0.25) == pytest.approx(
        2
    )
    for kind, text in (
        ("table", "0-1"),
        ("table", "1:0 0:1"),
        ("ramp", "start=0"),
        ("ramp", "start=1 end=1"),
        ("sine", "frequency=0"),
        ("step", "at=1 bogus=2"),
        ("saw", ""),
    ):
        with pytest.raises(ValueError):
            lt.parse_function(kind, text)


def test_factors():
    assert lt.parse_factors("dead 1.35\nlive 1.5 gust # c") == (
        {"dead": 1.35, "live": 1.5},
        {"live": "gust"},
    )
    for bad in ("", "a", "a x", "a 1\na 2"):
        with pytest.raises(ValueError):
            lt.parse_factors(bad)


def _mesh():
    m = mio.Mesh(np.zeros((3, 3)), [("triangle", np.array([[0, 1, 2]]))])
    m.point_data["dead"] = np.array([10.0, 0.0, 0.0])
    m.point_data["live"] = np.array([4.0, 2.0, 0.0])
    return m


def test_session_combines_with_time_function():
    s = Session()
    s.add(_mesh(), "m")
    gust = lt.parse_function("step", "at=1 value=0.5")
    rep = s.combine_point_loads("c", {"dead": 1.35, "live": 1.5}, {"live": gust}, t=2.0)
    assert list(s.documents["m"].mesh.point_data["c"]) == pytest.approx([16.5, 1.5, 0])
    assert rep["scales"] == {"dead": 1.0, "live": 0.5}
    s.undo()
    assert "c" not in s.documents["m"].mesh.point_data
    for args, exc in (
        (("dead", {"dead": 1}), ValueError),
        (("c", {"nope": 1}), KeyError),
        (("", {"dead": 1}), ValueError),
    ):
        with pytest.raises(exc):
            s.combine_point_loads(*args)


def test_dock(qtbot):
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = LoadDock(win)
    assert dock.save() is None and "identifier" in dock.status.text()
    dock.fname.setText("g")
    dock.params.setText("0-1")
    assert dock.save() is None and "Invalid function" in dock.status.text()
    dock.params.setText("0:0 1:2")
    assert dock.save() is not None and "Saved g" in dock.status.text()
    dock.plot.grab()
    dock.factors.setPlainText("dead 1 nofunc")
    assert dock.combine() is None and "unknown function" in dock.status.text()
    win.session.add(_mesh(), "m")
    dock.factors.setPlainText("dead 1 g\nlive 2")
    dock.time.setValue(0.5)
    assert dock.combine() is not None
    assert list(
        win.session.documents["m"].mesh.point_data["combined"]
    ) == pytest.approx([18.0, 4.0, 0.0])
