"""Derived point fields: safe expressions, dependencies, staleness."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import field_expr as fe  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def test_expressions():
    f = {"a": np.array([3.0, 0.0]), "b": np.array([4.0, 2.0])}
    assert list(fe.evaluate("sqrt(a**2 + b**2)", f)) == [5.0, 2.0]
    assert list(fe.evaluate("-a + 2", f)) == [-1.0, 2.0]
    assert fe.reads("sqrt(a) + c * 2") == ["a", "c"]
    for bad in ("__import__('os')", "a.real", "a[0]", "foo(a)", "a if b else 0"):
        with pytest.raises((ValueError, KeyError)):
            fe.evaluate(bad, f)
    with pytest.raises(KeyError):
        fe.evaluate("zzz", f)
    with pytest.raises(ValueError):
        fe.reads("a +")


def _mesh():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    m = mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))])
    m.point_data["ux"] = np.array([3.0, 0.0, 1.0])
    m.point_data["uy"] = np.array([4.0, 2.0, 1.0])
    return m


def test_dock_computes_and_tracks_staleness(qtbot):
    from meshioplusplus_gui.ui.derived_field_dock import DerivedFieldDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = DerivedFieldDock(win)
    assert not dock.define("1bad", "ux") and "identifier" in dock.status.text()
    assert not dock.define("m", "ux +") and "Cannot define" in dock.status.text()
    assert dock.define("mag", "sqrt(ux**2 + uy**2)")
    assert dock.define("big", "mag * 2")
    assert not dock.define("mag", "big") and "itself" in dock.status.text()
    assert dock.recompute() is None and "Cannot compute" in dock.status.text()
    win.session.add(_mesh(), "m")
    assert dock.recompute() == ["mag", "big"]
    data = win.session.documents["m"].mesh.point_data
    assert list(data["big"]) == pytest.approx([10.0, 4.0, 2 * 2**0.5])
    assert dock.recompute() == [] and "current" in dock.status.text()
    # an unrelated mesh edit marks the stored-input dependents stale
    win.session.undo()
    qtbot.wait(20)
    assert dock.table.item(0, 2).text().startswith("stale")
    # a missing input is reported; fields that can be computed still are
    dock.define("bad", "nothere + 1")
    assert dock.recompute() == ["mag", "big"]
    assert "Cannot compute bad" in dock.status.text()
    assert "Computed mag, big" in dock.status.text()


def test_cell_fields_and_sample_provenance(qtbot):
    from meshioplusplus_gui.ui.derived_field_dock import DerivedFieldDock
    from PySide6.QtWidgets import QMainWindow

    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    m = mio.Mesh(
        pts, [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))]
    )
    m.cell_data["p"] = [np.array([2.0]), np.array([5.0])]
    m.point_data["ux"] = np.array([3.0, 0.0, 1.0, 2.0])
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(m, "m")
    dock = DerivedFieldDock(win)
    assert dock.define("p2", "p * 2", where="cell")
    assert dock.define("u2", "ux * 2")
    assert sorted(dock.recompute()) == ["p2", "u2"]
    out = win.session.documents["m"].mesh
    assert [float(b[0]) for b in out.cell_data["p2"]] == [4.0, 10.0]
    assert out.point_data["u2"].tolist() == [6.0, 0.0, 2.0, 4.0]
    info = dock.provenance("p2", 1)
    assert info["association"] == "cell" and info["inputs"] == {"p": 5.0}
    assert info["value"] == 10.0 and info["expression"] == "p * 2"
    assert dock.provenance("u2", 3)["inputs"] == {"ux": 2.0}
    with pytest.raises(IndexError):
        dock.provenance("p2", 2)
    with pytest.raises(KeyError):
        dock.provenance("p", 0)
    assert "p2 (cell)" in dock.table.item(0, 0).text() or dock.table.rowCount() == 2
