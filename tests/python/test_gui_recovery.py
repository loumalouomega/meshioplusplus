"""Nodal averaging of cell results with jump detection."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _mesh(values=(1.0, 3.0, 100.0)):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 0, 0.0], [9, 9, 9]])
    tri = np.array([[0, 1, 2], [1, 3, 2], [1, 4, 3]])
    m = mio.Mesh(pts, [("triangle", tri)])
    m.cell_data["s"] = [np.array(values)]
    return m


def test_recover_averages_and_flags():
    s = Session()
    s.add(_mesh(), "m")
    rep = s.recover_field("s")
    pd = s.documents["m"].mesh.point_data
    assert pd["s:nodal"][0] == 1.0  # one cell
    assert pd["s:nodal"][1] == pytest.approx((1 + 3 + 100) / 3)
    assert np.isnan(pd["s:nodal"][5]) and rep["unused"] == 1 and rep["nodes"] == 5
    assert rep["max_jump"] > 0.5 and 1 in rep["flagged"] and 0 not in rep["flagged"]
    s.undo()
    assert "s:nodal" not in s.documents["m"].mesh.point_data
    with pytest.raises(KeyError):
        s.recover_field("nope")


def test_smooth_field_is_not_flagged():
    s = Session()
    s.add(_mesh((10.0, 10.0, 10.0)), "m")
    assert s.recover_field("s")["flagged"] == []


def test_dock(qtbot):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = RecoveryDock(win)
    assert dock.recover() is None and "No scalar" in dock.status.text()
    win.session.add(_mesh(), "m")
    assert dock.refresh() == ["s"]
    assert dock.select_flagged() == [] and "No flagged" in dock.status.text()
    assert dock.recover()["flagged"]
    assert dock.select_flagged() == [0, 1, 2] and "3 cell" in dock.status.text()


def test_integration_samples_of_a_cell():
    from meshioplusplus_gui.stress_recovery import sample_report

    field = np.array([[1.0, 3.0, 2.0], [5.0, 5.0, 5.0]])
    rep = sample_report(field, 0)
    assert rep["samples"].tolist() == [1.0, 3.0, 2.0]
    assert rep["mean"] == pytest.approx(2.0)
    assert rep["spread"] == pytest.approx(2.0 / 3.0)
    assert sample_report(field, 1)["spread"] == 0.0
    tensor = np.zeros((1, 2, 3))
    tensor[0, 1] = [1, 2, 3]
    rep = sample_report(tensor, 0)
    assert rep["mean"].tolist() == [0.5, 1.0, 1.5] and rep["spread"] == pytest.approx(1)
    with pytest.raises(ValueError, match="cells, samples"):
        sample_report(np.zeros(4), 0)
    with pytest.raises(IndexError):
        sample_report(field, 2)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))],
    )
    mesh.cell_data["sig"] = [np.array([[1.0, 3.0]]), np.array([[5.0, 7.0]])]
    mesh.cell_data["flat"] = [np.array([1.0]), np.array([2.0])]
    s = Session()
    s.add(mesh, "m")
    got = s.integration_samples("sig", 1)
    assert got["mean"] == pytest.approx(6.0) and got["cell"] == 1
    with pytest.raises(ValueError):
        s.integration_samples("flat", 0)
    with pytest.raises(KeyError):
        s.integration_samples("nope", 0)


def test_dock_inspects_integration_samples(qtbot):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = RecoveryDock(win)
    assert dock.inspect_samples() is None and "No integration-point" in (
        dock.status.text()
    )
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))],
    )
    mesh.cell_data["sig"] = [np.array([[1.0, 3.0, 2.0]]), np.array([[5.0, 7.0, 6.0]])]
    win.session.add(mesh, "m")
    dock.refresh()
    assert dock.sample_field.count() == 1
    dock.sample_cell.setValue(1)
    rep = dock.inspect_samples()
    assert rep["mean"] == pytest.approx(6.0) and dock.sample_table.rowCount() == 3
    assert "Cell 1: 3 sample(s)" in dock.status.text()
    dock.sample_cell.setValue(9)
    assert dock.inspect_samples() is None and "Cannot inspect" in dock.status.text()


def test_dock_colours_the_model_by_the_jump_index(qtbot):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = RecoveryDock(win)
    assert dock.show_jump() is None and "No scalar" in dock.status.text()
    win.session.add(_mesh(), "m")
    dock.refresh()
    assert dock.show_jump() == "s:jump"  # averages first
    view = win.session.documents["m"].view
    assert view.color_by == "point:s:jump" and tuple(view.range) == (0.0, 1.0)
    assert "from 0 (smooth) to 1" in dock.status.text()
    assert dock.show_jump() == "s:jump"  # already averaged: no second edit


_DAT = """
 displacements (vx,vy,vz) for set NALL and time  0.1000000E+01

         1  1.0E+00  0.0E+00  0.0E+00

 stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time  0.1000000E+01

         1   1  1.000000E+02  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00
         1   2  1.200000E+02  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00
         2   1  2.000000E+02  1.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00
         2   2  2.200000E+02  1.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00

 stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time  0.2000000E+01

         1   1  3.000000E+02  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00
         1   2  3.200000E+02  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00
         2   1  4.000000E+02  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00
         2   2  4.200000E+02  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00  0.000000E+00

 total force (fx,fy,fz) for set EALL and time  0.2000000E+01

            1.0E+00  2.0E+00  3.0E+00
"""


def test_calculix_dat_tables_parse_and_arrange_by_cell():
    from meshioplusplus_gui.solver_samples import parse_calculix_dat, to_cell_field

    tables = parse_calculix_dat(_DAT)
    assert [(t["name"], t["time"]) for t in tables] == [
        ("stresses", 1.0),
        ("stresses", 2.0),
    ]
    assert tables[0]["columns"][:2] == ["sxx", "syy"]
    field = to_cell_field(tables[0], 3)  # a third cell the table never mentions
    assert field.shape == (3, 2, 6) and field[1, 1, 0] == 220.0
    assert np.isnan(field[2]).all()
    swapped = to_cell_field(tables[0], 2, element_ids=[2, 1])
    assert swapped[0, 0, 0] == 200.0
    with pytest.raises(ValueError, match="does not match any cell"):
        to_cell_field(tables[0], 1)
    with pytest.raises(ValueError, match="expected 8"):
        parse_calculix_dat(
            " stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set E and time 1\n 1 1 5 6\n"
        )
    with pytest.raises(ValueError, match="no rows"):
        parse_calculix_dat(" stresses (elem, integ.pnt.,sxx) for set E and time 1\n\n")


def test_session_and_dock_read_solver_integration_points(qtbot, tmp_path):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    dat = tmp_path / "run.dat"
    dat.write_text(_DAT)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))],
    )
    s = Session()
    s.add(mesh, "m")
    rep = s.load_solver_samples(str(dat), time=1.0)
    assert rep["field"] == "stresses@1" and rep["cells"] == 2 and rep["samples"] == 2
    assert s.integration_samples("stresses@1", 1)["mean"][0] == pytest.approx(210.0)
    s.undo()
    assert "stresses@1" not in s.documents["m"].mesh.cell_data
    last = s.load_solver_samples(str(dat))
    assert last["field"] == "stresses@2"
    with pytest.raises(ValueError, match="at time 5"):
        s.load_solver_samples(str(dat), time=5.0)
    with pytest.raises(ValueError, match="no 'strains' table"):
        s.load_solver_samples(str(dat), "strains")
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(mesh, "m")
    dock = RecoveryDock(win)
    assert dock.read_dat() is None and "Name the .dat" in dock.status.text()
    dock.dat_path.setText(str(tmp_path / "missing.dat"))
    assert dock.read_dat() is None and "Cannot read" in dock.status.text()
    dock.dat_path.setText(str(dat))
    assert dock.read_dat()["field"] == "stresses@2"
    assert dock.sample_field.currentText() == "stresses@2"
    dock.sample_cell.setValue(0)
    assert dock.inspect_samples()["mean"][0] == pytest.approx(310.0)


def test_a_plain_table_from_any_solver_loads_like_a_dat_file(tmp_path):
    from meshioplusplus_gui.solver_samples import parse_sample_table

    text = (
        "# any solver's post-processing\n"
        "element,ip,time,sxx,syy\n"
        "1,1,0.5,100,10\n1,2,0.5,110,12\n2,1,0.5,200,20\n2,2,0.5,210,22\n"
        "1,1,1.0,300,30\n1,2,1.0,310,32\n2,1,1.0,400,40\n2,2,1.0,410,42\n"
    )
    tables = parse_sample_table(text, "stresses")
    assert [t["time"] for t in tables] == [0.5, 1.0]
    assert tables[0]["columns"] == ["sxx", "syy"]
    assert tables[1]["values"][3].tolist() == [410.0, 42.0]
    # no header: element, point, then the components, all at time 0
    bare = parse_sample_table("1 1 5 6\n1 2 7 8\n", "x")
    assert bare[0]["time"] == 0.0 and bare[0]["values"].shape == (2, 2)
    for bad, why in (
        ("", "no rows"),
        ("1,1,2\n1,2\n", "expected 3"),
        ("a,b,c\n1,1,2\nx,y,z\n", "not a number"),
        ("element,point\n1,1\n", "needs an element"),
        ("a,b\n1,1,2\n", "header has"),
    ):
        with pytest.raises(ValueError, match=why):
            parse_sample_table(bad)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))],
    )
    csv = tmp_path / "run.csv"
    csv.write_text(text)
    s = Session()
    s.add(mesh, "m")
    rep = s.load_solver_samples(str(csv), time=1.0)
    assert rep["field"] == "stresses@1" and rep["cells"] == 2
    assert s.integration_samples("stresses@1", 1)["mean"][0] == pytest.approx(405.0)


def test_browse_and_read_sample_time(tmp_path, qtbot, monkeypatch):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QFileDialog, QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(mio.Mesh(np.eye(3), [("triangle", np.array([[0, 1, 2]]))]), "m")
    dock = RecoveryDock(win)
    path = tmp_path / "stress.csv"
    path.write_text("element,ip,time,sxx,syy\n1,1,1,15,20\n1,1,2,25,30\n")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_: (str(path), ""))
    dock.browse_samples()
    dock.sample_time.setText("invalid")
    assert dock.read_dat() is None
    dock.sample_time.setText("1")
    assert dock.read_dat()["field"] == "stresses@1"
    assert dock.inspect_samples()["mean"][0] == 15
