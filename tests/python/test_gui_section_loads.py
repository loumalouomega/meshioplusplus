"""Closed-form section and equilibrium checks."""

import csv

import numpy as np
import pytest

import meshioplusplus as mio

loads = pytest.importorskip("meshioplusplus_gui.section_loads")
X = (1, 0, 0)
O = (0, 0, 0)
P = (0.4, 0, 0)


def bar(stress=4.0):
    mesh = mio.box(dims=(2, 1, 1), size=(2.0, 2.0, 3.0))
    mesh.cell_data["S"] = [
        np.array([[stress, 0, 0, 0, 0, 0], [2 * stress, 0, 0, 0, 0, 0]])
    ]
    mesh.point_data["RF"] = np.zeros_like(mesh.points)
    mesh.point_data["RF"][mesh.points[:, 0] == 0, 0] = -stress * 6 / 4
    mesh.point_data["CF"] = np.zeros_like(mesh.points)
    mesh.point_data["CF"][mesh.points[:, 0] == 2, 0] = 999
    return mesh


def test_sign_and_lever():
    m = bar()
    r = loads.section(m, "cell:S", P, X, O)
    assert r["area"] == pytest.approx(6)
    np.testing.assert_allclose(r["force"], [24, 0, 0])
    np.testing.assert_allclose(r["moment"], [0, 36, -24])
    rev = loads.section(m, "cell:S", P, (-1, 0, 0), (0, 1, 0))
    np.testing.assert_allclose(rev["force"], [-24, 0, 0])
    np.testing.assert_allclose(rev["moment"], [0, -36, 0], atol=1e-12)
    for sign, expected in [(1, 24), (-1, -48)]:
        assert loads.section(m, "cell:S", X, (sign, 0, 0))["force"][0] == pytest.approx(
            expected
        )


def test_linear_moment_and_rotation():
    m = bar()
    m.point_data["local"] = np.zeros((len(m.points), 9))
    m.point_data["local"][:, 4] = m.points[:, 1]
    result = loads.section(
        m, "point:local", P, X, O, [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    )
    np.testing.assert_allclose(result["force"], [6, 0, 0])
    np.testing.assert_allclose(result["moment"], [0, 9, -8])
    with pytest.raises(ValueError, match="basis"):
        loads.section(m, "point:local", P, X, O, -np.eye(3))


def test_history_and_sweep(tmp_path):
    a, b = bar(), bar(2.0)
    b.point_data["CF"][0, 2] = -2
    rows = list(loads.balance([(0, a), (1, b)], "cell:S", P, X, O, "RF", "CF"))
    path = tmp_path / "balance.csv"
    loads.export(path, rows)
    with path.open() as file:
        first, last = csv.DictReader(file)
    for k, v in first.items():
        if k.startswith("residual"):
            assert float(v) == pytest.approx(0)
    assert float(last["residual_Fz"]) == -2
    data = loads.sweep(a, "cell:S", [P, (1.6, 0, 0)], (0, 1, 0))
    np.testing.assert_allclose(
        data, [[0, 24, 0, 0, 0, 36, -24], [1.2, 48, 0, 0, 0, 72, -48]], atol=1e-12
    )


def test_unsupported():
    m = bar()
    m.cell_data["global:cell_id"] = [np.array([92, 17])]
    m.cell_data["S"][0][0, 0] = np.nan
    assert loads.section(m, "cell:S", P, X)["unsupported"] == [92]
    with pytest.raises(ValueError, match="92"):
        list(loads.balance([(0, m)], "cell:S", P, X, O, "RF", "CF"))


def test_panel(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.study_report_dock import StudyReportDock
    from PySide6.QtWidgets import QDialog, QFileDialog

    s = Session()
    s.add(bar(), "bar")
    dock = StudyReportDock(s)
    qtbot.addWidget(dock)
    panel = dock.section_tab
    s.find("node", 2)
    panel.pick()
    assert panel.about.text() == "1.0 0.0 0.0"
    panel.run("cut")
    assert "Supported area 6" in panel.status.text()
    panel.run("path")
    assert panel.findChild(QDialog)
    path = tmp_path / "history.csv"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a: (str(path), ""))
    panel.run("balance")
    assert "residual_Mx" in path.read_text()


@pytest.mark.parametrize(
    "kind,indices,area",
    [
        ("tetra", [0, 1, 2, 4], 0.125),
        ("wedge", [0, 1, 2, 4, 5, 6], 0.5),
        ("pyramid", [0, 1, 3, 2, 4], 0.25),
    ],
)
def test_mixed_section(kind, indices, area):
    m = mio.Mesh(
        mio.box(dims=(1, 1, 1)).points,
        [("line", np.array([[0, 4]])), (kind, np.array([indices]))],
        cell_data={"S": [np.zeros((1, 6)), np.ones((1, 6))]},
    )
    r = loads.section(m, "cell:S", [0, 0, 0.5], [0, 0, 1])
    assert r["area"] == pytest.approx(area)
    np.testing.assert_allclose(r["force"], [area] * 3)
    assert r["unsupported"] == [1]
