"""Refinement studies use the same physical surface, independent of numbering."""

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import convergence as cv  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402

import meshioplusplus as mio  # noqa: E402


def _cases(session):
    for n in (2, 4, 8):
        mesh = mio.box(dims=(n, n, 1), size=(1.0, 1.0, 1.0), cell_type="hexahedron")
        mesh.point_data["T"] = 1 + mesh.points[:, 1] + 0.4 / n**2
        doc = session.add(mesh, f"grid-{n}")
        yield doc, 1 / n, n / 10, n * 2


def test_surface_and_grid_order(qtbot, tmp_path):
    from meshioplusplus_gui.ui.study_report_dock import StudyReportDock

    session = Session()
    cases = list(_cases(session))
    support = cv.Support((0, 0, 0), (0, 0, 1))
    rows = cv.track(cases[::-1], support, "point:T", reference_area=1.1)
    assert [r["elements"] for r in rows] == [4, 16, 64]
    assert [r["lost_area"] for r in rows] == pytest.approx([0.1] * 3)
    assert rows[-1]["peak_MiB"] == 16 and rows[-1]["seconds"] == 0.8
    dock = StudyReportDock(session)
    qtbot.addWidget(dock)
    tab = dock.convergence_tab
    tab.axis.setText("0 0 1")
    for (_, size, time, peak), (_, h, t, m) in zip(tab.rows, cases):
        for widget, value in ((size, h), (time, t), (peak, m)):
            widget.setText(str(value))
    est = tab.compute()
    assert est is not None, tab.status.text()
    assert est.observed_order == pytest.approx(2)
    assert est.richardson_extrapolated == pytest.approx(1.5)
    assert dock.report.tables["Support coverage"][0]["area"] == pytest.approx(1)
    html = dock.export_html(tmp_path / "report.html").read_text()
    assert "data:image/png;base64" in html and "lost_area" in html
    tab.area.setText("1.2")
    tab.compute()
    assert "Check coverage" in dock.report.to_html()
    tab.tolerance.setText(".01")
    assert tab.compute().gci_fine is None
    assert "solver tolerance floor" in dock.report.to_html()
    tab.tolerance.setText("0")
    cases[-1][0].mesh.point_data["T"] += 0.1
    assert not tab.compute().valid
    html = dock.report.to_html()
    assert "oscillatory" in html and "gci_fine" not in html


def test_cylinder_area_and_loss():
    points = np.array(
        [
            [x, y, z]
            for z in (0.0, 1.0)
            for x, y in ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0))
        ]
    )
    cells = [[i, (i + 1) % 4, (i + 1) % 4 + 4, i + 4] for i in range(4)]
    support = cv.Support((0, 0, 0), (0, 0, 1), radius=1)
    cases = []
    session = Session()
    for i in range(3):
        mesh = mio.Mesh(
            points, [("quad", np.array(cells[: 4 - i]))], point_data={"u": points}
        )
        cases.append((session.add(mesh, "bore"), 0.5**i, None, None))
    rows = cv.track(cases, support, "point:u", "z")
    assert rows[0]["area"] == pytest.approx(4 * np.sqrt(2))
    assert rows[1]["coverage"] == pytest.approx(0.75)
    assert rows[2]["value"] == pytest.approx(0.5)
    assert rows[2]["lost_area"] == pytest.approx(2 * np.sqrt(2))
    with pytest.raises(ValueError, match="distinct"):
        cv.track([cases[0]] * 3, support, "point:u")


def test_diagnostics():
    sizes = [0.5, 0.3, 0.1]
    est, data = cv.diagnose(sizes, [1 + h * h for h in sizes])
    assert data["refinement"] == "unequal"
    assert est.observed_order == pytest.approx(2)
    for values in ([2, None, 1], [1, 1, 1], [1, 2, 4]):
        assert cv.diagnose(sizes, values)[0].gci_fine is None
    with pytest.raises(ValueError, match="uncertainty"):
        cv.diagnose(sizes, [1, 2, 3], -0.1)
