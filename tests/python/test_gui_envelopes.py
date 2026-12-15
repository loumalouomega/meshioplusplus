"""Governing cases, missing intervals and navigation from the result dock."""

import importlib.util
from types import SimpleNamespace

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")


def _mesh(values, reverse=False):
    points = np.array([[0.0, 0.0, 0.0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    cells = np.array([[0, 1, 2], [2, 1, 3]])
    order = np.arange(4)[::-1] if reverse else np.arange(4)
    if reverse:
        cells = 3 - cells[::-1]
    return mio.Mesh(
        points[order],
        [("triangle", cells)],
        point_data={
            "T": np.asarray(values, dtype=float)[order],
            "global:node_id": order + 10,
        },
        cell_data={"global:cell_id": [np.array([6, 5] if reverse else [5, 6])]},
    )


def _session():
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_mesh([-8, 0, 5, np.nan]), "A")
    s.add(_mesh([8, 10, np.nan, np.nan], True), "B")
    s.set_view(color_by="point:T")
    return s


def test_reordered_cases_and_ties():
    s = _session()
    result = s.envelope(
        "point:T", documents=["A", "B"], document="A", show="signed_peak", limit=5
    )
    data = result.mesh.point_data
    np.testing.assert_allclose(data["T_signed_peak"], [-8, 10, 5, np.nan])
    np.testing.assert_array_equal(data["T_signed_peak_source"], [1, 2, 1, 0])
    np.testing.assert_array_equal(data["T_samples"], [2, 2, 1, 0])
    np.testing.assert_array_equal(data["T_above_limit"], [1, 1, 0, 0])
    assert s.governing_source(10, "signed_peak")["name"] == "A"
    with pytest.raises(ValueError, match="No governing"):
        s.governing_source(13)
    s.governing_source(11, open_source=True)
    assert s.active == "B" and s.last_result["id"] == 11
    assert not result.view.visible


def test_reordered_cell_components():
    s = _session()
    for name, values in [("A", [1, -3]), ("B", [6, -7])]:
        s.documents[name].mesh.cell_data["U"] = [np.column_stack((values, [10, 20]))]
    result = s.envelope("cell:U", component="x", document="A", documents=["A", "B"])
    np.testing.assert_array_equal(result.mesh.cell_data["U_x_minimum"][0], [-7, -3])
    assert s.governing_source(5, "minimum")["name"] == "B"


class _Series(list):
    @property
    def times(self):
        return [t for t, _ in self]


def test_irregular_series_threshold_crossings_and_jump():
    s = _session()
    case = s.documents["A"]
    case.series = _Series(
        [
            (0.0, case.mesh),
            (2.0, s.documents["B"].mesh),
            (6.0, _mesh([0, 0, 9, np.nan])),
        ]
    )
    result = s.envelope("point:T", document="A", limit=5.0)
    data = result.mesh.point_data
    assert data["T_first_above"][1] == 1
    assert data["T_duration_above"][1] == 3
    assert data["T_observed_duration"][1] == 6
    assert data["T_observed_duration"][2] == 0
    assert data["T_maximum_time"][2] == 6
    assert np.isnan(data["T_maximum_time"][3])
    assert case.step == 0
    s.governing_source(11, open_source=True)
    assert case.step == 1 and s.active == "A"


@pytest.mark.parametrize(
    "problem", ["duplicate", "coordinates", "connectivity", "nonmonotonic", "cancel"]
)
def test_failed_envelope_is_atomic(problem):
    s = _session()
    a, b = s.documents.values()
    a.series = _Series([(0, a.mesh), (1, b.mesh)])
    if problem == "duplicate":
        b.mesh.point_data["global:node_id"][:] = 11
    elif problem == "coordinates":
        b.mesh.points[1, 0] += 1
    elif problem == "connectivity":
        b.mesh.cells[0].data[0, 0] = 0
    elif problem == "nonmonotonic":
        a.series[1] = (0, b.mesh)
    else:
        s.subscribe(lambda event, name: s.cancel() if event == "progress" else None)
    with pytest.raises(mio.CancelledError if problem == "cancel" else ValueError):
        s.envelope("point:T", document="A", limit=1)
    assert list(s.documents) == ["A", "B"] and a.view.visible and b.view.visible


def test_project_retains_case_map(tmp_path):
    s = _session()
    s.envelope("point:T", documents=["A", "B"])
    s.save_project(str(tmp_path / "study"))
    restored = type(s)()
    restored.open_project(str(tmp_path / "study"))
    assert restored.governing_source(11, open_source=True)["name"] == "B"
    assert restored.active == "B"


def test_changed_source_refuses_navigation():
    s = _session()
    result = s.envelope("point:T", documents=["A", "B"])
    s.documents["B"].mesh.point_data["T"][:] = 4
    with pytest.raises(ValueError, match="source value changed"):
        s.governing_source(11, open_source=True)
    assert s.document() is result and result.view.visible


@pytest.mark.skipif(
    importlib.util.find_spec("pytestqt") is None, reason="pytest-qt is not installed"
)
def test_envelope_dock(qtbot):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    w._confirm_discard = lambda: True
    for doc in _session().documents.values():
        w.session.add(doc.mesh, doc.name)
    w.session.set_view(color_by="point:T")
    w.commands["envelope"].trigger()
    d = w.envelope_dock
    d.refresh()
    d.limit.setText("nan")
    d.compute()
    assert "finite" in d.notice.text()
    d.limit.setText("5")
    d.compute()
    qtbot.waitUntil(lambda: not w._busy)
    assert w.session.document().envelope_info
    assert d.ranking.count() == 3
    d.pick(SimpleNamespace(document=w.session.active, point_id=10))
    assert "Source 2" in d.notice.text()
    d.open_source()
    qtbot.waitUntil(lambda: not w._busy)
    assert w.session.active == "B"
    d.return_to_envelope()
    assert w.session.document().envelope_info and w.session.document().view.visible
    d.focus_entity(d.ranking.item(0))
    assert w.session.last_result["id"] == 11
