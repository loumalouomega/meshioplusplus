"""Seam search and sewing for surface preparation."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _seamed():
    """Two triangles whose shared edge is duplicated 1e-7 apart."""
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 0, 1e-7], [0, 1, 1e-7], [1, 1, 0.0]]
    )
    m = mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [3, 5, 4]]))])
    m.point_data["id"] = np.arange(6.0)
    return m


def test_find_and_sew():
    s = Session()
    s.add(_seamed(), "m")
    assert len(s.find_seams(1e-9)) == 0
    assert [(a, b) for a, b, _ in s.find_seams(1e-6)] == [(1, 3), (2, 4)]
    rep = s.sew_document(1e-6)
    assert rep == dict(merged=2, dropped_cells=0, nodes=4)
    mesh = s.documents["m"].mesh
    assert len(mesh.points) == 4 and len(mesh.point_data["id"]) == 4
    assert np.asarray(mesh.cells[0].data).max() == 3
    s.undo()
    assert len(s.documents["m"].mesh.points) == 6
    assert s.sew_document(1e-12)["merged"] == 0


def test_collapsed_cells_are_dropped():
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1e-8, 0], [0, 1, 0.0]])
    m = mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [0, 1, 3]]))])
    m.cell_data["c"] = [np.array([1.0, 2.0])]
    s = Session()
    s.add(m, "m")
    rep = s.sew_document(1e-6)
    assert rep["merged"] == 1 and rep["dropped_cells"] == 1
    mesh = s.documents["m"].mesh
    assert np.asarray(mesh.cells[0].data).shape == (1, 3)
    assert list(mesh.cell_data["c"][0]) == [2.0]
    pts = np.array([[0, 0, 0], [1e-9, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    m = mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [1, 2, 3]]))])
    m.cell_data["c"] = [np.array([1.0, 2.0])]
    s.add(m, "n")
    rep = s.sew_document(1e-6, document="n")
    assert rep["dropped_cells"] == 1
    m2 = mio.Mesh(
        np.array([[0, 0, 0], [1e-9, 0, 0], [1, 0, 0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    s.add(m2, "o")
    assert s.sew_document(1e-6, document="o") == dict(
        merged=1, dropped_cells=1, nodes=2
    )


def test_dock(qtbot):
    from meshioplusplus_gui.ui.idealisation_dock import IdealisationDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = IdealisationDock(win)
    assert dock.find() is None and "Cannot search" in dock.status.text()
    assert dock.sew() is None and "Cannot sew" in dock.status.text()
    assert dock.check_thin() is True and "shell candidate" in dock.status.text()
    dock.thickness.setValue(30.0)
    assert dock.check_thin() is False
    win.session.add(_seamed(), "m")
    assert len(dock.find()) == 2 and dock.table.rowCount() == 2
    assert dock.sew()["merged"] == 2 and "Merged 2" in dock.status.text()


def _face(z):
    pts = np.array([[0, 0, z], [1, 0, z], [0, 1, z], [1, 1, z]], float)
    return mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))])


def test_midsurface_of_matched_faces():
    s = Session()
    s.add(_face(1.0), "top")
    s.add(_face(0.0), "bottom")
    r = s.extract_midsurface("top", "bottom")
    mesh = r["document"].mesh
    assert np.asarray(mesh.points)[:, 2] == pytest.approx([0.5] * 4)
    assert list(mesh.point_data["thickness"]) == pytest.approx([1.0] * 4)
    assert r["mean"] == pytest.approx(1.0)
    s.add(_seamed(), "other")
    with pytest.raises(ValueError, match="matching points"):
        s.extract_midsurface("top", "other")
    shifted = _face(0.0)
    shifted.cells[0].data[:] = [[0, 1, 3], [0, 3, 2]]
    s.add(shifted, "shifted")
    with pytest.raises(ValueError, match="connectivity"):
        s.extract_midsurface("top", "shifted")


def test_dock_extracts(qtbot):
    from meshioplusplus_gui.ui.idealisation_dock import IdealisationDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = IdealisationDock(win)
    assert dock.extract() is None and "Cannot extract" in dock.status.text()
    win.session.add(_face(2.0), "t")
    win.session.add(_face(0.0), "b")
    assert dock.refresh() == ["b", "t"]
    assert dock.top.currentText() != dock.bottom.currentText()
    dock.top.setCurrentText("t")
    dock.bottom.setCurrentText("b")
    assert dock.extract()["maximum"] == pytest.approx(2.0)
    assert "midsurface" in win.session.documents


def test_dock_selects_cells_at_seams(qtbot):
    from meshioplusplus_gui.ui.idealisation_dock import IdealisationDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = IdealisationDock(win)
    assert dock.select_seams() is None
    win.session.add(_seamed(), "m")
    dock.tolerance.setValue(1e-9)
    assert dock.select_seams() == [] and "No seams" in dock.status.text()
    dock.tolerance.setValue(1e-6)
    assert dock.select_seams() == [0, 1] and "selected 2 cell(s)" in dock.status.text()


def test_midsurface_of_unmatched_faces_pairs_nearest_nodes():
    s = Session()
    s.add(_face(1.0), "top")
    pts = np.array([[0.01, 0, 0], [1, 0.01, 0], [0, 1, 0], [1, 1, 0], [0.5, 0.5, 0.0]])
    s.add(
        mio.Mesh(pts, [("triangle", np.array([[0, 1, 4], [1, 3, 4], [3, 2, 4]]))]),
        "low",
    )
    with pytest.raises(ValueError, match="matching points"):
        s.extract_midsurface("top", "low")
    r = s.extract_midsurface("top", "low", nearest=True)
    mesh = r["document"].mesh
    assert len(mesh.points) == 4 and np.asarray(mesh.points)[:, 2] == pytest.approx(
        [0.5] * 4
    )
    assert r["minimum"] == pytest.approx(1.0, abs=1e-3)
    assert mesh.cells[0].data.tolist() == [[0, 1, 2], [1, 3, 2]]  # the top face's cells


def test_dock_nearest_option(qtbot):
    from meshioplusplus_gui.ui.idealisation_dock import IdealisationDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = IdealisationDock(win)
    win.session.add(_face(1.0), "t")
    win.session.add(_seamed(), "b")
    dock.refresh()
    dock.top.setCurrentText("t")
    dock.bottom.setCurrentText("b")
    assert dock.extract() is None and "matching points" in dock.status.text()
    dock.nearest.setChecked(True)
    assert dock.extract() is not None
    dock.nearest.setChecked(False)
    dock.to_surface.setChecked(True)
    res = dock.extract()
    assert res is not None and res["minimum"] >= 0.0


def test_closest_point_on_a_surface_beats_the_closest_node():
    from meshioplusplus_gui.idealisation import closest_on_triangles

    tri = np.array([[[0, 0, 0], [10, 0, 0], [0, 10, 0.0]]])
    pts = np.array([[2, 2, 1], [-1, -1, 0], [12, 0, 0], [5, 6, 3.0]])
    near, dist = closest_on_triangles(pts, tri)
    assert near[0].tolist() == pytest.approx([2, 2, 0]) and dist[0] == pytest.approx(1)
    assert near[1].tolist() == pytest.approx([0, 0, 0])  # a vertex
    assert near[2].tolist() == pytest.approx([10, 0, 0])
    assert near[3].tolist() == pytest.approx([4.5, 5.5, 0])  # the hypotenuse
    with pytest.raises(ValueError):
        closest_on_triangles(pts, np.zeros((0, 3, 3)))


def test_midsurface_thickness_to_the_other_surface():
    big = mio.Mesh(
        np.array([[0, 0, 0], [10, 0, 0], [0, 10, 0.0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    small = mio.Mesh(
        np.array([[2, 2, 1], [3, 2, 1], [2, 3, 1.0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    s = Session()
    s.add(small, "top")
    s.add(big, "bottom")
    by_node = s.extract_midsurface("top", "bottom", name="n", nearest=True)
    by_surface = s.extract_midsurface("top", "bottom", name="s", surface=True)
    assert by_surface["minimum"] == pytest.approx(1.0)
    assert by_surface["maximum"] == pytest.approx(1.0)
    assert by_node["mean"] > 2.0  # the nearest node is a corner far away
