"""Size-field editor over the active document."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402
from meshioplusplus_gui.size_field import Source  # noqa: E402


def _mesh():
    pts = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 2, 0.0]])
    return mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))])


def test_session_evaluates_and_attaches():
    s = Session()
    s.add(_mesh(), "m")
    rep = s.evaluate_size_field([Source([0, 0, 0], 0.1)], 1.0)
    assert rep["minimum"] == pytest.approx(0.1)
    assert rep["maximum"] <= 1.0 and rep["gradation"] > 1.0 and rep["cells"] > 0
    assert "size_field" not in s.documents["m"].mesh.point_data
    s.evaluate_size_field([Source([0, 0, 0], 0.1)], 1.0, attach=True)
    assert len(s.documents["m"].mesh.point_data["size_field"]) == 4
    s.undo()
    assert "size_field" not in s.documents["m"].mesh.point_data


def test_dock(qtbot):
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SizeFieldDock(win)
    assert dock.evaluate() is None and "Cannot evaluate" in dock.status.text()
    dock.a.setText("nonsense")
    assert dock.add_source() is None and "Invalid" in dock.status.text()
    dock.a.setText("0 0")
    dock.kind.setCurrentText("line")
    assert dock.add_source() is not None and dock.table.rowCount() == 1
    win.session.add(_mesh(), "m")
    dock.attach.setChecked(True)
    rep = dock.evaluate()
    assert rep and "gradation" in dock.status.text()
    assert "size_field" in win.session.documents["m"].mesh.point_data
    dock.clear()
    assert dock.table.rowCount() == 0


def test_sources_are_marked_in_the_viewport(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.size_field import LineSource, Source, source_segments
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    pts, segs = source_segments(
        [Source([0, 0], 0.1, radius=2), LineSource([0, 0], [1, 1], 0.1)]
    )
    assert pts.shape == (8, 3) and len(segs) == 4
    assert pts[1] == pytest.approx([2, 0, 0])  # the arm is the radius
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SizeFieldDock(win)
    assert dock.show_sources() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    assert dock.show_sources() == 0 and "Add a source" in dock.status.text()
    dock.a.setText("0 0 0")
    dock.add_source()
    assert dock.show_sources() == 3 and len(win.scene._overlay_actors) == 1


def test_refine_to_the_size_field(qtbot):
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    s.add(_mesh(), "m")
    near = [Source([0, 0, 0], 0.3, radius=0.5, growth=1.5)]
    rep = s.refine_to_size_field(near, 3.0, max_cycles=2)
    assert rep["after"] > rep["before"] == 2 and rep["history"]
    assert len(s.documents["m"].mesh.cells[0].data) == rep["after"]
    s.undo()
    assert len(s.documents["m"].mesh.cells[0].data) == 2
    # A field coarser than the mesh refines nothing and leaves no edit.
    none = s.refine_to_size_field([Source([0, 0, 0], 9.0)], 9.0)
    assert none["history"] == [] and none["after"] == 2
    # The cell cap stops the loop.
    capped = s.refine_to_size_field(near, 3.0, max_cells=3)
    assert capped["history"] == []
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SizeFieldDock(win)
    assert dock.refine() is None and "Cannot refine" in dock.status.text()
    win.session.add(_mesh(), "m")
    dock.sources.append(Source([0, 0, 0], 0.3, radius=0.5, growth=1.5))
    dock.background.setValue(3.0)
    assert dock.refine()["after"] > 2 and "Refined 2 ->" in dock.status.text()
    dock.sources[:] = [Source([0, 0, 0], 99.0)]
    dock.background.setValue(99.0)
    assert dock.refine()["history"] == []
    assert "already meets" in dock.status.text()


def _grid(n=14):
    xs, ys = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n))
    pts = np.column_stack([xs.ravel(), ys.ravel(), np.zeros(n * n)])
    tris = []
    for j in range(n - 1):
        for i in range(n - 1):
            a = j * n + i
            tris += [[a, a + 1, a + n], [a + 1, a + n + 1, a + n]]
    return mio.Mesh(pts, [("triangle", np.array(tris))])


def test_coarsen_to_the_size_field(qtbot):
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    s.add(_grid(), "g")
    n0 = len(s.documents["g"].mesh.cells[0].data)
    rep = s.coarsen_to_size_field([Source([0, 0, 0], 0.5)], 0.5)
    assert rep["before"] == n0 and 4 <= rep["after"] < n0
    assert len(s.documents["g"].mesh.cells[0].data) == rep["after"]
    s.undo()
    assert len(s.documents["g"].mesh.cells[0].data) == n0
    # A field finer than the mesh leaves it alone.
    fine = s.coarsen_to_size_field([Source([0, 0, 0], 0.001)], 0.001)
    assert fine["after"] == fine["before"] == n0
    quads = Session()
    quads.add(mio.Mesh(_mesh().points, [("quad", np.array([[0, 1, 3, 2]]))]), "q")
    with pytest.raises(ValueError):
        quads.coarsen_to_size_field([], 1.0)
    solid = Session()
    cube = mio.box(dims=(5, 5, 5), cell_type="tetra")
    solid.add(cube, "cube")
    n3 = len(cube.cells[0].data)
    rep3 = solid.coarsen_to_size_field([Source([0, 0, 0], 0.5)], 0.5)
    assert rep3["before"] == n3 and 4 <= rep3["after"] < n3
    assert solid.documents["cube"].mesh.cells[0].type == "tetra"
    solid.undo()
    keep = solid.coarsen_to_size_field([Source([0, 0, 0], 0.01)], 0.01)
    assert keep["after"] == keep["before"] == n3
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SizeFieldDock(win)
    assert dock.coarsen() is None and "Cannot coarsen" in dock.status.text()
    win.session.add(_grid(), "g")
    dock.background.setValue(0.5)
    assert dock.coarsen()["after"] < n0 and "Coarsened" in dock.status.text()
    dock.background.setValue(0.001)
    dock.coarsen()
    assert "already as coarse" in dock.status.text()


def test_remesh_to_the_size_field(qtbot):
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    s.add(_grid(), "g")
    n0 = len(s.documents["g"].mesh.cells[0].data)
    rep = s.remesh_to_size_field([Source([0, 0, 0], 0.5)], 0.5)
    assert rep["before"] == n0 and rep["after"] != n0 and rep["target"] >= 4
    s.undo()
    assert len(s.documents["g"].mesh.cells[0].data) == n0
    quads = Session()
    quads.add(mio.Mesh(_mesh().points, [("quad", np.array([[0, 1, 3, 2]]))]), "q")
    with pytest.raises(ValueError):
        quads.remesh_to_size_field([], 1.0)
    solid = Session()
    solid.add(mio.box(dims=(5, 5, 5), cell_type="tetra"), "cube")
    rep3 = solid.remesh_to_size_field([Source([0, 0, 0], 0.5)], 0.5)
    assert rep3["after"] > 0
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SizeFieldDock(win)
    assert dock.remesh() is None and "Cannot remesh" in dock.status.text()
    win.session.add(_grid(), "g")
    dock.background.setValue(0.5)
    assert dock.remesh() is not None and "Remeshed" in dock.status.text()


def test_source_points_from_a_click(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.scene = SimpleNamespace(last_pick_position=None)
    dock = SizeFieldDock(win)
    assert dock.use_picked(dock.a) is None and "Click a point" in dock.status.text()
    win.scene.last_pick_position = (1.5, 2.0, -3.0)
    dock.use_picked(dock.b)
    assert dock.b.text() == "1.5 2 -3"
    dock.kind.setCurrentText("line")
    dock.use_picked(dock.a)
    src = dock.add_source()
    assert src is not None and len(dock.sources) == 1


def test_a_source_is_added_at_the_last_click_in_one_step(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.scene = SimpleNamespace(last_pick_position=None)
    dock = SizeFieldDock(win)
    assert dock.add_source_at_click() is None and "Click a point" in dock.status.text()
    assert dock.sources == []
    win.scene.last_pick_position = (1.0, 2.0, 3.0)
    dock.size.setValue(0.25)
    src = dock.add_source_at_click()
    assert src is not None and len(dock.sources) == 1
    assert list(src.point) == [1.0, 2.0, 3.0] and src.size == 0.25
    dock.kind.setCurrentText("line")
    assert dock.add_source_at_click() is None and "both ends" in dock.status.text()
    assert len(dock.sources) == 1


def test_size_map_is_written_for_a_mesher(qtbot, tmp_path):
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    m = _mesh()
    m.point_data["other"] = np.arange(4.0)
    s.add(m, "m")
    out = tmp_path / "sizes.mesh"
    rep = s.export_size_field(out, [Source([0, 0, 0], 0.1)], 1.0)
    assert rep["minimum"] == pytest.approx(0.1) and rep["maximum"] <= 1.0
    assert out.exists() and (tmp_path / "sizes.sol").exists()
    back = mio.medit.read(str(out), sol=True)
    sol = [v for k, v in back.point_data.items() if "sol" in k]
    assert len(sol) == 1  # only the size field, not "other"
    assert np.asarray(sol[0]).ravel() == pytest.approx(
        s.evaluate_size_field([Source([0, 0, 0], 0.1)], 1.0)["sizes"]
    )
    assert set(s.documents["m"].mesh.point_data) == {"other"}  # untouched
    with pytest.raises(ValueError):
        s.export_size_field(tmp_path / "x.vtu", [], 1.0)
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = s
    dock = SizeFieldDock(win)
    assert dock.export_map() is None and "Enter" in dock.status.text()
    dock.export_path.setText(str(tmp_path / "d.mesh"))
    assert dock.export_map()["sol"].endswith("d.sol")
    assert "Wrote" in dock.status.text()
    dock.export_path.setText(str(tmp_path / "d.vtu"))
    assert dock.export_map() is None and "Cannot export" in dock.status.text()
