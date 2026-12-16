"""Section drawings of surface meshes."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import section_drawing as sd  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _cube():
    p = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], float)
    q = [
        [0, 1, 3, 2],
        [4, 6, 7, 5],
        [0, 4, 5, 1],
        [2, 3, 7, 6],
        [0, 2, 6, 4],
        [1, 5, 7, 3],
    ]
    return mio.Mesh(p, [("quad", np.array(q))])


def test_cube_section_is_a_unit_square():
    s = Session()
    s.add(_cube(), "cube")
    segs = s.section_view([0, 0, 0.5], [0, 0, 1])
    assert len(segs) == 4
    length = np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1)
    assert length == pytest.approx([1.0] * 4)
    assert len(s.section_view([0, 0, 5], [0, 0, 1])) == 0


def test_svg_is_deterministic_and_escaped():
    segs = np.array([[[0, 0], [1, 0]], [[1, 0], [1, 1]]], float)
    block = sd.title_block("A<B>&C", "1:1", "mm", "A")
    a, b = sd.to_svg(segs, block), sd.to_svg(segs, block)
    assert a == b and a.count("<line") == 2 and "A&lt;B&gt;&amp;C" in a


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SectionDock(win)
    assert dock.cut() is None and "Cannot cut" in dock.status.text()
    assert dock.export() is None
    win.session.add(_cube(), "cube")
    dock.origin.setText("0 0 0.5")
    assert len(dock.cut()) == 4
    assert dock.export() is None and "output file" in dock.status.text()
    dock.path.setText(str(tmp_path / "s.svg"))
    out = dock.export()
    assert out.read_text().count("<line") == 4
    dock.normal.setText("x")
    assert dock.cut() is None


def test_svg_dimensions(qapp, tmp_path):
    segs = np.array([[[0, 0], [3, 0]], [[3, 0], [3, 2]]], float)
    block = sd.title_block("t", "1:1", "mm", "A")
    plain = sd.to_svg(segs, block)
    dimmed = sd.to_svg(segs, block, dimensions=True)
    assert dimmed == sd.to_svg(segs, block, dimensions=True)
    assert plain.count("<line") == 2 and dimmed.count("<line") == 4
    assert ">3<" in dimmed and ">2<" in dimmed and 'stroke="blue"' not in plain
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    win.session = Session()
    win.session.add(_cube(), "cube")
    dock = SectionDock(win)
    dock.origin.setText("0 0 0.5")
    dock.cut()
    dock.dimensions.setChecked(True)
    dock.path.setText(str(tmp_path / "d.svg"))
    assert dock.export().read_text().count("<line") == 6


def test_loops_and_hatching(qapp, tmp_path):
    square = np.array(
        [[[0, 0], [2, 0]], [[2, 0], [2, 2]], [[2, 2], [0, 2]], [[0, 2], [0, 0]]], float
    )
    shuffled = square[[2, 0, 3, 1]][:, ::-1]  # other order, other direction
    rings = sd.loops(shuffled)
    assert len(rings) == 1 and len(rings[0]) == 4
    assert sd.loops(square[:3]) == []
    block = sd.title_block("t", "1:1", "mm", "A")
    plain = sd.to_svg(square, block)
    hatched = sd.to_svg(square, block, hatch_spacing=0.5)
    assert plain.count("<line") == 4 and hatched.count('stroke="gray"') >= 3
    assert hatched == sd.to_svg(square, block, hatch_spacing=0.5)
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    win.session = Session()
    win.session.add(_cube(), "cube")
    dock = SectionDock(win)
    dock.origin.setText("0 0 0.5")
    dock.cut()
    dock.hatch.setValue(0.25)
    dock.path.setText(str(tmp_path / "h.svg"))
    assert 'stroke="gray"' in dock.export().read_text()


def test_feature_dimensions(qapp, tmp_path):
    square = np.array(
        [[[0, 0], [2, 0]], [[2, 0], [2, 2]], [[2, 2], [0, 2]], [[0, 2], [0, 0]]], float
    )
    block = sd.title_block("t", "1:1", "mm", "A")
    svg = sd.to_svg(square, block, features=[([0, 0], [2, 2])])
    assert 'stroke="red"' in svg and ">2.82843<" in svg
    assert svg == sd.to_svg(square, block, features=[([0, 0], [2, 2])])
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    win.session = Session()
    win.session.add(_cube(), "cube")
    dock = SectionDock(win)
    dock.origin.setText("0 0 0.5")
    dock.cut()
    dock.path.setText(str(tmp_path / "f.svg"))
    dock.features.setPlainText("0 0 1")
    assert dock.export() is None and "Cannot read dimensions" in dock.status.text()
    dock.features.setPlainText("0 0 1 0")
    assert ">1<" in dock.export().read_text()


def test_plane_from_the_viewport(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SectionDock(win)
    assert dock.use_viewport_plane() is None and "Place a clip" in dock.status.text()
    win.session.add(_cube(), "cube")
    win.scene = Scene(win.session)
    assert dock.use_viewport_plane() is None
    win.scene.set_clip_plane((0, 0, 0.5), (0, 0, 1))
    assert dock.use_viewport_plane() is not None
    assert dock.origin.text() == "0 0 0.5" and dock.normal.text() == "0 0 1"
    assert len(dock.cut()) == 4


def test_dimension_points_snap_to_corners(qapp, tmp_path):
    square = np.array(
        [[[0, 0], [2, 0]], [[2, 0], [2, 2]], [[2, 2], [0, 2]], [[0, 2], [0, 0]]], float
    )
    v, d = sd.snap_to_vertices(square, [1.9, 0.1])
    assert v.tolist() == [2.0, 0.0] and d == pytest.approx(0.1414, abs=1e-3)
    with pytest.raises(ValueError):
        sd.snap_to_vertices(np.zeros((0, 2, 2)), [0, 0])
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    win.session = Session()
    win.session.add(_cube(), "cube")
    dock = SectionDock(win)
    dock.origin.setText("0 0 0.5")
    dock.cut()
    dock.path.setText(str(tmp_path / "s.svg"))
    dock.features.setPlainText("0.05 0.02 0.97 0.03")
    dock.snap.setChecked(True)
    assert ">1<" in dock.export().read_text()  # snapped to a unit edge


def test_clicks_become_dimension_points(qtbot):
    from meshioplusplus_gui.ui.section_dock import SectionDock
    from PySide6.QtWidgets import QMainWindow

    class Scene:
        last_pick_position = None

    class Host(QMainWindow):
        session = Session()
        scene = Scene()

    host = Host()
    qtbot.addWidget(host)
    host.session.add(_cube(), "cube")
    dock = SectionDock(host)
    assert dock.add_picked_point() is None and "Click a point" in dock.status.text()
    dock.origin.setText("0 0 0.5")
    dock.cut()
    u, v = sd.plane_basis([0, 0, 1])
    first = np.array([0.0, 0.0, 0.5]) + 0.02 * u + 0.01 * v
    second = np.array([0.0, 0.0, 0.5]) + 0.98 * u + 0.99 * v
    Scene.last_pick_position = first
    assert dock.add_picked_point() == pytest.approx([0.02, 0.01])
    Scene.last_pick_position = second
    dock.add_picked_point()
    rows = dock.features.toPlainText().splitlines()
    assert len(rows) == 1 and len(rows[0].split()) == 4  # two clicks, one dimension
    Scene.last_pick_position = first
    dock.add_picked_point()
    assert len(dock.features.toPlainText().splitlines()) == 2
    # snapping moves a click to the nearest section corner
    dock.features.setPlainText("")
    dock.snap.setChecked(True)
    xy = dock.add_picked_point()
    corners = {tuple(np.round(c, 6)) for c in dock.segments.reshape(-1, 2)}
    assert tuple(np.round(xy, 6)) in corners
    dock.normal.setText("0 0 0")
    assert dock.add_picked_point() is None and "plane" in dock.status.text()
