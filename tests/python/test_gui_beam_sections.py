import math

import pytest
from meshioplusplus_gui import beam_sections as bs
from meshioplusplus_gui.laminate import Layup


def test_rectangle_and_circle_match_closed_forms():
    p = bs.section_properties(bs.profile("rect", b=2.0, h=6.0))
    assert p["area"] == pytest.approx(12)
    assert p["iyy"] == pytest.approx(2 * 6**3 / 12)
    assert p["izz"] == pytest.approx(6 * 2**3 / 12)
    c = bs.section_properties(bs.profile("circle", d=2.0))
    assert c["iyy"] == pytest.approx(math.pi / 4, rel=5e-3)


def test_hollow_sections_subtract_the_hole():
    o, h = bs.profile("box", b=4.0, h=4.0, t=0.5)
    p = bs.section_properties(o, h)
    assert p["area"] == pytest.approx(16 - 9)
    assert p["iyy"] == pytest.approx((4**4 - 3**4) / 12)
    o, h = bs.profile("tube", d=4.0, t=0.5)
    assert bs.section_properties(o, h)["area"] == pytest.approx(
        math.pi * (4 - 2.25), rel=5e-3
    )


def test_i_beam_centroid_and_offset_shape():
    p = bs.section_properties(bs.profile("i", b=2.0, h=4.0, tf=0.5, tw=0.4))
    assert p["area"] == pytest.approx(2 * 2 * 0.5 + 3 * 0.4)
    assert p["centroid"] == pytest.approx((0, 0), abs=1e-12)
    # an L-shape has a tilted principal axis and a clockwise outline works too
    ell = [(0, 0), (3, 0), (3, 1), (1, 1), (1, 3), (0, 3)]
    a = bs.section_properties(bs.profile("custom", points=ell))
    b = bs.section_properties(bs.profile("custom", points=ell[::-1]))
    assert a["area"] == pytest.approx(5) and b["area"] == pytest.approx(5)
    assert abs(a["principal_angle"]) == pytest.approx(45, abs=1e-6)
    assert a["i1"] > a["i2"]


def test_bad_profiles_raise():
    with pytest.raises(ValueError):
        bs.profile("tube", d=2.0, t=1.5)
    with pytest.raises(ValueError):
        bs.profile("custom", points=[(0, 0), (1, 1)])
    with pytest.raises(ValueError):
        bs.profile("nope")


def test_stack_report_rows_mass_and_drops():
    lay = Layup([(0, 0.1), (45, 0.2), (90, 0.1)], dict(E1=100, E2=10, G12=5, nu12=0.3))
    r = bs.stack_report(lay, density=2.0, drops=[1])
    assert r["thickness"] == pytest.approx(0.4)
    assert r["mass_per_area"] == pytest.approx(0.8)
    assert r["rows"][0][3] == pytest.approx(-0.2) and r["rows"][2][4] == pytest.approx(
        0.2
    )
    assert r["thickness_after_drop"] == pytest.approx(0.2)
    with pytest.raises(ValueError):
        bs.stack_report(lay, drops=[5])


def test_beam_section_dock_computes_and_reports_errors():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    QApplication.instance() or QApplication([])
    dock = BeamSectionDock(QMainWindow())
    dock.dims.setText("b=2 h=6")
    assert dock.compute()["area"] == pytest.approx(12)
    dock.kind.setCurrentText("tube")
    dock.dims.setText("d=2 t=1.5")
    assert dock.compute() is None and "Cannot compute" in dock.report.text()
    dock.kind.setCurrentText("box")
    assert dock.compute()["area"] > 0
    assert len(dock.outline.loops) == 2


def test_chain_frames_transport_and_flag_twists():
    pts = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]]
    r = bs.chain_frames(pts, None)
    assert r["flags"] == [] and all(abs(t) < 1e-9 for t in r["twist"])
    t, u, side = r["frames"][1]
    assert t @ u == pytest.approx(0)
    assert side == pytest.approx(__import__("numpy").cross(t, u))
    r = bs.chain_frames([[0, 0, 0], [1, 0, 0], [2, 0, 0]], [[0, 0, 1], [0, 1, 0]])
    assert r["flags"] == [(1, "twist of -90.0 deg")]
    r = bs.chain_frames([[0, 0, 0], [1, 0, 0], [0, 0, 0]], None)
    assert (1, "reversed member") in r["flags"]
    r = bs.chain_frames([[0, 0, 0], [0, 0, 0], [1, 0, 0]], None)
    assert (0, "zero-length member") in r["flags"]
    with pytest.raises(ValueError):
        bs.chain_frames([[0, 0, 0]], None)


def test_shell_surfaces_follow_the_offset_and_thickness():
    pts = [[0, 0, 0], [1, 0, 0]]
    nrm = [[0, 0, 1], [0, 0, 1]]
    mid = bs.shell_surfaces(pts, nrm, 0.2)
    assert mid["top"][0][2] == pytest.approx(0.1)
    assert mid["bottom"][1][2] == pytest.approx(-0.1)
    top = bs.shell_surfaces(pts, nrm, [0.2, 0.4], "top")
    # reference on top: the mid-plane sits half a thickness below it
    assert top["middle"][:, 2] == pytest.approx([-0.1, -0.2])
    assert top["top"][:, 2] == pytest.approx([0.0, 0.0])
    assert bs.shell_surfaces(pts, nrm, 1.0, 0.25)["shift"] == pytest.approx(
        [0.25, 0.25]
    )
    for bad in (
        {"thickness": 0.0},
        {"thickness": 1, "offset": "side"},
        {"thickness": 1, "offset": 0.9},
    ):
        with pytest.raises(ValueError):
            bs.shell_surfaces(pts, nrm, **bad)


def test_reverse_patch_stops_at_disconnected_cells():
    cells = [(0, 1, 2), (1, 2, 3), (10, 11, 12)]
    assert bs.reverse_patch(cells, 0) == [0, 1]
    assert bs.reverse_patch(cells, 2) == [2]


def test_release_checks_find_mechanisms():
    members = {
        "m1": (1, 2, set(), {"rz"}),
        "m2": (2, 3, {"rz"}, set()),
        "m3": (3, 4, set(), {"ux"}),
        "m4": (4, 5, {"ux"}, {"ux"}),
        "m5": (5, 6, set(DOFS_ALL), set()),
    }
    rows = bs.check_releases(members)
    assert (2, "every member releases rz: hinge mechanism") in rows
    assert ("m4", "both ends release ux") in rows
    assert ("m5", "an end releases every degree of freedom") in rows
    assert not any(r[0] == 3 for r in rows)
    assert (2, "every member releases rz: hinge mechanism") not in bs.check_releases(
        members, {2: {"rz"}}
    )
    with pytest.raises(ValueError):
        bs.check_releases({"x": (1, 2, {"qq"}, set())})


DOFS_ALL = bs.DOFS


def test_beam_dock_checks_releases():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    QApplication.instance() or QApplication([])
    host = QMainWindow()
    dock = BeamSectionDock(host)
    rows = dock.check_releases()
    assert rows == [(2, "every member releases rz: hinge mechanism")]
    assert "hinge mechanism" in dock.report.text()
    dock.members.setPlainText("m1 1 2 - qq")
    assert dock.check_releases() is None and "Cannot check" in dock.report.text()
    dock.members.setPlainText("bad line")
    assert dock.check_releases() is None


def test_beam_dock_propagates_frames_and_places_shell_surfaces():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    QApplication.instance() or QApplication([])
    host = QMainWindow()
    dock = BeamSectionDock(host)
    assert dock.check_chain()["flags"] == [] and "member 3" in dock.report.text()
    dock.chain.setPlainText("0 0 0\n1 0 0\n0 0 0")
    assert (1, "reversed member") in dock.check_chain()["flags"]
    dock.chain.setPlainText("0 0 0")
    assert dock.check_chain() is None and "Cannot propagate" in dock.report.text()
    r = dock.check_shell()
    assert r["top"][0][2] == pytest.approx(0.005)
    dock.shell_text.setText("0.01 top")
    assert dock.check_shell()["top"][0][2] == pytest.approx(0.0)
    dock.shell_text.setText("0.01 0.25")
    assert dock.check_shell()["shift"][0] == pytest.approx(0.0025)
    dock.shell_text.setText("0 middle")
    assert dock.check_shell() is None and "Cannot place" in dock.report.text()


def test_frame_overlay_and_dock_draw():
    import numpy as np

    pts = [[0, 0, 0], [2, 0, 0], [2, 0, 0]]
    r = bs.chain_frames(pts, None)
    verts, segs = bs.frame_overlay(pts, r["frames"], 0.5)
    assert len(segs) == 3 and verts[2] == pytest.approx([1, 0, 0])
    assert np.allclose(verts[3], [1, 0, 1])  # up axis, 0.5 * length 2


def test_beam_dock_draws_the_frames_through_the_scene():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    QApplication.instance() or QApplication([])
    seen = []

    class Host(QMainWindow):
        class scene:  # noqa: N801
            @staticmethod
            def show_overlay_lines(v, s, color=None):
                seen.append((len(v), len(s)))
                return len(s)

    host = Host()
    dock = BeamSectionDock(host)
    assert dock.draw_chain() == 9 and seen == [(15, 9)]
    dock.chain.setPlainText("0 0 0")
    assert dock.draw_chain() is None


def test_shell_overlay_draws_top_bottom_and_posts():
    import numpy as np

    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]])
    n = bs.vertex_normals(pts, [[0, 1, 2, 3]])
    assert n == pytest.approx(np.tile([0, 0, 1], (4, 1)))
    verts, segs = bs.shell_overlay(pts, [[0, 1, 2, 3]], 0.2, "middle")
    assert len(verts) == 8 and len(segs) == 4 * 2 + 4
    assert verts[0][2] == pytest.approx(0.1) and verts[4][2] == pytest.approx(-0.1)
    assert segs.max() < len(verts)
    with pytest.raises(ValueError):
        bs.shell_overlay(pts, [], 0.2)


def test_beam_dock_draws_the_shell_on_the_active_model():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])
    seen = []

    class Host(QMainWindow):
        session = Session()

        class scene:  # noqa: N801
            @staticmethod
            def show_overlay_lines(v, s, color=None):
                seen.append((len(v), len(s)))
                return len(s)

    host = Host()
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]])
    host.session.add(mio.Mesh(pts, [("quad", np.array([[0, 1, 2, 3]]))]), "plate")
    dock = BeamSectionDock(host)
    assert dock.draw_shell() == 12 and seen == [(8, 12)]
    dock.shell_text.setText("-1 middle")
    assert dock.draw_shell() is None and "Cannot draw the shell" in dock.report.text()


def test_session_reverses_a_connected_shell_patch_and_previews_it():
    import numpy as np
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [5, 5, 0], [6, 5, 0], [5, 6, 0.0]]
    )
    mesh = mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [0, 2, 3], [4, 5, 6]]))])
    s = Session()
    s.add(mesh, "shell")
    assert s.reverse_shell_patch(0, preview=True) == dict(cells=[0, 1], count=2)
    assert s.documents["shell"].mesh.cells[0].data.tolist()[0] == [0, 1, 2]
    rep = s.reverse_shell_patch(1)
    assert rep["count"] == 2
    data = s.documents["shell"].mesh.cells[0].data.tolist()
    assert data == [[2, 1, 0], [3, 2, 0], [4, 5, 6]]
    s.undo()
    assert s.documents["shell"].mesh.cells[0].data.tolist()[0] == [0, 1, 2]
    with pytest.raises(ValueError):
        s.reverse_shell_patch(99)


def test_beam_dock_previews_and_reverses_a_patch():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])

    class Host(QMainWindow):
        session = Session()

    host = Host()
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]])
    host.session.add(
        mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [0, 2, 3]]))]), "p"
    )
    dock = BeamSectionDock(host)
    assert (
        dock.reverse_patch(True)["count"] == 2 and "Would reverse" in dock.report.text()
    )
    assert dock.reverse_patch(False)["count"] == 2 and "Reversed" in dock.report.text()
    dock.seed.setText("7")
    assert dock.reverse_patch(True) is None and "Cannot reverse" in dock.report.text()
    dock.seed.setText("x")
    assert dock.reverse_patch(True) is None


def test_seed_follows_the_last_click():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [9, 9, 0], [10, 9, 0], [9, 10, 0.0]]
    )
    assert bs.nearest_face(pts, [[0, 1, 2], [3, 4, 5]], [9.2, 9.2, 0]) == 1
    with pytest.raises(ValueError):
        bs.nearest_face(pts, [], [0, 0, 0])

    class Host(QMainWindow):
        session = Session()

        class scene:  # noqa: N801
            last_pick_position = None

    host = Host()
    host.session.add(
        mio.Mesh(
            pts,
            [
                ("line", np.array([[0, 1]])),
                ("triangle", np.array([[0, 1, 2], [3, 4, 5]])),
            ],
        ),
        "m",
    )
    dock = BeamSectionDock(host)
    assert dock.use_picked_seed() is None and "Click a point" in dock.report.text()
    Host.scene.last_pick_position = (9.1, 9.1, 0.0)
    assert dock.use_picked_seed() == 2 and dock.seed.text() == "2"  # line is cell 0
    assert dock.reverse_patch(True)["cells"] == [2]


def test_order_chain_follows_one_open_path_and_rejects_the_rest():
    import pytest
    from meshioplusplus_gui.beam_sections import order_chain

    assert order_chain([(2, 1), (1, 0), (3, 2)]) == [0, 1, 2, 3]
    with pytest.raises(ValueError, match="joins 3"):
        order_chain([(0, 1), (0, 2), (0, 3)])
    with pytest.raises(ValueError, match="closed loop"):
        order_chain([(0, 1), (1, 2), (2, 0)])
    with pytest.raises(ValueError, match="more than one"):
        order_chain([(0, 1), (2, 3)])
    with pytest.raises(ValueError, match="no line cells"):
        order_chain([])


def test_dock_takes_the_chain_from_the_models_line_cells():
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.beam_section_dock import BeamSectionDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])

    class Host(QMainWindow):
        session = Session()

    host = Host()
    pts = np.array([[0, 0, 0], [0, 2, 0], [1, 0, 0], [2, 0, 0.0]])
    lines = np.array([[3, 2], [2, 0], [0, 1]])
    host.session.add(mio.Mesh(pts, [("line", lines)]), "frame")
    dock = BeamSectionDock(host)
    r = dock.load_chain()
    assert len(r["frames"]) == 3
    assert dock.chain.toPlainText().splitlines()[0] == "0 2 0"
    host.session.add(
        mio.Mesh(pts, [("line", np.array([[0, 1], [0, 2], [0, 3]]))]), "star"
    )
    assert dock.load_chain() is None and "Cannot take" in dock.report.text()
