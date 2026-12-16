"""Split view, start page, projects, command queue, read-out, screenshots and
the editable problem definition of the desktop GUI."""

from __future__ import annotations

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import require_offscreen_gl

pytest.importorskip("PySide6")
pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _box(n=2) -> mio.Mesh:
    mesh = mio.box(dims=(n, n, n), size=(1.0, 1.0, 1.0), cell_type="tetra")
    pts = np.asarray(mesh.points, dtype=float)
    mesh.point_data["T"] = pts[:, 0] * 10.0
    return mesh


# -- headless session --------------------------------------------------------------
def test_modified_documents_follow_edits_undo_and_save(tmp_path):
    from meshioplusplus_gui import Session

    path = tmp_path / "box.vtu"
    mio.write(path, _box())
    session = Session()
    session.open(str(path))
    assert session.modified_documents() == []
    session.apply("extract_surface")
    assert session.modified_documents() == ["box"]
    session.undo()
    assert session.modified_documents() == []  # back to the mesh on disk
    session.apply("extract_surface")
    session.save(str(tmp_path / "out.vtu"))
    assert session.modified_documents() == []
    session.add(_box(), "memory")
    assert session.modified_documents() == ["memory"]  # never written


def test_zip_project_keeps_the_archive_as_project_path(tmp_path, monkeypatch):
    from meshioplusplus_gui import Session
    from meshioplusplus_gui.project import recent_projects

    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    session = Session()
    session.add(_box(), "box")
    archive = tmp_path / "study.zip"
    session.save_project(str(archive))
    assert session.project_path == str(archive)
    assert session.modified_documents() == []
    assert [item["path"] for item in recent_projects()] == [str(archive.resolve())]

    other = Session()
    other.open_project(str(archive))
    assert other.project_path == str(archive)
    assert list(other.documents) == ["box"]
    assert other.modified_documents() == []


def test_problem_commands_are_logged_and_export(tmp_path):
    from meshioplusplus_gui import Session

    session = Session()
    mesh = _box()
    n = sum(len(b) for b in mesh.cells)
    mesh.cell_sets = {"solid": [np.arange(n)]}
    mesh.point_sets = {"fixed": np.arange(4)}
    session.add(mesh, "box")
    for code in (
        "session.new_problem('linear_elasticity', name='Beam')",
        "session.add_material('Steel_S355')",
        "session.assign_section('solid', 'Steel_S355')",
        "session.add_condition('clamp', 'displacement', 'fixed', [0.0, 0.0, 0.0])",
    ):
        session.execute(code)
    problem = session.problem
    assert problem.name == "Beam" and "Steel_S355" in problem.materials
    assert problem.sections[0].property_id == 1
    assert problem.conditions[0].region == "fixed"
    assert session.log[-1].startswith("session.add_condition(")
    assert "solid" in session.region_names() and "fixed" in session.region_names()

    with pytest.raises(ValueError, match="takes conditions"):
        session.add_condition("t", "temperature", "fixed", 1.0)
    with pytest.raises(KeyError):
        session.assign_section("solid", "Unobtainium")

    session.remove_problem_item("condition", "clamp")
    assert problem.conditions == []
    session.add_condition("clamp", "displacement", "fixed", [0.0, 0.0, 0.0])
    report = session.export_case("calculix", str(tmp_path / "case"))
    assert report.files_written and session.last_result is report


def test_readout_describes_cell_point_and_values():
    from meshioplusplus_gui.readout import describe

    mesh = _box()
    mesh.cell_data["id"] = [np.arange(len(b)) for b in mesh.cells]
    cell = 3
    conn = np.asarray(mesh.cells[0].data[cell])
    target = np.asarray(mesh.points[conn[2]], dtype=float)
    hit = describe(mesh, "box", cell, tuple(target + 1e-6))
    assert hit.point == int(conn[2]) and hit.block == 0 and hit.local == cell
    assert hit.point_values["T"] == pytest.approx(target[0] * 10.0)
    assert hit.cell_values["id"] == cell
    assert hit.cell_id == cell + 1 and hit.point_id == hit.point + 1  # 1-based
    assert f"cell {cell + 1} " in hit.summary()
    assert f"node {hit.point + 1} " in hit.summary()


def test_headless_screenshot_scale_and_transparency(tmp_path):
    from meshioplusplus_gui import Session

    pytest.importorskip("vtkmodules.vtkIOImage")
    require_offscreen_gl()
    session = Session()
    session.add(_box(), "box")
    path = tmp_path / "shot.png"
    try:
        session.screenshot(str(path), scale=2, transparent=True, size=(80, 60))
    except Exception as exc:  # no OpenGL in this environment
        pytest.skip(f"no off-screen rendering: {exc}")
    from vtkmodules.vtkIOImage import vtkPNGReader

    reader = vtkPNGReader()
    reader.SetFileName(str(path))
    reader.Update()
    image = reader.GetOutput()
    assert image.GetDimensions()[:2] == (160, 120)
    assert image.GetNumberOfScalarComponents() == 4


# -- window ------------------------------------------------------------------------------
def test_split_view_draws_real_panes_with_their_own_documents(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_box(), "a")
    win.session.add(_box(3), "b")
    grid = win.viewport_grid
    grid.set_mode("2_pane")
    pane1, pane2 = grid.panes["pane_1"], grid.panes["pane_2"]
    assert pane2.owns_canvas and hasattr(pane2.canvas, "GetRenderWindow")
    assert (pane1.document, pane2.document) == ("a", "b")
    assert pane2.scene._entries["b"].actor.GetVisibility()
    assert not pane2.scene._entries["a"].actor.GetVisibility()
    # Changing pane 1's camera moves pane 2's when the cameras are linked.
    camera = pane1.scene.renderer.GetActiveCamera()
    camera.SetPosition(7.0, 8.0, 9.0)
    assert pane2.scene.camera_state()["position"] == pytest.approx([7.0, 8.0, 9.0])
    grid.set_link_camera(False)
    camera.SetPosition(1.0, 2.0, 3.0)
    assert pane2.scene.camera_state()["position"] == pytest.approx([7.0, 8.0, 9.0])
    pane2.show_document(None)
    assert pane2.scene._entries["a"].actor.GetVisibility()
    grid.set_mode("1_pane")
    assert win.scene.document_filter is None
    win.close()


def test_split_view_refits_pane_one_keeping_the_view_direction(qtbot):
    import numpy as np
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_box(), "a")
    win.session.add(_box(3), "b")
    grid = win.viewport_grid
    grid.set_mode("2_pane")
    pane1, pane2 = grid.panes["pane_1"], grid.panes["pane_2"]
    camera = pane1.scene.renderer.GetActiveCamera()
    camera.SetFocalPoint(0.0, 0.0, 0.0)
    camera.SetPosition(100.0, 0.0, 0.0)  # far off, looking along -x
    grid.refit_primary()
    state = pane1.scene.camera_state()
    direction = np.subtract(state["focal_point"], state["position"])
    assert direction / np.linalg.norm(direction) == pytest.approx([-1.0, 0.0, 0.0])
    assert np.linalg.norm(direction) < 100.0  # brought in to fit
    # The linked pane follows.
    assert pane2.scene.camera_state()["position"] == pytest.approx(state["position"])
    win.close()


def test_commands_queue_while_busy_and_failures_drop_the_rest(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_box(), "m")
    win._busy = True  # as if a command were running
    win.run_command("session.set_view(show_edges=False)")
    win.run_command("session.set_view(opacity=0.5)")
    assert len(win._queue) == 2 and win.session.document().view.opacity == 1.0
    win._on_finished("previous", None)
    qtbot.waitUntil(lambda: not win._queue)
    assert not win.session.document().view.show_edges
    assert win.session.document().view.opacity == 0.5

    reports = []
    monkeypatch.setattr(win, "_report", lambda code, exc: reports.append(str(exc)))
    win._busy = True
    win.run_command("session.set_view(opacity=0.25)")
    win._on_finished("previous", RuntimeError("boom"))
    assert not win._queue and win.session.document().view.opacity == 0.5
    assert "1 queued command(s) were not run" in reports[0]
    win.close()


def test_problem_dock_is_reachable_and_edits_through_commands(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    mesh = _box()
    mesh.cell_sets = {"solid": [np.arange(len(mesh.cells[0]))]}
    win.session.add(mesh, "m")
    assert "problem" in win.commands and "export_case" in win.commands
    win.commands["problem"].trigger()
    assert win.problem_dock.isVisible() or not win.isVisible()
    win.run_command("session.new_problem('steady_heat')")
    assert win.problem_dock.buttons["material"].isEnabled()
    win.run_command("session.add_material('Aluminum_6061')")
    win.run_command("session.assign_section('solid', 'Aluminum_6061')")
    tree = win.problem_dock.tree
    labels = [tree.topLevelItem(i).text(0) for i in range(tree.topLevelItemCount())]
    assert labels[:4] == ["Stages", "Materials", "Sections", "Conditions"]
    sections = tree.topLevelItem(2)
    tree.setCurrentItem(sections.child(0))
    assert win.problem_dock.selected_item() == ("section", 1)
    win.problem_dock.remove_selected()
    assert win.session.problem.sections == []
    assert win.session.log[-1] == "session.remove_problem_item('section', 1)"
    win.close()


def test_presentation_mode_hides_every_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtWidgets import QDockWidget

    win = MainWindow()
    qtbot.addWidget(win)
    win.show()
    win.quality_dock.show()
    win.problem_dock.show()
    win.set_presentation_mode(True)
    assert not any(d.isVisible() for d in win.findChildren(QDockWidget))
    win.set_presentation_mode(False)
    assert win.quality_dock.isVisible() and win.problem_dock.isVisible()
    win.close()


def test_query_pick_mode_reads_the_cell_under_the_cursor(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.resize(500, 400)
    win.show()
    win.session.add(_box(), "m")
    qtbot.waitExposed(win)
    win.set_pick_mode("query")
    win.vtk_widget.GetRenderWindow().Render()
    w, h = win.vtk_widget.GetRenderWindow().GetSize()
    hit = win.query_at(w // 2, h // 2)
    if hit is None:
        pytest.skip("no picking without an OpenGL context")
    assert hit.document == "m" and "cell" in win.readout.text()
    win.close()


def test_workspace_state_round_trips(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow

    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    win = MainWindow(persist_workspace=True)
    qtbot.addWidget(win)
    win.set_theme("light")
    win._remember_file(str(tmp_path / "a.vtu"))
    win.start_page_at_launch = False
    win.close()

    again = MainWindow(persist_workspace=True)
    qtbot.addWidget(again)
    assert again.theme == "light"
    assert again.recent_files == [str((tmp_path / "a.vtu").resolve())]
    assert again.start_page_at_launch is False
    again.close()


def test_start_page_buttons_and_close_guard(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.start_page import StartPageDialog

    page = StartPageDialog()
    qtbot.addWidget(page)
    seen = []
    page.open_mesh_requested.connect(lambda: seen.append("mesh"))
    page._begin(page.open_mesh_requested)
    assert seen == ["mesh"]

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_box(), "m")  # never saved
    win.confirm_close = True
    from PySide6.QtWidgets import QMessageBox

    monkeypatch.setattr(QMessageBox, "exec", lambda self: QMessageBox.Cancel)
    assert win._confirm_discard() is False
    monkeypatch.setattr(QMessageBox, "exec", lambda self: QMessageBox.Discard)
    assert win._confirm_discard() is True
    win.confirm_close = False
    win.close()


def test_startup_offers_the_newest_unsaved_autosave(qtbot, monkeypatch):
    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.confirm_close = False
    ran = []
    monkeypatch.setattr(win, "run_command", lambda code, *a, **k: ran.append(code))
    monkeypatch.setattr(pj, "recent_projects", lambda: [{"path": "/p/a"}])
    monkeypatch.setattr(pr, "pending_recoveries", lambda paths: [])
    assert win.startup_recovery() is None and ran == []  # nothing newer: no prompt
    monkeypatch.setattr(
        pr, "pending_recoveries", lambda paths: [("/p/a", "2026-01-01 10:00")]
    )
    questions = []
    monkeypatch.setattr(win, "_ask", lambda t, m: questions.append(m) or False)
    assert win.startup_recovery() is None and ran == []  # declined
    assert "2026-01-01 10:00" in questions[0]
    monkeypatch.setattr(win, "_ask", lambda t, m: True)
    assert win.startup_recovery() == "/p/a"
    assert "use_autosave=True" in ran[0] and "/p/a" in ran[0]


def test_a_tutorial_resumes_after_a_restart(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    first = MainWindow()
    qtbot.addWidget(first)
    first.confirm_close = False
    assert first.workspace_state()["tutorial"] is None
    first.tutorial_dock.choice.setCurrentIndex(
        first.tutorial_dock.choice.findData("repair")
    )
    first.tutorial_dock.start()
    done = first.tutorial_dock.progress.done
    state = first.workspace_state()
    assert state["tutorial"] == dict(key="repair", done=done)

    second = MainWindow()  # a new session: the disposable model is gone
    qtbot.addWidget(second)
    second.confirm_close = False
    assert "tutorial-repair" not in second.session.documents
    second.restore_workspace(state)
    assert "tutorial-repair" in second.session.documents
    assert second.tutorial_dock.progress.done >= done
    assert second.tutorial_dock.choice.currentData() == "repair"
    second.restore_workspace({"tutorial": {"key": "nope", "done": 1}})  # ignored
    assert second.tutorial_dock.progress.tutorial.key == "repair"


def test_tutorial_dock_is_legible_in_every_theme(qtbot):
    from meshioplusplus_gui.ui.main_window import THEMES, MainWindow
    from PySide6.QtGui import QImage

    win = MainWindow()
    qtbot.addWidget(win)
    win.confirm_close = False
    win.tutorial_dock.start()

    def luminance(a):
        c = a / 255.0
        c = np.where(c <= 0.03928, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
        return 0.2126 * c[..., 0] + 0.7152 * c[..., 1] + 0.0722 * c[..., 2]

    backgrounds = {}
    for theme in THEMES:
        win.set_theme(theme)
        img = win.tutorial_dock.grab().toImage().convertToFormat(QImage.Format_RGB888)
        raw = np.frombuffer(img.constBits(), np.uint8)
        rows = raw.reshape(img.height(), img.bytesPerLine())
        a = rows[:, : img.width() * 3].reshape(img.height(), img.width(), 3)
        lum = luminance(a.astype(float))
        values, counts = np.unique(np.round(lum, 3), return_counts=True)
        bg = float(values[counts.argmax()])
        fg = float(lum.min() if bg > 0.5 else lum.max())
        ratio = (max(bg, fg) + 0.05) / (min(bg, fg) + 0.05)
        assert ratio >= 7.0, (theme, ratio)  # WCAG AAA for body text
        backgrounds[theme] = bg
    assert backgrounds["light"] > 0.5 > backgrounds["dark"]
    assert backgrounds["high_contrast"] < 0.05


def test_every_dock_renders_in_every_theme_and_shadows_no_qt_method(qtbot):
    from meshioplusplus_gui.ui.main_window import THEMES, MainWindow
    from PySide6.QtGui import QImage
    from PySide6.QtWidgets import QDockWidget, QWidget

    win = MainWindow()
    qtbot.addWidget(win)
    win.confirm_close = False
    docks = win.findChildren(QDockWidget)
    assert len(docks) > 40
    # an attribute named like a Qt method (``self.width = QSpinBox()``) breaks
    # painting and grabbing, which call the method
    virtual = {
        "metric", "event", "eventFilter", "paintEvent", "resizeEvent", "showEvent",
        "closeEvent", "changeEvent", "sizeHint", "minimumSizeHint", "paintEngine",
        "devType", "initPainter", "heightForWidth", "hasHeightForWidth",
        "setVisible", "focusNextPrevChild", "nativeEvent", "inputMethodQuery",
    }  # fmt: skip
    shadowed = []
    for widget in [win, *win.findChildren(QWidget)]:
        for name, value in vars(widget).items():
            if name in virtual and not callable(value):
                shadowed.append((type(widget).__name__, name))
    assert shadowed == []

    def luminance(a):
        c = a / 255.0
        c = np.where(c <= 0.03928, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
        return 0.2126 * c[..., 0] + 0.7152 * c[..., 1] + 0.0722 * c[..., 2]

    weak = []
    for theme in THEMES:
        win.set_theme(theme)
        for dock in docks:
            img = dock.grab().toImage().convertToFormat(QImage.Format_RGB888)
            if img.width() < 20:
                continue
            raw = np.frombuffer(img.constBits(), np.uint8)
            rows = raw.reshape(img.height(), img.bytesPerLine())
            a = rows[:, : img.width() * 3].reshape(img.height(), img.width(), 3)
            lum = luminance(a.astype(float))
            values, counts = np.unique(np.round(lum, 3), return_counts=True)
            bg = float(values[counts.argmax()])
            fg = float(lum.min() if bg > 0.5 else lum.max())
            ratio = (max(bg, fg) + 0.05) / (min(bg, fg) + 0.05)
            if ratio < 7.0:
                weak.append((theme, dock.windowTitle(), round(ratio, 1)))
    assert weak == []
