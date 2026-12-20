"""Offline tutorials follow the model, not the input device."""

import pytest

pytest.importorskip("meshioplusplus_gui")
tu = pytest.importorskip("meshioplusplus_gui.tutorials")
from meshioplusplus_gui.session import Session  # noqa: E402


def test_steps_complete_in_order_from_any_input_path():
    s = Session()
    p = tu.start("repair", s)
    assert p.update(s) == 1 and p.current.text == "Clean the mesh"
    s.execute("mesh = mio.clean(mesh)")  # console, ribbon or shortcut: same log
    assert p.update(s) == 2
    assert not p.finished
    s.define_selection("free", target="element", ids=[0])
    assert p.update(s) == 3 and p.finished and p.current is None


def test_progress_resumes_and_blocked_hint():
    s = Session()
    p = tu.Progress(next(t for t in tu.TUTORIALS if t.key == "plate"), 1)
    assert p.blocked(s) == "Open the plate first"
    again = tu.Progress.from_dict(p.to_dict())
    assert again.done == 1 and again.tutorial.key == "plate"
    assert tu.Progress.from_dict(dict(key="plate", done=99)).done == 3
    assert tu.keyboard_path(again) == ["style", "measure"]


def test_disposable_data_is_removed_and_sensor_needs_no_fixture():
    s = Session()
    s.add(tu.TUTORIALS[0].make_fixture(), "mine")
    tu.start("plate", s)
    tu.start("sensor", s)
    assert tu.remove_tutorial_data(s) == ["tutorial-plate"] and "mine" in s.documents


def test_log_conditions_and_unknown_tutorial():
    s = Session()
    assert not tu.holds("log:clean", s)
    s.record("mesh = mio.clean(mesh)")
    assert tu.holds("log:clean", s)
    with pytest.raises(StopIteration):
        tu.start("nope", s)


def test_tutorial_dock_follows_the_session(qtbot):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.tutorial_dock import TutorialDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = TutorialDock(win)
    dock.choice.setCurrentIndex(1)  # repair
    dock.start()
    assert dock.steps.count() == 3 and dock.steps.item(0).text().startswith("✔")
    assert dock.hint.text() == "Clean the mesh"
    win.session.execute("mesh = mio.clean(mesh)")  # any route updates it
    assert dock.steps.item(1).text().startswith("✔")
    assert dock.cleanup() == ["tutorial-repair"]
    assert "Removed 1" in dock.hint.text()


def test_steps_ignore_unrelated_state_and_preserve_user_data():
    s = Session()
    s.add(tu.TUTORIALS[0].make_fixture(), "tutorial-user")
    s.record("print('clean measure color_by')")
    p = tu.start("plate", s)
    assert p.update(s) == 1
    s.activate("tutorial-user")
    s.set_view(color_by="part:block")
    assert p.update(s) == 1 and "Activate" in p.blocked(s)
    assert tu.remove_tutorial_data(s) == ["tutorial-plate"]
    assert s.active == "tutorial-user"
    p = tu.start("sensor", s)
    assert p.update(s) == 0
    tu.sensor_example(s, p)
    assert p.update(s) == 1
    s.document().histories.append(dict(observed=True))
    assert p.update(s) == 1


@pytest.mark.parametrize("theme", ["light", "dark", "high_contrast"])
def test_all_tutorials_by_command_and_model_state(qtbot, theme):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt

    win = MainWindow()
    qtbot.addWidget(win)
    win.set_theme(theme)
    dock = win.tutorial_dock
    session = win.session
    for i, tutorial in enumerate(tu.TUTORIALS):
        dock.choice.setCurrentIndex(i)
        dock.start_button.click()
        p = dock.progress
        assert all(step.command in win.commands for step in tutorial.steps)
        if tutorial.key == "plate":
            session.execute("session.set_view(color_by='part:block')")
            assert p.done == 2 and session.document().view.color_by == "part:block"
            session.measure_nodes("distance", [0, 1])
            assert session.dimensions[-1].kind == "distance"
        elif tutorial.key == "repair":
            qtbot.keyClick(dock.command_button, Qt.Key_Space)
            qtbot.waitUntil(lambda: p.done == 2, timeout=5000)
            assert session.document().history.current.operation == "clean"
            session.define_selection("free", target="element", ids=[0])
            assert session.selection_sets["free"].document == session.active
        elif tutorial.key == "heat":
            session.new_problem("linear_elasticity")
            assert p.done == 1
            session.new_problem("steady_heat")
            assert p.done == 2
            win.commands["preflight"].trigger()
            assert win.problem_dock.last_issues
        else:
            assert p.done == 0
            dock.example_button.click()
            assert p.done == 1
            dock.example_button.click()
            assert p.done == 2
            assert session.document().histories[0]["values"] == [300, 301, 302]
            dock.example_button.click()
            assert session.document().histories[-1]["observed"]
        assert p.finished and dock.hint.text() == "Tutorial complete"
        assert all(dock.steps.item(k).text().startswith("✔") for k in range(3))
        dock.clean_button.click()
        assert not session.documents
