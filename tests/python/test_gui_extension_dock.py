"""Extension manager: conflicts, safe mode and absent plugins."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.automation import DesktopExtension  # noqa: E402


def _ext(name, keys, enabled=True):
    e = DesktopExtension(name, "1.0", enabled=enabled)
    e.shortcuts = keys
    return e


def test_dock(qtbot):
    from meshioplusplus_gui.ui.extension_dock import ExtensionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = ExtensionDock(win)
    assert "No conflicts" in dock.status.text()
    reg = win.extensions
    reg.register(_ext("alpha", {"Ctrl+K": "run"}))
    reg.register(_ext("beta", {"Ctrl+K": "stop"}, enabled=False))
    reg.load_project_plugin_settings({"gone": {"x": 1}, "alpha": {}})
    dock.refresh()
    assert dock.table.rowCount() == 2
    assert "absent extension(s): gone" in dock.status.text()
    assert (
        dock.set_enabled(True) is None and "Select an extension" in dock.status.text()
    )
    dock.table.selectRow(1)  # beta
    clash = dock.set_enabled(True)
    assert clash and clash[0][0] == "Ctrl+K"
    assert "Enabled beta, which claims keys already used: Ctrl+K (alpha, beta)" in (
        dock.status.text()
    )
    assert dock.table.item(1, 2).text() == "running"
    dock.set_enabled(False)
    assert dock.table.item(1, 2).text() == "disabled"
    dock.safe.setChecked(True)
    assert dock.table.item(0, 2).text() == "held by safe mode"
    assert reg.active_extensions() == []
    dock.safe.setChecked(False)
    assert dock.table.item(0, 2).text() == "running"


def test_dock_lists_commands_and_writes_an_example(qtbot, tmp_path):
    from meshioplusplus_gui.ui.extension_dock import ExtensionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = ExtensionDock(win)
    win.extensions.register(
        DesktopExtension("alpha", "1", commands={"alpha.go": print})
    )
    dock.refresh()
    assert dock.table.item(0, 4).text() == "alpha.go"
    written = dock.write_example(tmp_path)
    assert len(written) == 2 and all(os.path.exists(w) for w in written)
    dock.example_name.setText("bad name")
    assert dock.write_example(tmp_path) == [] and "valid" in dock.status.text()


def test_dock_check_runs_over_the_window_docks(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow(persist_workspace=False)
    qtbot.addWidget(win)
    win.show()
    dock = win.extension_dock
    rows = dock.check_docks()
    assert len(rows) > 10 and all(ok for _, ok, _ in rows), [
        r for r in rows if not r[1]
    ]
    assert "all open and close cleanly" in dock.status.text()


def test_dock_runs_the_kit_and_the_cancellation_check(qtbot):
    from meshioplusplus_gui.ui.extension_dock import ExtensionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = ExtensionDock(win)
    win.extensions.register(
        DesktopExtension("alpha", "1", commands={"alpha.go": print})
    )
    win.extensions.register(DesktopExtension("odd", "1", commands={"odd.go": 3}))
    dock.refresh()
    assert dock.run_kit() is None and "Select" in dock.status.text()
    dock.table.selectRow(0)
    rows = dock.run_kit()
    assert len(rows) == 6 and "6 of 6" in dock.status.text()
    dock.table.selectRow(1)
    dock.run_kit()
    assert (
        "5 of 6" in dock.status.text() and "commands are callable" in dock.status.text()
    )
    assert dock.check_cancellation() is True and "Passed" in dock.status.text()


def test_dock_runs_the_migration_and_event_checks(qtbot):
    from meshioplusplus_gui.ui.extension_dock import ExtensionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = ExtensionDock(win)
    win.extensions.register(DesktopExtension("alpha", "1"))
    win.extensions.stored_settings["alpha"] = {"level": 2, "tags": ["a"]}
    dock.refresh()
    assert dock.check_migration() is True and "Passed" in dock.status.text()
    dock.table.selectRow(0)
    assert dock.check_migration() is True
    assert dock.check_events() is True and "event(s)" in dock.status.text()
