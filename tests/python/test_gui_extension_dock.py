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


def test_workspace_preview_and_form(qtbot, tmp_path):
    import runpy

    from meshioplusplus_gui.ui.extension_dock import ExtensionDock
    from PySide6.QtWidgets import QDoubleSpinBox, QLabel, QMainWindow, QPushButton

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = ExtensionDock(win)
    path, _ = dock.write_example(tmp_path)
    build = runpy.run_path(path)["build"]
    reg = dock.registry
    example = reg.load(build)
    example.enabled = False
    example.workspace_changes = ("Show tools panel",)
    reg.register(
        DesktopExtension(
            "alpha",
            "1",
            commands={"example_extension.scale": print},
            shortcuts={"Ctrl+Alt+S": "other"},
        )
    )
    dock.refresh()
    dock.table.selectRow(1)
    assert not example.enabled
    assert "Show tools panel" in dock.preview.text()
    assert "also owned by alpha" in dock.preview.text()
    assert "Ctrl+Alt+S shared by alpha" in dock.preview.text()
    assert dock.table.item(1, 6).text() == "PySide6"
    assert dock.table.item(1, 7).text() == path
    assert "factory + registration" in dock.table.item(1, 8).text()
    assert reg.startup_ms[example.name] >= 0
    assert dock.set_enabled(True)
    form = example.docks["example_extension.form"](win)
    form.findChild(QDoubleSpinBox).setValue(2.5)
    button = form.findChild(QPushButton)
    assert not button.icon().isNull()
    button.click()
    assert "[2.5, 5.0, 7.5]" in [label.text() for label in form.findChildren(QLabel)]
    dock.set_enabled(False)
    assert [ext.name for ext in reg.active_extensions()] == ["alpha"]
    assert dock.status.text() == "No conflicts"


def test_reopen_saved_settings(qtbot, tmp_path):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.extension_dock import ExtensionDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = ExtensionDock(win)
    assert dock.reopen_safe() is None
    reg = dock.registry
    reg.register(_ext("first", {"Ctrl+K": "run"}))
    reg.register(_ext("second", {"Ctrl+K": "other"}, False))
    stored = {"first": {"k": 2}, "second": {"k": 3}, "absent": {"tags": ["x"]}}
    reg.load_project_plugin_settings(stored)
    win.session.save_project(str(tmp_path / "study"))
    reg.stored_settings["first"] = {"k": 99}
    safe = dock.reopen_safe()
    assert safe is not None, dock.status.text()
    assert safe.extensions.safe_mode
    assert safe.extensions.load(lambda: pytest.fail("factory executed")) is None
    assert safe.extensions.stored_settings == stored
    assert reg.stored_settings["first"]["k"] == 99
    safe.close()
    win.session.open_project(str(tmp_path / "study"))
    assert reg.stored_settings == stored
