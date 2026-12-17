"""Workspace presets, named layouts and reset on the real window (21.1)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


@pytest.fixture
def window(qtbot, tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow(persist_workspace=False)
    qtbot.addWidget(w)
    return w


def _shown(w):
    return {n for n, d in w._dock_widgets().items() if not d.isHidden()}


def test_presets_show_only_their_docks(window):
    from meshioplusplus_gui.workspace import PRESET_DOCKS

    window.show()
    shown = window.apply_workspace_preset("meshing")
    assert set(shown) == set(PRESET_DOCKS["meshing"]) == _shown(window)
    assert set(window.apply_workspace_preset("compact")) == {"documents_dock"}
    with pytest.raises(KeyError):
        window.apply_workspace_preset("nope")


def test_reset_restores_the_start_layout_without_touching_the_model(window):
    import numpy as np

    import meshioplusplus as mio

    window.show()
    window.session.add(mio.Mesh(np.zeros((1, 3)), []), "m")
    before = _shown(window)
    window.apply_workspace_preset("results")
    assert _shown(window) != before
    window.reset_layout()
    assert _shown(window) == before
    assert "m" in window.session.documents


def test_named_workspace_round_trip_and_menu(window):
    window.show()
    window.apply_workspace_preset("results")
    window.save_named_workspace("review")
    window.apply_workspace_preset("compact")
    assert window.load_named_workspace("review")
    assert "events_dock" in _shown(window)
    assert not window.load_named_workspace("missing")
    with pytest.raises(ValueError):
        window.save_named_workspace("  ")
    window._fill_workspace_menu()
    labels = [a.text() for a in window.workspace_menu.actions()]
    assert {"Compact", "Cad", "Meshing", "Results", "review", "Reset layout"} <= set(
        labels
    )


def test_shortcut_editor_reports_conflicts_and_persists(window):
    from meshioplusplus_gui.ui.i18n import load_workspace_prefs

    ed = window.edit_shortcuts(show=False)
    rows = {ed.table.item(r, 0).text(): r for r in range(ed.table.rowCount())}
    a, b = "reset", "frame"
    ed.table.item(rows[a], 2).setText("Ctrl+Alt+7")
    ed.table.item(rows[b], 2).setText("Ctrl+Alt+7")
    assert not ed.apply() and "Ctrl+Alt+7" in ed.notice.text()
    assert window.commands[a].shortcut().toString() != "Ctrl+Alt+7"
    ed.table.item(rows[b], 2).setText("Ctrl+Alt+8")
    assert ed.apply() and window.commands[b].shortcut().toString() == "Ctrl+Alt+8"
    ed.table.item(rows[a], 2).setText("Ctrl+Bogus+")
    assert not ed.apply() and "valid" in ed.notice.text()
    ed.table.item(rows[a], 2).setText(ed.defaults[a])
    ed.accept()
    assert load_workspace_prefs()["shortcuts"]["frame"] == "Ctrl+Alt+8"
    again = window.edit_shortcuts(show=False)
    assert window.commands["frame"].shortcut().toString() == "Ctrl+Alt+8"
    again.restore()
    assert window.commands["frame"].shortcut().toString() == again.defaults["frame"]


def test_diagnostic_bundle_has_no_model_data(window, tmp_path):
    import json
    import zipfile

    import numpy as np

    import meshioplusplus as mio

    window.session.add(mio.Mesh(np.zeros((3, 3)), []), "secret-part")
    window.session.record("session.open('/home/alice/jobs/secret-part.step')")
    dlg = window.show_diagnostics(show=False)
    text = dlg.preview.toPlainText()
    assert "secret-part" not in text and "alice" not in text
    assert json.loads(text)["documents"] == 1
    dlg.log_box.setChecked(True)
    assert "alice" not in dlg.preview.toPlainText()
    assert "<user>" in dlg.preview.toPlainText()
    out = dlg.save(str(tmp_path / "d.zip"))
    names = zipfile.ZipFile(out).namelist()
    assert names == ["bundle.json"]


def test_quick_access_strip_pins_reorders_resets_and_persists(window):
    bar = window.quick_bar
    names = lambda: [a for a in window.quick_workspace.quick_access]  # noqa: E731
    assert names() == ["open", "save", "capture"] and len(bar.actions()) == 3
    window.pin_command("series")
    assert names()[-1] == "series" and window.commands["series"] in bar.actions()
    window.move_pinned("series", -3)
    assert names()[0] == "series"
    window.unpin_command("series")
    assert "series" not in names() and len(bar.actions()) == 3
    with pytest.raises(KeyError):
        window.pin_command("no_such_command")
    # a stored identifier that no longer exists is skipped, not lost
    window.quick_workspace.quick_access.append("gone")
    window._rebuild_quick_access()
    assert len(bar.actions()) == 3 and "gone" in names()
    state = window.workspace_state()
    assert state["quick_access"][-1] == "gone"
    window.reset_quick_access()
    assert names() == ["open", "save", "capture"]
    window.restore_workspace({"quick_access": ["save", "open"]})
    assert names() == ["save", "open"]
    window._fill_quick_menu()
    assert any(a.isChecked() for a in window.quick_menu.actions())


def test_shortcut_conflicts_depend_on_the_focus_context(window):
    from meshioplusplus_gui.ui.i18n import load_workspace_prefs

    ed = window.edit_shortcuts(show=False)
    rows = {ed.table.item(r, 0).text(): r for r in range(ed.table.rowCount())}
    a, b = "reset", "frame"
    for cmd in (a, b):
        ed.table.item(rows[cmd], 2).setText("Ctrl+Alt+7")
    ed.table.item(rows[a], 3).setText("viewport")
    ed.table.item(rows[b], 3).setText("text")
    assert ed.conflicts() == []  # a viewport key and a text key never meet
    assert ed.apply()
    ed.table.item(rows[b], 3).setText("global")  # a global key meets every context
    clash = ed.conflicts()
    assert clash and {clash[0][1][1], clash[0][2][1]} == {a, b}
    assert not ed.apply() and "(global)" in ed.notice.text()
    ed.table.item(rows[b], 3).setText("viewport")  # same context, same key
    assert ed.conflicts()
    ed.table.item(rows[b], 3).setText("text")
    ed.table.item(rows[b], 2).setText(ed.defaults[b])
    ed.table.item(rows[a], 2).setText(ed.defaults[a])
    ed.table.item(rows[a], 3).setText("sketch")
    assert ed.apply()
    ed.accept()
    assert load_workspace_prefs()["shortcut_contexts"] == {
        "reset": "sketch",
        "frame": "text",
    }
    ed.restore()


def test_named_workspace_keeps_the_viewport_layout_and_splitters(window):
    from meshioplusplus_gui.ui.i18n import load_workspace_prefs

    window.show()
    grid = window.viewport_grid
    grid.set_mode("2_pane")
    grid.set_splitter_ratios([[0.25, 0.75]])
    window.save_named_workspace("wide")
    saved = load_workspace_prefs()["workspace_views"]["wide"]
    assert saved["mode"] == "2_pane" and len(saved["splitters"]) == 1
    grid.set_mode("1_pane")
    assert grid.splitter_ratios() == []
    assert window.load_named_workspace("wide")
    assert grid.layout_model.mode == "2_pane"
    (ratio,) = grid.splitter_ratios()
    assert sum(ratio) == pytest.approx(1.0) and ratio[0] < ratio[1]
    grid.set_splitter_ratios([[1.0]])  # a stale entry is ignored
    grid.set_splitter_ratios([])


def test_portable_layout_preview_and_reset(window):
    import json

    from meshioplusplus_gui.ui.workspace_profiles import (
        GroupEditor,
        portable,
        restore,
        review,
    )
    from PySide6.QtCore import Qt

    ribbon = window.ribbon
    editor = GroupEditor(ribbon)
    editor.groups.item(0).setCheckState(Qt.Unchecked)
    hidden = editor.hidden()
    ribbon.set_hidden_groups(hidden)
    ribbon.tabs.setCurrentIndex(2)
    data = json.loads(json.dumps(portable(window)))
    data["view"]["quick_access"].append("missing-provider")
    assert "missing-provider" in review(window, data)
    assert "missing-provider" not in window.quick_workspace.quick_access
    editor.reset()
    assert not editor.hidden()
    window.reset_layout()
    assert not ribbon.groups[hidden[0]].isHidden()
    restore(window, data["view"])
    assert ribbon.groups[hidden[0]].isHidden()
    assert ribbon.tabs.currentIndex() == 2
    assert "missing-provider" in window.quick_workspace.quick_access
    data["view"]["splitters"] = [[float("nan")]]
    with pytest.raises(ValueError):
        review(window, data)


def test_keyboard_ribbon_travel(window, qtbot):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QToolButton

    window.show()
    tabs = window.ribbon.tabs
    tabs.setFocus()
    qtbot.keyClick(tabs, Qt.Key_Down)
    first = window.focusWidget()
    assert isinstance(first, QToolButton)
    qtbot.keyClick(first, Qt.Key_Right)
    assert window.focusWidget() != first
    qtbot.keyClick(window.focusWidget(), Qt.Key_Up)
    assert window.focusWidget() == tabs


def test_last_workspace_restores_groups_and_compact_mode(window):
    ribbon = window.ribbon
    key = next(iter(ribbon.groups))
    ribbon.set_hidden_groups([key])
    ribbon.tabs.setCurrentIndex(2)
    ribbon.compact.setChecked(True)
    prefs = window.workspace_state()
    window.reset_layout()
    window.restore_workspace(prefs)
    assert ribbon.compact.isChecked()
    assert ribbon.tabs.currentIndex() == 2 and ribbon.groups[key].isHidden()
    assert ribbon.prerequisites["save"] == "open"


def test_quick_editor_reorders_without_mutating_the_window(window):
    from meshioplusplus_gui.ui.workspace_profiles import QuickEditor

    window.quick_workspace.quick_access = ["open", "missing"]
    dialog = QuickEditor(window)
    dialog.search.setText("series")
    dialog.pin()
    dialog.pin()
    dialog.move(-1)
    assert dialog.keys() == ["open", "series", "missing"]
    dialog.unpin()
    assert dialog.keys() == ["open", "missing"]
    assert window.quick_workspace.quick_access == ["open", "missing"]


def test_task_menus_keep_shared_commands_and_collapsed_settings(window):
    from meshioplusplus_gui.ui.ribbon import PAGES
    from PySide6.QtWidgets import QToolButton

    for page, key in (
        ("Results", "events"),
        ("Solve", "load functions"),
        ("Mesh", "size field"),
        ("CAD", "sketch"),
        ("Tools", "workflow_tools"),
        ("Results", "events"),
    ):
        window.ribbon.tabs.setCurrentIndex(list(PAGES).index(page))
        action = window.commands[key]
        assert action in window.ribbon.panels.menu().actions()
        assert not action.icon().isNull()
        window._sync_commands(None)
    dock = window.events_dock
    button = next(
        b
        for b in dock.findChildren(QToolButton, "toolSection")
        if "Crossings" in b.text()
    )
    assert not button.isChecked() and not dock.hysteresis.isVisibleTo(dock)
    button.click()
    assert dock.hysteresis.isVisibleTo(dock)
    dock.hysteresis.setValue(2.5)
    button.click()
    assert dock.hysteresis.value() == 2.5 and not dock.hysteresis.isVisibleTo(dock)
    assert dock.find.isVisibleTo(dock)


def test_calculator_chooser_keeps_values(window):
    dock = window.workflow_dock
    assert dock.chooser.count() == dock.tabs.count()
    dock.chooser.setCurrentIndex(3)
    assert dock.tabs.currentIndex() == 3
    dock.tabs.setCurrentIndex(0)
    assert dock.chooser.currentText() == dock.tabs.tabText(0)
    panel = window.size_field_dock
    assert not panel.b.isVisibleTo(panel)
    panel.kind.setCurrentText("line")
    assert panel.b.isVisibleTo(panel)


def test_parameter_help_by_mouse_and_keyboard(window, qtbot, monkeypatch):
    from meshioplusplus_gui.ui.parameter_help import InfoButton
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QWhatsThis

    dock = window.thermal_dock
    field = dock.fields["nu"]
    button = next(
        b
        for b in dock.findChildren(InfoButton)
        if "Kinematic viscosity" in b.accessibleName()
    )
    assert not button.icon().isNull()
    assert "density" in button.accessibleDescription() == field.accessibleDescription()
    calls = []
    monkeypatch.setattr(QWhatsThis, "showText", lambda *args: calls.append(args[1]))
    qtbot.mouseClick(button, Qt.LeftButton)
    qtbot.keyClick(field, Qt.Key_F1)
    assert calls == [field.whatsThis()] * 2


def test_parameter_rows_follow_mode_and_keep_values(window):
    bolts = window.fastener_dock
    bolts.radius.setValue(39)
    bolts.kind.setCurrentText("listed")
    assert bolts.radius.isHidden() and bolts.count.isHidden()
    bolts.kind.setCurrentText("circular")
    assert not bolts.radius.isHidden() and bolts.radius.value() == 39
    study = window.study_dock
    assert study.levels.isHidden()
    study.kind.setCurrentText("factorial")
    assert (
        not study.levels.isHidden() and study.runs.isHidden() and study.seed.isHidden()
    )
    flow = window.streamline_dock
    assert flow.ring_radius.isHidden()
    flow.shape.setCurrentText("ring")
    assert not flow.ring_radius.isHidden()


def test_each_calculator_input_has_help(window):
    for fields in window.workflow_dock.fields.values():
        for field, _ in fields.values():
            assert field.whatsThis(), field.accessibleName()


def test_filtering_customisation_keeps_hidden_edits(window):
    from meshioplusplus_gui.ui.workspace_profiles import GroupEditor
    from PySide6.QtCore import Qt

    editor = window.edit_shortcuts(show=False)
    rows = {editor.table.item(i, 0).text(): i for i in range(editor.table.rowCount())}
    editor.table.item(rows["frame"], 2).setText("Ctrl+Alt+8")
    editor.search.setText("reset")
    assert editor.table.isRowHidden(rows["frame"])
    assert not editor.table.isRowHidden(rows["reset"])
    assert editor.entries()["frame"] == "Ctrl+Alt+8"
    editor.search.setText("ctrl+alt+8")
    assert not editor.table.isRowHidden(rows["frame"])
    groups = GroupEditor(window.ribbon)
    first = groups.groups.item(0)
    first.setCheckState(Qt.Unchecked)
    groups.search.setText("no match")
    assert first.isHidden() and first.data(Qt.UserRole) in groups.hidden()
    groups.search.clear()
    assert not first.isHidden() and first.checkState() == Qt.Unchecked


def test_panel_guidance_and_colour_preview(window):
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QToolButton

    picks = window.selection_dock
    assert not picks.type_filter.isVisibleTo(picks)
    toggle = next(
        b
        for b in picks.findChildren(QToolButton, "toolSection")
        if b.text() == "Limit viewport picks"
    )
    toggle.click()
    assert picks.type_filter.isVisibleTo(picks)
    assert picks.type_filter.whatsThis()
    picks.type_filter.setText("triangle")
    toggle.click()
    assert picks.type_filter.text() == "triangle"
    assert window.recovery_dock.sample_time.whatsThis()
    assert window.time_bar.mode.whatsThis()
    window.analysis_dock.set_colors(QColor("#223344"), QColor("#eeeeee"))
    assert "#223344" in window.analysis_dock.preview.styleSheet()
    assert "#eeeeee" in window.analysis_dock.preview.styleSheet()
    for theme in ("light", "high_contrast", "dark"):
        window.set_theme(theme)
        assert not picks.create_btn.icon().isNull()
        assert not window.time_bar.mode_info.icon().isNull()
