"""Workspace presets, named layouts and reset on the real window (21.1)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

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
