"""The solver deck inspector dock (offscreen Qt)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")

DECK = """** header
*NODE
1, 0, 0
2, 1, 0
*MATERIAL, NAME=steel
*SOLID SECTION, ELSET=all, MATERIAL=brass
"""


@pytest.fixture
def dock(qtbot):
    from meshioplusplus_gui.ui.deck_dock import DeckDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    return DeckDock(win)


def test_blocks_issues_and_round_trip(dock):
    bad = dock.load(DECK)
    assert bad == [(6, "SOLID SECTION", "brass")]
    assert dock.tree.topLevelItemCount() == 3
    assert "line 6: SOLID SECTION uses undefined brass" in dock.issues.text()
    assert "Round trip: exact" in dock.issues.text()
    dock.tree.topLevelItem(0).setSelected(True)
    assert dock.detail.toPlainText() == "1, 0, 0\n2, 1, 0"


def test_open_and_save_normalised(dock, tmp_path):
    src = tmp_path / "a.inp"
    src.write_text(DECK)
    assert dock.open(str(src)) == str(src)
    out = dock.save_normalised(str(tmp_path / "n.inp"))
    text = open(out).read()
    assert "*SOLID SECTION, ELSET=all, MATERIAL=brass" in text
    assert dock.open(str(tmp_path / "missing.inp")) is None
    assert "Cannot read the deck" in dock.issues.text()


def test_main_window_has_the_dock(qtbot, tmp_path, monkeypatch):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    assert w.deck_dock.objectName() == "deckDock"
