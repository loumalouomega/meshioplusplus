"""The blocking dock: linked divisions, propagation and sweep layers."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")


@pytest.fixture
def dock(qtbot):
    from meshioplusplus_gui.ui.blocking_dock import BlockingDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    d = BlockingDock(win)
    d.add_block("a", (4, 3, 2))
    d.add_block("b", (6, 3, 2))
    d.links.setPlainText("a, 0, b, 0")
    return d


def test_check_then_propagate(dock):
    bad = dock.check()
    assert bad == [("a", 0, "b", 0, 4, 6)]
    assert "a axis 0 has 4 but b axis 0 has 6" in dock.status.text()
    blocks = dock.propagate()
    assert [b.divisions for b in blocks] == [(6, 3, 2), (6, 3, 2)]
    assert dock.table.cellWidget(0, 1).value() == 6
    assert dock.check() == [] and "Consistent: 72 cells" in dock.status.text()


def test_input_errors_are_explained(dock):
    dock.links.setPlainText("a, 0, nope, 0")
    assert dock.check() is None and "Link line 1" in dock.status.text()
    dock.links.setPlainText("a, 5, b, 0")
    assert dock.check() is None and "axis must be" in dock.status.text()
    dock.links.setPlainText("")
    dock.table.item(1, 0).setText("a")
    assert dock.check() is None and "unique" in dock.status.text()
    dock.table.item(1, 0).setText("")
    assert dock.propagate() is None and "needs a block name" in dock.status.text()


def test_sweep_plan(dock):
    layers = dock.sweep()
    assert sum(layers) == pytest.approx(10.0) and layers[:2] == [0.5, 0.6]
    assert "layers" in dock.status.text()
    dock.ratio.setValue(1.0)
    assert len(dock.sweep()) == 20
