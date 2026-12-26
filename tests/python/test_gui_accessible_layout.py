"""Large text, right-to-left and long labels, locale-free numbers and shape
cues (roadmap 20.9)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")

from meshioplusplus_gui.ui.dock_kit import cue_status, status_level  # noqa: E402
from meshioplusplus_gui.ui.main_window import MainWindow  # noqa: E402
from PySide6.QtCore import QLocale, Qt  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QApplication,
    QDoubleSpinBox,
    QLabel,
    QPushButton,
    QScrollArea,
)

import meshioplusplus as mio  # noqa: E402


def test_status_cues_are_shape_and_word(qtbot):
    assert status_level("Cannot search: nope") == "error"
    assert status_level("2 faces missing") == "warning"
    assert status_level("Saved") == "ok"
    label = QLabel()
    qtbot.addWidget(label)
    cue_status(label)
    cue_status(label)
    label.setText("Saved")
    assert label.text() == "● OK: Saved"
    label.setText("")
    assert label.text() == ""


def test_large_text_right_to_left_and_long_labels_keep_every_panel_reachable(qtbot):
    app = QApplication.instance()
    base = app.font()
    win = MainWindow()
    qtbot.addWidget(win)
    try:
        QLocale.setDefault(QLocale(QLocale.German))
        win2 = MainWindow()
        qtbot.addWidget(win2)
        spin = QDoubleSpinBox()
        qtbot.addWidget(spin)
        spin.setValue(1.5)
        assert spin.text().startswith("1.5")
        win.apply_options({"text_percent": 200, "reduce_motion": True})
        assert not win.isAnimated()
        assert app.font().pointSizeF() == pytest.approx(2 * base.pointSizeF())
        app.setLayoutDirection(Qt.RightToLeft)
        for button in win.findChildren(QPushButton):
            button.setText(button.text() + " — Überlänge " * 3)
        win.show()
        win.resize(1280, 800)
        app.processEvents()
        right = [
            d
            for d in win._dock_widgets().values()
            if win.dockWidgetArea(d) == Qt.RightDockWidgetArea
        ]
        tall = [
            d
            for d in right
            if not isinstance(d.widget(), QScrollArea)
            and d.widget().minimumSizeHint().height() > 800
        ]
        assert not tall, [d.objectName() for d in tall]
    finally:
        app.setLayoutDirection(Qt.LeftToRight)
        app.setFont(base)
        app.setProperty("meshioTextPercent", 100)
        QLocale.setDefault(QLocale.c())


def test_an_announcement_is_spoken_once(qtbot):
    win = MainWindow()
    qtbot.addWidget(win)
    pts = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
    win.session.add(mio.Mesh(pts, [("triangle", [[0, 1, 2]])]), "t")
    before = len(win.messages.history)
    win.messages.post("cell 1, 0.5")
    win.messages.post("cell 1, 0.5")
    assert len(win.messages.history) == before + 1
