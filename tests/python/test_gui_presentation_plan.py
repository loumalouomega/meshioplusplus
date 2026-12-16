"""Presentation tracks and the resumable frame plan."""

import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import presentation_text as px  # noqa: E402
from meshioplusplus_gui import presentation_tracks as pt  # noqa: E402

TEXT = "zoom ease\n0 1\n2 3\n\nangle\n0 0\n2 90"


def test_parse_tracks():
    zoom, angle = px.parse_tracks(TEXT)
    assert zoom.mode == "ease" and angle.mode == "linear"
    assert zoom.value(1.0) == pytest.approx(2.0) and angle.value(1.0) == pytest.approx(
        45
    )
    assert px.parse_tracks("pos\n0 0 0 0\n1 1 2 3")[0].value(0.5) == pytest.approx(
        [0.5, 1, 1.5]
    )
    for bad in ("", "a b c d", "a bogus", "a\n0", "a\n0 x", "a\n0 1\n\na\n0 1", "a"):
        with pytest.raises(ValueError):
            px.parse_tracks(bad)


def test_output_times():
    assert list(px.output_times(0, 1, 4)) == [0, 0.25, 0.5, 0.75, 1.0]
    with pytest.raises(ValueError):
        px.output_times(1, 0, 4)


def test_dock_plans_and_resumes(qtbot, tmp_path):
    from meshioplusplus_gui.ui.presentation_plan_dock import PresentationPlanDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = PresentationPlanDock(win)
    assert dock.save() is None and "Plan the frames" in dock.status.text()
    dock.folder.setText(str(tmp_path))
    plan = dock.plan()
    assert len(plan) == 21 and f"21 still to render in {tmp_path}" in dock.status.text()
    path = dock.save()
    assert json.loads(path.read_text())[0]["frame"] == 0
    # one verified frame is skipped on the next plan
    (tmp_path / "frame_00000.png").write_bytes(b"x")
    pt.record_frame(str(tmp_path), plan[0])
    dock.plan()
    assert "20 still to render" in dock.status.text()
    dock.tracks.setPlainText("bad bogus")
    assert dock.plan() is None and "Cannot plan" in dock.status.text()
    dock.tracks.setPlainText(TEXT)
    dock.folder.setText("")
    dock.plan()
    assert dock.save() is None and "output folder" in dock.status.text()
