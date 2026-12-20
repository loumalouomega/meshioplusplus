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


def _session():
    pytest.importorskip("vtkmodules")
    import numpy as np
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    s = Session()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "m")
    return s


def test_render_plan_is_resumable(tmp_path):
    from meshioplusplus_gui import presentation_render as pr

    tracks = px.parse_tracks("zoom\n0 1\n1 2\n\nazimuth\n0 0\n1 90")
    plan = pt.plan_frames(tracks, px.output_times(0, 1, 2))
    folder = str(tmp_path)
    seen = []
    written = pr.render_plan(
        _session(), plan[:2], folder, (48, 32), lambda i, n: seen.append((i, n))
    )
    assert written == ["frame_00000.png", "frame_00001.png"] and seen == [
        (0, 2),
        (1, 2),
    ]
    assert (tmp_path / "frame_00001.png").read_bytes()[:4] == b"\x89PNG"
    # resume: only the third frame is still missing
    assert pr.render_plan(_session(), plan, folder, (48, 32)) == ["frame_00002.png"]
    assert pr.render_plan(_session(), plan, folder, (48, 32)) == []


def test_render_plan_rejects_unknown_property_and_bad_zoom(tmp_path):
    from meshioplusplus_gui import presentation_render as pr

    plan = pt.plan_frames(px.parse_tracks("opacity\n0 1\n1 0"), [0.0, 1.0])
    with pytest.raises(ValueError, match="cannot drive opacity"):
        pr.render_plan(_session(), plan, str(tmp_path), (32, 24))
    plan = pt.plan_frames(px.parse_tracks("zoom\n0 -1\n1 1"), [0.0])
    with pytest.raises(ValueError, match="zoom must be positive"):
        pr.render_plan(_session(), plan, str(tmp_path), (32, 24))


def test_dock_renders_and_resumes(qtbot, tmp_path):
    from meshioplusplus_gui.ui.presentation_plan_dock import PresentationPlanDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    dock = PresentationPlanDock(win)
    assert dock.render() is None and "Plan the frames" in dock.status.text()
    dock.end.setValue(0.5)
    dock.fps.setValue(2)
    dock.plan()
    assert dock.render() is None and "output folder" in dock.status.text()
    dock.folder.setText(str(tmp_path))
    dock.width_box.setValue(32)
    dock.height_box.setValue(24)
    assert len(dock.render()) == 2 and "Rendered 2 frame(s)" in dock.status.text()
    assert dock.render() == [] and "already rendered" in dock.status.text()
    dock.tracks.setPlainText("opacity\n0 1\n1 0")
    dock.plan()
    assert dock.render() is None and "Cannot render" in dock.status.text()


def test_assemble_needs_every_frame(tmp_path):
    from meshioplusplus_gui import presentation_render as pr

    plan = pt.plan_frames(px.parse_tracks("zoom\n0 1\n1 2"), px.output_times(0, 1, 2))
    with pytest.raises(ValueError, match="3 frame"):
        pr.assemble(plan, str(tmp_path), tmp_path / "v.gif", 2)
    pr.render_plan(_session(), plan, str(tmp_path), (32, 24))
    out = pr.assemble(plan, str(tmp_path), tmp_path / "v.gif", 2)
    assert out.read_bytes()[:3] == b"GIF"


def test_dock_assembles(qtbot, tmp_path):
    from meshioplusplus_gui.ui.presentation_plan_dock import PresentationPlanDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    dock = PresentationPlanDock(win)
    assert dock.assemble() is None and "Plan the frames" in dock.status.text()
    dock.end.setValue(0.5)
    dock.fps.setValue(2)
    dock.plan()
    assert dock.assemble() is None and "output folder and a video" in dock.status.text()
    dock.folder.setText(str(tmp_path))
    dock.video.setText("clip.gif")
    assert dock.assemble() is None and "not rendered yet" in dock.status.text()
    dock.width_box.setValue(32)
    dock.height_box.setValue(24)
    dock.render()
    assert dock.assemble() == tmp_path / "clip.gif" and (tmp_path / "clip.gif").exists()


def test_parse_callouts():
    from meshioplusplus_gui.presentation_render import parse_callouts

    assert parse_callouts("0 1 Hello world") == [(0.0, 1.0, "Hello world")]
    assert parse_callouts("") == []
    for bad in ("0 1", "a 1 x", "2 1 x"):
        with pytest.raises(ValueError):
            parse_callouts(bad)


def test_render_plan_draws_callouts(tmp_path):
    from meshioplusplus_gui import presentation_render as pr

    tracks = px.parse_tracks("zoom\n0 1\n1 2")
    base = {"callouts": pr.parse_callouts("0 0.5 first half")}
    plan = pt.plan_frames(tracks, px.output_times(0, 1, 2), base)
    out = pr.render_plan(_session(), plan, str(tmp_path), (48, 32))
    assert len(out) == len(plan)
    plain = pt.plan_frames(tracks, px.output_times(0, 1, 2))
    assert [p["key"] for p in plan] != [p["key"] for p in plain]


def test_render_plan_rolls_camera(tmp_path):
    from meshioplusplus_gui import presentation_render as pr

    tracks = px.parse_tracks("roll\n0 0\n1 45")
    plan = pt.plan_frames(tracks, px.output_times(0, 1, 2))
    assert len(pr.render_plan(_session(), plan, str(tmp_path), (48, 32))) == len(plan)


def test_paired_export_matches_clean_run(qtbot, tmp_path):
    from types import SimpleNamespace

    import numpy as np
    from meshioplusplus_gui import presentation_render as pr
    from meshioplusplus_gui.ui.presentation_plan_dock import PresentationPlanDock
    from PIL import Image
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    doc = win.session.document()
    mesh = doc.mesh
    other = _session().document().mesh
    for i, m in enumerate((mesh, other)):
        m.point_data["u"] = np.eye(3) * 0.1
        m.point_data["T"] = np.arange(3, dtype=float) + i

    class Series:
        times = [0, 0.75]

        def __getitem__(self, index):
            return self.times[index], (mesh, other)[index]

    doc.series = Series()
    doc.view.warp_field = "u"
    doc.view.color_by = "point:T"
    doc.view.range = (0.0, 4.0)
    win.events_dock = SimpleNamespace(
        result=dict(occurrences=[SimpleNamespace(entry=0.5, exit=1)])
    )
    dock = PresentationPlanDock(win)
    dock.tracks.setPlainText(
        "result_time linear\n0 0\n1 1\n\nclip ease\n0 0 0 0 1 0 0\n1 0.6 0 0 1 0 0\n\nwarp_scale\n0 0\n1 2\n\nannotations hold\n0 1\n0.51 0"
    )
    dock.callouts.setPlainText("0 1 Pulse")
    dock.snap.setValue(0.02)
    dock.end.setValue(1)
    dock.fps.setValue(2)
    for check in dock.options.values():
        check.setChecked(True)
    dock.width_box.setValue(640)
    dock.height_box.setValue(240)
    folder = tmp_path / "resumed"
    dock.folder.setText(str(folder))
    plan = dock.plan()
    assert [e["settings"]["source"]["physical_time"] for e in plan] == [0, 0, 0.75]
    assert plan[1]["settings"]["annotations"] == 0
    assert plan[1]["settings"]["clip"][0] == pytest.approx(0.3)
    pr.render_plan(win.session, plan[:1], folder, (640, 240))
    assert len(dock.render()) == 2
    assert doc.mesh is mesh and doc.step == 0 and doc.view.warp_scale == 1
    clean = tmp_path / "clean"
    pr.render_plan(win.session, plan, clean, (640, 240))
    for image in clean.glob("*.png"):
        assert image.read_bytes() == (folder / image.name).read_bytes()
    with Image.open(folder / "frame_00002.png") as image:
        assert image.size == (640, 240) and image.mode == "RGBA"
        assert image.getextrema()[3] == (0, 255)
        data = np.asarray(image)
        assert not np.array_equal(data[:, :320], data[:, 320:])
    record = json.loads((folder / "manifest.json").read_text())["done"][-1]
    assert record["settings"]["source"]["step"] == 1
    assert len(record["camera"]) == 2 and record["camera"][0]["parallel_projection"]
    (folder / "frame_00001.png").write_bytes(b"damaged")
    assert dock.render() == ["frame_00001.png"]
    other.point_data["T"][0] = 9
    assert dock.render() == ["frame_00002.png"]
    dock.width_box.setValue(660)
    assert len(dock.render()) == 3


def test_reject_ambiguous_or_invalid_keys():
    with pytest.raises(ValueError, match="coincide"):
        px.parse_tracks("zoom\n1.1 1\n1.2 2", snap=[1], tol=0.3)
    with pytest.raises(ValueError, match="finite"):
        px.parse_tracks("zoom\n1 nan")


def test_anchored_preview(qtbot, tmp_path):
    from meshioplusplus_gui.presentation_labels import _position
    from meshioplusplus_gui.ui.presentation_plan_dock import PresentationPlanDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    dock = PresentationPlanDock(win)
    dock.folder.setText(str(tmp_path))
    dock.callouts.setPlainText("0 1 @node 1 32 20 Origin\n0 1 @cell 1 20 30 Surface")
    preview = dock.preview()
    assert preview is not None, dock.status.text()
    assert preview.widget().pixmap().width() == 640
    assert not list(tmp_path.iterdir())
    preview.close()
    dock.callouts.setPlainText("0 1 @node 9 10 10 Missing")
    assert dock.preview() is None and "Cannot attach" in dock.status.text()
    occupied = []
    assert _position(10, 20, 20, 20, 200, 100, 5, occupied) == (10, 20)
    assert _position(10, 20, 20, 20, 200, 100, 5, occupied) == (10, 44)
    with pytest.raises(ValueError, match="No space"):
        _position(10, 10, 200, 100, 200, 100, 5, occupied)


def test_encoder_diagnostics(monkeypatch, tmp_path):
    import subprocess

    from meshioplusplus_gui import animation
    from meshioplusplus_gui import presentation_render as pr

    plan = pt.plan_frames([], [0])
    pr.render_plan(_session(), plan, tmp_path, (32, 24))
    monkeypatch.setattr(animation.shutil, "which", lambda name: None)
    with pytest.raises(RuntimeError, match="ffmpeg not found"):
        pr.assemble(plan, tmp_path, tmp_path / "movie.mp4", 2)
    monkeypatch.setattr(animation.shutil, "which", lambda name: "ffmpeg")

    def fail(*args, **kwargs):
        raise subprocess.CalledProcessError(
            1, "ffmpeg", stderr="Unknown encoder libx264"
        )

    monkeypatch.setattr(subprocess, "run", fail)
    with pytest.raises(RuntimeError, match="Unknown encoder libx264"):
        pr.assemble(plan, tmp_path, tmp_path / "movie.mp4", 2)
