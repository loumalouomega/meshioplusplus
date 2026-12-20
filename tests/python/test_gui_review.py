"""Portable field and event evidence, including stale decisions."""

import json
import zipfile

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import gallery, review, tutorials  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def test_recheck_exact_source_even_if_value_rounds_the_same(tmp_path):
    session = Session()
    path = tmp_path / "case.inp"
    path.write_text("first")
    doc = session.add(gallery.by_key("plate").build(), "test", source=str(path))
    row = review.pin(doc, "point:temperature", "node", 1, upper=99)
    row["disposition"] = "Approved"
    assert review.evaluate(row, doc) == "Unchanged"
    assert row["disposition"] == "Approved"
    path.write_text("second")
    assert review.evaluate(row, doc) == "Changed evidence"
    assert row["disposition"] == "Open"
    doc.mesh.point_data["temperature"][0] += 1e-10
    assert review.evaluate(row, doc) == "Changed evidence"
    assert round(row["comparison"]["value"], 5) == round(row["original"]["value"], 5)
    doc.mesh.point_data["temperature"][0] = 30
    assert review.evaluate(row, doc) == "Resolved"
    del doc.mesh.point_data["temperature"]
    assert review.evaluate(row, doc) == "Missing reference"


def test_reopen_jump_and_compare(qtbot, tmp_path):
    from meshioplusplus_gui.ui.review_tab import ReviewTab

    session = Session()
    progress = tutorials.start("sensor", session)
    tutorials.sensor_example(session, progress)
    session.set_view(color_by="point:T")
    session.set_step(2)
    doc = session.document()
    original = ReviewTab(session, None)
    qtbot.addWidget(original)
    original.item.setText("1")
    original.upper.setText("301")
    original.unit.setText("K")
    original.note.setText(
        r"Check /home/person/cases/run.frd and C:\data\heat.inp <b>peak</b>"
    )
    row = original.pin_result()
    assert row["camera"] and row["original"]["value"] == 302
    assert doc.step == 2 and session.last_result is None
    original.disposition.setCurrentText("Approved")
    original.decide()
    path = original.save(tmp_path / "review.zip")
    with zipfile.ZipFile(path) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        assert set(manifest) == {
            "frame-1.png",
            "review.json",
            "samples.csv",
            "index.html",
        }
        assert b"&lt;b&gt;" in archive.read("index.html")
        assert b"run.frd" not in archive.read("review.json")
        assert b"heat.inp" not in archive.read("review.json")
        assert b"Approved" in archive.read("samples.csv")
        with zipfile.ZipFile(tmp_path / "bad.zip", "w") as bad:
            for name in archive.namelist():
                bad.writestr(
                    name, b"altered" if name.endswith(".png") else archive.read(name)
                )
    with pytest.raises(ValueError, match="checksum"):
        review.load(tmp_path / "bad.zip")
    session.set_step(0)
    reopened = ReviewTab(session, None)
    qtbot.addWidget(reopened)
    reopened.load(path)
    assert not reopened.image.pixmap().isNull()
    reopened.jump()
    assert doc.step == 2 and session.last_result["id"] == 1
    assert reopened.compare() == "Unchanged"
    doc.mesh.point_data["T"][0] = 300
    assert reopened.compare() == "Resolved"
    assert reopened.disposition.currentText() == "Open"
    reopened.disposition.setCurrentText("Approved")
    with pytest.raises(ValueError, match="new evidence"):
        reopened.decide()


def test_event_includes_governing_id_and_gaps(qtbot, tmp_path):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.events_dock import EventsDock
    from meshioplusplus_gui.ui.study_report_dock import StudyReportDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    doc = win.session.add(gallery.by_key("plate").build(), "plate")
    doc.histories.append(
        dict(
            label="peak",
            entity="node",
            field="point:temperature",
            statistic="max",
            source_ids=[1, 3, None, 4, 5],
            times=[0, 1, 2, 3, 4],
            values=[0, 20, np.nan, 25, 0],
        )
    )
    win.time_bar = SimpleNamespace(seek_time=lambda t: None)
    win.study_report_dock = StudyReportDock(win.session, parent=win)
    dock = EventsDock(win)
    dock.upper.setValue(10)
    dock.compute()
    assert len(dock.result["occurrences"]) == 2
    dock.table.selectRow(1)
    row = dock.pin_review()
    tab = win.study_report_dock.review
    assert row is not None, tab.status.text()
    assert row["id"] == 4 and row["original"]["value"] == 25
    assert row["event"]["anchors"][0]["id"] == 4
    assert row["event"]["gaps"][0]["intervals"]
    assert row["event"]["occurrence"]["contributors"][0]["peak_index"] == 3
    saved, _ = review.load(tab.save(tmp_path / "events.zip"))
    assert saved[0]["event"] == row["event"]
    doc.histories[0]["values"][1] = 22
    assert tab.compare() == "Changed evidence"
    doc.histories.clear()
    assert tab.compare() == "Missing reference"
