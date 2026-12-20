"""The offline sample gallery: recorded results, verification and reset."""

import numpy as np
import pytest

pytest.importorskip("PySide6")


def test_every_sample_builds_to_what_it_promises():
    from meshioplusplus_gui import gallery

    rows = gallery.catalogue()
    assert [r["key"] for r in rows] == [
        "plate",
        "cantilever",
        "channel",
        "ccx_heat",
        "ccx_beam",
    ]
    for s in gallery.SAMPLES:
        assert gallery.verify(s, s.build()) == []
        assert s.download_bytes == 0 and gallery.missing_dependencies(s) == []
    with pytest.raises(KeyError):
        gallery.by_key("nope")


def test_verify_finds_a_damaged_copy():
    from meshioplusplus_gui import gallery

    s = gallery.by_key("plate")
    mesh = s.build()
    mesh.point_data["temperature"] = mesh.point_data["temperature"] * 2
    assert "field range" in gallery.verify(s, mesh)[0]
    del mesh.point_data["temperature"]
    assert gallery.verify(s, mesh)[-1] == "field 'temperature' is missing"
    smaller = gallery.by_key("channel")
    assert "points" in gallery.verify(s, smaller.build())[0]


def test_cantilever_deflection_is_the_closed_form():
    from meshioplusplus_gui import gallery

    m = gallery.by_key("cantilever").build()
    v = m.point_data["displacement"]
    tip = m.points[:, 0] == 12.0
    assert np.allclose(v[tip, 1], -(144.0 * 24.0) / 6.0)
    assert np.allclose(v[m.points[:, 0] == 0.0], 0.0)


def test_dock_opens_verifies_and_resets(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.gallery_dock import GalleryDock
    from PySide6.QtWidgets import QMainWindow

    class Host(QMainWindow):
        session = Session()

    host = Host()
    qtbot.addWidget(host)
    dock = GalleryDock(host)
    assert dock.table.rowCount() == 5 and dock.table.item(0, 5).text().startswith(
        "none"
    )
    assert dock.verify_sample() is None and "Open the sample" in dock.report.text()
    assert dock.open_sample() == "sample-plate"
    assert dock.verify_sample() == []
    assert dock.open_sample() == "sample-plate" and "already open" in dock.report.text()
    doc = host.session.documents["sample-plate"]
    doc.mesh.point_data["temperature"] = doc.mesh.point_data["temperature"] + 5
    assert dock.verify_sample() and "Differs" in dock.report.text()
    dock.reset_sample()
    assert dock.verify_sample() == []
    dock.table.selectRow(2)
    assert dock.open_sample() == "sample-channel"
    dock.table.selectRow(3)
    assert dock.open_sample() == "sample-ccx_heat"
    assert "CalculiX" in dock.table.item(3, 6).text()
    host.session.document().mesh.point_data["NDTEMP"][0] = np.nan
    assert dock.verify_sample()
    dock.reset_sample()
    assert not dock.verify_sample()


@pytest.mark.parametrize("key", ["ccx_heat", "ccx_beam"])
def test_gallery_matches_calculix_recordings(key):
    import gzip
    from importlib.resources import files
    from pathlib import Path

    from meshioplusplus_gui import gallery

    sample = gallery.by_key(key)
    data = (
        files("meshioplusplus_gui").joinpath("samples", sample.recording).read_bytes()
    )
    source = Path(__file__).parent / "meshes" / "frd" / sample.recording[:-3]
    assert gzip.decompress(data) == source.read_bytes()
    mesh = sample.build()
    assert mesh.field_data["meshio:time"][0] == (0.5 if key == "ccx_heat" else 1.0)
    assert ("FLUX" if key == "ccx_heat" else "STRESS") in mesh.point_data
