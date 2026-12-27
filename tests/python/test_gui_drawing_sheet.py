"""A two-view plate drawing with a hole detail (roadmap 20.18)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.drawing_sheet import circles  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _plate(hole=True):
    """A 40 x 30 x 5 plate with a round hole, as a volume mesh."""
    t = np.linspace(0, 2 * np.pi, 32, endpoint=False)
    holes = [np.column_stack([10 + 4 * np.cos(t), 15 + 4 * np.sin(t)])] if hole else []
    flat = mio.triangulate_polygon_2d(
        np.array([(0, 0), (40, 0), (40, 30), (0, 30)], float), holes, 3.0
    )
    return mio.extrude(flat, (0, 0, 5), num_layers=1)


def _drawing():
    s = Session()
    s.add(_plate(), "plate")
    s.sheet_new(title="Plate", revision="B", notes="deburr")
    s.sheet_view("top", scale=(1, 2))
    s.sheet_view("front", scale=(1, 2))
    return s


def test_reference_dimension_scales_and_dxf_keeps_model_units(tmp_path):
    s = _drawing()
    s.sheet_annotate("top", "dimension", a=(0, 0), b=(40, 0))
    lines, texts = s._sheet().primitives()
    dim = next((a, b) for a, b, style in lines if style == "dimension")
    assert np.isclose(np.linalg.norm(dim[1] - dim[0]), 20)
    assert any(t[1] == "40" for t in texts)
    dxf = s.sheet_export(tmp_path / "top.dxf", view="top").read_text()
    assert "40" in dxf.split() and "20" not in [v for v in dxf.split() if v == "20.0"]
    hole = s.sheet_holes("top")
    assert len(hole) == 1 and np.isclose(hole[0]["diameter"], 8, rtol=0.01)


def test_detail_callout_detaches_when_the_hole_goes(tmp_path):
    s = _drawing()
    hole = s.sheet_holes("top")[0]
    s.sheet_annotate("top", "hole callout", ref_id=hole["id"])
    s.sheet_detail("D", "top", hole["centre"], 6, scale=(2, 1))
    s.sheet_annotate("top", "datum", at=(0, 0), letter="A")
    s.sheet_annotate("top", "fit note", at=(20, 5), text="H7 (press)")
    s.sheet_annotate("top", "ordinate", origin=(0, 0), points=[(10, 0), (40, 0)])
    s.sheet_annotate("top", "centreline", a=(10, 8), b=(10, 22))
    assert s.sheet_check() == []
    svg = s.sheet_export(tmp_path / "plate.svg").read_text()
    assert "D 2:1" in svg and "deburr" in svg and "rev B" in svg
    pdf = s.sheet_export(tmp_path / "plate.pdf").read_bytes()
    assert pdf.startswith(b"%PDF-1.4") and pdf.rstrip().endswith(b"%%EOF")
    assert s.sheet_refresh() == []
    s._replace(s.document("plate"), _plate(hole=False))
    assert s.sheet_refresh() == [0]
    assert any("detached" in p for p in s.sheet_check())
    with pytest.raises(ValueError, match="detached"):
        s.sheet_export(tmp_path / "again.svg")


def test_section_break_convention_and_bounds():
    s = _drawing()
    s.sheet_section("A-A", (20, 15, 2.5), (0, 1, 0), parent="top")
    assert s._sheet().views["A-A"]["hatches"].shape[0] > 0
    s.sheet_break("front", 10, 30)
    seg = s._sheet().views["front"]["segments"]
    assert np.ptp(seg[..., 0]) < 40
    third = s._sheet().default_place("top")[1]
    s.sheet_new(convention="first angle")
    assert s._sheet().default_place("top")[1] < third
    s.sheet_view("top", scale=(20, 1))
    assert any("off the page" in p for p in s.sheet_check())
    with pytest.raises(ValueError, match="unsupported"):
        s.sheet_annotate("top", "weld symbol")
    s.sheet_view("isometric")
    s.sheet_view("aux", kind="auxiliary", direction=(1, 1, 1))
    assert s.sheet_parts_list() == []
    assert circles(np.zeros((0, 2, 2))) == []


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_plate(), "plate")
    dock = win.sheet_dock
    dock.refresh()
    dock.new()
    dock.kind.setCurrentText("top")
    dock.name.setText("top")
    dock.add_view()
    assert dock.views.rowCount() == 1 and "hole" in dock.views.item(0, 3).text()
    dock.views.selectRow(0)
    dock.data.setText("0,0 40,0")
    dock.annotate()
    assert dock.check() == []
    dock.export(tmp_path / "d.pdf")
    qtbot.waitUntil(lambda: (tmp_path / "d.pdf").exists())
