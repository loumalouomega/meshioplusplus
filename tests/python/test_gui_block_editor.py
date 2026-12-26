"""Block-structured annulus and sheet editing (roadmap 20.20)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.block_editor import CountConflict  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _annulus():
    s = Session()
    s.block_template("ogrid", (0, 0), 1.0, 2.0, 4, around=6, across=3)
    return s


def test_annulus_counts_propagate_and_interfaces_match():
    s = _annulus()
    b = s.blocks()
    ids = b.blocks["sector_0"]
    opposite = b.blocks["sector_0"]
    chain = s.block_count(ids[1], ids[2], 10)
    assert b.count(opposite[0], opposite[3]) == 10 and len(chain) == 2
    for k in range(1, 4):
        assert b.count(b.blocks[f"sector_{k}"][1], b.blocks[f"sector_{k}"][2]) == 6
    s.block_count(ids[0], ids[1], 5)  # the radial chain is shared by all sectors
    assert b.count(b.blocks["sector_3"][0], b.blocks["sector_3"][1]) == 5
    doc = s.block_mesh()
    mesh = doc.mesh
    assert set(mesh.cell_data["block"][0]) == {0, 1, 2, 3}
    radii = np.hypot(*np.asarray(mesh.points)[:, :2].T)
    assert np.isclose(radii.min(), 1) and np.isclose(radii.max(), 2)
    assert len(mesh.cells[0].data) == 5 * (10 + 6 * 3)
    assert mio.compute_quality(mesh)["num_inverted"] == 0
    report = s.block_inspect()
    assert report["duplicates"] == [] and report["hanging"] == []


def test_locked_conflict_is_localised():
    s = _annulus()
    b = s.blocks()
    ids = b.blocks["sector_0"]
    s.block_count(ids[1], ids[2], 8, locked=True)
    with pytest.raises(CountConflict) as err:
        s.block_count(ids[0], ids[3], 9)
    assert len(err.value.chain) == 2
    assert b.count(ids[0], ids[3]) == 8


def test_split_merge_collapse_and_bias():
    s = Session()
    s.block_add("a", [(0, 0), (2, 0), (2, 1), (0, 1)])
    s.block_add("b", [(2, 0), (4, 0), (4, 1), (2, 1)])
    b = s.blocks()
    a = b.blocks["a"]
    names = s.block_split(a[0], a[3], 0.25)
    assert names == ["aa", "ab", "ba", "bb"]
    assert s.block_inspect()["hanging"] == []
    s.block_merge("aa", "ab")
    assert len(b.blocks) == 3
    s.block_bias(*[b.blocks["ba"][0], b.blocks["ba"][1]], bias=2.0)
    s.block_count(b.blocks["ba"][0], b.blocks["ba"][1], 4)
    pts = b.stations(b.blocks["ba"][0], b.blocks["ba"][1])
    assert np.diff(np.linalg.norm(pts - pts[0], axis=1))[0] < 0.5
    with pytest.raises(ValueError):
        s.block_bias(0, 1, table=[0, 0.5, 0.4, 1])
    s.block_template("ogrid", (0, 0), 1.0, 2.0, 4)
    ids = s.blocks().blocks["sector_0"]
    assert len(s.block_collapse(ids[1], ids[2])) == 3


def test_stack_hexes_cgrid_sweep_and_diagram(tmp_path):
    s = Session()

    def square(z):
        return [(0, 0, z), (1, 0, z), (1, 1, z), (0, 1, z)]

    s.blocks().from_sections("col", [square(0), square(1), square(3)])
    mesh = s.block_mesh().mesh
    assert mesh.cells[0].type == "hexahedron" and len(mesh.cells[0].data) == 2
    s.block_template("cgrid", 1.0, 3.0, 4.0, around=5, across=3, along=4)
    assert mio.compute_quality(s.block_mesh("c").mesh)["num_inverted"] == 0
    out = s.block_diagram(tmp_path / "d.svg").read_text()
    assert "wake_top" in out and "<polyline" in out

    def ring(r):
        return [(r * np.cos(a), r * np.sin(a)) for a in np.linspace(0, 6.0, 6)]

    ok = s.block_sweep([ring(1)], [ring(2)], 4)
    assert ok["failed_station"] is None and len(ok["sections"]) == 4
    bad = s.block_sweep(
        [[(0, 0), (1, 0), (1, 1), (0, 1)]], [[(1, 0), (0, 0), (1, 1), (0, 1)]], 5
    )
    assert bad["failed_station"] is not None
    with pytest.raises(ValueError, match="loops"):
        s.block_sweep([ring(1)], [], 3)


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    dock = win.block_editor_dock
    dock.create()
    assert dock.blocks.rowCount() == 4 and dock.edges.rowCount() == 12
    dock.edges.selectRow(0)
    dock.count.setValue(7)
    dock.lock.setCurrentText("yes")
    dock.set_count()
    assert "propagated" in dock.status.text()
    assert dock.inspect()["duplicates"] == []
    dock.build()
    qtbot.waitUntil(lambda: any("block_mesh" in line for line in win.session.log))
    dock.diagram(tmp_path / "d.svg")
    qtbot.waitUntil(lambda: (tmp_path / "d.svg").exists())
