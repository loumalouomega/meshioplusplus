"""A bent passage with named ports, a seam leak and a sealed void (20.17)."""

import json

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.commands_fluid import LeakError  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _duct(seam=False):
    """An L-shaped duct skin, open at both ends."""
    outline = [(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (0, 2)]
    flat = mio.triangulate_polygon_2d(np.array(outline, float), [], 0.7)
    volume = mio.extrude(flat, (0, 0, 2), num_layers=1)
    skin = mio.extract_surface(volume)
    pts = np.asarray(skin.points)
    tris = []
    for block in skin.cells:
        data = np.asarray(block.data)
        if block.type == "quad":
            data = np.vstack([data[:, [0, 1, 2]], data[:, [0, 2, 3]]])
        tris.extend(data.tolist())
    keep = []
    for t in tris:
        c = pts[t]
        if np.all(np.isclose(c[:, 0], 0)) or np.all(np.isclose(c[:, 1], 6)):
            continue  # the two ports
        keep.append(t)
    if seam:  # one triangle missing from the floor
        floor = next(
            i
            for i, t in enumerate(keep)
            if np.all(np.isclose(pts[t][:, 2], 0))
            and pts[t][:, 0].min() > 0.3
            and pts[t][:, 1].max() < 5.7
        )
        del keep[floor]
    return mio.Mesh(pts, [("triangle", np.array(keep))])


def _void():
    box = mio.box(dims=(1, 1, 1), size=(0.5, 0.5, 0.5), cell_type="tetra")
    box.points = np.asarray(box.points) + (8, 8, 0)
    return mio.extract_surface(box)


SEED = (1.0, 1.0, 1.0)


def _ports(s):
    found = s.port_candidates()
    inlet = min(found, key=lambda p: p["centre"][0])["leak"]
    outlet = max(found, key=lambda p: p["centre"][1])["leak"]
    return {"in": ("inlet", inlet), "out": ("outlet", outlet)}


def test_passage_keeps_named_caps_and_drops_the_void(tmp_path):
    s = Session()
    s.add(_duct(), "duct")
    s.add(_void(), "void")
    report = s.extract_passage(SEED, _ports(s))
    patches = {p["name"]: p for p in report["patches"]}
    assert set(patches) == {"in", "out", "wall"}
    assert np.isclose(patches["in"]["area"], 4) and np.isclose(
        patches["out"]["area"], 4
    )
    assert np.allclose(patches["in"]["normal"], [-1, 0, 0])
    assert np.allclose(patches["out"]["normal"], [0, 1, 0])
    assert patches["in"]["source_faces"] == ["cap:in"]
    mesh = s.document(report["document"]).mesh
    assert np.asarray(mesh.points).max() < 7  # the void is not part of it
    assert set(mesh.cell_sets) == {"wall", "in", "out"}
    out = s.export_patch_inventory(tmp_path / "patches.json", report["document"])
    assert json.loads(out.read_text())[0]["name"] == "in"


def test_seam_shows_a_leak_path_and_closing_it_recovers_the_passage():
    s = Session()
    s.add(_duct(seam=True), "duct")
    found = s.port_candidates()
    assert len(found) == 3
    seam = next(p["leak"] for p in found if abs(p["centre"][2]) < 1e-9)
    with pytest.raises(LeakError) as err:
        s.extract_passage(SEED, {k: v for k, v in _ports(s).items()})
    assert np.allclose(err.value.path[0], SEED)
    ports = _ports(s)
    ports["patched"] = ("wall", seam)
    report = s.extract_passage(SEED, ports)
    assert {p["name"] for p in report["patches"]} == {"in", "out", "patched", "wall"}
    with pytest.raises(ValueError, match="same opening"):
        s.extract_passage(SEED, {"a": ("inlet", 0), "b": ("outlet", 0)}, ["duct"])


def test_imprint_two_solids_shares_the_interface():
    pytest.importorskip("cadquery")
    s = Session()
    s.cad_feature("Box", length=10, width=10, height=4, name="fluid")
    s.cad_feature("Box", length=4, width=4, height=4, z=4, mode="New", name="pillar")
    report = s.imprint_interfaces(["fluid", "pillar"])
    assert report["shared_faces"] == 1 and np.isclose(report["shared_area"], 16)
    assert report["duplicate_walls"] == 0
    assert len(s.cad_graph("fluid")) == 0
    assert s.imprint_interfaces(["fluid", "pillar"], separate=True)["separate"]


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_duct(), "duct")
    dock = win.passage_dock
    found = dock.find()
    ports = _ports(win.session)
    for name, (role, leak) in ports.items():
        dock.openings.selectRow([p["leak"] for p in found].index(leak))
        dock.port_name.setText(name)
        dock.role.setCurrentText(role)
        dock.name_port()
    dock.seed.setText("1 1 1")
    assert dock.extract()["trapped_voids"] == 0
    assert dock.patches.rowCount() == 3
