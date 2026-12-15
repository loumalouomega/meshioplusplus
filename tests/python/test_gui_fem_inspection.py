"""Model inspection in the desktop GUI: colour by part (block, cell type,
region, material), node and element ID labels, find by ID, shrunk elements
and free / non-manifold edge checks."""

from __future__ import annotations

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import needs_qtbot

pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _two_parts():
    """Hexahedra and tetrahedra side by side, with two cell sets."""
    hexes = mio.box(dims=(4, 2, 2), size=(2.0, 1.0, 1.0), cell_type="hexahedron")
    tets = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
    pts = np.vstack([hexes.points, np.asarray(tets.points) + [2.0, 0.0, 0.0]])
    shift = len(hexes.points)
    cells = [
        ("hexahedron", np.asarray(hexes.cells[0].data)),
        ("tetra", np.asarray(tets.cells[0].data) + shift),
    ]
    mesh = mio.Mesh(pts, cells)
    n_hex, n_tet = len(cells[0][1]), len(cells[1][1])
    mesh.cell_sets = {
        "Left": [np.arange(n_hex // 2), np.zeros(0, dtype=int)],
        "Right": [np.zeros(0, dtype=int), np.arange(n_tet)],
    }
    return mesh


def _plate(fin: bool = False):
    """A 4 x 4 quad plate; ``fin`` stands one more quad up on an inner edge
    (three faces on one edge: non-manifold)."""
    n = 5
    x, y = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n), indexing="ij")
    points = np.column_stack([x.ravel(), y.ravel(), np.zeros(n * n)])
    i = np.arange(n * (n - 1)).reshape(n - 1, n)[:, :-1].ravel()
    quads = np.column_stack([i, i + n, i + n + 1, i + 1])
    if fin:
        a, b = 2 * n + 1, 2 * n + 2  # an inner edge along y
        top = len(points)
        points = np.vstack([points, points[[a, b]] + [0.0, 0.0, 0.5]])
        quads = np.vstack([quads, [a, b, top + 1, top]])
    return mio.Mesh(points, [("quad", quads)])


# -- parts ---------------------------------------------------------------------------
def test_part_values_for_every_mode():
    from meshioplusplus_gui import results_display as rd

    mesh = _two_parts()
    n_hex, n_tet = (len(b) for b in mesh.cells)
    codes, names = rd.part_values(mesh, "block")
    assert names == ["0: hexahedron", "1: tetra"]
    assert codes.tolist() == [0] * n_hex + [1] * n_tet
    codes, names = rd.part_values(mesh, "cell_type")
    assert names == ["hexahedron", "tetra"]
    codes, names = rd.part_values(mesh, "region")
    assert names == ["Left", "Right", rd.UNASSIGNED]  # half the hexes are in none
    assert (codes == 2).sum() == n_hex - n_hex // 2
    codes, names = rd.part_values(mesh, "material", [("Right", "Steel")])
    assert names == ["Steel", rd.UNASSIGNED]
    assert rd.part_modes(mesh) == ["block", "cell_type", "region"]
    assert rd.part_modes(mesh, [("Right", "Steel")])[-1] == "material"
    colours = rd.part_colors(names)
    assert colours[-1] == rd.UNASSIGNED_COLOR


def test_colour_by_part_draws_a_legend():
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_two_parts(), "model")
    scene = Scene(s)
    assert "part:region" in s.color_options()
    assert "part:material" not in s.color_options()  # no problem yet
    s.set_view(color_by="part:region")
    assert s.document().view.component is None
    scene.sync()
    entry = scene._entries["model"]
    lut = entry.mapper.GetLookupTable()
    assert lut.GetIndexedLookup()
    assert lut.GetNumberOfAnnotatedValues() == 3
    assert lut.GetAnnotation(0) == "Left"
    assert scene.scalar_bar.GetTitle() == "Region"
    with pytest.raises(ValueError):
        s.extrema()
    with pytest.raises(ValueError):
        s.fit_range("data")

    s.new_problem("linear_elasticity", name="Study")
    s.add_material("Steel_S355")
    s.assign_section("Right", "Steel_S355")
    assert "part:material" in s.color_options()
    s.set_view(color_by="part:material")
    scene.sync()
    names = entry.part_names
    assert names[0] == "Steel_S355" and names[-1] == "(none)"


# -- IDs and find -------------------------------------------------------------------
def test_find_by_original_and_default_ids():
    from meshioplusplus_gui.session import Session

    mesh = _two_parts()
    mesh.point_data["T"] = np.asarray(mesh.points)[:, 0]
    s = Session()
    s.add(mesh, "model")
    hit = s.find("node", 3)
    assert hit["index"] == 2 and hit["values"]["point:T"] == mesh.points[2][0]
    hit = s.execute("session.find('cell', 1)")
    assert s.last_result["cell_type"] == "hexahedron"
    assert len(s.last_result["nodes"]) == 8 and min(s.last_result["nodes"]) >= 1
    mesh2 = _two_parts()
    mesh2.point_data["abaqus:id"] = np.arange(len(mesh2.points)) * 10 + 100
    s.add(mesh2, "abq")
    hit = s.find("node", 120)
    assert hit["index"] == 2
    with pytest.raises(KeyError):
        s.find("node", 3)
    with pytest.raises(ValueError):
        s.find("face", 1)


def test_id_labels_limit_and_highlight_fallback(monkeypatch):
    from meshioplusplus_gui import results_display as rd
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_two_parts(), "model")
    scene = Scene(s)
    s.set_view(labels="nodes")
    scene.sync()
    entry = scene._entries["model"]
    assert entry.labels_count == len(s.document().mesh.points)
    assert entry.labels.GetVisibility()
    s.set_view(labels="cells")
    scene.sync()
    assert entry.labels_count > 0  # one per visible face of the volume cells

    monkeypatch.setattr(rd, "LABEL_LIMIT", 3)
    s.set_view(labels="nodes")
    entry.labels_key = None
    scene.sync()
    assert entry.labels_count == 0 and "too many" in entry.labels_note
    scene.highlight_cells([0])
    scene.sync()
    assert entry.labels_count == 8  # the nodes of the highlighted hexahedron
    with pytest.raises(ValueError):
        s.set_view(labels="faces")


# -- shrink and mesh checks ----------------------------------------------------------
def test_shrink_and_mesh_checks():
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_plate(fin=True), "plate")
    scene = Scene(s)
    s.set_view(mesh_check="free_edges")
    scene.sync()
    entry = scene._entries["plate"]
    assert entry.check_count == 16 + 3  # the plate's rim and the fin's
    assert entry.check.GetVisibility()
    s.set_view(mesh_check="non_manifold")
    scene.sync()
    assert entry.check_count == 1  # the edge the fin stands on

    s.set_view(shrink=0.5, mesh_check=None)
    scene.sync()
    drawn = entry.mapper.GetInput()
    assert drawn.GetNumberOfPoints() == 4 * len(s.document().mesh.cells[0])
    with pytest.raises(ValueError):
        s.set_view(shrink=0.0)


# -- window --------------------------------------------------------------------------
@needs_qtbot
def test_window_parts_find_and_inspection_toggles(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_two_parts(), "model")
    qtbot.waitUntil(lambda: win.doc_list.count() == 1)
    items = [win.field_box.itemText(i) for i in range(win.field_box.count())]
    assert "part:block" in items and "part:region" in items
    win.field_box.setCurrentText("part:cell_type")
    assert win.session.document().view.color_by == "part:cell_type"
    assert not win.commands["extrema"].isEnabled()

    win.commands["cell_ids"].trigger()
    assert win.session.document().view.labels == "cells"
    win.commands["free_edges"].trigger()
    assert win.session.document().view.mesh_check == "free_edges"
    assert "0 free edges" in win.extrema_label.text()  # a closed solid
    win.commands["shrink"].trigger()
    assert win.session.document().view.shrink == 0.8

    from PySide6.QtWidgets import QInputDialog

    monkeypatch.setattr(
        QInputDialog, "getText", staticmethod(lambda *a, **k: ("cell 2", True))
    )
    win.commands["find"].trigger()
    qtbot.waitUntil(lambda: "cell 2" in win.readout.text())
    assert win.session.log[-1] == "session.find('cell', 2)"
    assert win.scene._found[1].GetVisibility()
    assert win.scene._highlighted == {"model": (1,)}
    win.close()
