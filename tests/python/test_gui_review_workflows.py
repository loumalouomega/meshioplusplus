"""CAD revision review, boundary coverage and layered scenes (roadmap 20.2-20.6)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.problem import (  # noqa: E402
    BoundaryCondition,
    ProblemDefinition,
)
from meshioplusplus_gui.session import Session  # noqa: E402

_QUADS = np.array([[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])


def _plate(bore_x: float) -> "mio.Mesh":
    """A square outer wall of side 10 around a square bore wall at ``bore_x``."""
    ring = [[0, 0], [10, 0], [10, 10], [0, 10]]
    bore = [[bore_x, 4], [bore_x + 2, 4], [bore_x + 2, 6], [bore_x, 6]]
    pts, cells = [], []
    for loop in (ring, bore):
        base = len(pts)
        pts += [[x, y, 0.0] for x, y in loop] + [[x, y, 1.0] for x, y in loop]
        cells += (_QUADS + base).tolist()
    return mio.Mesh(
        np.array(pts, float),
        [("quad", np.array(cells))],
        cell_sets={"outer": [np.arange(4)], "bore": [np.arange(4, 8)]},
    )


def _review_session():
    s = Session()
    s.add(_plate(3.0), "old")
    s.add(_plate(4.0), "new")
    s.problem = ProblemDefinition(name="p")
    s.problem.conditions.append(
        BoundaryCondition(
            name="load", kind="force", region="bore", value=[10.0, 0.0, 0.0]
        )
    )
    return s


def test_moved_bore_highlights_both_walls_without_changing_the_outside_box():
    s = _review_session()
    out = s.review_revision("old", "new", 1e-6)
    assert np.isclose(out["max_deviation"], 1.0)
    walls = {(r["direction"], r["source"]) for r in out["rows"]}
    assert walls == {("old → new", "bore"), ("new → old", "bore")}
    for k, row in enumerate(out["rows"]):
        s.show_deviation(k)
        assert s.active == ("old" if row["direction"].startswith("old") else "new")
        assert s.working_selection() and set(s.working_selection()) <= {4, 5, 6, 7}


def test_split_loaded_face_needs_approval_before_the_load_transfers():
    old = mio.Mesh(
        np.array([[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0.0]]),
        [("quad", np.array([[0, 1, 2, 3]]))],
        cell_sets={"face": [np.array([0])]},
    )
    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0.0]])
    new = mio.Mesh(
        pts,
        [("quad", np.array([[0, 1, 4, 3], [1, 2, 5, 4]]))],
        cell_sets={"a": [np.array([0])], "b": [np.array([1])]},
    )
    s = Session()
    s.add(old, "old")
    s.add(new, "new")
    s.problem = ProblemDefinition(name="p")
    s.problem.conditions.append(
        BoundaryCondition(
            name="F",
            kind="force",
            region="face",
            value=[10.0, 0.0, 0.0],
            distribution="total_force",
        )
    )
    out = s.review_revision("old", "new")
    assert out["blocked"]
    assert out["entries"][0]["affected_assignments"] == ["force F"]
    with pytest.raises(ValueError, match="approve or resolve"):
        s.transfer_reviewed_assignments()
    assert s.problem.conditions[0].region == "face"
    assert s.approve_face("face") is False
    assert s.undo_face_decision() == "face"
    with pytest.raises(ValueError):
        s.transfer_reviewed_assignments()
    s.approve_face("face")
    assert s.transfer_reviewed_assignments() == 2
    regions = [c.region for c in s.problem.conditions]
    assert regions == ["a", "b"]
    assert [c.value[0] for c in s.problem.conditions] == [5.0, 5.0]
    s.undo_assignment_transfer()
    assert [c.region for c in s.problem.conditions] == ["face"]


def _cube():
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1.0],
        ]
    )
    quads = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ]
    sets = {f"s{i}": [np.array([i])] for i in range(6)}
    return mio.Mesh(pts, [("quad", np.array(quads))], cell_sets=sets)


def test_unit_cube_with_one_unassigned_side():
    s = Session()
    s.add(_cube(), "cube")
    s.problem = ProblemDefinition(name="p")
    for i in range(5):
        s.problem.conditions.append(
            BoundaryCondition(name=f"c{i}", kind="pressure", region=f"s{i}", value=1.0)
        )
    report = s.boundary_coverage()
    (patch,) = [p for p in report.patches if p.status == "unassigned"]
    assert np.isclose(patch.area, 1.0) and patch.regions == ["s5"]
    assert np.allclose(patch.normal, (-1, 0, 0))
    assert s.select_patch(patch.patch_id) == [5]


def test_reversed_contact_partner_is_identified():
    def pair(upper):
        pts = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        pts += [[x, y, 0.1] for x, y, _ in pts]
        return mio.Mesh(
            np.array(pts, float),
            [("quad", np.array([[0, 1, 2, 3], upper]))],
            cell_sets={"m": [np.array([0])], "s": [np.array([1])]},
        )

    s = Session()
    s.add(pair([4, 7, 6, 5]), "good")
    s.add(pair([4, 5, 6, 7]), "flipped")
    good = s.contact_coverage("m", "s", 0.2, document="good")
    bad = s.contact_coverage("m", "s", 0.2, document="flipped")
    assert good.opposing_normals and not good.reversed_normal
    assert bad.reversed_normal
    with pytest.raises(ValueError, match="matched"):
        s.activate("good")
        s.select_unmatched("m", "s", "fix", 0.2)
    assert s.select_unmatched("m", "s", "fix", 0.01) == 2
    assert s.selection_cells("fix").tolist() == [0, 1]


def _thermal_box():
    n = 4
    xs = np.linspace(0, 1, n + 1)
    pts = np.array([[x, y, z] for z in xs for y in xs for x in xs])
    idx = np.arange(len(pts)).reshape(n + 1, n + 1, n + 1)
    hexa = [
        [
            idx[k, j, i],
            idx[k, j, i + 1],
            idx[k, j + 1, i + 1],
            idx[k, j + 1, i],
            idx[k + 1, j, i],
            idx[k + 1, j, i + 1],
            idx[k + 1, j + 1, i + 1],
            idx[k + 1, j + 1, i],
        ]
        for k in range(n)
        for j in range(n)
        for i in range(n)
    ]
    mesh = mio.Mesh(pts, [("hexahedron", np.array(hexa))])
    mesh.point_data["T"] = pts[:, 0] + pts[:, 1]
    mesh.point_data["speed"] = pts[:, 2]
    mesh.point_data["p"] = pts[:, 1] ** 2
    mesh.point_data["U"] = np.stack([pts[:, 2], 0 * pts[:, 0], 0 * pts[:, 0]], axis=1)
    return mesh


def test_isosurface_coloured_by_speed_reopens_beside_a_pressure_cut():
    s = Session()
    s.add(_thermal_box(), "box")
    s.add_result_layer(
        "iso", "contour", "point:T", "point:speed", params={"levels": [1.0]}
    )
    s.add_result_layer(
        "cut",
        "slice",
        "point:p",
        cmap="viridis",
        color_range=(0.0, 1.0),
        params={"origin": [0.5, 0.5, 0.5], "normal": [0, 0, 1]},
    )
    legends = s.layer_stack.legends()
    assert [x["color_field"] for x in legends] == ["point:speed", "point:p"]
    s.save_scene(
        "both",
        camera={
            "position": [0, 0, 5],
            "focal_point": [0, 0, 0],
            "view_up": [0, 1, 0],
            "parallel_scale": 1,
            "view_angle": 30,
        },
    )
    for name in ("iso", "cut"):
        s.remove_result_layer(name)
    s.apply_view_preset("both")
    meshes = dict((x.name, m) for x, m in s.layer_meshes())
    assert set(meshes) == {"iso", "cut"}
    iso = meshes["iso"]
    assert np.allclose(iso.points[:, 0] + iso.points[:, 1], 1.0)
    assert np.allclose(np.asarray(iso.point_data["speed"]), iso.points[:, 2])
    # Hiding either layer keeps the other.
    s.set_result_layer("iso", visible=False)
    assert [x.name for x, _ in s.layer_meshes()] == ["cut"]
    s.set_result_layer("iso", visible=True)
    s.solo_result_layer("cut")
    assert [x.name for x, _ in s.layer_meshes()] == ["cut"]
    s.solo_result_layer()
    assert len(s.layer_meshes()) == 2
    s.lock_result_layer("cut")
    with pytest.raises(ValueError, match="locked"):
        s.remove_result_layer("cut")
    assert s.duplicate_result_layer("cut") == "cut (copy)"
    # A removed source is named.
    mesh = s.documents["box"].mesh.copy()
    del mesh.point_data["speed"]
    s.set_mesh(mesh)
    assert s.missing_layer_sources() == ["iso: missing field 'point:speed' of 'box'"]


def test_threshold_and_glyph_layers():
    s = Session()
    s.add(_thermal_box(), "box")
    s.add_result_layer("hot", "threshold", "point:T", params={"low": 1.5})
    s.add_result_layer("flow", "glyph", "point:U", params={"scale": 0.1, "stride": 7})
    meshes = {x.name: m for x, m in s.layer_meshes()}
    assert meshes["hot"].points[:, :2].sum(axis=1).min() >= 1.0
    assert meshes["flow"].cells[0].type == "line"
    with pytest.raises(ValueError, match="no cell"):
        s.add_result_layer("none", "threshold", "point:T", params={"low": 10.0})
    with pytest.raises(KeyError):
        s.add_result_layer("x", "slice", "point:nothing")


def test_review_dock_drives_the_commands(qtbot):
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_plate(3.0), "old")
    win.session.add(_plate(4.0), "new")
    dock = win.review_dock
    dock.refresh()
    dock.old.setCurrentText("old")
    dock.new.setCurrentText("new")
    result = dock.compare()
    assert result is not None and dock.deviations.rowCount() == len(result["rows"])
    dock.deviations.selectRow(0)
    assert win.session.working_selection()
    dock.classify()
    assert dock.patches.rowCount() >= 1
    win.session.documents["old"].mesh.point_data["x"] = np.arange(16.0)
    dock.refresh()
    dock.layer_document.setCurrentText("old")
    dock.layer_kind.setCurrentText("slice")
    dock.layer_source.setCurrentText("point:x")
    dock.layer_color.setCurrentText("point:x")
    dock.layer_params.setText("origin=0 0 0.5 normal=0 0 1")
    dock.add_layer()
    assert dock.layers_table.rowCount() == 1, dock.status.text()
    assert len(win.scene._layer_actors) == 1
    dock.layers_table.selectRow(0)
    dock.remove_layer()
    assert not win.scene._layer_actors
    assert any("review_revision" in line for line in win.session.log)
