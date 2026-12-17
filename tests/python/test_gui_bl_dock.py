"""Boundary-layer stack design."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import bl_design as bl  # noqa: E402

ARGS = dict(y_plus=1, velocity=10, length=1, nu=1.5e-5, ratio=1.2,
            thickness=0.02, core_size=0.01)  # fmt: skip


def test_plan_reaches_the_thickness():
    r = bl.plan(**ARGS)
    assert r["total"][-1] >= 0.02 > r["total"][-2]
    assert r["heights"][0] == pytest.approx(r["first"])
    assert r["heights"][1] / r["heights"][0] == pytest.approx(1.2)
    assert r["transition"] == pytest.approx(0.01 / r["last"])
    assert bl.plan(**{**ARGS, "y_plus": 30})["first"] > 20 * r["first"]


def test_bad_inputs():
    with pytest.raises(ValueError, match="positive: nu"):
        bl.plan(**{**ARGS, "nu": 0})
    with pytest.raises(ValueError, match="at least 1"):
        bl.plan(**{**ARGS, "ratio": 0.9})
    with pytest.raises(ValueError, match="not below"):
        bl.plan(**{**ARGS, "thickness": 1e-6})


def test_dock(qtbot):
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = BoundaryLayerDock(win)
    res = dock.design()
    assert (
        dock.table.rowCount() == res["count"] and "layer(s) reach" in dock.status.text()
    )
    dock.fields["core_size"].setValue(10.0)
    dock.design()
    assert "abrupt" in dock.status.text()
    dock.fields["ratio"].setValue(1.0)
    assert dock.design()["count"] > res["count"]
    dock.fields["velocity"].setValue(0.0)
    assert dock.design() is None and "Cannot design" in dock.status.text()


def test_solve_stack_for_each_unknown():
    from meshioplusplus_gui import bl_design as bl

    t = bl.stack_thickness(1e-3, 1.2, 10)
    assert t == pytest.approx(1e-3 * (1.2**10 - 1) / 0.2)
    assert bl.stack_thickness(2.0, 1.0, 5) == 10.0
    assert bl.solve_stack(first=1e-3, ratio=1.2, count=10)["thickness"] == (
        pytest.approx(t)
    )
    f = bl.solve_stack(ratio=1.2, count=10, thickness=t)
    assert f["first"] == pytest.approx(1e-3) and f["solved"] == "first"
    r = bl.solve_stack(first=1e-3, count=10, thickness=t)
    assert r["ratio"] == pytest.approx(1.2, rel=1e-9)
    n = bl.solve_stack(first=1e-3, ratio=1.2, thickness=t * 0.99)
    assert n["count"] == 10 and n["achieved"] >= t * 0.99
    assert bl.solve_stack(first=0.5, ratio=1.0, thickness=2.0)["count"] == 4
    for bad in (
        dict(first=1e-3, ratio=1.2, count=10, thickness=1.0),
        dict(first=1e-3, ratio=1.2),
        dict(first=-1, ratio=1.2, count=3),
        dict(first=1.0, ratio=0.5, count=3),
        dict(first=1.0, ratio=1.2, count=2.5),
        dict(first=1.0, ratio=1.2, thickness=0.5),
        dict(first=1.0, count=5, thickness=2.0),
    ):
        with pytest.raises(ValueError):
            bl.solve_stack(**bad)
    a = bl.assumptions(1.0, 10.0, 1.0, 1.5e-5)
    assert a["reynolds"] == pytest.approx(10 / 1.5e-5) and "flat plate" in a["model"]


def test_dock_solves_and_states_assumptions(qtbot):
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = BoundaryLayerDock(win)
    dock.design()
    assert "Assumes flat plate" in dock.status.text()
    dock.solve_for.setCurrentText("thickness")
    dock.first_height.setValue(1e-3)
    dock.count.setValue(10)
    dock.fields["ratio"].setValue(1.2)
    res = dock.solve()
    assert res["thickness"] == pytest.approx(0.025959, rel=1e-3)
    assert dock.table.rowCount() == 10
    assert dock.fields["thickness"].value() == pytest.approx(res["thickness"], rel=1e-6)
    dock.solve_for.setCurrentText("ratio")
    assert dock.solve()["ratio"] == pytest.approx(1.2, rel=1e-5)
    dock.solve_for.setCurrentText("count")
    dock.fields["ratio"].setValue(0.5)
    assert dock.solve() is None and "Cannot solve" in dock.status.text()


def _channel(gap):
    import numpy as np

    import meshioplusplus as mio

    # Two facing walls ``gap`` apart: normals +z (lower) and -z (upper).
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, gap], [1, 0, gap], [0, 1, gap]],
        float,
    )
    tris = np.array([[0, 1, 2], [3, 5, 4]])
    return mio.Mesh(pts, [("triangle", tris)], cell_sets={"Wall": [np.arange(2)]})


def test_collision_rays_report_clearance():
    from meshioplusplus_gui.boundary_layers import collision_rays

    r = collision_rays(_channel(0.5), "Wall", 0.2)
    assert r["cells"] == [0, 1] and r["opposite"] == [1, 0]
    assert r["gap"][0] == pytest.approx(0.5)
    assert r["clearance"][0] == pytest.approx(0.1) and r["colliding"] == []
    assert r["end"][0][2] == pytest.approx(0.2)
    tight = collision_rays(_channel(0.5), "Wall", 0.3)
    assert tight["colliding"] == [0, 1]
    assert tight["clearance"][0] == pytest.approx(-0.1)
    with pytest.raises(ValueError):
        collision_rays(_channel(0.5), "Missing", 0.2)
    with pytest.raises(ValueError):
        collision_rays(_channel(0.5), "Wall", 0.0)


def test_dock_previews_the_rays(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_channel(0.5), "ch")
    win.scene = Scene(win.session)
    dock = BoundaryLayerDock(win)
    assert dock.preview_rays() is None and "Name the wall" in dock.status.text()
    dock.wall.setText("Wall")
    dock.fields["thickness"].setValue(0.3)
    res = dock.preview_rays()
    assert len(res["colliding"]) == 2 and "2 would collide" in dock.status.text()
    assert len(win.scene._overlay_actors) == 1
    dock.fields["thickness"].setValue(0.1)
    dock.preview_rays()
    assert "0 would collide" in dock.status.text()
    dock.wall.setText("Nope")
    assert dock.preview_rays() is None and "Cannot preview" in dock.status.text()


def test_facet_normals_and_growth_side(qtbot):
    from meshioplusplus_gui.boundary_layers import facet_normals
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    res = facet_normals(_channel(0.5), "Wall", 0.25)
    assert res["cells"] == [0, 1]
    assert res["normal"][0].tolist() == pytest.approx([0, 0, 1])
    assert res["normal"][1].tolist() == pytest.approx([0, 0, -1])
    assert res["end"][0][2] == pytest.approx(0.25)
    assert facet_normals(_channel(0.5), "Wall")["end"][0][2] > 0
    with pytest.raises(ValueError):
        facet_normals(_channel(0.5), "Missing")
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_channel(0.5), "ch")
    win.scene = Scene(win.session)
    dock = BoundaryLayerDock(win)
    assert dock.show_normals() is None and "Name the wall" in dock.status.text()
    dock.wall.setText("Wall")
    out = dock.show_normals()
    assert "along the facet normal" in dock.status.text()
    assert out["growth"][0][2] > out["centre"][0][2]
    dock.inward.setChecked(True)
    out = dock.show_normals()
    assert "against" in dock.status.text() and out["growth"][0][2] < 0
    assert len(win.scene._overlay_actors) == 1


def test_compare_strategies_for_a_narrow_channel(qtbot):
    from meshioplusplus_gui import bl_design as bl
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    # 10 layers of 1 mm at ratio 1.2 are 25.96 mm thick: too much for a 40 mm gap.
    rows = bl.compare_strategies(1e-3, 1.2, 10, 0.04, core_size=0.01)
    by = {r["strategy"]: r for r in rows}
    assert [r["strategy"] for r in rows] == [
        "full",
        "truncate",
        "reduce growth",
        "exclude",
    ]
    assert not by["full"]["fits"] and by["full"]["thickness"] == pytest.approx(
        0.02596, rel=1e-3
    )
    assert by["truncate"]["count"] < 10 and by["truncate"]["fits"]
    assert by["truncate"]["thickness"] <= 0.02
    assert by["reduce growth"]["count"] == 10 and by["reduce growth"]["fits"]
    assert by["reduce growth"]["ratio"] < 1.2
    assert by["reduce growth"]["thickness"] == pytest.approx(0.02)
    assert by["exclude"]["count"] == 0 and by["exclude"]["jump"] is None
    assert by["truncate"]["jump"] == pytest.approx(0.01 / by["truncate"]["last"])
    roomy = {r["strategy"]: r for r in bl.compare_strategies(1e-3, 1.2, 10, 0.2)}
    assert roomy["full"]["fits"] and roomy["truncate"]["count"] == 10
    assert roomy["reduce growth"]["note"] == "no reduction needed"
    tight = {r["strategy"]: r for r in bl.compare_strategies(1e-3, 1.2, 10, 0.01)}
    assert "not possible" in tight["reduce growth"]["note"]
    with pytest.raises(ValueError):
        bl.compare_strategies(1e-3, 1.2, 10, 0.0)
    win = QMainWindow()
    qtbot.addWidget(win)
    dock = BoundaryLayerDock(win)
    dock.first_height.setValue(1e-3)
    dock.count.setValue(10)
    dock.fields["ratio"].setValue(1.2)
    dock.gap.setValue(0.04)
    out = dock.compare()
    assert len(out) == 4 and dock.table.rowCount() == 4
    assert (
        "truncate" in dock.status.text() and "collides" in dock.table.item(0, 2).text()
    )
    dock.gap.setValue(0.0)
    assert dock.compare() is None and "Cannot compare" in dock.status.text()


def _layered_wall(heights=(0.1, 0.1, 0.1, 0.1)):
    """A unit square wall on z = 0 split into two wedge columns, one layer
    each, with the layer top at the given heights (one per node)."""
    import numpy as np

    import meshioplusplus as mio

    base = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    top = base + np.column_stack([np.zeros(4), np.zeros(4), heights])
    pts = np.vstack([base, top])
    tris = np.array([[0, 1, 2], [1, 3, 2]])
    wedges = np.array([[0, 1, 2, 4, 5, 6], [1, 3, 2, 5, 7, 6]])
    return mio.Mesh(
        pts,
        [("triangle", tris), ("wedge", wedges)],
        cell_sets={"Wall": [np.arange(2), np.array([], dtype=int)]},
    )


def test_measure_the_achieved_first_height(qtbot):
    from meshioplusplus_gui.boundary_layers import measure_first_height
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    res = measure_first_height(_layered_wall(), ["Wall"], requested=0.1)
    row = res["Wall"]
    assert row["nodes"] == 4 and row["missing"] == 0 and row["survival"] == 1.0
    assert row["mean"] == pytest.approx(0.1) and row["within_10pct"] == 1.0
    uneven = measure_first_height(
        _layered_wall((0.1, 0.1, 0.2, 0.2)), ["Wall"], requested=0.1
    )["Wall"]
    assert uneven["minimum"] == pytest.approx(0.1)
    assert uneven["maximum"] == pytest.approx(0.2)
    assert uneven["within_10pct"] == pytest.approx(0.5)
    with pytest.raises(ValueError):
        measure_first_height(_layered_wall(), ["Missing"])
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_layered_wall(), "w")
    dock = BoundaryLayerDock(win)
    assert dock.measure() is None and "Name the wall" in dock.status.text()
    dock.wall.setText("Wall")
    dock.first_height.setValue(0.1)
    out = dock.measure()
    assert "Wall" in out and "100% within 10%" in dock.table.item(0, 2).text()
    assert "100% survive" in dock.table.item(0, 1).text()
    assert "1-1 layer(s)" in dock.table.item(0, 2).text()
    assert "y+" in dock.table.item(0, 2).text() and out["Wall"]["y_plus"]["mean"] > 0
    dock.wall.setText("Nope")
    assert dock.measure() is None and "Cannot measure" in dock.status.text()


def test_assign_roles_and_skip():
    import numpy as np
    from meshioplusplus_gui.boundary_layers import assign_roles, collision_rays

    import meshioplusplus as mio

    m = _channel(0.5)
    m.cell_sets = {
        "Wall": [np.array([0])],
        "Lid": [np.array([1])],
        "Both": [np.array([0])],
    }
    r = assign_roles(m, {"Wall": "wall", "Lid": "symmetry"})
    assert r["growth"] == [0] and r["blocked"] == [1]
    assert r["regions"]["Lid"] == dict(role="symmetry", facets=1)
    with pytest.raises(ValueError):
        assign_roles(m, {"Wall": "paint"})
    with pytest.raises(ValueError):
        assign_roles(m, {"Nope": "wall"})
    with pytest.raises(ValueError):
        assign_roles(m, {"Wall": "wall", "Both": "exclude"})
    full = _channel(0.5)
    assert isinstance(full, mio.Mesh)
    skipped = collision_rays(full, "Wall", 0.2, skip=[1])
    assert skipped["cells"] == [0]


def test_dock_assigns_roles(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_channel(0.5), "ch")
    win.scene = Scene(win.session)
    dock = BoundaryLayerDock(win)
    dock.roles.setText("Wall=wall")
    assert dock.assign_roles()["growth"] == [0, 1]
    dock.roles.setText("Wall")
    assert dock.assign_roles() is None and "Cannot assign" in dock.status.text()
    dock.roles.setText("Wall=exclude")
    dock.assign_roles()
    dock.wall.setText("Wall")
    dock.fields["thickness"].setValue(0.1)
    res = dock.preview_rays()
    assert res is None or res["cells"] == []


def test_achieved_y_plus_inverts_the_first_height():
    h = bl.first_height(30.0, 10.0, 1.0, 1.5e-5)
    assert bl.achieved_y_plus(h, 10.0, 1.0, 1.5e-5) == pytest.approx(30.0)
    arr = bl.achieved_y_plus([h, 2 * h], 10.0, 1.0, 1.5e-5)
    assert arr.tolist() == pytest.approx([30.0, 60.0])


def test_dock_attaches_the_wall_y_plus(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_layered_wall((0.1, 0.1, 0.2, 0.2)), "w")
    dock = BoundaryLayerDock(win)
    assert dock.attach_y_plus() is None and "Name the wall" in dock.status.text()
    dock.wall.setText("Wall")
    values = dock.attach_y_plus()
    field = win.session.documents["w"].mesh.point_data["first_layer_y_plus"]
    assert np.allclose(field, values, equal_nan=True) and np.nanmax(field) > 0
    win.session.undo()
    assert "first_layer_y_plus" not in win.session.documents["w"].mesh.point_data
    dock.wall.setText("Nope")
    assert dock.attach_y_plus() is None and "Cannot colour" in dock.status.text()


def test_layer_thickness_follows_the_stack():
    import numpy as np
    from meshioplusplus_gui.boundary_layers import layer_thickness

    import meshioplusplus as mio

    base = np.array([[0, 0, 0], [1, 0, 0], [0, 1.0, 0]])
    pts = np.vstack([base, base + [0, 0, 0.1], base + [0, 0, 0.3]])
    mesh = mio.Mesh(
        pts,
        [
            ("triangle", np.array([[0, 1, 2]])),
            ("wedge", np.array([[0, 1, 2, 3, 4, 5], [3, 4, 5, 6, 7, 8]])),
        ],
        cell_sets={"Wall": [np.arange(1), np.array([], dtype=int)]},
    )
    row = layer_thickness(mesh, ["Wall"])["Wall"]
    assert row["layers"] == (2, 2.0, 2) and row["missing"] == 0
    assert row["thickness"][1] == pytest.approx(0.3)
    flat = layer_thickness(_layered_wall((0.1, 0.1, 0.2, 0.2)), ["Wall"])["Wall"]
    assert flat["layers"][2] == 1
    assert flat["thickness"][0] == pytest.approx(0.1)
    assert flat["thickness"][2] == pytest.approx(0.2)
    with pytest.raises(ValueError):
        layer_thickness(mesh, ["Missing"])


def _patches():
    import numpy as np

    import meshioplusplus as mio

    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [0, 1, 1],
            [2, 0, 0],
            [2, 1, 0],
            [1, 0, 1],
        ],
        float,
    )
    tris = np.array(
        [
            [0, 1, 2],
            [0, 2, 3],  # Floor, normal +z
            [1, 6, 7],
            [1, 7, 2],  # Floor2, coplanar with the floor
            [0, 3, 5],
            [0, 5, 4],  # Side wall, normal +x
            [0, 4, 1],  # Inlet (no layers)
            [0, 1, 8],  # Mid, a plane at y = 0 with normal -y
        ]
    )
    sets = {
        "Floor": [np.array([0, 1])],
        "Floor2": [np.array([2, 3])],
        "Side": [np.array([4, 5])],
        "Inlet": [np.array([6])],
        "Mid": [np.array([7])],
    }
    return mio.Mesh(pts, [("triangle", tris)], cell_sets=sets)


def test_explain_neighbours_says_what_layers_do_at_each_join():
    from meshioplusplus_gui.boundary_layers import explain_neighbours

    roles = {
        "Floor": "wall",
        "Floor2": "wall",
        "Side": "wall",
        "Inlet": "exclude",
        "Mid": "symmetry",
    }
    rows = explain_neighbours(_patches(), roles)
    by = {(r["wall"], r["other"]): r for r in rows}
    smooth = by[("Floor", "Floor2")]
    assert smooth["shared"] == 2 and smooth["angle"] == pytest.approx(0.0)
    assert "continue across" in smooth["text"]
    corner = by[("Floor", "Side")]
    assert corner["angle"] == pytest.approx(90.0) and "corner of 90" in corner["text"]
    assert "step in thickness" in by[("Floor", "Inlet")]["text"]
    sym = by[("Floor", "Mid")]
    assert sym["angle"] == pytest.approx(90.0) and "off by 0 deg" in sym["text"]
    assert ("Inlet", "Floor") not in by and ("Mid", "Floor") not in by  # walls only
    with pytest.raises(ValueError, match="must be one of"):
        explain_neighbours(_patches(), {"Floor": "glass"})
    with pytest.raises(ValueError, match="no surface facets"):
        explain_neighbours(_patches(), {"Floor": "wall", "Nope": "wall"})


def test_dock_explains_the_patch_joins(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_patches(), "m")
    dock = BoundaryLayerDock(win)
    assert dock.explain() is None and "Assign the layer roles" in dock.status.text()
    dock.roles.setText("Floor=wall, Side=wall, Inlet=exclude")
    dock.assign_roles()
    rows = dock.explain()
    assert (
        len(rows) == 4 and "corner of 90" in dock.status.text()
    )  # each wall, each side
    dock.roles.setText("Floor=wall, Floor2=wall")
    dock.assign_roles()
    assert "continue across" in dock.explain()[0]["text"]


def test_dock_paints_selected_facets_with_a_role(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_patches(), "m")
    dock = BoundaryLayerDock(win)
    assert dock.paint() is None and "Name the patch" in dock.status.text()
    dock.paint_name.setText("Painted")
    assert dock.paint() is None and "Select some facets" in dock.status.text()
    win.session.select_cells([4, 5])  # the side wall
    dock.paint_role.setCurrentText("wall")
    res = dock.paint()
    assert res["regions"]["Painted"] == dict(role="wall", facets=2)
    assert dock.roles.text() == "Painted=wall"
    win.session.select_cells([6])
    dock.paint_name.setText("Open")
    dock.paint_role.setCurrentText("exclude")
    res = dock.paint()
    assert set(res["regions"]) == {"Painted", "Open"} and res["blocked"] == [6]
    # the painted patches take part in the neighbour explanation
    assert any("step in thickness" in r["text"] for r in dock.explain())


def test_wall_surface_keeps_only_the_given_facets():
    from meshioplusplus_gui.boundary_layers import wall_surface

    surf = wall_surface(_patches(), [0, 1, 4])
    assert sum(len(b.data) for b in surf.cells) == 3
    assert len(surf.points) == 5  # the floor's four nodes plus one of the side wall
    assert surf.cells[0].data.max() < len(surf.points)
    with pytest.raises(ValueError, match="no triangle or quad"):
        wall_surface(_patches(), [])


def test_dock_grows_layers_from_the_wall_facets(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_patches(), "m")
    dock = BoundaryLayerDock(win)
    assert dock.grow() is None and "Cannot grow" in dock.status.text()
    dock.wall.setText("Floor")
    dock.first_height.setValue(0.01)
    dock.count.setValue(3)
    report = dock.grow()
    assert report["num_cells"] == 6  # two triangles, three layers each
    assert "m-layers" in win.session.documents
    assert win.session.document().name == "m"  # the surface stays active
    wedges = sum(
        len(b.data)
        for b in win.session.documents["m-layers"].mesh.cells
        if b.type == "wedge"
    )
    assert wedges == 6 and "Grew 6 cell(s)" in dock.status.text()
    # roles replace the region name: only the wall patches grow
    dock.roles.setText("Floor=wall, Side=wall, Inlet=exclude")
    dock.assign_roles()
    again = dock.grow()
    assert (
        again["num_cells"] == 12
        and len([n for n in win.session.documents if n.endswith("-layers")]) == 1
    )


def test_layers_over_a_symmetry_plane_are_held_in_it():
    import numpy as np
    from meshioplusplus_gui.boundary_layers import hold_on_plane

    import meshioplusplus as mio

    # half a roof: the ridge sits on x = 0, the slope tilts the layer normals there
    pts = np.array(
        [[-1, 0, 0], [0, 0, 1], [1, 0, 0], [-1, 1, 0], [0, 1, 1], [1, 1, 0]], float
    )
    pts = pts[[1, 2, 4, 5]]  # the right slope only; the ridge is points 0 and 2
    quads = np.array([[0, 1, 3, 2]])
    surface = mio.Mesh(pts, [("quad", quads)])
    grown = mio.boundary_layer(surface, 0.1, num_layers=2)
    n = len(pts)
    held, moved = hold_on_plane(grown, pts, [0, 0, 0], [1, 0, 0])
    ridge = [0, 2]
    for k in (1, 2):
        for i in ridge:
            assert held.points[k * n + i][0] == 0.0
    assert np.allclose(held.points[:n], pts)
    assert moved > 0
    assert moved == sum(
        abs(grown.points[k * n + i][0]) > 0 for k in (1, 2) for i in ridge
    )
    # a layout that does not follow k * n + i is returned as it was
    same, none = hold_on_plane(grown, pts[:1].repeat(5, 0), [0, 0, 0], [1, 0, 0])
    assert none == 0 and same is grown
    with pytest.raises(ValueError):
        hold_on_plane(grown, pts, [0, 0, 0], [0, 0, 0])


def test_dock_reads_the_symmetry_plane_field(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_patches(), "m")
    dock = BoundaryLayerDock(win)
    dock.wall.setText("Floor")
    dock.first_height.setValue(0.01)
    dock.symmetry_plane.setText("0 0 0")
    assert dock.grow() is None and "six numbers" in dock.status.text()
    dock.symmetry_plane.setText("0 0 0  1 0 0")
    assert dock.grow()["num_cells"] > 0
