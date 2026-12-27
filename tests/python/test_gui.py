"""The meshioplusplus-gui package: session/macros (no Qt, no VTK), the zero-copy
VTK adapter (VTK only) and the window (PySide6 + pytest-qt, offscreen)."""

import sys
from pathlib import Path

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import require_offscreen_gl

_SRC = (
    Path(__file__).resolve().parents[2]
    / "packages"
    / "python"
    / "meshioplusplus-gui"
    / "src"
)
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from meshioplusplus_gui.app import main as gui_main  # noqa: E402
from meshioplusplus_gui.session import Session, call_text  # noqa: E402


def _two_tets():
    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ]
    )
    cells = [("tetra", np.array([[0, 1, 2, 3], [1, 2, 3, 4]]))]
    return mio.Mesh(
        points,
        cells,
        point_data={"T": np.arange(5, dtype=float), "u": np.ones((5, 3))},
        cell_data={"id": [np.array([10, 20])]},
    )


def _mixed():
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]], dtype=float
    )
    cells = [("quad", np.array([[0, 1, 2, 3]])), ("triangle", np.array([[1, 4, 2]]))]
    return mio.Mesh(points, cells, cell_data={"c": [np.array([1.0]), np.array([2.0])]})


# -- session -------------------------------------------------------------------------
def test_call_text_round_trips():
    assert (
        call_text("session", "apply", "remesh", target=0.1)
        == "session.apply('remesh', target=0.1)"
    )


def test_commands_are_logged_and_replay(tmp_path):
    src = tmp_path / "a.vtu"
    mio.write(src, _two_tets())
    s = Session()
    s.execute(call_text("session", "open", str(src)))
    s.execute("session.set_view(color_by='point:T', show_edges=False)")
    s.execute("mesh = mio.extract_surface(mesh)")
    assert s.document().mesh.cells[0].type == "triangle"
    assert len(s.document().undo) == 1
    macro = tmp_path / "replay.py"
    s.save_macro(macro)

    t = Session()
    t.run_macro(str(macro))
    assert t.log == []  # a macro's own lines are not logged one by one
    np.testing.assert_array_equal(
        t.document().mesh.cells[0].data, s.document().mesh.cells[0].data
    )
    assert not t.document().view.show_edges  # the replayed choice, not the default


def test_view_validation_and_undo():
    s = Session()
    s.add(_two_tets(), "m")
    with pytest.raises(ValueError):
        s.set_view(color_by="point:nope")
    with pytest.raises(ValueError):
        s.set_view(kind="wireframe")
    s.color_by("cell:id")
    s.apply("extract_surface")
    assert s.document().view.color_by is None  # the field is gone with the old mesh
    s.undo()
    assert s.document().mesh.cells[0].type == "tetra"
    with pytest.raises(RuntimeError):
        s.undo()


def test_apply_report_leaves_document_and_as_new():
    s = Session()
    s.add(_two_tets(), "m")
    s.apply("extract_surface", as_new="skin")
    assert list(s.documents) == ["m", "skin"] and s.active == "skin"
    assert not s.document("m").view.visible and s.document("skin").view.visible
    assert s.namespace["mesh"] is s.document("skin").mesh
    with pytest.raises(AttributeError):
        s.apply("no_such_operation")


def test_named_macros_and_cli(tmp_path, monkeypatch, capsys):
    macros = tmp_path / "macros"
    macros.mkdir()
    (macros / "skin.py").write_text("session.apply('extract_surface')\n")
    monkeypatch.setenv("MESHIOPLUSPLUS_GUI_MACROS", str(macros))
    s = Session()
    s.add(_two_tets())
    s.execute("session.run_macro('skin')")
    assert s.log == ["session.run_macro('skin')"]
    assert s.document().mesh.cells[0].type == "triangle"
    with pytest.raises(FileNotFoundError):
        s.run_macro("missing")
    src = tmp_path / "a.vtu"
    mio.write(src, _two_tets())
    assert s.cli(["info", str(src)]) == 0


def test_headless_app(tmp_path):
    src = tmp_path / "a.vtu"
    mio.write(src, _two_tets())
    macro = tmp_path / "m.py"
    macro.write_text(
        "mesh = mio.extract_surface(mesh)\nsession.save(%r)\n"
        % str(tmp_path / "out.vtu")
    )
    log = tmp_path / "log.py"
    assert (
        gui_main(
            [str(src), "--macro", str(macro), "--headless", "--save-log", str(log)]
        )
        == 0
    )
    assert mio.read(tmp_path / "out.vtu").cells[0].type == "triangle"
    text = log.read_text()
    assert "session.open(" in text and "session.run_macro(" in text


# -- VTK adapter ------------------------------------------------------------------------
def test_vtk_adapter_zero_copy():
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.vtk_adapter import mesh_to_vtk
    from vtkmodules.util.numpy_support import vtk_to_numpy

    mesh = _two_tets()
    mesh.cells[0].data = mesh.cells[0].data.astype(np.int64)
    grid = mesh_to_vtk(mesh)
    assert grid.GetNumberOfCells() == 2 and grid.GetNumberOfPoints() == 5
    assert np.shares_memory(vtk_to_numpy(grid.GetPoints().GetData()), mesh.points)
    assert np.shares_memory(
        vtk_to_numpy(grid.GetPointData().GetArray("T")), mesh.point_data["T"]
    )
    conn = vtk_to_numpy(grid.GetCells().GetConnectivityArray())
    assert np.shares_memory(conn, mesh.cells[0].data)
    np.testing.assert_array_equal(
        vtk_to_numpy(grid.GetCellData().GetArray("id")), [10, 20]
    )


def test_vtk_adapter_mixed_and_surface():
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.vtk_adapter import mesh_to_vtk
    from vtkmodules.util.numpy_support import vtk_to_numpy

    grid = mesh_to_vtk(_mixed())
    assert [grid.GetCellType(i) for i in range(2)] == [9, 5]  # VTK_QUAD, VTK_TRIANGLE
    np.testing.assert_array_equal(
        vtk_to_numpy(grid.GetCellData().GetArray("c")), [1.0, 2.0]
    )
    assert grid.GetPoints().GetNumberOfPoints() == 5

    surf = mesh_to_vtk(_two_tets(), kind="surface")
    assert surf.GetNumberOfCells() == 6  # two tets sharing one face
    ids = vtk_to_numpy(surf.GetCellData().GetArray("id"))
    assert sorted(set(ids.tolist())) == [10, 20]


def test_headless_screenshot(tmp_path):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.render import Scene, screenshot

    s = Session()
    s.add(_two_tets())
    s.color_by("point:u")
    scene = Scene(s)
    assert scene.scalar_bar.GetVisibility()
    out = tmp_path / "shot.png"
    require_offscreen_gl()
    try:
        screenshot(s, out, size=(160, 120))
    except Exception as exc:  # no offscreen OpenGL in this environment
        pytest.skip(f"no offscreen OpenGL: {exc}")
    assert out.stat().st_size > 0


# -- window ---------------------------------------------------------------------------------
try:
    import pytestqt  # noqa: F401
    import qtconsole  # noqa: F401
except ImportError:  # pragma: no cover
    _HAS_QT = False
else:
    _HAS_QT = True


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_window_runs_commands(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window)
    window.session.add(_two_tets(), "m")
    qtbot.waitUntil(lambda: window.doc_list.count() == 1)
    window.field_box.setCurrentText("point:T")
    assert window.session.document().view.color_by == "point:T"
    assert window.session.log[-1] == "session.set_view(color_by='point:T')"
    window.run_command("session.apply('extract_surface')", background=True)
    qtbot.waitUntil(lambda: not window._busy, timeout=10000)
    assert window.session.document().mesh.cells[0].type == "triangle"
    assert window.scene.grid().GetNumberOfCells() == 6
    window.close()


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_console_cells_are_logged_once(qtbot, tmp_path):
    from meshioplusplus_gui.ui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window)
    shell = window.console.kernel_manager.kernel.shell
    window.session.add(_two_tets(), "m")
    shell.run_cell("mesh = mio.extract_surface(mesh)")
    assert window.session.document().mesh.cells[0].type == "triangle"
    shell.run_cell("session.execute('session.undo()')")  # logged by execute only
    shell.run_cell("%macro save " + str(tmp_path / "s.py"))
    assert window.session.log == ["mesh = mio.extract_surface(mesh)", "session.undo()"]
    assert window.session.document().mesh.cells[0].type == "tetra"
    window.close()


# -- phase 2: operation forms, pipeline export, progress and cancellation -------------
_CAD = (
    Path(__file__).resolve().parent / "meshes" / "cad_json" / "capped_cylinder.cad.json"
)


def test_catalogue_forms_follow_the_signatures():
    from meshioplusplus_gui.operations import catalogue, command_spec, op_spec

    ops = catalogue()
    assert "smooth" in ops and "clean" in ops and "view" not in ops
    assert not any(name.startswith("to_") for name in ops)
    smooth = op_spec("smooth")
    method = smooth.param("method")
    assert method.kind == "choice" and method.default == "taubin"
    assert {"taubin", "laplacian", "odt"} <= set(method.choices)
    assert smooth.param("iterations").kind == "int"
    assert smooth.param("fix_boundary").kind == "bool"
    assert "return_report" not in [p.name for p in smooth.params]
    target = op_spec("mesh_cad_surface").param("target_size")
    assert target.required and target.kind == "float"
    assert op_spec("crop").param("bbox").parse("(0, 0, 0, 1, 1, 1)") == (
        0,
        0,
        0,
        1,
        1,
        1,
    )
    assert smooth.non_default({"method": "taubin", "iterations": 3}) == {
        "iterations": 3
    }
    assert [p.name for p in command_spec("mesh_surface").params][:3] == [
        "target_size",
        "face_size",
        "edge_size",
    ]


def test_packaged_pipeline_spec_is_current():
    import meshioplusplus_gui

    root = Path(__file__).resolve().parents[2]
    packaged = Path(meshioplusplus_gui.__file__).with_name("pipeline_steps.json")
    assert packaged.read_text() == (root / "tools" / "pipeline_steps.json").read_text()


def test_pipeline_export_replays_the_session(tmp_path):
    src = tmp_path / "in.vtu"
    mio.write(src, mio.box(dims=(5, 5, 5), cell_type="tetra"))
    s = Session()
    s.execute(call_text("session", "open", str(src)))
    s.execute("session.set_view(show_edges=True)")
    s.execute("session.apply('clean', weld=True)")
    s.execute("session.apply('smooth', method='laplacian', iterations=3)")
    s.execute(call_text("session", "save", str(tmp_path / "gui.vtu")))
    doc = s.export_pipeline(tmp_path / "p.json")
    assert [op["Op"] for op in doc["Operations"]] == ["Clean", "Smooth"]
    mio.run_pipeline(str(tmp_path / "p.json"), output_path=str(tmp_path / "pipe.vtu"))
    np.testing.assert_allclose(
        mio.read(tmp_path / "pipe.vtu").points, mio.read(tmp_path / "gui.vtu").points
    )
    s.execute("mesh = mio.extract_surface(mesh)")
    with pytest.raises(ValueError, match="extract_surface"):
        s.export_pipeline(tmp_path / "q.json")


def test_cancel_leaves_the_document_and_results_are_kept():
    s = Session()
    s.add(mio.mesh_cad_surface(mio.read(_CAD), 0.2), "surface")
    events = []
    s.subscribe(lambda event, name: events.append(event))
    s._cancel.cancel()  # a stale request does not cancel the next run
    # cancel as soon as the run reports (the window's Cancel button does the
    # same from the Qt thread); the operation stops at its next checkpoint
    s.subscribe(lambda event, name: event == "progress" and s.cancel())
    with pytest.raises(mio.CancelledError):
        s.mesh_volume(max_size=0.01, as_new="volume")
    s._listeners.pop()
    assert list(s.documents) == ["surface"] and "progress" in events
    report = s.apply("compute_stats")
    assert s.last_result is report and "result" in events


# -- phase 3: CAD selection and meshing -------------------------------------------------
def test_cad_ids_selection_and_meshing():
    from meshioplusplus_gui import cad

    model = mio.read(_CAD)
    brep = model.info["brep"]
    kind, index = cad.entity_ids(model)
    assert set(index[kind == cad.FACE]) == set(range(len(brep["faces"])))
    assert set(index[kind == cad.EDGE]) == set(range(len(brep["edges"])))
    assert cad.edge_overlay(model) is None  # CAD JSON carries its own edges

    s = Session()
    s.add(model, "cad")
    s.execute("session.select(faces=[1])")
    s.execute("session.select(edges=[0], mode='add')")
    assert s.document().selection == {"faces": {1}, "edges": {0}}
    s.execute("session.mesh_surface(0.25, face_size=0.08)")
    surface = s.document("surface").mesh
    face = np.concatenate(surface.cell_data["cad:face"])
    tri = np.concatenate([np.full(len(b), b.dim == 2) for b in surface.cells])
    counts = np.bincount(face[tri & (face >= 0)])
    coarse = mio.mesh_cad_surface(model, 0.25)
    coarse_face = np.concatenate(coarse.cell_data["cad:face"])
    coarse_counts = np.bincount(coarse_face[coarse_face >= 0])
    # the selected face is refined much more than its neighbours, which only
    # grade towards it
    assert counts[1] / coarse_counts[1] > 2 * counts[0] / coarse_counts[0]

    s.execute("session.select(faces=[0])")
    assert cad.entity_of(surface, int(np.flatnonzero(face == 2)[0])) == ("face", 2)
    s.execute("session.boundary_layer(0.01, num_layers=2)")
    layers = s.document("layers").mesh
    assert any(b.type == "wedge" for b in layers.cells)
    sub = cad.faces_submesh(surface, [0])
    assert len(sub.cells[0]) == counts[0]
    s.execute("session.mesh_volume(document='surface')")
    assert any(b.type == "tetra" for b in s.document("volume").mesh.cells)
    replay = Session()
    replay.add(model, "cad")
    for line in s.log:
        replay.execute(line)
    assert list(replay.documents) == list(s.documents)


def test_step_read_draws_and_meshes_brep_edges(tmp_path):
    """STEP through OpenCASCADE: the read has face triangles only, so the
    B-rep's edges come from the sampled overlay; skipped without OCCT."""
    from meshioplusplus_gui import cad

    box = mio.extract_surface(
        mio.box(dims=(3, 3, 3), size=(2, 1, 1), cell_type="tetra")
    )
    mio.write(tmp_path / "box.step", box)  # the native writer needs no kernel
    try:
        model = mio.read(tmp_path / "box.step")
    except NotImplementedError:
        pytest.skip("this build reads STEP without OpenCASCADE")
    kind, index = cad.entity_ids(model)
    assert set(index[kind == cad.FACE]) == set(range(6))
    overlay = cad.edge_overlay(model)
    assert overlay is not None
    _, edge_index = cad.entity_ids(overlay)
    assert set(edge_index) == set(range(len(model.info["brep"]["edges"])))
    s = Session()
    s.add(model, "box")
    s.select(faces=[0])
    s.mesh_surface(0.3, face_size=0.1)
    assert set(np.concatenate(s.document().mesh.cell_data["cad:face"])) >= set(range(6))


def test_picking_returns_the_face_under_the_cursor():
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui import cad
    from meshioplusplus_gui.render import Scene
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    require_offscreen_gl()
    model = mio.read(_CAD)
    s = Session()
    s.add(model, "cad")
    scene = Scene(s)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(400, 300)
    scene.reset_camera()
    try:
        window.Render()
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"no offscreen OpenGL: {exc}")
    ren = scene.renderer
    kind, index = cad.entity_ids(model)
    points = np.asarray(model.points)
    diagonal = np.linalg.norm(points.max(0) - points.min(0))
    checked = 0
    offset = 0
    for block in model.cells:
        data = np.asarray(block.data)
        for row in range(0, len(data), 7):
            if kind[offset + row] != cad.FACE:
                continue
            ren.SetWorldPoint(*points[data[row]].mean(0), 1.0)
            ren.WorldToDisplay()
            hit = scene.pick(*ren.GetDisplayPoint()[:2])
            assert hit is not None and hit[0] == "cad"
            if hit[1] != "face":  # a cell at a face boundary: the edge wins
                continue
            # the hit is the face actually under the cursor: the picked
            # position lies next to a node of that face's cells
            nodes = _face_nodes(model, hit[2])
            gap = np.linalg.norm(points[nodes] - scene.last_pick_position, axis=1).min()
            assert gap < 0.05 * diagonal
            checked += 1
        offset += len(block)
    assert checked > 10
    s.select(faces=[0], edges=[1])
    scene.on_event("selection", "cad")  # the window forwards events on its thread
    entry = scene._entries["cad"]
    assert entry.highlight.GetVisibility()
    highlighted = entry.highlight.GetMapper().GetInput().GetNumberOfCells()
    # curved cells are subdivided for drawing, so at least one piece per cell
    assert highlighted >= len(cad.cells_of(model, faces=[0], edges=[1]))


def _face_nodes(mesh, face):
    from meshioplusplus_gui import cad

    kind, index = cad.entity_ids(mesh)
    nodes, offset = [], 0
    for block in mesh.cells:
        data = np.asarray(block.data)
        rows = (kind[offset : offset + len(data)] == cad.FACE) & (
            index[offset : offset + len(data)] == face
        )
        nodes.append(data[rows].reshape(-1))
        offset += len(data)
    return np.unique(np.concatenate(nodes))


# -- phase 4: series and probes -----------------------------------------------------------
def _write_series(tmp_path, steps=3):
    base = mio.box(dims=(4, 4, 4), cell_type="tetra")
    for k in range(steps):
        m = mio.Mesh(base.points, base.cells)
        m.point_data["T"] = base.points[:, 0] * (k + 1)
        mio.write(tmp_path / f"out_{k}.vtu", m)
    return str(tmp_path / "out_*.vtu")


def test_series_steps_and_probes(tmp_path):
    from meshioplusplus_gui.probe import probe_line

    pattern = _write_series(tmp_path)
    s = Session()
    s.execute(call_text("session", "open_series", pattern))
    doc = s.document()
    assert doc.series is not None and len(doc.series) == 3 and doc.step == 0
    s.execute("session.set_view(color_by='point:T', range=(0, 3))")
    s.execute("session.set_step(2)")
    assert doc.step == 2 and doc.view.color_by == "point:T" and doc.undo == []
    assert doc.time == doc.series.times[2]
    with pytest.raises(IndexError):
        s.set_step(5)
    with pytest.raises(ValueError):
        s.set_view(range=(1, 1))
    arc, values = s.probe((0, 0.5, 0.5), (1, 0.5, 0.5), n=10, field="T")
    np.testing.assert_allclose(values["T"], 3 * arc, atol=1e-12)
    arc, values = probe_line(doc.mesh, (-1, 0.5, 0.5), (0.5, 0.5, 0.5), 3)
    assert np.isnan(values["T"][0]) and not np.isnan(values["T"][-1])
    assert len(doc.probes) == 1
    assert gui_main(["--series", pattern, "--headless"]) == 0


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_window_forms_pick_time_and_plot(qtbot, tmp_path):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.op_dialog import CommandDialog, OperationDialog

    require_offscreen_gl()
    window = MainWindow()
    qtbot.addWidget(window)
    window.session.add(_two_tets(), "m")
    dialog = OperationDialog(window, initial="smooth")
    dialog.form.set_value("iterations", 2)
    dialog.form.set_value("method", "laplacian")
    assert (
        dialog.build_command()
        == "session.apply('smooth', method='laplacian', iterations=2, return_report=True)"
    )
    dialog.form.set_value("iterations", "two")
    with pytest.raises(ValueError, match="iterations"):
        dialog.build_command()
    dialog.reject()

    from meshioplusplus_gui.operations import command_spec

    cad_dialog = CommandDialog(
        "Mesh surface", "mesh_surface", command_spec("mesh_surface")
    )
    cad_dialog.form.set_value("target_size", 0.3)
    assert cad_dialog.build_command() == "session.mesh_surface(0.3)"
    cad_dialog.reject()

    window.run_command(
        call_text("session", "open_series", _write_series(tmp_path)), background=True
    )
    qtbot.waitUntil(lambda: not window._busy, timeout=10000)
    assert window.time_bar.isVisibleTo(window) and window.time_bar.slider.maximum() == 2
    window.time_bar.slider.setValue(1)
    assert window.session.document().step == 1
    assert window.session.log[-1] == "session.set_step(1)"
    window.run_command("session.probe((0, 0.5, 0.5), (1, 0.5, 0.5), n=20)")
    assert window.plot_dock.lines == 1
    window.time_bar._tick()  # playback steps are not logged
    assert window.session.document().step == 2
    assert window.session.log[-1].startswith("session.probe(")

    window.session.add(mio.read(_CAD), "cad")
    window.set_pick_mode("faces")
    window.scene.reset_camera()
    window.vtk_widget.GetRenderWindow().SetSize(400, 300)
    window.vtk_widget.GetRenderWindow().Render()
    hits = 0
    for x in range(40, 400, 40):
        for y in range(30, 300, 30):
            if window.pick_at(x, y):
                hits += 1
                break
        if hits:
            break
    assert hits and window.session.document("cad").selection["faces"]
    assert window.session.log[-1].startswith("session.select(faces=[")
    window.close()


def test_display_modes_and_layer_visibility():
    session = Session()
    first = session.add(_two_tets(), "first")
    second = session.add(_two_tets(), "second")
    session.execute("session.show_layers(isolate=True)")
    assert not first.view.visible and second.view.visible
    session.execute("session.show_layers()")
    assert first.view.visible and second.view.visible
    session.execute("session.set_view(representation='wireframe', opacity=0.35)")
    assert second.view.representation == "wireframe" and second.view.opacity == 0.35
    for changes in (
        {"representation": "invalid"},
        {"opacity": 1.1},
        {"opacity": float("nan")},
    ):
        with pytest.raises(ValueError):
            session.set_view(**changes)
    from meshioplusplus_gui.operations import pipeline_document

    assert pipeline_document(session.log, "a.vtu", "b.vtu")


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_desktop_help(qtbot, monkeypatch, tmp_path):
    from urllib.error import HTTPError
    from urllib.request import ProxyHandler, Request, build_opener
    from zipfile import ZipFile

    from meshioplusplus_gui import help_site
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtGui import QDesktopServices

    archive = tmp_path / "help.zip"
    monkeypatch.setattr(help_site, "ARCHIVE", archive)
    opened = []

    def capture(url):
        opened.append(url.toString())
        return True

    monkeypatch.setattr(QDesktopServices, "openUrl", capture)
    window = MainWindow()
    qtbot.addWidget(window)
    menu = window.menuBar().actions()[-1].menu()
    actions = {a.text().replace("&", ""): a for a in menu.actions()}
    actions["Desktop guide"].trigger()
    assert opened.pop() == help_site.ONLINE + "gui.html"
    assert window._help_site is None
    with ZipFile(archive, "w") as site:
        site.writestr("index.html", "Manual")
        site.writestr("gui.html", "Guide")
        site.writestr("assets/@search.js", "export default {}")
    actions["Documentation"].trigger()
    actions["Desktop guide"].trigger()
    actions["Online documentation"].trigger()
    server = window._help_site
    base = server.url
    assert opened == [base, base + "gui.html", help_site.ONLINE]
    client = build_opener(ProxyHandler({}))
    with client.open(base, timeout=5) as response:
        assert response.read() == b"Manual"
    with client.open(base + "assets/%40search.js?v=1", timeout=5) as response:
        assert response.headers.get_content_type() == "text/javascript"
    with pytest.raises(HTTPError, match="404"):
        client.open(base + "../help.zip", timeout=5)
    with pytest.raises(HTTPError, match="403"):
        client.open(Request(base, headers={"Host": "invalid.example"}), timeout=5)
    window.close()
    assert not server.thread.is_alive()
    assert server.archive.fp is None


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_desktop_menus(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtGui import QKeySequence
    from PySide6.QtWidgets import QMessageBox, QToolButton

    window = MainWindow()
    qtbot.addWidget(window)
    window._confirm_discard = lambda: True
    menus = window.menuBar().actions()
    assert [a.text().replace("&", "") for a in menus] == [
        "File",
        "Edit",
        "View",
        "Window",
        "Settings",
        "Help",
    ]
    commands = window.commands
    assert window.macro_menu.menuAction() in menus[0].menu().actions()
    window._fill_macro_menu()
    assert commands["run"] in window.macro_menu.actions()
    assert commands["cad_model"] in menus[3].menu().actions()
    buttons = window.ribbon.stack.findChildren(QToolButton)
    button = next(b for b in buttons if b.defaultAction() is commands["range"])
    assert button.menu().actions() == [
        commands["range"],
        commands["range_data"],
        commands["range_visible"],
    ]
    window._fill_switch_menu()
    assert not window.switch_menu.actions()[0].isEnabled()
    window.session.add(_two_tets(), "A&B")
    window.session.add(_two_tets(), "B")
    window._fill_switch_menu()
    first, second = window.switch_menu.actions()
    assert second.isChecked()
    first.trigger()
    assert window.session.active == "A&B"

    messages = []
    monkeypatch.setattr(
        QMessageBox, "information", lambda parent, title, body: messages.append(body)
    )
    window.ribbon.fold.trigger()
    window._show_shortcuts()
    for key in ("operation", "probe"):
        action = commands[key]
        assert action in window.actions()
        assert action.shortcut().toString(QKeySequence.NativeText) in messages[0]


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_ribbon_and_view_sync(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QToolButton

    window = MainWindow()
    qtbot.addWidget(window)
    ribbon = window.ribbon
    actions = window.commands
    assert [ribbon.tabs.tabText(i) for i in range(ribbon.tabs.count())] == [
        "Home",
        "CAD",
        "Mesh",
        "Solve",
        "Results",
        "Inspect",
        "Tools",
    ]
    assert not actions["edges"].isEnabled()
    buttons = ribbon.stack.findChildren(QToolButton)
    assert buttons and all(not b.icon().isNull() for b in buttons)
    ribbon.compact.trigger()
    assert all(b.toolButtonStyle() == Qt.ToolButtonIconOnly for b in buttons)
    ribbon.fold.trigger()
    assert ribbon.scroll.isHidden()
    ribbon.fold.trigger()
    window.session.add(_two_tets(), "a")
    doc = window.session.add(_two_tets(), "b")
    assert window.edges_box.isChecked()  # a small mesh opens with its edges
    actions["edges"].trigger()
    assert not window.edges_box.isChecked() and not doc.view.show_edges
    actions["edges"].trigger()
    assert window.edges_box.isChecked()
    actions["wire"].trigger()
    prop = window.scene._entries["b"].actor.GetProperty()
    assert prop.GetRepresentationAsString() == "Wireframe"
    actions["points"].trigger()
    assert (
        not actions["wire"].isChecked() and prop.GetRepresentationAsString() == "Points"
    )
    window.run_command("session.set_view(representation='surface', opacity=0.4)")
    assert not actions["points"].isChecked() and prop.GetOpacity() == 0.4
    actions["isolate"].trigger()
    assert window.doc_list.item(0).checkState() == Qt.Unchecked
    window.doc_list.item(0).setCheckState(Qt.Checked)
    assert window.session.document("a").view.visible
    assert window.session.document() is doc
    actions["front"].trigger()
    actions["bookmark"].trigger()
    actions["top"].trigger()
    actions["ortho"].trigger()
    actions["restore"].trigger()
    camera = window.scene.renderer.GetActiveCamera()
    assert not camera.GetParallelProjection()
    assert camera.GetDirectionOfProjection() == pytest.approx((0, 0, -1))
    actions["faces"].trigger()
    assert window.pick_mode == "faces"
    window.close()


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_ribbon_open_multiple(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow

    monkeypatch.setattr(mio, "read", lambda path: _two_tets())
    window = MainWindow()
    qtbot.addWidget(window)
    window._open_paths(["left.vtu", "right.vtu"])
    qtbot.waitUntil(lambda: not window._busy, timeout=10000)
    assert list(window.session.documents) == ["left", "right"]
    assert window.session.log == [
        "session.open('left.vtu')",
        "session.open('right.vtu')",
    ]
    window.close()


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_command_search(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication, QLineEdit

    window = MainWindow()
    qtbot.addWidget(window)
    window.session.add(_two_tets(), "m")

    def search():
        dialog = QApplication.activeModalWidget()
        dialog.findChild(QLineEdit).setText("wireframe")
        dialog.accept()

    QTimer.singleShot(0, search)
    window.ribbon.find_command()
    assert window.session.document().view.representation == "wireframe"
    assert window.session.log == ["session.set_view(representation='wireframe')"]
    window.close()


def test_saved_scene_round_trip(tmp_path):
    session = Session()
    layer = session.add(_two_tets(), "beam")
    session.set_view(
        color_by="point:T", range=(0, 5), opacity=0.4, field_filter=("iso", 1.5)
    )
    session.add(_two_tets(), "fixture")
    session.set_view(visible=False, color=(1, 0, 0))
    session.activate(layer.name)
    session.save_scene("Hot spot")
    assert session.scenes_modified
    with pytest.raises(ValueError):
        session.save_scene("Hot spot")
    session.rename_scene("Hot spot", "Detail")
    session.set_view(color_by=None, range=None, opacity=1.0)
    session.activate("fixture")
    session.show_layers()
    path = str(tmp_path / "study")
    session.save_project(path, portable=True)
    assert not session.scenes_modified
    restored = Session()
    restored.open_project(path)
    restored.apply_view_preset("Detail")
    assert restored.active == "beam"
    view = restored.document().view
    assert view.color_by == "point:T" and view.opacity == 0.4
    assert view.range == (0, 5) and view.field_filter == ("iso", 1.5)
    assert not restored.documents["fixture"].view.visible
    restored.delete_scene("Detail")
    assert not restored.view_presets and restored.scenes_modified


def test_saved_scene_validates_all_sources_before_restore():
    class Series:
        times = [0.0, 0.25]

        def __getitem__(self, index):
            return self.times[index], _two_tets()

        def __len__(self):
            return len(self.times)

    session = Session()
    doc = session.add(_two_tets(), "series", source="run")
    doc.series = Series()
    session.set_step(1)
    session.add(_two_tets(), "mesh")
    session.save_scene("Peak")
    session.set_step(0, document="series")
    session.apply_view_preset("Peak")
    assert doc.step == 1 and doc.time == 0.25 and not doc.modified
    session.set_step(0, document="series")
    session.close("mesh")
    session.add(_two_tets(), "mesh")
    with pytest.raises(ValueError, match="replaced"):
        session.apply_view_preset("Peak")
    assert doc.step == 0
    session.save_scene("Peak", replace=True)
    session.set_step(1, document="series")
    doc.saved = None
    with pytest.raises(ValueError, match="Save edits"):
        session.apply_view_preset("Peak")
    with pytest.raises(ValueError, match="RGB"):
        session.set_view(color=(1, 0, 2))


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_scene_controls(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QColorDialog, QInputDialog

    window = MainWindow()
    qtbot.addWidget(window)
    dock = window.model_tree_dock
    session = window.session
    first = session.add(_two_tets(), "first")
    session.add(_two_tets(), "second")
    window.commands["scenes"].trigger()
    assert not dock.isHidden()
    root = dock.tree.topLevelItem(0)
    root.setExpanded(False)
    root.setCheckState(0, Qt.Unchecked)
    assert not first.view.visible
    dock.tree.setCurrentItem(root)
    assert session.active == "first"
    window.commands["frame"].trigger()
    assert first.view.visible and not root.isExpanded()
    dock.opacity.setValue(52)
    monkeypatch.setattr(QColorDialog, "getColor", lambda *args: QColor("red"))
    dock.colours["color"].click()
    assert window.scene._entries["first"].actor.GetProperty().GetColor() == (1, 0, 0)
    window.commands["front"].trigger()
    state = window.scene.camera_state()
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **kw: ("Front", True))
    window.clip_dock.mode_box.setCurrentIndex(1)
    window.clip_dock.ox.setValue(0.25)
    window.clip_dock.show_plane_cb.setChecked(False)
    plane = window.clip_dock.apply_clip()
    dock.save.click()
    window.clip_dock.clear_clip()
    window.clip_dock.mode_box.setCurrentIndex(0)
    assert dock.scenes.currentItem().text() == "Front"
    window.commands["right"].trigger()
    dock.opacity.setValue(82)
    dock.camera_only.click()
    assert window.scene.clip_plane_state() is None
    assert first.view.opacity == 0.82
    assert window.scene.camera_state() == state
    session.activate("second")
    dock.restore.click()
    assert window.scene.clip_plane_state() == plane
    assert window.clip_dock.mode_box.currentData() == "slice"
    assert first.view.opacity == 0.52 and session.active == "first"
    assert session.log[-1] == "session.apply_view_preset('Front')"
    session.close("second")
    assert not dock.restore.isEnabled()
    assert "second" in dock.details.text()


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_responsive_home_ribbon(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window)
    ribbon = window.ribbon
    window.session.add(_two_tets(), "beam")
    assert "Frame active" in window.commands["frame"].toolTip()
    ribbon.resize(750, 100)
    ribbon._fit()
    assert not ribbon.views.isHidden()
    assert all(button.isHidden() for button in ribbon.directions)
    assert ribbon.views.menu().actions() == [
        button.defaultAction() for button in ribbon.directions
    ]
    original = window.commands["frame"].icon().pixmap(24, 24).toImage()
    window.set_theme("light")
    assert window.commands["frame"].icon().pixmap(24, 24).toImage() != original
    ribbon.resize(4000, 100)
    ribbon._fit()
    assert ribbon.views.isHidden()
    assert all(not button.isHidden() for button in ribbon.directions)


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_viewport_controls_follow_the_active_mesh(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window)
    window.confirm_close = False
    bar = window.view_bar
    assert not bar.field.isEnabled()
    assert not window.empty_view.isHidden()
    a = window.session.add(_two_tets(), "A&B")
    b = window.session.add(_two_tets(), "Second")
    window.ribbon.fold.trigger()
    window.documents_dock.hide()
    assert bar.document.menu() is window.switch_menu
    assert window.empty_view.isHidden()
    window._fill_switch_menu()
    bar.document.menu().actions()[0].trigger()
    assert window.session.active == a.name
    assert "A&B" in bar.document.toolTip()
    bar.fields.aboutToShow.emit()
    next(
        action for action in bar.fields.actions() if action.text() == "point:T"
    ).trigger()
    assert a.view.color_by == bar.field.text() == "point:T"
    assert b.view.color_by is None
    window.session.activate(b.name)
    assert bar.field.text() == "Solid"
    assert not window.cmap_box.itemIcon(0).isNull()
    assert not window.model_tree_dock.tree.topLevelItem(0).icon(0).isNull()
    window.set_presentation_mode(True)
    assert bar.isHidden()
    window.set_presentation_mode(False)
    assert not bar.isHidden()
    assert window.ribbon.scroll.isHidden()
    assert window.scene.renderer.GetBackground() == window.viewport_grid.background
    window.white_canvas.trigger()
    assert window.scene.renderer.GetBackground() == (1, 1, 1)
    assert window.workspace_state()["white_canvas"]


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_start_page_launches_a_tutorial(qtbot, monkeypatch):
    from meshioplusplus_gui.tutorials import TUTORIALS
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.start_page import StartPageDialog

    window = MainWindow()
    qtbot.addWidget(window)
    window.confirm_close = False

    def choose(page):
        page.tutorial_list.itemActivated.emit(page.tutorial_list.item(1))
        return page.result()

    monkeypatch.setattr(StartPageDialog, "exec", choose)
    window.show_start_page()
    assert not window.tutorial_dock.isHidden()
    assert window.tutorial_dock.progress.tutorial.key == TUTORIALS[1].key
    assert window.session.active == f"tutorial-{TUTORIALS[1].key}"


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_field_tools_and_navigation(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QDialog, QLineEdit

    window = MainWindow()
    qtbot.addWidget(window)
    window.confirm_close = False
    window.session.add(_two_tets(), "A")
    window.show()
    window.activateWindow()
    qtbot.waitUntil(window.isActiveWindow)
    tabs = window.ribbon.tabs
    qtbot.keyPress(tabs, Qt.Key_Alt)
    assert tabs.tabText(0).startswith("1")
    qtbot.keyRelease(tabs, Qt.Key_Alt)
    qtbot.keyClick(tabs, Qt.Key_5, Qt.AltModifier)
    assert tabs.tabText(tabs.currentIndex()) == "Results"
    window.doc_list.setFocus()
    dialog = QDialog(window)
    dialog.open()
    qtbot.waitUntil(dialog.isVisible)
    dialog.reject()
    qtbot.waitUntil(window.doc_list.hasFocus)
    window.view_bar.fields.popup(window.mapToGlobal(window.rect().center()))
    search = window.view_bar.fields.findChild(QLineEdit)
    search.setText("point:T")
    qtbot.keyClick(search, Qt.Key_Return)
    assert window.session.document().view.color_by == "point:T"
    scale = window.colour_scale
    assert not scale.isHidden()
    assert scale.mode.text() == "Automatic"
    window.commands["range_data"].trigger()
    assert scale.mode.text() == "Fixed"
    scale.position.click()
    assert window.scene.scalar_bar.GetOrientation() == 0
    assert window.presentation_dock.orient_combo.currentText() == "horizontal"
    window.set_pick_mode("query")
    assert window.mode_badge.text() == "Query"
    window.session.set_view(color_by=None)
    assert scale.isHidden()


def test_cli_json_macro(tmp_path, monkeypatch):
    import json

    from meshioplusplus_gui.session import find_macros

    src = tmp_path / "triangle.obj"
    src.write_text("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n")
    output = tmp_path / "mesh.pmsh"
    path = tmp_path / "clean mesh.json"
    monkeypatch.setenv("MESHIOPLUSPLUS_GUI_MACROS", str(tmp_path))
    session = Session()
    session.log.extend(
        [
            call_text("session", "open", str(src)),
            "session.set_view(show_edges=True)",
            "session.apply('clean', weld=True)",
            call_text("session", "save", str(output)),
        ]
    )
    session.save_macro(path)
    assert json.loads(path.read_text()) == {
        "Version": 1,
        "Input": {"Path": str(src)},
        "Operations": [{"Op": "Clean", "Weld": True}],
        "Output": {"Path": str(output)},
    }
    assert find_macros()["clean mesh"] == path
    replay = Session()
    replay.execute("session.run_macro('clean mesh')")
    assert replay.last_result["steps"][0]["op"] == "Clean"
    assert (output / "meta.json").is_file()
    assert replay.log == ["session.run_macro('clean mesh')"]
    headless = tmp_path / "headless.pmsh"
    session.export_pipeline(path, output_path=str(headless))
    assert gui_main(["--headless", "--macro", str(path)]) == 0
    assert (headless / "meta.json").is_file()
    before = path.read_bytes()
    session.log.append("print('arbitrary Python')")
    with pytest.raises(ValueError, match="arbitrary Python"):
        session.save_macro(path)
    assert path.read_bytes() == before
    path.write_text("raise RuntimeError('not Python')")
    with pytest.raises(ValueError, match="Pipeline"):
        replay.run_macro(str(path))


@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_settings_and_macro_dialogs(qtbot, monkeypatch, tmp_path):
    import json

    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.preferences import Preferences
    from PySide6.QtWidgets import QDialog, QFileDialog, QMessageBox

    window = MainWindow()
    window.confirm_close = False
    qtbot.addWidget(window)
    assert window.commands["preferences"].isEnabled()
    assert window.commands["preferences"] in window.settings_menu.actions()
    window.recent_files = ["a", "b", "c"]

    def choose(dialog):
        dialog.theme.setCurrentIndex(dialog.theme.findData("light"))
        dialog.motion.setChecked(True)
        dialog.compact.setChecked(True)
        dialog.white.setChecked(True)
        dialog.start.setChecked(False)
        for key, value in dict(
            autosave_minutes=0,
            recent_limit=2,
            brush_radius=45,
            xray_opacity=65,
            playback_fps=12,
        ).items():
            dialog.fields[key].setValue(value)
        return QDialog.Accepted

    monkeypatch.setattr(Preferences, "exec", choose)
    window.commands["preferences"].trigger()
    assert window.theme == "light" and window.white_canvas.isChecked()
    assert window.ribbon.compact.isChecked() and not window.start_page_at_launch
    assert window.recent_files == ["a", "b"]
    assert not window._autosave_timer.isActive() and not window.isAnimated()
    saved = window.workspace_state()
    window.apply_options({"brush_radius": -1, "autosave_minutes": "bad"})
    assert window.options["brush_radius"] == 20
    assert window._autosave_timer.interval() == 300000
    window.restore_workspace(saved)
    assert window.options["brush_radius"] == 45 and window.time_bar.fps.value() == 12
    assert not window._autosave_timer.isActive()
    window.session.add(_two_tets(), "part")
    window.commands["translucent"].trigger()
    assert window.session.document().view.opacity == 0.65
    window.session.log[:] = ["session.open('part.obj')", "session.apply('clean')"]
    path = tmp_path / "recipe.json"
    choices = iter(
        [(str(path.with_suffix("")), "CLI pipeline (*.json)"), ("result.pmsh", "")]
    )
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: next(choices))
    window.commands["macro"].trigger()
    assert json.loads(path.read_text())["Output"]["Path"] == "result.pmsh"
    calls = []
    monkeypatch.setattr(window, "run_command", lambda *args: calls.append(args))
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: (str(path), ""))
    monkeypatch.setattr(QMessageBox, "exec", lambda self: QMessageBox.Cancel)
    window.commands["run"].trigger()
    assert not calls
    monkeypatch.setattr(QMessageBox, "exec", lambda self: QMessageBox.Yes)
    window.commands["run"].trigger()
    assert calls == [(call_text("session", "run_macro", str(path)), True)]


def test_forms_offer_the_mesh_generators():
    """The generated forms carry the new operations and every backend."""
    from meshioplusplus_gui.operations import catalogue, op_spec, pipeline_document

    new = {"adapt_surface", "convex_hull", "delaunay_2d", "delaunay_3d"}
    assert new <= set(catalogue())

    session = Session()
    points = np.random.default_rng(0).random((40, 3))
    session.add(mio.Mesh(points, [("vertex", np.arange(40)[:, None])]), "cloud")
    session.apply("delaunay_3d")
    assert session.documents["cloud"].mesh.cells[0].type == "tetra"
    log = [
        "session.open('cloud.vtu')",
        "session.apply('delaunay_3d', alpha=0.5)",
        "session.save('tets.vtu')",
    ]
    assert pipeline_document(log)["Operations"] == [{"Op": "Delaunay3D", "Alpha": 0.5}]
    backends = op_spec("tetrahedralize").param("backend").choices
    assert {"native", "tetgen", "gmsh", "cdt", "delmesher"} <= set(backends)
    assert op_spec("remesh_volume").param("method").choices == ("stuffing", "cut")
    assert op_spec("isosurface").param("method").choices == ("tetra", "dual")
    assert all(p.help for p in op_spec("adapt_surface").params)
