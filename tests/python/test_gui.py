"""The meshioplusplus-gui package: session/macros (no Qt, no VTK), the zero-copy
VTK adapter (VTK only) and the window (PySide6 + pytest-qt, offscreen)."""

import sys
from pathlib import Path

import numpy as np
import pytest

import meshioplusplus as mio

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
    s.execute("session.set_view(color_by='point:T', show_edges=True)")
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
    assert t.document().view.show_edges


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
