"""Modal assurance criterion between mode shapes stored as point fields."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402

X = np.linspace(0, 1, 8)


def _beam(modes, scale=1.0):
    pts = np.column_stack([X, np.zeros(8), np.zeros(8)])
    m = mio.Mesh(pts, [("line", np.array([[i, i + 1] for i in range(7)]))])
    for name, k in modes.items():
        m.point_data[name] = scale * np.sin(k * np.pi * X)
    return m


def _session():
    s = Session()
    s.add(_beam({"m1": 1, "m2": 2}), "model")
    s.add(_beam({"t1": 2, "t2": 1}, scale=-3.0), "test")  # swapped, scaled, flipped
    return s


def test_mac_pairs_modes_regardless_of_order_and_scale():
    s = _session()
    r = s.mode_correlation("model", ["m1", "m2"], "test", ["t1", "t2"])
    assert r["mac"][0, 1] == pytest.approx(1.0) and r["mac"][0, 0] < 0.2
    assert [(i, j) for i, j, _ in r["matches"]] == [(0, 1), (1, 0)]


def test_errors():
    s = _session()
    s.add(mio.Mesh(np.zeros((3, 3)), [("line", np.array([[0, 1]]))]), "small")
    s.documents["small"].mesh.point_data["z"] = np.ones(3)
    zero = s.documents["test"].mesh
    zero.point_data["zero"] = np.zeros(8)
    for args, exc in (
        (("model", [], "test", ["t1"]), ValueError),
        (("model", ["nope"], "test", ["t1"]), KeyError),
        (("model", ["m1"], "small", ["z"]), ValueError),
        (("model", ["m1"], "test", ["zero"]), ValueError),
    ):
        with pytest.raises(exc):
            s.mode_correlation(*args)


def test_dock(qtbot):
    from meshioplusplus_gui.ui.modal_dock import ModalDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    dock = ModalDock(win)
    assert dock.compare() is None and "Cannot compare" in dock.status.text()
    dock.doc_a.setCurrentText("model")
    dock.doc_b.setCurrentText("test")
    for lst in (dock.list_a, dock.list_b):
        for i in range(lst.count()):
            lst.item(i).setSelected(True)
    res = dock.compare()
    assert res and dock.table.rowCount() == 2 and "m1↔t2" in dock.status.text()
    dock.threshold.setValue(1.0)
    dock.list_b.item(0).setSelected(False)
    assert dock.compare() is not None


def test_show_mode_sweeps_the_phase(qtbot):
    from meshioplusplus_gui.ui.modal_dock import ModalDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    mesh = _beam({})
    mesh.point_data["shape"] = np.column_stack(
        [np.zeros(8), np.sin(np.pi * X), np.zeros(8)]
    )
    mesh.point_data["scalar"] = np.arange(8.0)
    win.session.add(mesh, "model")
    dock = ModalDock(win)
    assert dock.show_mode("A") is None and "Select a mode" in dock.status.text()
    dock.list_a.item(1).setSelected(True)
    dock.amplitude.setValue(2.0)
    dock.phase.setValue(90)
    view = win.session.documents["model"].view
    assert view.warp_field == "shape" and view.warp_scale == pytest.approx(2.0)
    dock.phase.setValue(270)
    assert view.warp_scale == pytest.approx(-2.0)
    dock.list_a.clearSelection()
    dock.list_a.item(0).setSelected(True)
    assert dock.show_mode("A") is None and "Cannot show mode" in dock.status.text()


def test_dock_browses_the_frequency_response(qtbot):
    from meshioplusplus_gui.ui.modal_dock import ModalDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    dock = ModalDock(win)
    assert dock.frequency_response() is None
    assert "select the modes" in dock.status.text()
    dock.doc_a.setCurrentText("model")
    dock.list_a.item(0).setSelected(True)
    assert dock.frequency_response() is None and "modal frequenc" in dock.status.text()
    dock.modal_freqs.setText("50")
    dock.f_range.setText("10 90 5")
    dock.drive_node.setValue(3)
    dock.response_node.setValue(999)
    assert dock.frequency_response() is None and "out of range" in dock.status.text()
    dock.response_node.setValue(3)  # an anti-node: the response is not zero
    dock.f_range.setText("1 2")
    assert dock.frequency_response() is None
    dock.f_range.setText("0 100 401")
    grid, h, peaks = dock.frequency_response()
    assert dock.frf_table.rowCount() == 401 and len(peaks) == 1
    assert peaks[0][0] == pytest.approx(50.0, abs=0.5)  # the resonance
    assert "Peaks at" in dock.status.text()
    xs, ys, _ = dock.frf_plot.curves[0]
    assert len(xs) == 401 and max(ys) == pytest.approx(float(abs(h).max()))


def test_modal_frequencies_from_field_data(qtbot):
    from meshioplusplus_gui.modal import modal_frequency
    from meshioplusplus_gui.ui.modal_dock import ModalDock
    from PySide6.QtWidgets import QMainWindow

    fd = {
        "m1_frequency": np.array([12.5]),
        "eigenvalue_m2": np.array([(2 * np.pi * 40.0) ** 2]),
        "m3:eigenvalue": np.array([-1.0]),
    }
    assert modal_frequency(fd, "m1") == 12.5
    assert modal_frequency(fd, "m2") == pytest.approx(40.0)
    assert modal_frequency(fd, "zzz") is None
    with pytest.raises(ValueError, match="negative"):
        modal_frequency(fd, "m3")
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _session()
    mesh = win.session.documents["model"].mesh
    mesh.field_data["m1_frequency"] = np.array([12.5])
    dock = ModalDock(win)
    assert dock.read_frequencies() is None and "Select the modes" in dock.status.text()
    dock.doc_a.setCurrentText("model")
    dock.list_a.item(0).setSelected(True)  # m1
    assert dock.read_frequencies() == [12.5]
    assert dock.modal_freqs.text() == "12.5"
    dock.list_a.item(1).setSelected(True)  # m2 has none
    assert dock.read_frequencies() is None and "No frequency recorded" in (
        dock.status.text()
    )


def test_dock_records_the_phase_sweep_as_a_video(qtbot, tmp_path):
    pytest.importorskip("PIL")
    from meshioplusplus_gui.ui.modal_dock import ModalDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    mesh = mio.box(dims=(4, 2, 1), size=(4.0, 2.0, 1.0), cell_type="hexahedron")
    mesh.point_data["bend"] = np.column_stack(
        [np.zeros(len(mesh.points)), np.zeros(len(mesh.points)), mesh.points[:, 0] / 4]
    )
    win.session.add(mesh, "model")
    dock = ModalDock(win)
    assert dock.record_sweep() is None and "Select a mode" in dock.status.text()
    dock.list_a.item(0).setSelected(True)
    assert dock.record_sweep() is None and "Name the video" in dock.status.text()
    dock.sweep_path.setText(str(tmp_path / "mode.avi"))
    assert dock.record_sweep() is None and "Use a .gif" in dock.status.text()
    dock.sweep_path.setText(str(tmp_path / "mode.gif"))
    dock.sweep_frames.setValue(4)
    out = dock.record_sweep()
    assert out == tmp_path / "mode.gif" and out.stat().st_size > 0
    frames = sorted((tmp_path / "mode_frames").glob("modal_*.png"))
    assert len(frames) == 4
    assert "Recorded 4 frames of bend" in dock.status.text()
    # frames at different phases differ (the mode really moves)
    assert len({f.read_bytes() for f in frames}) >= 2


def _dock(qtbot, session):
    from meshioplusplus_gui.ui.modal_dock import ModalDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = session
    return ModalDock(win)


def test_reported_modal_properties(qtbot):
    session = _session()
    mesh = session.documents["model"].mesh
    mesh.point_data["m3"] = np.ones(8)
    mesh.point_data["m4"] = np.ones(8)
    mesh.field_data.update(
        m1_frequency=np.array([0.0]),
        m1_damping=np.array([0.02]),
        m1_participation=np.array([1.5, 0, -2]),
        m2_frequency=np.array([10.0]),
        m3_eigenvalue=np.array([(20 * np.pi) ** 2]),
    )
    dock = _dock(qtbot, session)
    rows = [dock.list_a.item(i).text() for i in range(4)]
    assert "rigid" in rows[0] and "damping 0.02" in rows[0]
    assert "participation 1.5, 0, -2" in rows[0]
    assert all("repeated" in r for r in rows[1:3])
    assert "—" in rows[3] and "rigid" not in rows[3]
    dock.list_a.item(1).setSelected(True)
    assert dock.read_frequencies() == [10]


def test_normalised_loop_tracks_side_b_without_changing_data(qtbot):
    session = _session()
    mesh = session.documents["test"].mesh
    shape = np.tile([0.0, 3.0, 4.0], (len(X), 1))
    mesh.point_data["bend"] = shape.copy()
    reference = mesh.points.copy()
    dock = _dock(qtbot, session)
    dock.doc_b.setCurrentText("test")
    dock.list_b.item(0).setSelected(True)
    dock.show_b.click()
    dock.normalise.setChecked(True)
    dock.amplitude.setValue(2)
    dock.phase.setValue(84)
    dock.loop.setChecked(True)
    assert dock.timer.isActive()
    dock._advance()
    assert dock.phase.value() == 90
    view = session.documents["test"].view
    assert view.warp_scale == pytest.approx(0.4)
    dock.phase.setValue(270)
    assert view.warp_scale == pytest.approx(-0.4)
    assert session.documents["model"].view.warp_field is None
    dock.phase.setValue(354)
    dock._advance()
    assert view.warp_scale == 0
    dock.list_b.clearSelection()
    dock._advance()
    assert not dock.timer.isActive()
    np.testing.assert_array_equal(mesh.points, reference)
    np.testing.assert_array_equal(mesh.point_data["bend"], shape)


def test_supplied_response_breaks_phase_at_a_null(qtbot):
    dock = _dock(qtbot, _session())
    dock.supplied.setPlainText("0,1,0\n1,0,1\n2,-1,0\n3,0,-1\n4,1e-12,0\n5,0,-1")
    dock.load_button.click()
    dock.channel.setCurrentIndex(dock.channel.findData("phase"))
    _, phase, _ = dock.frf_plot.curves[0]
    assert phase[:4] == pytest.approx([0, 90, 180, 270])
    assert np.isnan(phase[4]) and phase[5] == pytest.approx(-90)
    assert dock.frf_table.item(4, 2).text() == "Unreliable"
    dock.frf_plot.grab()
    dock.channel.setCurrentIndex(dock.channel.findData("imaginary"))
    assert dock.frf_plot.curves[0][1] == pytest.approx([0, 1, 0, -1, 0, -1])
    dock.channel.setCurrentIndex(dock.channel.findData("real"))
    assert dock.frf_plot.curves[0][1][2] == -1
    for invalid in ("0 1", "1 0 1\n1 1 1", "0 nan 1\n1 0 1"):
        dock.supplied.setPlainText(invalid)
        assert dock.load_response() is None
        assert not dock.frf_plot.curves and not dock.frf_table.rowCount()


def test_mac_aligns_ids_and_applies_diagonal_mass(qtbot):
    session = _session()
    a, b = [doc.mesh for doc in session.documents.values()]
    ids = np.arange(100, 108)
    a.point_data["global:node_id"] = ids
    b.point_data["global:node_id"] = ids[::-1].copy()
    b.points = b.points[::-1].copy()
    for key in ("t1", "t2"):
        b.point_data[key] = b.point_data[key][::-1].copy()
    a.point_data["mass"] = X + 1
    result = session.mode_correlation(
        "model", ["m1", "m2"], "test", ["t1", "t2"], mass_field="mass"
    )
    assert result["node_order_b"] == list(reversed(range(8)))
    assert result["alignment"] == "node IDs"
    assert result["mac"][0, 1] == pytest.approx(1)
    assert result["mac"][0, 0] > 0.01
    dock = _dock(qtbot, session)
    dock.doc_b.setCurrentText("test")
    dock.list_a.item(0).setSelected(True)
    dock.list_b.item(1).setSelected(True)
    dock.mass.setCurrentText("mass")
    assert dock.compare()["mass_field"] == "mass"
    assert "node IDs" in dock.status.text()
    b.points[0, 0] += 1
    assert dock.compare() is None
    assert not dock.table.rowCount()
    assert "coordinates" in dock.status.text()
    b.point_data["global:node_id"][:] = 1
    with pytest.raises(ValueError, match="Duplicate"):
        session.mode_correlation("model", ["m1"], "test", ["t2"])


def test_mac_component_weights_and_compatibility():
    from meshioplusplus_gui.modal import mac

    session = _session()
    a, b = [doc.mesh for doc in session.documents.values()]
    a.point_data["a"] = np.tile([1.0, 1.0], (8, 1))
    b.point_data["b"] = np.tile([1.0, -1.0], (8, 1))
    a.point_data["weights"] = np.tile([3.0, 1.0], (8, 1))
    args = ("model", ["a"], "test", ["b"])
    assert session.mode_correlation(*args)["mac"][0, 0] == 0
    assert session.mode_correlation(*args, mass_field="weights")["mac"][
        0, 0
    ] == pytest.approx(0.25)
    for value in (0, -1, np.inf, np.nan):
        a.point_data["weights"][0, 0] = value
        with pytest.raises(ValueError, match="positive"):
            session.mode_correlation(*args, mass_field="weights")
    with pytest.raises(ValueError, match="component"):
        session.mode_correlation("model", ["a"], "test", ["t1"])
    assert mac(np.array([1j, 1]), np.array([-1, 1j]))[0, 0] == pytest.approx(1)


def test_peak_selection_maps_the_same_sensor_value(qtbot, tmp_path):
    session = _session()
    dock = _dock(qtbot, session)
    for i in (0, 1):
        dock.list_a.item(i).setSelected(True)
    dock.modal_freqs.setText("10 30")
    dock.f_range.setText("0 40 401")
    dock.drive_node.setValue(2)
    dock.response_node.setValue(3)
    grid, h, peaks = dock.frequency_response()
    panel = dock.resonance
    assert len(peaks) == panel.peaks.count() == 2
    panel.peaks.setCurrentIndex(1)
    row = dock.frf_table.currentRow()
    assert grid[row] == peaks[1][0]
    assert panel.shape[3] == pytest.approx(h[row])
    panel.phase.setValue(90)
    assert panel.cycle["value"] == pytest.approx(-h[row].imag)
    assert panel.cycle["seconds"][-1] == pytest.approx(1 / grid[row])
    panel.normalise.setChecked(True)
    assert panel.cycle["divisor"] == pytest.approx(np.max(abs(panel.shape)))
    panel.reference.setCurrentText("Sine")
    assert panel.cycle["snapshot"][3] == pytest.approx(panel.cycle["trace"][90])
    assert panel.cycle["value"] == pytest.approx(h[row].real / panel.cycle["divisor"])
    panel.units.setCurrentText("rad/s")
    assert "rad/s" in panel.peaks.currentText()
    assert panel.frequency == grid[row]
    assert f"{grid[row] * 2 * np.pi:.8g} rad/s" in panel.figure()._suptitle.get_text()
    panel.path.setText(str(tmp_path / "response.svg"))
    svg = panel.export().read_text()
    for label in (
        "rad/s",
        "Sine drive",
        "90°",
        "peak nodal amplitude",
        "Operating shape",
    ):
        assert label in svg
    before = session.documents["model"].mesh
    added = panel.map_shape()
    assert session.document() is added
    assert "snapshot" not in before.point_data
    assert added.view.color_by == "point:snapshot"
    assert added.mesh.point_data["snapshot"][3] == pytest.approx(panel.cycle["value"])
    assert added.mesh.point_data["magnitude"][3] == pytest.approx(abs(h[row]))
    assert added.mesh.field_data["frequency_Hz"][0] == grid[row]
    dock.frf_table.selectRow(panel.peaks.itemData(0))
    assert panel.peaks.currentIndex() == 0
    session.documents["model"].mesh = _beam({"new": 1})
    assert panel.map_shape() is None
    assert "Recompute" in panel.notice.text()


def test_single_channel_peak_and_clear(qtbot, tmp_path):
    dock = _dock(qtbot, _session())
    panel = dock.resonance
    dock.supplied.setPlainText("0 1 0\n5 0 2\n10 0 0")
    dock.load_response()
    assert not panel.map_button.isEnabled() and panel.map_shape() is None
    assert panel.cycle["trace"][90] == pytest.approx(-2)
    panel.normalise.setChecked(True)
    assert panel.cycle["trace"][90] == pytest.approx(-1)
    panel.path.setText(str(tmp_path / "sensor.png"))
    assert panel.export().stat().st_size > 0
    dock.supplied.setPlainText("0 1 0\n5 2 0")
    dock.load_response()
    assert not panel.peaks.count()
    assert not panel.trace.curves and not panel.save.isEnabled()
    assert panel.export() is None
    assert "No local" in panel.readout.text()
