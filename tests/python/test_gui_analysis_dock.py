"""The tabbed analysis dock (offscreen Qt)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")


@pytest.fixture
def dock(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    win.session = Session()
    doc = win.session.add(mio.Mesh(np.zeros((1, 3)), []), "m")
    t = np.arange(0, 2, 0.01)
    doc.histories.append(
        dict(label="sim", times=t.tolist(), values=np.sin(2 * np.pi * 5 * t).tolist())
    )
    doc.histories.append(
        dict(
            label="obs",
            times=t.tolist(),
            values=np.sin(2 * np.pi * 5 * (t - 0.02)).tolist(),
        )
    )
    d = AnalysisDock(win)
    qtbot.addWidget(win)
    return d


def test_signals_tab(dock):
    dock.refresh()
    dock.curve.setCurrentText("sim")
    dock.reference.setCurrentText("obs")
    dock.analyse()
    text = dock.signal_out.text()
    assert "Dominant frequency: 5" in text and "lag" in text
    assert "Sampling:" in text and "Weighted" not in text
    dock.sigma.setValue(0.1)
    dock.analyse()
    assert "Weighted RMSE" in dock.signal_out.text()
    dock.window.session._require(None).histories.clear()
    dock.refresh()
    dock.analyse()
    assert "Cannot analyse" in dock.signal_out.text()


def test_contrast_tab(dock):
    from PySide6.QtGui import QColor

    assert dock.check_contrast() > 4.5 and "OK" in dock.contrast_out.text()
    dock.set_colors(fg=QColor("#cccccc"))
    assert "Error" in dock.contrast_out.text() or "Warning" in dock.contrast_out.text()


def test_memory_and_size_tabs(dock):
    dock.points.setValue(1000)
    dock.cells.setValue(2000)
    e = dock.estimate()
    assert e["geometry"] == 24000 and "MiB" in dock.memory_out.text()
    assert dock.gradation() == 2.0 and "exceeds" in dock.size_out.text()
    dock.sizes.setText("1")
    assert dock.gradation() is None and "Cannot check" in dock.size_out.text()


def test_main_window_exposes_the_dock(qtbot):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    w.commands["analysis"].trigger()
    assert w.analysis_dock.objectName() == "analysisDock"


def test_derived_histories(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.derive("smooth") is None and "Cannot derive" in dock.signal_out.text()
    doc = win.session.add(
        mio.Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))]), "m"
    )
    t = list(range(20))
    doc.histories.append(dict(label="raw", times=t, values=[x + (-1) ** x for x in t]))
    dock.refresh()
    smooth = dock.derive("smooth")
    assert smooth["label"] == "raw (smoothed 5)" and len(smooth["values"]) == 20
    assert abs(smooth["values"][10] - 10.2) < 1e-9  # the ±1 ripple mostly averages out
    assert dock.derive("smooth") is None and "already exists" in dock.signal_out.text()
    flat = dock.derive("detrend")
    assert max(abs(v) for v in flat["values"]) < 1.5
    dock.smoothing_width.setValue(99)
    dock.smoothing_width.setValue(41)
    assert dock.derive("smooth") is None and "fewer than 41" in dock.signal_out.text()
    assert len(doc.histories) == 3


def test_align_reference_in_time(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.align() is None and "Cannot align" in dock.signal_out.text()
    doc = win.session.add(
        mio.Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))]), "m"
    )
    t = [float(x) for x in range(60)]
    pulse = lambda c: [float(np.exp(-((x - c) ** 2) / 8.0)) for x in t]  # noqa: E731
    doc.histories.append(dict(label="model", times=t, values=pulse(20)))
    doc.histories.append(dict(label="test", times=t, values=pulse(25)))
    dock.refresh()
    dock.curve.setCurrentText("model")
    dock.reference.setCurrentText("model")
    assert dock.align() is None and "second history" in dock.signal_out.text()
    dock.reference.setCurrentText("test")
    curve = dock.align()
    assert curve["label"] == "test (aligned by -5)"
    peak = curve["times"][int(np.argmax(curve["values"]))]
    assert peak == 20.0
    assert dock.align() is None and "already exists" in dock.signal_out.text()


def test_synchronise_all(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.synchronise() == [] and "Cannot synchronise" in dock.signal_out.text()
    doc = win.session.add(
        mio.Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))]), "m"
    )
    t = [float(x) for x in range(60)]
    pulse = lambda c: [float(np.exp(-((x - c) ** 2) / 8.0)) for x in t]  # noqa: E731
    doc.histories.append(dict(label="model", times=t, values=pulse(20)))
    doc.histories.append(dict(label="test", times=t, values=pulse(25)))
    dock.refresh()
    dock.curve.setCurrentText("model")
    added = dock.synchronise()
    assert len(added) == 1 and "synchronised by -5" in added[0]
    assert len(doc.histories) == 3
    assert dock.synchronise() == [] and doc.histories[1]["times"] == t


def test_uncertainty_band_histories(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.add_band() == [] and "Cannot add band" in dock.signal_out.text()
    doc = win.session.add(
        mio.Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))]), "m"
    )
    doc.histories.append(dict(label="obs", times=[0.0, 1.0], values=[1.0, 2.0]))
    dock.refresh()
    dock.curve.setCurrentText("obs")
    assert dock.add_band() == [] and "above 0" in dock.signal_out.text()
    dock.sigma.setValue(0.5)
    assert dock.add_band() == ["obs -0.5", "obs +0.5"]
    assert doc.histories[1]["values"] == [0.5, 1.5]
    assert doc.histories[2]["values"] == [1.5, 2.5]
    assert dock.add_band() == []


def test_band_curves_are_shaded(qtbot):
    from matplotlib.figure import Figure
    from meshioplusplus_gui.ui.panels import PlotDock

    ax = Figure().subplots()
    lo = dict(label="a -1", times=[0, 1], values=[0, 1], band="lo", band_of="a")
    hi = dict(label="a +1", times=[0, 1], values=[2, 3], band="hi", band_of="a")
    PlotDock._shade_bands(ax, [lo, hi])
    assert len(ax.collections) == 1
    PlotDock._shade_bands(ax := Figure().subplots(), [lo])
    assert len(ax.collections) == 0


def test_resolution_badge(qtbot):
    from meshioplusplus_gui import large_models
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    assert "Full resolution" in large_models.resolution_badge(10, 10, 20)
    assert "1 in 4" in large_models.resolution_badge(1000, 250, 500)
    assert large_models.resolution_badge(0, 0) == "Empty model"
    with pytest.raises(ValueError):
        large_models.resolution_badge(10, 11)
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert "Cannot assess" in dock.resolution()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    tris = np.array([[0, 1, 2]] * 40)
    win.session.add(mio.Mesh(pts, [("triangle", tris)]), "m")
    dock.proxy_cells.setValue(10)
    text = dock.resolution()
    assert "Decimated: 10 of 40" in text
    dock.proxy_cells.setValue(100)
    assert "Full resolution" in dock.resolution()


def test_progressive_refinement(qtbot):
    from meshioplusplus_gui import large_models
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    assert large_models.refinement_levels(100, 10, 4) == [10, 40, 100]
    assert large_models.refinement_levels(5, 10) == [5]
    assert large_models.next_level(100, 40, 10, 4) == 100
    assert large_models.next_level(100, 100, 10, 4) is None
    with pytest.raises(ValueError):
        large_models.refinement_levels(10, 0)
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.refine() is None and "Cannot refine" in dock.badge_out.text()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    win.session.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]] * 2000))]), "m")
    dock.proxy_cells.setValue(500)
    assert dock.refine() == 2000
    assert "Full resolution" in dock.badge_out.text()
    assert dock.refine() is None


def test_benchmark_panel(qtbot):
    from meshioplusplus_gui import large_models
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    t = large_models.time_operation(lambda: sum(range(100)), 4)
    assert t["runs"] == 4 and t["best"] <= t["mean"] <= t["worst"]
    with pytest.raises(ValueError):
        large_models.time_operation(lambda: None, 0)
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.benchmark() == [] and "Cannot benchmark" in dock.badge_out.text()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    win.session.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]] * 50))]), "m")
    rows = dock.benchmark(2)
    assert [r[0] for r in rows] == [
        "Build the interaction proxy",
        "Cell centroids",
        "Quality metrics",
        "Point bounds",
        "Write and read back (STL)",
    ]
    assert dock.bench_table.rowCount() == 5
    assert all(r[1]["best"] >= 0 for r in rows)
    assert "Peak memory" in dock.badge_out.text()
    assert large_models.peak_memory_mib() > 0


def test_benchmark_includes_viewport_rows(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    class Window_:
        def Render(self):
            pass

    class Renderer:
        def GetRenderWindow(self):
            return Window_()

        def GetSize(self):
            return (200, 100)

    picks = []

    class FakeScene:
        renderer = Renderer()

        def pick(self, x, y):
            picks.append((x, y))

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.scene = FakeScene()
    dock = AnalysisDock(win)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    win.session.add(mio.Mesh(pts, [("tetra", np.array([[0, 1, 2, 2]]))]), "m")
    names = [r[0] for r in dock.benchmark(2)]
    assert names[-2:] == ["Render a frame", "Pick at the view centre"]
    assert picks and picks[0] == (100, 50)


def test_progressive_proxy_in_the_viewport(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    s = win.session = Session()
    dock = AnalysisDock(win)
    assert dock.apply_proxy() is None and "Cannot show" in dock.badge_out.text()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]] * 2000))]), "big")
    dock.proxy_cells.setValue(100)
    rep = dock.apply_proxy()
    assert rep["drawn"] <= 100 and rep["total"] == 2000
    assert s.documents["big"].view.visible is False and "big [proxy]" in s.documents
    assert s.active == "big" and len(s.documents) == 2
    assert dock.refine() == 500  # the first level above 100
    assert len(s.documents["big"].mesh.cells[0].data) == 2000  # never altered
    assert len(s.documents) == 2 and "big [proxy]" in s.documents
    assert len(s.documents["big [proxy]"].mesh.cells[0].data) <= 500
    assert dock.refine() == 2000  # full detail: the proxy goes away
    assert s.documents["big"].view.visible and list(s.documents) == ["big"]


def test_baseline_record_and_compare(qtbot, tmp_path):
    from meshioplusplus_gui import large_models
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    t = lambda x: dict(best=x, mean=x, worst=x, runs=1)  # noqa: E731
    path = str(tmp_path / "b.json")
    saved = large_models.save_baseline([("a", t(1.0)), ("b", t(1.0))], path, "ci")
    assert saved["rows"] == {"a": 1.0, "b": 1.0} and saved["machine"]["cpus"] >= 1
    res = large_models.compare_baseline(
        [("a", t(2.0)), ("b", t(0.5)), ("c", t(1.0))], path
    )
    assert [r["status"] for r in res["results"]] == ["slower", "faster", "new"]
    assert res["same_machine"] and res["label"] == "ci"
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    assert dock.record_baseline() is None and "file name" in dock.badge_out.text()
    dock.baseline_path.setText(path)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    win.session.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]] * 20))]), "m")
    dock.baseline_path.setText(str(tmp_path / "mine.json"))
    assert dock.record_baseline()["rows"]
    out = dock.compare_baseline()
    assert len(out["results"]) == dock.bench_table.rowCount()
    assert "[" in dock.bench_table.item(0, 0).text()
    dock.baseline_path.setText(str(tmp_path / "missing.json"))
    assert dock.compare_baseline() is None
    assert "Cannot read" in dock.badge_out.text()


def test_background_loader_orders_and_cancels():
    import threading

    from meshioplusplus_gui.large_models import BackgroundLoader

    gate = threading.Event()

    def reader(path):
        if path == "slow":
            gate.wait(5)
        if path == "bad":
            raise OSError("unreadable")
        return path.upper()

    loader = BackgroundLoader(reader)
    loader.start(["a", "bad", "slow", "b"])
    for _ in range(200):
        if loader.finished >= 2:
            break
        threading.Event().wait(0.01)
    got = loader.poll()
    assert [g[0] for g in got] == ["a", "bad"]  # first files arrive while slow reads
    assert got[0][1] == "A" and "unreadable" in got[1][2]
    assert loader.busy
    loader.cancel()
    gate.set()
    loader.wait(2)
    assert loader.poll() == [] and not loader.busy  # nothing from the old batch
    loader.start(["x"])
    loader.wait(2)
    assert loader.poll() == [("x", "X", None)]


def test_dock_loads_in_the_background(qtbot):
    import numpy as np
    from meshioplusplus_gui.large_models import BackgroundLoader
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AnalysisDock(win)
    mesh = mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    dock.loader = BackgroundLoader(lambda p: mesh)
    assert (
        dock.load_in_background() is None and "List the files" in dock.load_out.text()
    )
    dock.load_paths.setText("one.vtu, two.vtu")
    assert dock.load_in_background() == 2
    dock.loader.wait(2)
    opened, errors = dock.collect_loaded()
    assert opened == ["one", "two"] and not errors
    assert {"one", "two"} <= set(win.session.documents) and "Loaded 2/2" in (
        dock.load_out.text()
    )
    dock.cancel_loading()
    assert "cancelled" in dock.load_out.text()


def test_view_contrast_uses_current_background_and_line_alpha(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtGui import QColor

    window = MainWindow()
    window.confirm_close = False
    qtbot.addWidget(window)
    dock = window.analysis_dock
    axis = window.plot_dock.axes
    axis.set_facecolor("white")
    axis.plot([0, 1], [1, 2], label="Force", color="black", alpha=0.1)
    table = dock.view_contrast
    dock.check_contrast()
    row = table.rowCount() - 1
    assert table.item(row, 0).text() == "Force"
    assert "Warning" in table.item(row, 2).text()
    axis.set_facecolor("black")
    dock.view_check.click()
    assert table.item(row, 1).text() == "1.00:1"
    before = dock.preview.styleSheet()
    dock.set_colors(fg=QColor("red"))
    original = dock.preview.styleSheet()
    dock.vision.setCurrentText("Deuteranopia")
    assert before != original != dock.preview.styleSheet()
    assert dock.fg == QColor("red")


def test_spectral_controls_and_clock_gaps(dock):
    dock.refresh()
    dock.curve.setCurrentText("sim")
    result = dock.plot_spectrum()
    assert result["frequency"][np.argmax(result["values"])] == pytest.approx(5)
    assert "100 Hz sampling" in dock.spectral_out.text()
    assert not dock.segment.isEnabled()
    dock.spectral_kind.setCurrentText("Spectrogram")
    dock.segment.setValue(100)
    assert dock.plot_spectrum()["values"].shape == (3, 51)
    assert len(dock.spectral_canvas.figure.axes) == 2
    dock.spectral_kind.setCurrentText("Power spectral density")
    dock.overlap.setValue(0)
    dock.taper.setCurrentText("rectangular")
    dock.spectral_button.click()
    assert "2 frames" in dock.spectral_out.text()
    assert "rectangular" in dock.spectral_out.text()
    assert len(dock.spectral_canvas.figure.axes) == 1
    history = dock.window.session.document().histories[0]
    assert len(history["times"]) == 200
    del history["times"][50], history["values"][50]
    assert dock.plot_spectrum() is None
    assert "gaps after [49]" in dock.spectral_out.text()
    assert dock.spectral_canvas.isHidden()
    dock.analyse()
    assert "FFT withheld" in dock.signal_out.text()
    assert "Dominant frequency" not in dock.signal_out.text()


def test_compare_signals_by_frequency(dock):
    dock.refresh()
    dock.spectral_kind.setCurrentText("Channel comparison")
    assert dock.plot_spectrum() is None
    dock.reference.setCurrentText("sim")
    dock.curve.setCurrentText("obs")
    dock.segment.setValue(100)
    for i in range(dock.comparison_view.count()):
        dock.comparison_view.setCurrentIndex(i)
        result = dock.plot_spectrum()
        assert result["coherence"][5] == pytest.approx(1)
        assert np.angle(result["transfer"][5], deg=True) == pytest.approx(-36)
        assert "200 samples" in dock.spectral_out.text()
        assert "low excitation" in dock.spectral_out.text()


def test_preview_alignment_approval_and_discard(dock):
    doc = dock.window.session.document()
    t = np.arange(60)
    for curve, centre in zip(doc.histories, (10, 14)):
        curve["times"] = t.tolist()
        curve["values"] = (np.exp(-((t - centre) ** 2) / 4) + 10 * (t == 50)).tolist()
    dock.refresh()
    dock.reference.setCurrentText("obs")
    panel = dock.history_preview
    panel.interval.setText("0 30")
    curve = panel.preview()
    assert curve["transform"]["offset"] == -4
    assert curve["transform"]["window"] == [0, 30]
    assert len(doc.histories) == 2
    panel.cancel_button.click()
    assert panel.approve() is None
    panel.operation.setCurrentText("Align by triggers")
    panel.triggers.setText("10 13.5")
    assert panel.preview()["times"][0] == -3.5
    panel.triggers.setText("10 14")
    assert not panel.apply_button.isEnabled()
    panel.preview_button.click()
    panel.apply_button.click()
    assert len(doc.histories) == 3
    assert doc.histories[-1]["transform"]["original_times"] == t.tolist()
    assert doc.histories[-1]["times"][14] == 10
    assert doc.histories[1]["times"] == t.tolist()


def test_calibration_revisions_and_band(dock):
    from matplotlib.figure import Figure
    from meshioplusplus_gui.ui.panels import PlotDock

    doc = dock.window.session.document()
    t = doc.histories[0]["times"]
    doc.histories.extend(
        [
            dict(label="error", times=t, values=[0.1] * len(t)),
            dict(label="censor", times=t, values=[1] + [0] * (len(t) - 1)),
        ]
    )
    dock.refresh()
    dock.reference.setCurrentText("obs")
    panel = dock.history_preview
    panel.operation.setCurrentText("Calibrate sensor")
    for revision in (1, 2):
        panel.uncertainty.setCurrentText("error")
        panel.censor.setCurrentText("censor")
        panel.gain.setText(str(revision))
        proposal = panel.preview()
        assert proposal["transform"]["metrics"]["used"][0] == 1
        assert proposal["transform"]["revision"] == revision
        assert panel.approve() is proposal
    ax = Figure().subplots()
    PlotDock._shade_bands(ax, doc.histories)
    assert len(ax.collections) == 2
    assert doc.histories[-1]["values"] == pytest.approx(
        2 * np.asarray(doc.histories[1]["values"])
    )
    dock.window.session.remove_history(len(doc.histories) - 1)
    assert doc.histories[-1]["transform"]["revision"] == 1


def test_preview_filters_keep_original_samples(dock):
    dock.refresh()
    panel = dock.history_preview
    doc = dock.window.session.document()
    original = list(doc.histories[0]["values"])
    for kind in ("Smooth", "Detrend", "Resample"):
        panel.operation.setCurrentText(kind)
        panel.step.setText("0.02")
        curve = panel.preview()
        assert panel.approve() is curve
        assert curve["transform"]["source"] == "sim"
    assert len(doc.histories[-1]["times"]) == 100
    assert doc.histories[0]["values"] == original
