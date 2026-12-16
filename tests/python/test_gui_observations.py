"""Delimited observations, error analysis and Plot controls."""

import csv
from types import SimpleNamespace

import numpy as np
import pytest

from .helpers_gl import needs_qtbot

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.observations import (  # noqa: E402
    compare_histories,
    export_errors,
    import_curves,
)
from meshioplusplus_gui.session import Session  # noqa: E402


def test_observation_columns_and_conversions(tmp_path):
    path = tmp_path / "test.tsv"
    path.write_text(
        '\ufeffT\tTime\tT\tNotes\n3\t0\tNA\t"a\tb"\n5\t250\t6\t"two\nlines"\n',
        encoding="utf-8",
    )
    a, b = import_curves(
        path, 1, [0, 2], time_scale=0.001, time_offset=1, value_scale=-2, value_offset=1
    )
    assert a["times"] == [1, 1.25] and a["values"] == [-5, -9]
    assert a["label"] != b["label"]
    np.testing.assert_allclose(b["values"], [np.nan, -11])
    path.write_text("0;12\n1;13\n")
    curve = import_curves(path, 0, [1], header=False)[0]
    assert curve["values"] == [12, 13]


@pytest.mark.parametrize("line", ["1,10", "1,10,bad", "0,10,20", "inf,10,20"])
def test_failed_import_does_not_change_plot(tmp_path, line):
    import meshioplusplus as mio

    path = tmp_path / "invalid.csv"
    path.write_text(f"time,load,stress\n0,1,2\n{line}\n")
    s = Session()
    doc = s.add(mio.box(dims=(1, 1, 1)))
    with pytest.raises(ValueError):
        s.import_history(path, 0, [1, 2])
    assert not doc.histories and not s.profiles_modified


def test_error_interpolation_gaps_and_export(tmp_path):
    a = dict(times=[0, 1, 2, 3, 4], values=[0, 4, np.nan, 6, 8])
    b = dict(
        times=[-1, 0.25, 1, 1.5, 2.5, 3, 4, 5], values=[1, 2, 2, 0, 0, np.nan, 8, 1]
    )
    result = compare_histories(a, b)
    assert result["count"] == 3 and result["peak"] == 2
    assert result["bias"] == pytest.approx(1 / 3)
    assert result["mae"] == 1 and result["rmse"] == pytest.approx(np.sqrt(5 / 3))
    np.testing.assert_allclose(
        result["residual"], [np.nan, -1, 2, np.nan, np.nan, np.nan, 0, np.nan]
    )
    path = tmp_path / "errors.csv"
    export_errors(path, result)
    with path.open() as stream:
        rows = list(csv.reader(stream))
    assert len(rows) == 9 and rows[1] == ["-1.0", "1.0", "", ""]
    with pytest.raises(ValueError, match="increasing"):
        compare_histories(dict(times=[1, 1], values=[1, 1]), b)
    with pytest.raises(ValueError, match="overlapping"):
        compare_histories(a, dict(times=[8], values=[10]))


@needs_qtbot
def test_observation_actions(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.observation_dialogs import (
        CompareHistories,
        ImportHistory,
    )
    from PySide6.QtWidgets import QFileDialog

    import meshioplusplus as mio

    path = tmp_path / "gauge.csv"
    path.write_text("Reading,Time [ms]\n1,0\n1,100\n9,200\n2,300\n")

    class Series:
        times = [0.0, 0.3]

        def __len__(self):
            return 2

        def __getitem__(self, step):
            mesh = mio.box(dims=(1, 1, 1))
            mesh.point_data["T"] = np.full(len(mesh.points), 2.0)
            return self.times[step], mesh

    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    series = Series()
    doc = w.session.add(series[0][1], source="run")
    doc.series = series
    w.session.time_history("node", 1, "point:T")

    def submit(dialog):
        assert dialog.preview.rowCount() == 4 and dialog.time.currentIndex() == 1
        dialog.factors["time_scale"].setText("0.001")
        dialog._submit()
        return dialog.result()

    monkeypatch.setattr(ImportHistory, "exec", submit)
    monkeypatch.setattr(
        QFileDialog, "getOpenFileName", lambda *a, **kw: (str(path), "")
    )
    w.commands["import_history"].trigger()
    qtbot.waitUntil(lambda: not w._busy)
    assert w.session.profiles_modified and doc.histories[1]["observed"]
    assert "import_history" in w.session.log[-1]
    plot = w.plot_dock
    assert plot.compare_button.isVisible()
    plot._inspect(SimpleNamespace(inaxes=plot.history_axes, xdata=0.2, ydata=9))
    assert "gauge" in plot.readout.text()

    def compare(dialog):
        assert dialog.comparison["peak"] == 2
        dialog._jump()
        return dialog.result()

    monkeypatch.setattr(CompareHistories, "exec", compare)
    plot.compare_button.trigger()
    assert doc.step == 1
    w.session.set_step(0)
    w._history_peak(1, 2)
    assert doc.step == 1
    w.session.remove_history(1)
    assert not plot.compare_button.isVisible()
