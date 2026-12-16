"""Parameter study planning and response analysis."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import study_text as st  # noqa: E402


def test_parameters_validate():
    assert st.parse_parameters("a 0 1\nb, 2, 4 # c") == {"a": (0, 1), "b": (2, 4)}
    for bad in ("a 0", "a 1 0", "a x 1", "a 0 1\na 0 2", ""):
        with pytest.raises(ValueError):
            st.parse_parameters(bad)


def test_plans():
    names, x = st.plan({"a": (0, 1), "b": (10, 20)}, "latin", 6, seed=3)
    assert names == ["a", "b"] and x.shape == (6, 2)
    # one sample per stratum in every column
    assert sorted(np.floor(x[:, 0] * 6)) == list(range(6))
    _, f = st.plan({"a": (0, 1), "b": (0, 1)}, "factorial", levels=3)
    assert len(f) == 9
    assert np.array_equal(
        x, st.plan({"a": (0, 1), "b": (10, 20)}, "latin", 6, seed=3)[1]
    )
    with pytest.raises(ValueError):
        st.plan({"a": (0, 1)}, "factorial", levels=1)
    with pytest.raises(ValueError):
        st.plan({f"p{i}": (0, 1) for i in range(20)}, "factorial", levels=3)


def test_response_and_sensitivity():
    names, x = st.plan({"a": (0, 1), "b": (0, 1)}, "latin", 30, seed=1)
    y = 5 * x[:, 0] + 0.1 * x[:, 1]
    res = st.analyse(names, x, y)
    assert res["r2"] > 0.99 and abs(res["sensitivity"]["a"]) > 10 * abs(
        res["sensitivity"]["b"]
    )
    y[3] = np.nan
    assert st.analyse(names, x, y)["failed"] == 1
    text = "\n".join("" if i == 3 else repr(v) for i, v in enumerate(y.tolist()))
    assert np.isnan(st.parse_response(text, 30)[3])
    with pytest.raises(ValueError):
        st.parse_response("1\n2", 3)
    with pytest.raises(ValueError):
        st.analyse(names, x[:2], np.array([1.0, 2.0]))


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.study_dock import StudyDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = StudyDock(win)
    assert dock.export() is None and dock.analyse() is None
    dock.parameters.setPlainText("oops")
    assert dock.generate() is None and "Cannot plan" in dock.status.text()
    dock.parameters.setPlainText("t 1 3\nf 0 10")
    assert len(dock.generate()) == 8 and dock.table.columnCount() == 2
    assert dock.export() is None and "output file" in dock.status.text()
    dock.path.setText(str(tmp_path / "p.csv"))
    out = dock.export()
    assert out.read_text().splitlines()[0] == "run,t,f"
    dock.response.setPlainText("1\n2")
    assert dock.analyse() is None and "Cannot analyse" in dock.status.text()
    dock.response.setPlainText("\n".join(str(2 * v[0] + v[1]) for v in dock.samples))
    res = dock.analyse()
    assert res["r2"] > 0.99 and "influence" in dock.status.text()
