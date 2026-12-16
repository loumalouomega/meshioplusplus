"""Streamlines through a vector point field."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _flow():
    """A grid with a uniform field (1, 0, 0)."""
    pts = np.array([[i, j, 0.0] for i in range(5) for j in range(3)])
    tri = []
    for i in range(4):
        for j in range(2):
            a, b = i * 3 + j, (i + 1) * 3 + j
            tri += [[a, b, b + 1], [a, b + 1, a + 1]]
    m = mio.Mesh(pts, [("triangle", np.array(tri))])
    m.point_data["u"] = np.tile([1.0, 0.0, 0.0], (len(pts), 1))
    m.point_data["p"] = pts[:, 0].copy()
    return m


def test_lines_follow_the_flow_and_stop_at_the_boundary():
    s = Session()
    s.add(_flow(), "flow")
    doc, reasons = s.trace_streamlines(
        "u", [[0.0, 1.0, 0.0]], 0.5, 100, document="flow"
    )
    pts = np.asarray(doc.mesh.points)
    assert reasons == ["left domain"]
    assert pts[:, 1] == pytest.approx(1.0) and np.all(np.diff(pts[:, 0]) > 0)
    assert pts[:, 0].max() <= 4.0
    assert s.active == doc.name


def test_stagnation_and_errors():
    s = Session()
    m = _flow()
    m.point_data["u"] = np.zeros_like(m.point_data["u"])
    s.add(m, "still")
    with pytest.raises(ValueError, match="no streamline"):
        s.trace_streamlines("u", [[1, 1, 0]], 0.1)
    s.add(_flow(), "flow")
    for args, exc in (
        (("nope", [[0, 0, 0]], 0.1), KeyError),
        (("p", [[0, 0, 0]], 0.1), ValueError),
        (("u", [[0, 0, 0]], 0.0), ValueError),
    ):
        with pytest.raises(exc):
            s.trace_streamlines(*args, document="flow")


def test_dock(qtbot):
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = StreamlineDock(win)
    assert dock.trace() is None and "No vector" in dock.status.text()
    win.session.add(_flow(), "flow")
    assert dock.refresh() == ["u"]
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.step.setValue(0.5)
    doc = dock.trace()
    assert doc is not None and "5 streamline(s)" in dock.status.text()
    assert "5 left domain" in dock.status.text()
    dock.start.setText("a")
    assert dock.trace() is None and "Cannot trace" in dock.status.text()
