"""Linked plot panels built from recorded time histories."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")


def _curve(field, label, scale):
    t = [0.0, 1.0, 2.0]
    return dict(field=field, label=label, times=t, values=[scale * x for x in t])


def test_dock(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.composition_dock import CompositionDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = CompositionDock(win)
    assert dock.build() is None and "Record a time history" in dock.status.text()
    assert dock.read() is None and "Build the panels" in dock.status.text()
    mesh = mio.Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))])
    doc = win.session.add(mesh, "m")
    doc.histories.extend(
        [
            _curve("T", "T 1", 10.0),
            _curve("T", "T 2", 20.0),
            _curve("u", "u 1", 0.5),
            dict(field="short", label="x", times=[0.0], values=[1.0]),
        ]
    )
    comp = dock.build()
    assert [p.name for p in comp.panels] == ["T", "u"]
    assert "2 panel(s) on a 1 x 2 grid" in dock.status.text()
    dock.cursor.setValue(1.5)
    values = dock.read()
    assert values["T"] == {"T 1": 15.0, "T 2": 30.0} and values["u"]["u 1"] == 0.75
    assert dock.table.rowCount() == 3


def _study():
    return [
        dict(
            _curve("T", "surface", -1),
            entity="node",
            statistic="max",
            source_ids=[1, 2, 3],
            unit="K",
        ),
        dict(_curve("T", "core", 3), entity="node", id=2, unit="K"),
        _curve("p", "pressure", 2),
        _curve("u", "motion", 1),
    ]


def test_reusable_grid(qtbot, tmp_path):
    import xml.etree.ElementTree as ET

    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.composition_dock import CompositionDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    class Scene:
        def show_overlay_lines(self, points=None, cells=None, **kw):
            self.overlay_handles = points

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.scene = Scene()
    dock = CompositionDock(win)
    mesh = mio.Mesh(np.eye(3), [("triangle", np.array([[0, 1, 2]]))])
    first = win.session.add(mesh, "first")
    first.histories.extend(_study())
    dock.build()
    dock.curve.setCurrentText("core")
    dock.destination.setCurrentText("inside")
    dock.move_curve()
    dock.caption.setText("Core temperature")
    dock.scale.setCurrentText("symlog")
    dock.band.setText("1 2")
    dock.apply_panel()
    dock.panel.setCurrentText("u")
    dock.link.setChecked(False)
    dock.apply_panel()
    dock.style_token.setCurrentText("ink")
    dock.width_in.setValue(9)
    dock.file.setText(str(tmp_path / "layout.json"))
    assert dock.save_recipe()
    second = win.session.add(mesh, "second")
    second.histories.extend(reversed(_study()))
    second.histories[2].update(label="renamed", values=[3, 6, 9])
    dock.width_in.setValue(4)
    comp = dock.load_recipe()
    assert comp is not None, dock.status.text()
    assert [p.name for p in comp.panels] == ["T (K)", "p", "u", "inside"]
    a, b, c, d = dock.axes
    assert d.get_title() == "Core temperature" and d.get_ylabel() == "T (K)"
    assert d.get_yscale() == "symlog" and len(d.patches) == 1
    dock.toolbar.push_current()
    old = c.get_xlim()
    a.set_xlim(0, 1)
    dock.toolbar.push_current()
    assert b.get_xlim() == d.get_xlim() == (0, 1) and c.get_xlim() == old
    dock.toolbar.back()
    assert a.get_xlim() == old
    stats = dock.brush(a, 2, 0)
    assert [r["mean"] for r in stats] == [-1, 2, 6]
    assert len(a.patches) == len(b.patches) == 1 and not c.patches
    np.testing.assert_array_equal(win.scene.overlay_handles, mesh.points)
    assert dock.table.selectionModel().selectedRows()
    assert dock.brush(a, 0.1, 0.2) == [] and win.scene.overlay_handles is None
    dock.pick(a, 0.1)
    dock.pick(a, 1.9)
    assert float(dock.table.item(0, 6).text()) == -2
    assert second.histories[-1]["values"] == [0, -1, -2]
    second.histories[2]["unit"] = "C"
    assert dock.load_recipe() is None and "Incompatible" in dock.status.text()
    assert dock.composition is comp
    dock.file.setText(str(tmp_path / "panels.svg"))
    root = ET.parse(dock.export_figure()).getroot()
    assert (root.get("width"), root.get("height")) == ("648pt", "432pt")


def test_chart_controls_and_missing_sources():
    pytest.importorskip("matplotlib")
    from matplotlib.figure import Figure
    from meshioplusplus_gui.plot_composition import CHARTS, Composition

    comp = Composition.from_histories(_study())
    with pytest.raises(ValueError, match="quantity"):
        comp.move("core", "u")
    with pytest.raises(ValueError, match="Missing"):
        Composition.relink(comp.recipe(), _study()[:-1])
    with pytest.raises(ValueError, match="increasing"):
        Composition.from_histories([dict(_study()[0], times=[0, 0, 1])])
    p = comp.panels[1]
    fig = Figure()
    for chart in CHARTS:
        p.configure(dict(p.settings(), chart=chart, bins=3, x_source="core"))
        _, ax, _ = comp.draw(fig, 2)
        if chart == "phase":
            assert list(ax.lines[0].get_xdata()) == [0, 3, 6]
        elif chart == "heatmap":
            assert ax.get_ylim() == (-0.5, 0.5)
        elif chart == "histogram":
            assert len(ax.patches) == 3
        elif chart == "cumulative":
            assert ax.lines[0].get_ydata()[-1] == 1
        elif chart == "scatter":
            assert len(ax.collections) == 1
        elif chart == "step":
            assert ax.lines[0].get_drawstyle() == "steps-post"
        else:
            assert len(ax.lines) == 1
