"""Selection Sets dock and the assistant's engines (rules, and Claude through
a mocked HTTP transport: no network, no credentials)."""

import json

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("vtk")

import meshioplusplus as mio  # noqa: E402


def _bar():
    """Two-by-two hexahedra with a cell field T = 1..4."""
    pts = np.array(
        [[x, y, z] for z in (0, 1) for y in (0, 1, 2) for x in (0, 1, 2)], float
    )

    def idx(x, y, z):
        return z * 9 + y * 3 + x

    hexes = [
        [
            idx(x, y, 0),
            idx(x + 1, y, 0),
            idx(x + 1, y + 1, 0),
            idx(x, y + 1, 0),
            idx(x, y, 1),
            idx(x + 1, y, 1),
            idx(x + 1, y + 1, 1),
            idx(x, y + 1, 1),
        ]
        for y in (0, 1)
        for x in (0, 1)
    ]
    return mio.Mesh(
        pts,
        [("hexahedron", np.array(hexes))],
        cell_data={"T": [np.array([1.0, 2.0, 3.0, 4.0])]},
    )


# -- selection sets -----------------------------------------------------------------
def test_selection_dock_builds_combines_promotes_and_deletes(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.selection_dock import SelectionSetsDock

    session = Session()
    session.add(_bar(), "bar")
    dock = SelectionSetsDock(session)
    qtbot.addWidget(dock)

    # The form follows the active document: a box over its lower x half.
    dock.refresh()
    assert dock.kind_box.currentText() == "bbox"
    assert "'bbox': [0.0, 0.0, 0.0, 1.0, 2.0, 1.0]" in dock.query_edit.text()
    dock.create_from_form()
    assert list(session.evaluate_selection("bbox_1")) == [0, 2]

    dock.kind_box.setCurrentText("field_range")
    assert "'field': 'T'" in dock.query_edit.text()
    dock.name_edit.setText("hot")
    dock.query_edit.setText("{'field': 'T', 'lo': 2.5, 'hi': 4.0}")
    dock.create_from_form()
    dock.refresh()
    assert dock.table.rowCount() == 2
    assert dock.table.item(1, 3).text() == "2"

    dock.select("bbox_1")
    dock.op_box.setCurrentText("union")
    dock.other_box.setCurrentText("hot")
    dock.combine_selected()
    assert list(session.evaluate_selection("bbox_1_union_hot")) == [0, 2, 3]

    dock.refresh()
    dock.select("bbox_1")
    dock.promote_selected()
    assert "bbox_1" in session.region_names()
    session.undo()
    assert "bbox_1" not in session.region_names()

    dock.refresh()
    dock.select("hot")
    dock.delete_selected()
    assert "hot" not in session.selection_sets
    assert session.log == [
        "session.define_selection('bbox_1', mode='query', "
        "query={'kind': 'bbox', 'bbox': [0.0, 0.0, 0.0, 1.0, 2.0, 1.0]})",
        "session.define_selection('hot', mode='query', "
        "query={'kind': 'field_range', 'field': 'T', 'lo': 2.5, 'hi': 4.0})",
        "session.combine_selections('bbox_1_union_hot', 'bbox_1', 'hot', op='union')",
        "session.promote_selection_to_region('bbox_1')",
        "session.delete_selection('hot')",
    ]


def test_selection_dock_rejects_a_bad_query(qtbot, monkeypatch):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.selection_dock import SelectionSetsDock
    from PySide6.QtWidgets import QMessageBox

    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a: warnings.append(a[2]))
    session = Session()
    session.add(_bar(), "bar")
    dock = SelectionSetsDock(session)
    qtbot.addWidget(dock)
    dock.query_edit.setText("[1, 2")
    assert dock.create_from_form() is None
    assert "not a Python dict" in warnings[-1]
    assert not session.selection_sets


def test_node_sets_map_to_cells_and_cannot_become_regions():
    from meshioplusplus_gui.session import Session

    session = Session()
    session.add(_bar(), "bar")
    session.define_selection("corner", target="node", ids=[0])
    session.define_selection("middle", target="node", ids=[4])
    assert list(session.selection_cells("corner")) == [0]
    assert list(session.selection_cells("middle")) == [0, 1, 2, 3]
    with pytest.raises(ValueError, match="selects nodes"):
        session.promote_selection_to_region("corner")


def test_highlight_maps_volume_cells_to_their_boundary_faces(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.selection_dock import SelectionSetsDock

    session = Session()
    session.add(_bar(), "bar")
    scene = Scene(session)
    scene.sync()
    session.define_selection("one", ids=[0])
    dock = SelectionSetsDock(session, scene)
    qtbot.addWidget(dock)
    dock.select("one")
    assert dock.highlight_selected() == 1  # drawn as volume cells
    session.documents["bar"].view.kind = "surface"
    scene.on_event("changed", "bar")
    # Drawn as a boundary, a corner hexahedron of the 2x2 bar shows four faces.
    assert dock.highlight_selected() == 4


# -- assistant: command checking and context ----------------------------------------
@pytest.mark.parametrize(
    "line",
    [
        "session.apply('clean', weld=True)",
        "session.define_selection('a', ids=[1, 2])",
        "session.preview_operation('smooth', iterations=3)",
        "session.set_view(color_by='T')",
    ],
)
def test_check_command_accepts_literal_session_calls(line):
    from meshioplusplus_gui.assistant import check_command

    assert check_command(line) == line


@pytest.mark.parametrize(
    "line, reason",
    [
        ("session.save('out.vtu')", "may call"),
        ("session.cli('convert a b')", "may call"),
        ("session.apply('fit_cad', path='a.step')", "not an operation"),
        ("session.apply('no_such_op')", "not an operation"),
        ("session.apply('clean', weld=__import__('os'))", "plain literal"),
        ("session.apply('clean', **opts)", "kwargs"),
        ("import os", "not a Python expression"),
        ("print(session)", "only session"),
    ],
)
def test_check_command_refuses_everything_else(line, reason):
    from meshioplusplus_gui.assistant import check_command

    with pytest.raises(ValueError, match=reason):
        check_command(line)


def test_mesh_context_describes_without_coordinates():
    from meshioplusplus_gui.assistant import mesh_context
    from meshioplusplus_gui.session import Session

    session = Session()
    session.add(_bar(), "bar")
    session.define_selection("one", ids=[0])
    context = mesh_context(session)
    assert context["active_document"] == "bar"
    (doc,) = context["documents"]
    assert doc["points"] == 18 and doc["cell_blocks"] == [
        {"type": "hexahedron", "cells": 4}
    ]
    assert doc["cell_data"] == ["T"]
    assert context["selection_sets"]["one"]["target"] == "element"
    assert "2.0" not in json.dumps(context)  # no coordinates or values
