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


# -- assistant: Claude through a mocked transport ------------------------------------
def _claude(responses, seen):
    import importlib

    anthropic = pytest.importorskip("anthropic")
    # Recent SDKs ship their HTTP client as httpx2, older ones use httpx.
    for module in ("httpx2", "httpx"):
        try:
            httpx = importlib.import_module(module)
            break
        except ImportError:
            continue
    else:
        pytest.skip("no HTTP client module for a mock transport")

    def handler(request):
        seen.append(
            {
                "body": json.loads(request.content),
                "beta": request.headers.get("anthropic-beta"),
            }
        )
        status, body = responses.pop(0)
        return httpx.Response(status, json=body)

    client = anthropic.Anthropic(
        api_key="test",
        max_retries=0,
        http_client=httpx.Client(transport=httpx.MockTransport(handler)),
    )
    from meshioplusplus_gui.assistant import ClaudeAssistant

    return ClaudeAssistant(client=client)


def _message(payload, stop_reason="end_turn"):
    return {
        "id": "msg_test",
        "type": "message",
        "role": "assistant",
        "model": "claude-opus-5-5",
        "content": [{"type": "text", "text": json.dumps(payload)}],
        "stop_reason": stop_reason,
        "stop_sequence": None,
        "usage": {"input_tokens": 10, "output_tokens": 5},
    }


def test_claude_engine_request_shape_checks_commands_and_keeps_history():
    from meshioplusplus_gui.assistant import mesh_context
    from meshioplusplus_gui.session import Session

    session = Session()
    session.add(_bar(), "bar")
    seen = []
    answer = {
        "explanation": "Weld, then mark the hot cells.",
        "commands": [
            "session.apply('clean', weld=True)",
            "session.save('elsewhere.vtu')",
            "session.define_selection('hot', mode='query', "
            "query={'kind': 'field_range', 'field': 'T', 'lo': 3, 'hi': 4})",
        ],
    }
    engine = _claude(
        [
            (200, _message(answer)),
            (200, _message({"explanation": "ok", "commands": []})),
        ],
        seen,
    )
    proposal = engine.propose(mesh_context(session), "clean it and select hot cells")
    assert proposal.commands == [answer["commands"][0], answer["commands"][2]]
    assert len(proposal.rejected) == 1 and "session.save" in proposal.rejected[0]
    assert proposal.backend == "claude-opus-5-5"

    body = seen[0]["body"]
    assert body["model"] == "claude-opus-5-5"
    assert body["fallbacks"] == "default"
    assert "server-side-fallback-2026-07-01" in seen[0]["beta"]
    assert body["output_config"]["format"]["type"] == "json_schema"
    assert body["system"][0]["cache_control"] == {"type": "ephemeral"}
    assert "\n- clean:" in body["system"][0]["text"]
    assert "\n- fit_cad:" not in body["system"][0]["text"]
    assert "thinking" not in body and "temperature" not in body
    assert '"active_document": "bar"' in body["messages"][0]["content"]

    engine.propose(mesh_context(session), "and now?")
    assert [m["role"] for m in seen[1]["body"]["messages"]] == [
        "user",
        "assistant",
        "user",
    ]
    engine.reset()
    assert engine.messages == []


def test_claude_engine_refusal_and_sign_in_errors():
    from meshioplusplus_gui.assistant import AssistantError

    seen = []
    engine = _claude(
        [
            (200, _message({"explanation": "", "commands": []}, "refusal")),
            (
                401,
                {
                    "type": "error",
                    "error": {"type": "authentication_error", "message": "bad key"},
                },
            ),
        ],
        seen,
    )
    refused = engine.propose({}, "something")
    assert refused.commands == [] and "declined" in refused.explanation
    assert engine.messages == []  # a declined turn is not kept
    with pytest.raises(AssistantError, match="ant auth login"):
        engine.propose({}, "again")


# -- assistant dock -------------------------------------------------------------------
class _FakeClaude:
    model = "fake-model"

    def __init__(self, commands):
        self.commands = commands
        self.contexts = []

    def reset(self):
        pass

    def propose(self, context, prompt):
        from meshioplusplus_gui.assistant import AssistantProposal

        self.contexts.append(context)
        return AssistantProposal(
            prompt=prompt,
            explanation="done",
            commands=self.commands,
            backend=self.model,
        )


def test_assistant_dock_asks_claude_off_thread_and_applies_through_run(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.assistant_dock import AssistantDock

    session = Session()
    session.add(_bar(), "bar")
    ran = []
    fake = _FakeClaude(["session.define_selection('first', ids=[0])"])
    dock = AssistantDock(session, run=ran.append, claude=fake)
    qtbot.addWidget(dock)
    assert dock.backend == "claude"

    dock.prompt_edit.setText("select the first cell")
    dock.ask_from_ui()
    qtbot.waitUntil(lambda: dock.apply_btn.isEnabled(), timeout=5000)
    assert "[fake-model] done" in dock.transcript.toPlainText()
    assert fake.contexts[0]["active_document"] == "bar"
    assert dock.apply_proposed() == 1
    assert ran == ["session.define_selection('first', ids=[0])"]


def test_assistant_dock_refuses_an_edited_unsafe_line(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.assistant_dock import AssistantDock

    session = Session()
    session.add(_bar(), "bar")
    dock = AssistantDock(session, backend="rules")
    qtbot.addWidget(dock)
    dock.ask("clean it")
    dock.preview_box.setPlainText(
        "session.apply('clean', weld=True)\nimport os; os.remove('x')"
    )
    assert dock.apply_proposed() == 0
    assert session.log == []  # nothing ran: one refused line stops them all
    assert "not applied" in dock.transcript.toPlainText()


def test_assistant_dock_without_the_sdk_offers_only_the_rules(qtbot, monkeypatch):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui import assistant_dock

    monkeypatch.setattr(assistant_dock, "claude_available", lambda: False)
    dock = assistant_dock.AssistantDock(Session(), backend="claude")
    qtbot.addWidget(dock)
    assert dock.backend == "rules"
    assert not dock.backend_box.model().item(0).isEnabled()
