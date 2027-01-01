"""The assistant's chat engine (no Qt): history, providers against a local
server, the tool loop, saved chats, definitions, attachments and MCP servers.
The panel is tested in ``test_gui_chat_panel.py``."""

import json
import os
import sys
import threading
import time

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui", reason="needs meshioplusplus-gui")

from meshioplusplus_gui.chat import (  # noqa: E402
    attachments,
    definitions,
    keys,
    transcript,
)
from meshioplusplus_gui.chat.loop import RulesProvider, run_turn  # noqa: E402
from meshioplusplus_gui.chat.providers import (  # noqa: E402
    Cancel,
    ClaudeProvider,
    OpenAIProvider,
    is_local,
)
from meshioplusplus_gui.chat.store import ChatStore  # noqa: E402
from meshioplusplus_gui.chat.tools import (  # noqa: E402
    approval_key,
    builtin_tools,
    check_arguments,
    system_prompt,
)
from meshioplusplus_gui.chat.transcript import Conversation  # noqa: E402

import meshioplusplus as mio  # noqa: E402

from . import helpers_chat as fake  # noqa: E402


def _session():
    from meshioplusplus_gui.session import Session

    points = np.array([[x, y, 0.0] for y in (0, 1) for x in range(4)])
    quads = np.array([[i, i + 1, i + 5, i + 4] for i in range(3)])
    session = Session()
    session.add(
        mio.Mesh(points, [("quad", quads)], point_data={"T": points[:, 0]}), "bar"
    )
    return session


class _Host:
    """Runs calls on a real session and answers approvals from a list."""

    def __init__(self, session, answers=()):
        self.session, self.answers = session, list(answers)
        self.asked, self.text, self.events = [], [], []

    def emit(self, event, data):
        self.events.append(event)
        if event == "text":
            self.text.append(data)

    def approve(self, call, tool):
        self.asked.append(call["args"])
        return self.answers.pop(0)

    def run(self, call, tool):
        if tool.prepare is not None:
            return {
                "ok": True,
                "text": tool.prepare(self.session, call["args"])(),
            }
        self.session.execute(call["args"]["line"])
        return {"ok": True, "text": "Done."}


def _claude(server, **kwargs):
    anthropic = pytest.importorskip("anthropic")
    client = anthropic.Anthropic(api_key="test", base_url=server.url, max_retries=0)
    return ClaudeProvider(client=client, **kwargs)


def _openai(server, **kwargs):
    pytest.importorskip("openai")
    provider = OpenAIProvider("local-model", server.url + "/v1", **kwargs)
    provider._get_client().max_retries = 0
    return provider


def _run(chat, provider, host, tools=None, **kwargs):
    cancel = kwargs.pop("cancel", Cancel())
    tools = builtin_tools() if tools is None else tools
    run_turn(chat, provider, system_prompt(), tools, host, cancel, **kwargs)
    return chat.entries


def _kinds(chat):
    return [e["kind"] for e in chat.entries]


# -- Claude ------------------------------------------------------------------------------
THINKING = {"type": "thinking", "thinking": "", "signature": "sig-1"}


def test_claude_reads_asks_runs_and_replays_history_unchanged():
    session = _session()
    host = _Host(session, ["allow"])
    chat = Conversation()
    chat.add_user("smooth it", '{"documents": ["bar"]}')
    line = "session.apply('smooth', iterations=2)"
    with fake.FakeModels(
        [
            fake.claude(
                THINKING, fake.tool("field_statistics", {"name": "T"}), stop="tool_use"
            ),
            fake.claude(
                "Now smoothing.",
                fake.tool("session_command", {"line": line}, "toolu_2"),
                stop="tool_use",
            ),
            fake.claude("**Done.**"),
            fake.claude("You are welcome."),
        ]
    ) as server:
        provider = _claude(server)
        _run(chat, provider, host)
        chat.add_user("thanks", '{"documents": ["bar"]}')
        _run(chat, provider, host)
        seen = [s["body"] for s in server.seen]
        beta = server.seen[0]["headers"]["anthropic-beta"]
    assert session.log == [line]
    assert host.asked == [{"line": line}]
    assert "".join(host.text) == "Now smoothing.**Done.**You are welcome."
    assert _kinds(chat) == [
        "user", "assistant", "result", "assistant", "result", "assistant", "note",
        "user", "assistant", "note",
    ]  # fmt: skip
    statistics = json.loads(chat.entries[2]["text"])
    assert statistics["point_data"]["max"] == 3 and statistics["field"] == "T"
    assert chat.usage == {"input": 40, "output": 20}
    assert "stays on this machine" in chat.entries[6]["text"]
    assert "field_statistics" in chat.entries[6]["text"]

    first = seen[0]
    assert first["model"] == "claude-opus-5-5" and first["stream"] is True
    assert first["fallbacks"] == "default"
    assert "server-side-fallback-2026-07-01" in beta and "compact-2026" in beta
    assert first["thinking"] == {"type": "adaptive", "display": "updates"}
    assert first["output_config"] == {"effort": "medium"}
    assert first["system"][0]["cache_control"] == {"type": "ephemeral"}
    assert "temperature" not in first
    # Each request repeats the one before it and only adds messages.
    for before, after in zip(seen, seen[1:]):
        assert after["messages"][: len(before["messages"])] == before["messages"]
        assert (after["system"], after["tools"]) == (before["system"], before["tools"])
    assert seen[1]["messages"][1]["content"][0]["signature"] == "sig-1"
    assert seen[1]["messages"][2]["content"][0]["tool_use_id"] == "toolu_1"
    # The same summary is not sent twice.
    assert "Unchanged" in seen[3]["messages"][-1]["content"][0]["text"]


def test_claude_leaves_reasoning_out_once_its_basis_changed():
    chat = Conversation()
    provider = ClaudeProvider(client=object())
    tools = builtin_tools()
    old = provider.prefix("system", tools, 0)
    chat.add_user("one")
    raw = {"provider": "claude", "prefix": old, "content": [THINKING, {"type": "text", "text": "a"}]}  # fmt: skip
    chat.append({"kind": "assistant", "text": "a", "calls": [], "raw": raw})
    kept = provider.messages(chat, old)[1]["content"]
    assert [b["type"] for b in kept] == ["thinking", "text"]
    new = provider.prefix("system", tools[:-1], 0)
    assert new != old
    left = provider.messages(chat, new)[1]["content"]
    assert [b["type"] for b in left] == ["text"]
    # After a fallback, what the first model reasoned or called is dropped.
    raw["content"] = [
        THINKING, fake.tool("x", {}), {"type": "fallback"}, THINKING,
        {"type": "text", "text": "b"},
    ]  # fmt: skip
    kept = provider.messages(chat, old)[1]["content"]
    assert [b["type"] for b in kept] == ["fallback", "thinking", "text"]


def test_claude_refusal_is_not_sent_again_and_cut_off_calls_do_not_run():
    host = _Host(_session())
    chat = Conversation()
    chat.add_user("something")
    with fake.FakeModels(
        [
            fake.claude(stop="refusal"),
            fake.claude(
                "Let me",
                fake.tool("session_command", {"line": "se"}),
                stop="max_tokens",
            ),
            fake.claude("Hello."),
        ]
    ) as server:
        provider = _claude(server)
        _run(chat, provider, host)
        assert "declined" in chat.entries[1]["text"]
        chat.add_user("another")
        _run(chat, provider, host)
        assert "cut off" in chat.entries[-2]["text"]
        chat.add_user("go on")
        _run(chat, provider, host)
        seen = [s["body"]["messages"] for s in server.seen]
    assert len(seen[1]) == 1 and seen[1][0]["content"][0]["text"] == "another"
    assert seen[2][1]["content"] == [{"type": "text", "text": "Let me"}]
    assert host.asked == []


@pytest.mark.parametrize(
    "status, message, shown",
    [
        (401, "bad key", "ant auth login"),
        (403, "no", "refused the credentials"),
        (429, "slow down", "rate limited"),
        (500, "oops", "500"),
    ],
)
def test_claude_errors_are_shown_and_the_question_stays(status, message, shown):
    chat = Conversation()
    chat.add_user("hi")
    with fake.FakeModels([fake.error(status, message)]) as server:
        _run(chat, _claude(server), _Host(_session()))
    assert _kinds(chat) == ["user", "note"]
    assert shown in chat.entries[1]["text"] and chat.entries[1]["level"] == "error"


def test_claude_retries_once_without_optional_features():
    chat = Conversation()
    chat.add_user("hi")
    with fake.FakeModels(
        [fake.error(400, "fallbacks: Extra inputs"), fake.claude("Hi.")]
    ) as server:
        provider = _claude(server)
        _run(chat, provider, _Host(_session()))
        bare = server.seen[1]["body"]
    assert chat.entries[1]["text"] == "Hi." and provider.plain
    assert not {"fallbacks", "context_management", "output_config"} & set(bare)
    assert "eager_input_streaming" not in bare["tools"][0]


# -- OpenAI-compatible ---------------------------------------------------------------------
def test_openai_streams_calls_and_errors_back_to_the_model():
    session = _session()
    host = _Host(session, ["always", "deny"])
    chat = Conversation()
    chat.add_user("go", "{}", [attachments.attach("a.png", _PNG)])

    def command(line):
        return ("session_command", json.dumps({"line": line}))

    with fake.FakeModels(
        [
            fake.openai(
                "Working.",
                [
                    command("session.set_view(opacity=0.5)"),
                    command("session.set_view(opacity=0.6)"),
                    command("session.save('x.vtu')"),
                    ("nothing", "{}"),
                    ("operation_help", '{"name": '),
                    command("session.undo()"),
                ],
            ),
            fake.openai("Finished."),
        ]
    ) as server:
        _run(chat, _openai(server, effort="low"), host)
        first, second = (s["body"] for s in server.seen)
        assert server.seen[0]["headers"]["authorization"] == "Bearer not-needed"
    assert first["reasoning_effort"] == "low"
    assert first["messages"][0]["role"] == "system"
    assert first["messages"][1]["content"][0]["type"] == "image_url"
    results = [e for e in chat.entries if e["kind"] == "result"]
    assert [r["ok"] for r in results] == [True, True, False, False, False, False]
    # "Always" covered the second set_view, but not undo.
    assert [a["line"] for a in host.asked] == [
        "session.set_view(opacity=0.5)",
        "session.undo()",
    ]
    assert "may call" in results[2]["text"]
    assert "no tool named" in results[3]["text"]
    assert "not a JSON object" in results[4]["text"]
    assert "denied" in results[5]["text"]
    assert len({r["id"] for r in results}) == 6  # our own ids
    sent = second["messages"][2:]
    assert sent[0]["tool_calls"][0]["id"] == sent[1]["tool_call_id"]
    assert sent[3]["content"].startswith("Error: Not run")
    assert chat.usage == {"input": 20, "output": 10}


def test_openai_drops_optional_fields_and_clears_old_results():
    chat = Conversation()
    chat.add_user("q")
    for i in range(6):
        call = {"id": f"c{i}", "name": "session_summary", "args": {}}
        chat.append({"kind": "assistant", "text": "", "calls": [call], "raw": None})
        chat.append(
            {"kind": "result", "id": f"c{i}", "name": "x", "ok": True, "text": f"r{i}"}
        )
    chat.add_user("and now")
    with fake.FakeModels(
        [
            fake.error(400, "unknown field stream_options"),
            fake.error(400, "too long", code="context_length_exceeded"),
            fake.openai("ok"),
        ]
    ) as server:
        provider = _openai(server, effort="high")
        _run(chat, provider, _Host(_session()))
        bodies = [s["body"] for s in server.seen]
    assert "stream_options" in bodies[0] and "stream_options" not in bodies[1]
    texts = [m["content"] for m in bodies[2]["messages"] if m["role"] == "tool"]
    assert texts[2:] == ["r2", "r3", "r4", "r5"] and "cleared" in texts[0]
    assert chat.entries[2]["text"] == "r0"  # only the request was shortened
    assert chat.entries[-2]["text"] == "ok"


def test_openai_never_sends_a_key_unencrypted_or_the_environments(monkeypatch):
    pytest.importorskip("openai")
    from meshioplusplus_gui.assistant import AssistantError

    monkeypatch.setenv("OPENAI_API_KEY", "secret-openai-key")
    with pytest.raises(AssistantError, match="not encrypted"):
        OpenAIProvider("m", "http://10.0.0.2/v1", "k")._get_client()
    with pytest.raises(AssistantError, match="not an http"):
        OpenAIProvider("m", "ftp://x", "k")._get_client()
    with pytest.raises(AssistantError, match="needs an API key"):
        OpenAIProvider("m", "https://api.openai.com/v1")._get_client()
    client = OpenAIProvider("m", "http://localhost:1/v1")._get_client()
    assert client.api_key == "not-needed"
    assert is_local("http://127.0.0.1:8000/v1") and is_local("http://[::1]/v1")
    assert not is_local("https://localhost.example.com/v1")


# -- the loop --------------------------------------------------------------------------------
@pytest.mark.parametrize("make", [_claude, _openai])
def test_stop_ends_a_waiting_answer_and_keeps_its_text(make):
    chat = Conversation()
    chat.add_user("hi")
    host, cancel, hold = _Host(_session()), Cancel(), threading.Event()
    with fake.FakeModels([hold]) as server:
        provider = make(server)
        worker = threading.Thread(
            target=_run, args=(chat, provider, host), kwargs={"cancel": cancel}
        )
        worker.start()
        deadline = time.time() + 10
        while not host.text and time.time() < deadline:
            time.sleep(0.01)
        started = time.time()
        cancel.set()
        worker.join(10)
        assert not worker.is_alive() and time.time() - started < 5
        hold.set()
    assert _kinds(chat)[:3] == ["user", "assistant", "note"]
    assert chat.entries[1]["text"].startswith("Half")
    assert chat.entries[2]["text"] == "Stopped."


def test_a_stop_while_asking_gives_every_call_a_result():
    cancel = Cancel()

    class Host(_Host):
        def approve(self, call, tool):
            cancel.set()
            return "deny"

    chat = Conversation()
    chat.add_user("go")
    line = json.dumps({"line": "session.undo()"})
    calls = [("session_command", line)] * 2
    with fake.FakeModels([fake.openai("", calls)]) as server:
        _run(chat, _openai(server), Host(_session()), cancel=cancel)
    results = [e for e in chat.entries if e["kind"] == "result"]
    assert len(results) == 2 and not any(r["ok"] for r in results)


def test_the_loop_stops_when_stuck_and_after_too_many_steps():
    call = [("list_operations", '{"search": "smooth"}')]
    chat = Conversation()
    chat.add_user("go")
    with fake.FakeModels([fake.openai("", call) for _ in range(5)]) as server:
        _run(chat, _openai(server), _Host(_session()))
        assert len(server.seen) == 3
    assert any("same result" in e["text"] for e in chat.entries)

    answers = [
        fake.openai("", [("list_operations", json.dumps({"search": str(i)}))])
        for i in range(4)
    ]
    chat = Conversation()
    chat.add_user("go")
    with fake.FakeModels(answers) as server:
        _run(chat, _openai(server), _Host(_session()), max_steps=4)
    assert any("after 4 steps" in e["text"] for e in chat.entries)


def test_a_failing_command_is_reported_to_the_model():
    chat = Conversation()
    chat.add_user("go")
    line = json.dumps({"line": "session.activate('missing')"})
    with fake.FakeModels(
        [fake.openai("", [("session_command", line)]), fake.openai("Sorry.")]
    ) as server:
        _run(chat, _openai(server), _Host(_session(), ["allow"]))
        said = server.seen[1]["body"]["messages"][-1]["content"]
    assert said.startswith("Error:") and "missing" in said


def test_offline_rules_propose_calls_to_allow():
    from meshioplusplus_gui.assistant import propose_with_rules

    session = _session()
    chat = Conversation()
    chat.add_user("smooth 3 iterations")
    provider = RulesProvider(propose_with_rules(session, "smooth 3 iterations"))
    host = _Host(session, ["allow"])
    _run(chat, provider, host)
    assert host.asked == [{"line": "session.apply('smooth', iterations=3)"}]
    assert "Ran 1 of 1" in chat.entries[-1]["text"]


# -- the tools ---------------------------------------------------------------------------------
def test_read_tools_give_numbers_not_arrays():
    session = _session()
    tools = {t.name: t for t in builtin_tools()}
    quality = json.loads(tools["check_quality"].prepare(session, {})())
    assert quality["document"] == "bar" and quality["cells"] == 3
    assert {"passed", "metrics", "findings"} <= set(quality)
    summary = json.loads(tools["session_summary"].prepare(session, {})())
    assert summary["active_document"] == "bar"
    assert "smooth" in tools["list_operations"].prepare(session, {"search": "smooth"})()
    text = tools["operation_help"].prepare(session, {"name": "smooth"})()
    assert "- iterations (" in text
    for name, args, message in (
        ("field_statistics", {"name": "nope"}, "there are"),
        ("operation_help", {"name": "read"}, "not an operation"),
        ("problem_check", {}, "no problem"),
    ):
        with pytest.raises(ValueError, match=message):
            tools[name].prepare(session, args)
    reads = {t.name for t in tools.values() if t.reads}
    assert set(tools) - reads == {"session_command", "viewport_picture"}


def test_arguments_and_approval_keys():
    tools = {t.name: t for t in builtin_tools()}
    schema = tools["check_quality"].schema
    check_arguments(schema, {"document": "a"})
    for bad in ({"document": 1}, {"other": 1}, {"profile": "nope"}, [1]):
        with pytest.raises(ValueError):
            check_arguments(schema, bad)
    with pytest.raises(ValueError, match="missing"):
        check_arguments(tools["session_command"].schema, {})
    command = tools["session_command"]
    assert approval_key(command, {"line": "session.undo()"}) != approval_key(
        command, {"line": "session.redo()"}
    )


# -- saved chats ---------------------------------------------------------------------------------
def test_store_saves_lists_renames_deletes_and_survives_damage(tmp_path):
    store = ChatStore(tmp_path, keep=3)
    ids = []
    for i in range(4):
        chat = Conversation()
        chat.add_user(f"question {i}\nwith two lines")
        chat.updated = float(i)
        store.save(chat)
        ids.append(chat.id)
    assert [r["id"] for r in store.list()] == ids[:0:-1]  # the oldest is gone
    assert store.list()[0]["title"] == "question 3 with two lines"
    store.rename(ids[1], "  My   chat ")
    assert store.load(ids[1]).title == "My chat"
    (tmp_path / "index.json").write_text("{broken")
    assert len(store.list()) == 3
    (tmp_path / f"{ids[2]}.json").write_text('{"entries": [')
    (tmp_path / "index.json").unlink()
    assert store.load(ids[2]) is None
    assert {r["id"] for r in store.list()} == {ids[1], ids[3]}
    store.delete(ids[1])
    assert [r["id"] for r in store.list()] == [ids[3]]
    with pytest.raises(ValueError):
        store.load("../../etc/passwd")
    store.save(Conversation())  # an empty chat leaves no file
    assert len(store.list()) == 1


def test_a_chat_cut_short_is_closed_when_read_back():
    chat = Conversation()
    chat.add_user("go")
    call = {"id": "c1", "name": "session_command", "args": {}}
    chat.append({"kind": "assistant", "text": "", "calls": [call], "raw": None})
    chat.allowed.add("session_command:undo")
    data = json.loads(json.dumps(chat.to_json()))
    data["entries"].append({"kind": "result", "id": 5})
    back = Conversation.from_json(data)
    assert back.entries[-1]["id"] == "c1" and not back.entries[-1]["ok"]
    assert back.edits == 1 and back.allowed == set()


def test_old_attachments_are_dropped_beyond_the_budget(monkeypatch):
    monkeypatch.setattr(transcript, "ATTACHMENT_BUDGET", 250)
    chat = Conversation()
    for i in range(3):
        item = {"name": f"{i}.png", "mime": "image/png", "data": "x" * 100}
        chat.add_user("look", attachments=[item])
    data = [e["attachments"][0]["data"] for e in chat.entries]
    assert data[0] is None and data[1] and data[2] and chat.edits == 1
    sent = ClaudeProvider(client=object()).messages(chat, "")
    assert "no longer attached" in sent[0]["content"][0]["text"]


# -- attachments and definitions ------------------------------------------------------------------
_PNG = b"\x89PNG\r\n\x1a\n" + b"0" * 20


def test_attachments_are_known_by_content():
    assert attachments.attach("dir/a.txt", _PNG)["mime"] == "image/png"
    pdf = attachments.attach("a.pdf", b"%PDF-1.7 ...")
    assert pdf["mime"] == "application/pdf" and pdf["name"] == "a.pdf"
    with pytest.raises(ValueError, match="is not a PNG"):
        attachments.attach("a.png", b"hello")
    with pytest.raises(ValueError, match="5 MB"):
        attachments.attach("a.pdf", b"%PDF-" + b"0" * (5 << 20))
    with pytest.raises(ValueError, match="4 images"):
        attachments.check_count([{"mime": "image/png"}] * 5)
    with pytest.raises(ValueError, match="3 PDFs"):
        attachments.check_count([pdf] * 4)


def test_definitions_are_read_from_the_settings_folder(tmp_path):
    (tmp_path / "skills" / "report").mkdir(parents=True)
    (tmp_path / "skills" / "Bad Name").mkdir()
    (tmp_path / "prompts").mkdir()
    (tmp_path / "instructions.md").write_text("<!-- hint -->\nUse millimetres.")
    (tmp_path / "skills" / "report" / "SKILL.md").write_text(
        "---\nname: report\ndescription: How to write reports\n---\n# Reports\nBe brief."
    )
    (tmp_path / "skills" / "Bad Name" / "SKILL.md").write_text("x")
    (tmp_path / "prompts" / "check.md").write_text("Check $ARGUMENTS carefully.")
    (tmp_path / "prompts" / "long.md").write_text("x" * 9000)
    found = definitions.load_definitions(tmp_path)
    assert found.instructions == "Use millimetres."
    assert found.skills == {"report": "How to write reports"}
    assert "Be brief." in found.skill("report")
    with pytest.raises(ValueError):
        found.skill("../x")
    assert len(found.problems) == 2
    assert "report: How to write reports" in found.system_text()
    assert definitions.expand("/check the bar", found.prompts) == (
        "Check the bar carefully."
    )
    assert definitions.expand("//check", found.prompts) == "/check"
    assert definitions.expand("a /check", found.prompts) == "a /check"
    with pytest.raises(ValueError, match="/check"):
        definitions.expand("/nope", found.prompts)


# -- keys and MCP servers --------------------------------------------------------------------------
@pytest.fixture
def no_keychain(monkeypatch):
    monkeypatch.setattr(keys, "keychain", lambda: None)
    monkeypatch.setattr(keys, "_memory", {})


def test_keys_without_a_keychain_last_for_the_run_only(no_keychain):
    assert keys.set_key("openai:host", "k") is False
    assert keys.get_key("openai:host") == "k"
    keys.delete_key("openai:host")
    assert keys.get_key("openai:host") is None


SERVER = '''
import os, sys
try:
    from mcp.server.mcpserver import MCPServer as Server
except ImportError:
    from mcp.server.fastmcp import FastMCP as Server
server = Server("test")
@server.tool()
def add(a: int, b: int) -> str:
    """Add two numbers."""
    return f"{a + b} {os.environ.get('WORD')}"
@server.tool()
def fail() -> str:
    """Always fails."""
    raise ValueError("no luck")
server.run()
'''


def _wait(manager, server_id, state):
    deadline = time.time() + 30
    while manager.status(server_id)[0] != state and time.time() < deadline:
        time.sleep(0.05)
    assert manager.status(server_id)[0] == state, manager.status(server_id)


def test_mcp_servers_run_ask_and_are_marked_read_only(tmp_path, no_keychain):
    pytest.importorskip("mcp")
    from meshioplusplus_gui.chat.mcp_servers import Server, ServerManager

    script = tmp_path / "server.py"
    script.write_text(SERVER)
    path = tmp_path / "servers.json"
    manager = ServerManager(path)
    try:
        server = Server("my-server", command=sys.executable, args=[str(script)])
        assert manager.put(server, env={"WORD": "secret-word"}) is False
        _wait(manager, "my-server", "ready")
        assert "secret-word" not in path.read_text() and "WORD" in path.read_text()
        tools = {t.name: t for t in manager.tools()}
        assert set(tools) == {"my-server__add", "my-server__fail"}
        add = tools["my-server__add"]
        assert not add.reads and add.description == "Add two numbers."
        assert manager.call(add, {"a": 2, "b": 3}, Cancel()) == {
            "ok": True,
            "text": "5 secret-word",
            "attachments": [],
        }
        failed = manager.call(tools["my-server__fail"], {}, Cancel())
        assert not failed["ok"]
        manager.set_read_only("my-server", "add", True)
        assert {t.name for t in manager.tools() if t.reads} == {"my-server__add"}
        # Saved, without the secret; another command drops the mark.
        again = ServerManager(path)
        assert again.servers["my-server"].read_only == ["add"]
        changed = Server(**{**vars(server), "args": [str(script), "x"]})
        manager.put(changed)
        _wait(manager, "my-server", "ready")
        assert not any(t.reads for t in manager.tools())
        with pytest.raises(RuntimeError, match="changed"):
            manager.call(add, {"a": 1, "b": 1}, Cancel())
        manager.set_enabled("my-server", False)
        assert manager.tools() == []
    finally:
        manager.shutdown()


def test_mcp_server_failures_are_explained(tmp_path, no_keychain):
    pytest.importorskip("mcp")
    from meshioplusplus_gui.chat.mcp_servers import Server, ServerManager

    manager = ServerManager(tmp_path / "servers.json")
    try:
        manager.put(Server("gone", command=str(tmp_path / "nothing-here")))
        _wait(manager, "gone", "failed")
        assert manager.status("gone")[1]
        code = "import sys; sys.exit('cannot start: no licence')"
        manager.put(Server("bad", command=sys.executable, args=["-c", code]))
        _wait(manager, "bad", "failed")
        assert "no licence" in manager.status("bad")[1]
        for wrong in (
            Server("Bad Name", command="x"),
            Server("a", command=" "),
            Server("a", transport="http", url="http://example.com/mcp"),
            Server("a", transport="http", url="file:///x"),
        ):
            with pytest.raises(ValueError):
                manager.put(wrong)
        manager.remove("gone")
        assert "gone" not in ServerManager(manager.path).servers
    finally:
        manager.shutdown()
    assert os.path.exists(manager.path)
