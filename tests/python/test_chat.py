"""``meshioplusplus chat``: the loop with a scripted model, and the request the
``anthropic`` SDK sends to a local server."""

import argparse
import ast
import inspect
import io
import json
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from types import SimpleNamespace

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _chat
from meshioplusplus._cli import _chat as cli
from meshioplusplus.mcp import _tools


def _text(text):
    return SimpleNamespace(type="text", text=text)


def _call(tool, _id="t1", **arguments):
    return SimpleNamespace(type="tool_use", id=_id, name=tool, input=arguments)


class _Script:
    """A model whose replies are given: each a list of blocks or a stop reason."""

    def __init__(self, *replies):
        self._replies = list(replies)
        self.seen = []

    def reply(self, tools, messages, on_text):
        self.seen.append(json.loads(json.dumps(messages, default=vars)))
        given = self._replies.pop(0)
        if isinstance(given, str):
            return SimpleNamespace(content=[], stop_reason=given)
        if isinstance(given, BaseException):
            raise given
        for block in given:
            if block.type == "text":
                on_text(block.text)
        uses = any(b.type == "tool_use" for b in given)
        return SimpleNamespace(
            content=given, stop_reason="tool_use" if uses else "end_turn"
        )


@pytest.fixture
def root(tmp_path, monkeypatch):
    monkeypatch.setattr(_tools, "_ROOT", None)
    directory = tmp_path / "files"
    directory.mkdir()
    points = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0.5, 0]])
    mesh = meshioplusplus.Mesh(
        points, [("quad", np.array([[0, 1, 2, 3]])), ("triangle", [[1, 4, 2]])]
    )
    mesh.write(directory / "bracket.vtu")
    (tmp_path / "secret.vtu").write_bytes((directory / "bracket.vtu").read_bytes())
    return directory


def _run(model, *command):
    parser = argparse.ArgumentParser()
    cli.add_args(parser)
    return cli.chat_cmd(parser.parse_args([str(c) for c in command]), model=model)


def test_a_question_is_answered_by_calling_info(root, capsys):
    model = _Script(
        [_text("Looking."), _call("info", input_path="bracket.vtu")],
        [_text("One quad and one triangle.")],
    )
    question = "what cell types does bracket.vtu hold?"
    assert _run(model, "--root", root, question) == 0
    out, err = capsys.readouterr()
    assert out == "Looking.\nOne quad and one triangle.\n"
    assert err == '> info(input_path="bracket.vtu")\n'
    first, second = model.seen
    assert first == [{"role": "user", "content": question}]
    assert second[0] == first[0] and [m["role"] for m in second] == [
        "user",
        "assistant",
        "user",
    ]
    (result,) = second[2]["content"]
    assert result["type"] == "tool_result" and result["tool_use_id"] == "t1"
    assert result["is_error"] is False
    assert "quad" in result["content"] and "triangle" in result["content"]


def test_a_tool_cannot_leave_the_root_and_its_error_goes_back(root, capsys):
    model = _Script([_call("info", input_path="../secret.vtu")], [_text("No.")])
    assert _run(model, "--root", root, "q") == 0
    (result,) = model.seen[1][2]["content"]
    assert result["is_error"] is True
    assert "outside the configured root" in result["content"]


def test_only_offered_tools_and_parameters_run(root, capsys):
    calls = [
        _call("convert", "a", input_path="bracket.vtu", output_path="b.stl"),
        _call("quality", "b", input_path="bracket.vtu", output_path="q.vtu"),
        _call("no_such_tool", "c"),
        _call("quality", "d", input_path="bracket.vtu"),
    ]
    model = _Script(calls, [_text("done")])
    assert _run(model, "--root", root, "--read-only", "q") == 0
    results = model.seen[1][2]["content"]
    assert [r["tool_use_id"] for r in results] == ["a", "b", "c", "d"]
    assert [r["is_error"] for r in results] == [True, True, True, False]
    assert sorted(p.name for p in root.iterdir()) == ["bracket.vtu"]
    assert capsys.readouterr().err.count("> ") == 1  # only what ran is echoed


def test_a_failed_turn_leaves_the_conversation_as_it_was(root):
    model = _Script(
        [_text("one")],
        [_call("formats")],
        "refusal",
        "max_tokens",
        "something_new",
        KeyboardInterrupt(),
        [_text("two")],
    )
    chat = _chat.Chat(model, _chat.select_tools(["formats"]))
    assert chat.ask("first") == "one"
    before = list(chat.messages)
    for message in ("declined", "cut off", "something_new"):
        with pytest.raises(_chat.ChatError, match=message):
            chat.ask("bad")
        assert chat.messages == before
    with pytest.raises(KeyboardInterrupt):
        chat.ask("stopped")
    assert chat.messages == before
    assert chat.ask("second") == "two"
    assert [m["content"] for m in model.seen[-1] if m["role"] == "user"] == [
        "first",
        "second",
    ]


def test_a_paused_turn_goes_on():
    model = _Script("pause_turn", [_text("done")])
    assert _chat.Chat(model, _chat.select_tools(["formats"])).ask("q") == "done"
    assert [m["role"] for m in model.seen[1]] == ["user", "assistant"]


def test_a_conversation_reads_lines_until_they_end(root, monkeypatch, capsys):
    monkeypatch.setattr(sys, "stdin", io.StringIO("one\n\ntwo\nthree\nquit\nfour\n"))
    model = _Script([_text("1")], "refusal", [_text("3")])
    assert _run(model, "--root", root) == 0
    out, err = capsys.readouterr()
    assert out.split() == ["1", "3"] and "declined" in err


def test_allowed_tools_are_checked(root, capsys):
    names = [t["name"] for t in _chat.select_tools(["stats", "info"])]
    assert names == ["info", "stats"]
    assert _run(None, "--root", root, "--allow", "info,nothing", "q") == 1
    assert "unknown tool nothing" in capsys.readouterr().err
    assert _run(None, "--root", root, "--allow", "clean", "--read-only", "q") == 1
    assert "no tool is left" in capsys.readouterr().err
    assert _run(None, "--root", root / "none", "q") == 1
    assert "no directory" in capsys.readouterr().err


def test_a_missing_sdk_is_named(root, monkeypatch, capsys):
    monkeypatch.setitem(sys.modules, "anthropic", None)
    assert _run(None, "--root", root, "q") == 1
    assert "pip install meshioplusplus[chat]" in capsys.readouterr().err


def test_read_only_offers_no_writer():
    """A tool that resolves a path for writing is withheld, or only does so for
    a parameter that read-only mode removes."""
    everything = {t["name"]: t for t in _chat.select_tools()}
    assert _chat._WRITING_TOOLS <= set(everything)
    assert set(_chat._COMMON_TOOLS) <= set(everything)
    offered = _chat.select_tools(read_only=True)
    assert {"info", "stats", "quality"} <= {t["name"] for t in offered}
    for tool in offered:
        assert not _chat._WRITE_PARAMETERS & set(tool["input_schema"]["properties"])
        source = inspect.getsource(_tools.TOOL_REGISTRY[tool["name"]]["fn"])
        tree = ast.parse(source)
        given = set(_chat._WRITE_PARAMETERS)
        for node in ast.walk(tree):  # target = _resolve(output_path)
            if isinstance(node, ast.Assign) and given & {
                n.id for n in ast.walk(node.value) if isinstance(n, ast.Name)
            }:
                given |= {t.id for t in node.targets if isinstance(t, ast.Name)}
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and (
                any(k.arg == "for_write" for k in node.keywords)
                or getattr(node.func, "id", "") == "_store"
            ):
                names = {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}
                assert names & given, (tool["name"], names)


class _Api(BaseHTTPRequestHandler):
    """Answers a streamed Messages request with ``server.replies``."""

    def do_POST(self):
        body = self.rfile.read(int(self.headers["content-length"]))
        self.server.requests.append((dict(self.headers), json.loads(body)))
        status, events = self.server.replies.pop(0)
        self.send_response(status)
        kind = "text/event-stream" if status == 200 else "application/json"
        self.send_header("content-type", kind)
        self.end_headers()
        if status != 200:
            self.wfile.write(json.dumps(events).encode())
            return
        for event in events:
            data = f"event: {event['type']}\ndata: {json.dumps(event)}\n\n"
            self.wfile.write(data.encode())

    def log_message(self, *args):
        pass


def _stream(stop_reason, *blocks):
    message = {
        "id": "msg_1",
        "type": "message",
        "role": "assistant",
        "model": _chat.DEFAULT_MODEL,
        "content": [],
        "stop_reason": None,
        "stop_sequence": None,
        "usage": {"input_tokens": 1, "output_tokens": 1},
    }
    events = [{"type": "message_start", "message": message}]
    for i, (start, delta) in enumerate(blocks):
        events += [
            {"type": "content_block_start", "index": i, "content_block": start},
            {"type": "content_block_delta", "index": i, "delta": delta},
            {"type": "content_block_stop", "index": i},
        ]
    delta = {"stop_reason": stop_reason, "stop_sequence": None}
    events.append(
        {"type": "message_delta", "delta": delta, "usage": {"output_tokens": 2}}
    )
    return 200, events + [{"type": "message_stop"}]


@pytest.fixture
def api():
    anthropic = pytest.importorskip("anthropic")
    server = HTTPServer(("127.0.0.1", 0), _Api)
    server.requests, server.replies = [], []
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    server.client = anthropic.Anthropic(
        api_key="test",
        base_url=f"http://127.0.0.1:{server.server_port}",
        max_retries=0,
    )
    yield server
    server.shutdown()
    server.server_close()
    thread.join()


def test_the_sdk_sends_the_tools_and_the_history(root, api, capsys):
    tool = {"type": "tool_use", "id": "t1", "name": "info", "input": {}}
    arguments = {
        "type": "input_json_delta",
        "partial_json": '{"input_path": "bracket.vtu"}',
    }
    text = {"type": "text", "text": ""}, {"type": "text_delta", "text": "A quad."}
    api.replies = [_stream("tool_use", (tool, arguments)), _stream("end_turn", text)]
    model = _chat.AnthropicModel(client=api.client)
    assert _run(model, "--root", root, "what is in bracket.vtu?") == 0
    assert capsys.readouterr().out == "A quad.\n"
    (headers, first), (_, second) = api.requests
    assert first["model"] == _chat.DEFAULT_MODEL and first["stream"] is True
    assert first["output_config"] == {"effort": "medium"}
    assert "server-side-fallback" in headers["anthropic-beta"]
    search, *tools = first["tools"]
    assert search["type"].startswith("tool_search_tool_bm25")
    assert len(tools) == len(_tools.TOOL_REGISTRY)
    loaded = [t["name"] for t in tools if not t.get("defer_loading")]
    assert sorted(loaded) == sorted(_chat._COMMON_TOOLS)
    # The history only grows: what was sent before is sent again unchanged.
    assert second["tools"] == first["tools"]
    assert second["messages"][: len(first["messages"])] == first["messages"]
    assert second["messages"][1]["content"][0]["input"] == {"input_path": "bracket.vtu"}
    assert "quad" in second["messages"][2]["content"][0]["content"]


def test_haiku_is_sent_no_fallback(api):
    text = {"type": "text", "text": ""}, {"type": "text_delta", "text": "Yes."}
    api.replies = [_stream("end_turn", text)]
    model = _chat.AnthropicModel("claude-haiku-5-5", client=api.client)
    assert _chat.Chat(model, _chat.select_tools(["info"])).ask("q") == "Yes."
    assert "fallbacks" not in api.requests[0][1]


@pytest.mark.parametrize(
    "status, message",
    [(401, "credentials"), (404, "no model"), (429, "rate limit"), (400, "400")],
)
def test_an_api_error_is_one_line(root, api, capsys, status, message):
    error = {"type": "error", "error": {"type": "error", "message": "no"}}
    api.replies = [(status, error)]
    model = _chat.AnthropicModel(client=api.client)
    assert _run(model, "--root", root, "q") == 1
    err = capsys.readouterr().err
    assert message in err and err.count("\n") == 1


def test_a_few_tools_need_no_search():
    tools = _chat.select_tools(["info", "stats"])
    assert _chat.AnthropicModel._declare(tools) == tools
