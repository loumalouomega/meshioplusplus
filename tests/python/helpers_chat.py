"""A local HTTP server that answers like the Claude and OpenAI chat APIs.

Give it a list of answers, made with :func:`claude` and :func:`openai`; it
streams them in order and keeps the requests in ``seen``.
"""

import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


def claude(*blocks, stop="end_turn", model="claude-opus-5-5", usage=(10, 5)):
    """A streamed Messages answer; a string is a text block."""
    message = {
        "id": "msg_test",
        "type": "message",
        "role": "assistant",
        "model": model,
        "content": [],
        "stop_reason": None,
        "stop_sequence": None,
        "usage": {"input_tokens": usage[0], "output_tokens": 1},
    }
    events = [("message_start", {"message": message})]
    for i, block in enumerate(blocks):
        if isinstance(block, str):
            block = {"type": "text", "text": block}
        start, deltas = dict(block), []
        if block["type"] == "text":
            start["text"] = ""
            half = len(block["text"]) // 2
            deltas = [
                {"type": "text_delta", "text": t}
                for t in (block["text"][:half], block["text"][half:])
                if t
            ]
        elif block["type"] == "thinking":
            start.update(thinking="", signature="")
            if block["thinking"]:
                deltas.append({"type": "thinking_delta", "thinking": block["thinking"]})
            deltas.append({"type": "signature_delta", "signature": block["signature"]})
        elif block["type"] == "tool_use":
            start["input"] = {}
            deltas.append(
                {
                    "type": "input_json_delta",
                    "partial_json": json.dumps(block["input"]),
                }
            )
        events.append(("content_block_start", {"index": i, "content_block": start}))
        for delta in deltas:
            events.append(("content_block_delta", {"index": i, "delta": delta}))
        events.append(("content_block_stop", {"index": i}))
    events.append(
        (
            "message_delta",
            {
                "delta": {"stop_reason": stop, "stop_sequence": None},
                "usage": {"output_tokens": usage[1]},
            },
        )
    )
    events.append(("message_stop", {}))
    return [
        f"event: {name}\ndata: {json.dumps({'type': name, **data})}\n\n"
        for name, data in events
    ]


def tool(name, args, call_id="toolu_1"):
    return {"type": "tool_use", "id": call_id, "name": name, "input": args}


def openai(text="", calls=(), finish=None, usage=(10, 5)):
    """A streamed chat completion; ``calls`` are ``(name, arguments text)``."""

    def chunk(delta, finish=None, **extra):
        choice = {"index": 0, "delta": delta, "finish_reason": finish}
        body = {
            "id": "c1",
            "object": "chat.completion.chunk",
            "created": 0,
            "model": "local-model",
            "choices": [choice],
            **extra,
        }
        return f"data: {json.dumps(body)}\n\n"

    out = [chunk({"role": "assistant", "content": ""})]
    half = len(text) // 2
    out += [chunk({"content": t}) for t in (text[:half], text[half:]) if t]
    for i, (name, arguments) in enumerate(calls):
        head = {"name": name, "arguments": ""}
        out.append(
            chunk(
                {
                    "tool_calls": [
                        {
                            "index": i,
                            "id": f"id{i}",
                            "type": "function",
                            "function": head,
                        }
                    ]
                }
            )
        )
        cut = len(arguments) // 2
        for piece in (arguments[:cut], arguments[cut:]):
            part = {"index": i, "function": {"arguments": piece}}
            out.append(chunk({"tool_calls": [part]}))
    out.append(chunk({}, finish or ("tool_calls" if calls else "stop")))
    totals = {"prompt_tokens": usage[0], "completion_tokens": usage[1]}
    totals["total_tokens"] = sum(usage)
    out.append(chunk({}, choices=[], usage=totals))
    out.append("data: [DONE]\n\n")
    return out


def error(status, message, kind="invalid_request_error", **extra):
    body = {"type": "error", "error": {"type": kind, "message": message, **extra}}
    return status, body


class FakeModels:
    """``with FakeModels([...]) as fake``: ``fake.url``, ``fake.seen``. An
    answer that is a :class:`threading.Event` holds the stream after its first
    words until the event is set or the reader leaves."""

    def __init__(self, answers, pause=0.0):
        self.answers, self.seen, self.pause = list(answers), [], pause
        fake = self

        class Handler(BaseHTTPRequestHandler):
            def do_POST(self):
                body = self.rfile.read(int(self.headers["Content-Length"]))
                fake.seen.append(
                    {
                        "path": self.path,
                        "headers": {k.lower(): v for k, v in self.headers.items()},
                        "body": json.loads(body),
                    }
                )
                answer = fake.answers.pop(0)
                if isinstance(answer, tuple):
                    data = json.dumps(answer[1]).encode()
                    self.send_response(answer[0])
                    self.send_header("Content-Type", "application/json")
                    self.send_header("Content-Length", str(len(data)))
                    self.end_headers()
                    self.wfile.write(data)
                    return
                hold = None
                if isinstance(answer, threading.Event):
                    hold = answer
                    make = claude if "messages" in self.path else openai
                    answer = make("Half an answer and the rest")
                self.send_response(200)
                self.send_header("Content-Type", "text/event-stream")
                self.end_headers()
                try:
                    for i, piece in enumerate(answer):
                        if hold is not None and i == 3:
                            hold.wait(20)
                        self.wfile.write(piece.encode())
                        self.wfile.flush()
                        if fake.pause:
                            threading.Event().wait(fake.pause)
                except OSError:  # the reader went away
                    pass

            def log_message(self, *args):
                pass

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.server.daemon_threads = True
        self.url = f"http://127.0.0.1:{self.server.server_port}"
        self._thread = threading.Thread(target=self.server.serve_forever, daemon=True)

    def __enter__(self):
        self._thread.start()
        return self

    def __exit__(self, *_exc):
        self.server.shutdown()
        self.server.server_close()
