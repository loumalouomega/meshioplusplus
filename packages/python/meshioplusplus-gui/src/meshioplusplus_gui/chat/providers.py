"""Model providers: Claude, and any OpenAI-compatible endpoint.

Each turns a conversation (:mod:`.transcript`) into its own request format and
streams one answer as a :class:`Turn`. Calls run on a worker thread; a
:class:`Cancel` stops one from another thread.
"""

from __future__ import annotations

import hashlib
import importlib.util
import ipaddress
import json
import os
import queue
import re
import socket
import threading
from dataclasses import dataclass, field
from typing import Callable, Iterator, Optional
from urllib.parse import urlsplit

from ..assistant import AssistantError
from .transcript import Conversation, new_id

__all__ = [
    "CLAUDE_MODELS",
    "Cancel",
    "ClaudeProvider",
    "OpenAIProvider",
    "Turn",
    "is_local",
    "signed_in_hint",
]

#: Used unless a chat picks another; ``MESHIOPLUSPLUS_GUI_ASSISTANT_MODEL``
#: overrides it.
DEFAULT_MODEL = "claude-opus-5-5"

CLAUDE_MODELS = {
    "claude-opus-5-5": "Claude Opus 5.5",
    "claude-opus-5-6": "Claude Opus 5.6",
    "claude-sonnet-5-6": "Claude Sonnet 5.6",
    "claude-haiku-5-5": "Claude Haiku 5.5",
    "claude-fable-5-2": "Claude Fable 5.2",
}

MAX_TOKENS = 32000

SIGN_IN = (
    "Claude needs credentials: run `ant auth login` in a terminal, or set "
    "ANTHROPIC_API_KEY, then ask again."
)

_FALLBACK = "server-side-fallback-2026-07-01"
_COMPACT = "compact-2026-01-12"
_UPDATES = "thinking-display-updates-2026-08-18"


def claude_model() -> str:
    return os.environ.get("MESHIOPLUSPLUS_GUI_ASSISTANT_MODEL") or DEFAULT_MODEL


def installed(package: str) -> bool:
    return importlib.util.find_spec(package) is not None


def signed_in_hint() -> bool:
    """Whether Claude credentials are likely set up, to pick a default."""
    from pathlib import Path

    if os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("ANTHROPIC_AUTH_TOKEN"):
        return True
    config = Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config")
    return (config / "anthropic").is_dir()


def is_local(url: str) -> bool:
    """Whether ``url`` is on this machine."""
    host = urlsplit(url).hostname or ""
    if host == "localhost" or host.endswith(".localhost"):
        return True
    try:
        return ipaddress.ip_address(host).is_loopback
    except ValueError:
        return False


class Cancel:
    """A stop request, seen by the worker that waits for an answer."""

    def __init__(self):
        self._event = threading.Event()

    def __bool__(self) -> bool:
        return self._event.is_set()

    def set(self) -> None:
        self._event.set()


def _hang_up(stream) -> None:
    """End a response another thread is reading. Closing it would not: only
    shutting the socket down wakes a read that waits."""
    try:
        network = stream.response.extensions["network_stream"]
        network.get_extra_info("socket").shutdown(socket.SHUT_RDWR)
    except Exception:  # already ended, or a transport without a socket
        pass


def _pump(read: Callable, cancel: Cancel) -> Iterator:
    """The items of the generator ``read(opened)``, run on a thread of its own
    so that a stop never waits for the server: the read is hung up on and left
    to end by itself. ``read`` passes its stream to ``opened``."""
    items: queue.Queue = queue.Queue()
    streams: list = []

    def work():
        # Whatever ends the thread, the loop below has to hear of it.
        last = ("error", RuntimeError("Reading the answer broke off."))
        try:
            for item in read(streams.append):
                if cancel:
                    return
                items.put(("item", item))
            last = ("end", None)
        except Exception as exc:
            last = ("error", exc)
        finally:
            items.put(last)

    threading.Thread(target=work, name="chat-stream", daemon=True).start()
    while not cancel:
        try:
            kind, value = items.get(timeout=0.05)
        except queue.Empty:
            continue
        if kind == "end":
            return
        if kind == "error":
            raise value
        yield value
    for stream in streams:
        _hang_up(stream)


@dataclass
class Turn:
    """One answer of a model."""

    text: str = ""
    calls: list = field(default_factory=list)
    raw: Optional[dict] = None
    model: str = ""
    #: ``end``, ``tools``, ``pause``, ``length``, ``refusal`` or ``stopped``.
    stop: str = "end"
    notice: str = ""
    input_tokens: int = 0
    output_tokens: int = 0
    compacted: bool = False


def _digest(*parts) -> str:
    text = json.dumps(parts, sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


# -- Claude ----------------------------------------------------------------------------
class ClaudeProvider:
    key = "claude"
    label = "Claude"
    #: What the thinking picker offers, as ``{effort: label}``.
    efforts = {"": "Auto", "low": "Low", "medium": "Medium", "high": "High"}

    def __init__(self, model: Optional[str] = None, effort: str = "", client=None):
        self.model = model or claude_model()
        self.effort = effort
        self._client = client
        #: Set once a request only worked without the optional features (a
        #: proxy, or an older model).
        self.plain = False

    @property
    def destination(self) -> str:
        url = str(getattr(self._client, "base_url", "") or "")
        url = url or os.environ.get("ANTHROPIC_BASE_URL", "")
        return urlsplit(url).hostname or "api.anthropic.com"

    @property
    def local(self) -> bool:
        return self.destination in ("localhost", "127.0.0.1", "::1")

    def _get_client(self):
        if self._client is None:
            import anthropic

            try:
                self._client = anthropic.Anthropic()
            except anthropic.AnthropicError as exc:
                raise AssistantError(SIGN_IN + f" ({exc})") from None
        return self._client

    # -- the request ------------------------------------------------------------
    @staticmethod
    def prefix(system: str, tools: list, edits: int) -> str:
        return _digest(
            system, [(t.name, t.description, t.schema) for t in tools], edits
        )

    def messages(self, chat: Conversation, prefix: str) -> list:
        """The conversation as Messages API messages. Reasoning is replayed
        only while everything it was based on is unchanged: from the end back
        to the first answer given under another ``prefix``."""
        entries = chat.sent()
        first = len(entries)
        for i in range(len(entries) - 1, -1, -1):
            raw = entries[i].get("raw") or {}
            if raw.get("provider") == self.key:
                if raw.get("prefix") != prefix:
                    break
                first = i
        out: list = []

        def add(role, content):
            if not content:
                return
            if out and out[-1]["role"] == role:
                out[-1]["content"].extend(content)
            else:
                out.append({"role": role, "content": list(content)})

        for i, entry in enumerate(entries):
            if entry["kind"] == "user":
                add("user", self._user(entry))
            elif entry["kind"] == "assistant":
                add("assistant", self._assistant(entry, keep_thinking=i >= first))
            elif entry["kind"] == "result":
                add("user", [self._result(entry)])
        return out

    @staticmethod
    def _file(item: dict) -> dict:
        if not item.get("data"):
            return {"type": "text", "text": f"[{item['name']}: no longer attached]"}
        pdf = item["mime"] == "application/pdf"
        return {
            "type": "document" if pdf else "image",
            "source": {
                "type": "base64",
                "media_type": item["mime"],
                "data": item["data"],
            },
        }

    def _user(self, entry: dict) -> list:
        content = [self._file(a) for a in entry.get("attachments", ())]
        if entry.get("context"):
            content.append({"type": "text", "text": _context_text(entry)})
        if entry["text"].strip():
            content.append({"type": "text", "text": entry["text"]})
        return content

    def _assistant(self, entry: dict, keep_thinking: bool) -> list:
        raw = entry.get("raw") or {}
        thinking = ("thinking", "redacted_thinking")
        if raw.get("provider") == self.key:
            blocks = raw["content"]
            last = max(
                (i for i, b in enumerate(blocks) if b.get("type") == "fallback"),
                default=-1,
            )
            # What the declined model reasoned or began to call is not replayed.
            blocks = [
                b
                for i, b in enumerate(blocks)
                if i >= last or b.get("type") not in (*thinking, "tool_use")
            ]
            if not keep_thinking:
                blocks = [b for b in blocks if b.get("type") not in thinking]
            return [b for b in blocks if b.get("type") != "text" or b["text"].strip()]
        content = []
        if entry["text"].strip():
            content.append({"type": "text", "text": entry["text"]})
        for call in entry["calls"]:
            content.append(
                {
                    "type": "tool_use",
                    "id": call["id"],
                    "name": call["name"],
                    "input": call["args"],
                }
            )
        return content

    def _result(self, entry: dict) -> dict:
        content = [{"type": "text", "text": entry["text"] or "(no output)"}]
        content += [self._file(a) for a in entry.get("attachments", ())]
        return {
            "type": "tool_result",
            "tool_use_id": entry["id"],
            "content": content,
            "is_error": not entry.get("ok", True),
        }

    def _request(self, chat, system, tools, prefix) -> dict:
        definitions = [
            {
                "name": t.name,
                "description": t.description,
                "input_schema": t.schema,
                # Streamed inputs are checked by the loop before a tool runs.
                **({} if self.plain else {"eager_input_streaming": True}),
            }
            for t in tools
        ]
        request = {
            "model": self.model,
            "max_tokens": MAX_TOKENS,
            "system": [
                {
                    "type": "text",
                    "text": system,
                    "cache_control": {"type": "ephemeral"},
                }
            ],
            "messages": self.messages(chat, prefix),
        }
        if definitions:
            request["tools"] = definitions
        betas = []
        compacted = any(e.get("compacted") for e in chat.sent())
        if not self.plain or compacted:
            betas.append(_COMPACT)
            request["context_management"] = {"edits": [{"type": "compact_20260112"}]}
        if not self.plain:
            request["cache_control"] = {"type": "ephemeral"}
            request["output_config"] = {"effort": self.effort or "medium"}
            request["thinking"] = {"type": "adaptive"}
            if "haiku" not in self.model:
                # A declined request is retried on the model the API picks for
                # the reason, inside the same call.
                betas.append(_FALLBACK)
                request["fallbacks"] = "default"
                # The notes written between tool calls come back as text.
                betas.append(_UPDATES)
                request["thinking"]["display"] = "updates"
        if betas:
            request["betas"] = betas
        return request

    # -- the answer -------------------------------------------------------------
    def stream_turn(
        self,
        chat: Conversation,
        system: str,
        tools: list,
        emit: Callable[[str], None],
        cancel: Cancel,
    ) -> Turn:
        """Stream one answer, passing its text to ``emit`` as it arrives."""
        import anthropic

        client = self._get_client()
        tried_plain = tried_edit = False
        while True:
            prefix = self.prefix(system, tools, chat.edits)
            shown: list = []
            try:
                return self._stream(
                    client, chat, system, tools, prefix, emit, cancel, shown
                )
            except anthropic.BadRequestError as exc:
                if cancel:
                    return Turn("".join(shown), stop="stopped")
                message = str(exc.message)
                if "bound to a different conversation" in message and not tried_edit:
                    tried_edit = True
                    chat.edits += 1  # replay without the old reasoning
                    continue
                if not self.plain and not tried_plain and _about_a_feature(message):
                    tried_plain = self.plain = True
                    continue
                if tried_plain:
                    self.plain = False  # that was not the reason
                raise AssistantError(f"Claude API error 400: {message}") from None
            except anthropic.AuthenticationError:
                raise AssistantError(SIGN_IN) from None
            except anthropic.PermissionDeniedError as exc:
                raise AssistantError(
                    f"Claude refused the credentials: {exc.message}"
                ) from None
            except anthropic.RateLimitError:
                raise AssistantError(
                    "Claude is rate limited; try again shortly."
                ) from None
            except anthropic.APIStatusError as exc:
                raise AssistantError(
                    f"Claude API error {exc.status_code}: {exc.message}"
                ) from None
            except anthropic.APIConnectionError:
                if cancel:
                    return Turn("".join(shown), stop="stopped")
                raise AssistantError(
                    "Could not reach the Claude API (network)."
                ) from None
            except TypeError as exc:
                if "authentication" in str(exc):  # the SDK found no credentials
                    raise AssistantError(SIGN_IN) from None
                raise
            except ValueError:  # a tool input that is not JSON
                raise AssistantError(
                    "Claude's answer was not readable; ask again."
                ) from None
            except Exception as exc:
                if cancel:
                    return Turn("".join(shown), stop="stopped")
                raise AssistantError(
                    f"The connection to Claude broke: {type(exc).__name__}: {exc}"
                ) from None

    def _stream(self, client, chat, system, tools, prefix, emit, cancel, shown):
        def say(text):
            shown.append(text)
            emit(text)

        request = self._request(chat, system, tools, prefix)

        def read(opened):
            with client.beta.messages.stream(**request) as stream:
                opened(stream)
                yield from stream
                yield stream.get_final_message()

        message, gap = None, False
        for event in _pump(read, cancel):
            if event.type == "message":
                message = event
            elif event.type == "content_block_start":
                # Two blocks of text are two paragraphs.
                gap = bool(shown) and event.content_block.type in ("text", "thinking")
            elif event.type == "content_block_delta":
                text = getattr(event.delta, "text", None) or getattr(
                    event.delta, "thinking", None
                )
                if text:
                    say("\n\n" + text if gap else text)
                    gap = False
        if cancel or message is None:
            return Turn("".join(shown), stop="stopped")
        return self._turn(message, prefix, "".join(shown))

    def _turn(self, message, prefix: str, shown: str) -> Turn:
        content = []
        for block in message.content:
            data = block.to_dict(mode="json")
            data.pop("parsed_output", None)
            data.pop("parsed_arguments", None)
            content.append(data)
        turn = Turn(text=shown, model=message.model)
        usage = message.usage
        turn.input_tokens = sum(
            getattr(usage, k, None) or 0
            for k in (
                "input_tokens",
                "cache_creation_input_tokens",
                "cache_read_input_tokens",
            )
        )
        turn.output_tokens = usage.output_tokens or 0
        turn.compacted = any(b["type"] == "compaction" for b in content)
        reason = message.stop_reason
        if reason == "refusal":
            turn.stop = "refusal"
            details = getattr(message, "stop_details", None)
            turn.notice = "Claude declined to answer this request." + (
                f" {details.explanation}"
                if getattr(details, "explanation", None)
                else ""
            )
            return turn
        if reason in ("tool_use", "pause_turn", "end_turn", "stop_sequence"):
            boundary = max(
                (i for i, b in enumerate(content) if b["type"] == "fallback"),
                default=-1,
            )
            turn.calls = [
                {"id": b["id"], "name": b["name"], "args": b["input"]}
                for i, b in enumerate(content)
                if b["type"] == "tool_use" and i > boundary
            ]
            turn.stop = {"tool_use": "tools", "pause_turn": "pause"}.get(reason, "end")
        else:
            # Cut off: a call at its end may be incomplete, so none is kept.
            content = [b for b in content if b["type"] != "tool_use"]
            turn.stop = "length"
            turn.notice = (
                "The conversation is too long for this model; start a new chat."
                if reason == "model_context_window_exceeded"
                else "The answer was cut off; ask a narrower question."
            )
        turn.raw = {"provider": self.key, "prefix": prefix, "content": content}
        return turn


def _about_a_feature(message: str) -> bool:
    """Whether a 400 may be about an optional part of the request."""
    low = message.lower()
    if "prompt is too long" in low or "credit" in low or "image" in low:
        return False
    return True


def _context_text(entry: dict) -> str:
    return f"<session>\n{entry['context']}\n</session>"


# -- OpenAI-compatible endpoints ---------------------------------------------------------
_TOO_LONG = re.compile(
    r"context_length|context length|context window|maximum context|too many tokens"
    r"|prompt is too long|reduce the length",
    re.I,
)
KEEP_RESULTS = 4
_CLEARED = "[Earlier result cleared to save space. Call the tool again if needed.]"


class OpenAIProvider:
    key = "openai"
    label = "OpenAI-compatible"
    efforts = {
        "": "Auto",
        "none": "Off",
        "low": "Low",
        "medium": "Medium",
        "high": "High",
    }

    def __init__(
        self,
        model: str,
        base_url: str,
        api_key: Optional[str] = None,
        effort: str = "",
        client=None,
    ):
        self.model, self.base_url, self.effort = model, base_url, effort
        self._api_key, self._client = api_key, client
        #: Set once the endpoint refused the optional fields.
        self.plain = False

    @property
    def destination(self) -> str:
        return urlsplit(self.base_url).netloc or self.base_url

    @property
    def local(self) -> bool:
        return is_local(self.base_url)

    def _get_client(self):
        if self._client is None:
            import openai

            url = urlsplit(self.base_url)
            if url.scheme not in ("http", "https") or not url.hostname:
                raise AssistantError(
                    f"{self.base_url!r} is not an http(s) address; set the endpoint "
                    "in Preferences > Assistant."
                )
            if self._api_key and url.scheme == "http" and not self.local:
                raise AssistantError(
                    "The API key was not sent: this endpoint is not encrypted "
                    "(http). Use an https address."
                )
            if not self._api_key and url.hostname == "api.openai.com":
                raise AssistantError(
                    "This endpoint needs an API key: add it in Preferences > "
                    "Assistant, or set OPENAI_API_KEY."
                )
            # A placeholder, never the environment's key: that one is OpenAI's.
            self._client = openai.OpenAI(
                base_url=self.base_url, api_key=self._api_key or "not-needed"
            )
        return self._client

    # -- the request ------------------------------------------------------------
    @staticmethod
    def _file(item: dict) -> dict:
        if not item.get("data"):
            return {"type": "text", "text": f"[{item['name']}: no longer attached]"}
        url = f"data:{item['mime']};base64,{item['data']}"
        if item["mime"] == "application/pdf":
            return {
                "type": "file",
                "file": {"filename": item["name"], "file_data": url},
            }
        return {"type": "image_url", "image_url": {"url": url}}

    def messages(self, chat: Conversation, system: str, clear: bool = False) -> list:
        entries = chat.sent()
        good = [i for i, e in enumerate(entries) if e["kind"] == "result" and e["ok"]]
        old = set(good[:-KEEP_RESULTS]) if clear else set()
        out = [{"role": "system", "content": system}]
        pictures: list = []

        def flush():
            # A tool message holds only text: its pictures follow the results.
            if pictures:
                out.append({"role": "user", "content": list(pictures)})
                pictures.clear()

        for i, entry in enumerate(entries):
            if entry["kind"] == "result":
                text = _CLEARED if i in old else entry["text"] or "(no output)"
                if not entry["ok"]:
                    text = f"Error: {text}"
                out.append(
                    {"role": "tool", "tool_call_id": entry["id"], "content": text}
                )
                pictures += [self._file(a) for a in entry.get("attachments", ())]
                continue
            flush()
            if entry["kind"] == "user":
                parts = [self._file(a) for a in entry.get("attachments", ())]
                texts = [_context_text(entry)] if entry.get("context") else []
                text = "\n\n".join([*texts, entry["text"]])
                if parts:
                    parts.append({"type": "text", "text": text})
                out.append({"role": "user", "content": parts or text})
            elif entry["text"].strip() or entry["calls"]:
                message: dict = {"role": "assistant", "content": entry["text"] or None}
                if entry["calls"]:
                    message["tool_calls"] = [
                        {
                            "id": c["id"],
                            "type": "function",
                            "function": {
                                "name": c["name"],
                                "arguments": json.dumps(c["args"]),
                            },
                        }
                        for c in entry["calls"]
                    ]
                out.append(message)
        flush()
        return out

    def _request(self, chat, system, tools, clear) -> dict:
        request: dict = {
            "model": self.model,
            "messages": self.messages(chat, system, clear),
            "stream": True,
        }
        if tools:
            request["tools"] = [
                {
                    "type": "function",
                    "function": {
                        "name": t.name,
                        "description": t.description,
                        "parameters": t.schema,
                    },
                }
                for t in tools
            ]
        if not self.plain:
            request["stream_options"] = {"include_usage": True}
            if self.effort:
                request["reasoning_effort"] = self.effort
        return request

    # -- the answer -------------------------------------------------------------
    def stream_turn(
        self,
        chat: Conversation,
        system: str,
        tools: list,
        emit: Callable[[str], None],
        cancel: Cancel,
    ) -> Turn:
        import openai

        client = self._get_client()
        clear = tried_plain = False
        where = self.destination
        while True:
            shown: list = []
            try:
                return self._stream(
                    client,
                    self._request(chat, system, tools, clear),
                    emit,
                    cancel,
                    shown,
                )
            except (openai.BadRequestError, openai.UnprocessableEntityError) as exc:
                message = f"{exc.message} {exc.code or ''}"
                if _TOO_LONG.search(message):
                    if not clear:
                        clear = True
                        continue
                    raise AssistantError(
                        "The conversation is too long for this model; start a new "
                        "chat."
                    ) from None
                if not self.plain and not tried_plain:
                    tried_plain = self.plain = True
                    continue
                if tried_plain:
                    self.plain = False
                raise AssistantError(f"{where} refused: {exc.message}") from None
            except openai.AuthenticationError:
                raise AssistantError(
                    f"{where} did not accept the API key; check it in "
                    "Preferences > Assistant."
                ) from None
            except openai.NotFoundError as exc:
                raise AssistantError(
                    f"{where} does not know the model {self.model!r} or this "
                    f"address: {exc.message}"
                ) from None
            except openai.RateLimitError as exc:
                raise AssistantError(
                    f"{where} is rate limited: {exc.message}"
                ) from None
            except openai.APIStatusError as exc:
                raise AssistantError(
                    f"{where} error {exc.status_code}: {exc.message}"
                ) from None
            except openai.APIConnectionError:
                if cancel:
                    return Turn("".join(shown), stop="stopped")
                raise AssistantError(f"Could not reach {where}.") from None
            except AssistantError:
                raise
            except Exception as exc:
                if cancel:
                    return Turn("".join(shown), stop="stopped")
                raise AssistantError(
                    f"The connection to {where} broke: {type(exc).__name__}: {exc}"
                ) from None

    def _stream(self, client, request, emit, cancel, shown) -> Turn:
        slots: list = []  # [their id, name, arguments]
        turn = Turn(model=self.model)
        finish = None

        def read(opened):
            stream = client.chat.completions.create(**request)
            opened(stream)
            with stream:
                yield from stream

        for chunk in _pump(read, cancel):
            usage = getattr(chunk, "usage", None)
            if usage is not None:
                turn.input_tokens = usage.prompt_tokens or 0
                turn.output_tokens = usage.completion_tokens or 0
            turn.model = getattr(chunk, "model", None) or turn.model
            if not chunk.choices:
                continue
            choice = chunk.choices[0]
            finish = choice.finish_reason or finish
            delta = choice.delta
            if delta is None:
                continue
            if delta.content:
                shown.append(delta.content)
                emit(delta.content)
            for part in delta.tool_calls or ():
                self._collect(slots, part)
        turn.text = "".join(shown)
        if cancel:
            turn.stop = "stopped"
            return turn
        if finish == "length":
            turn.stop = "length"
            turn.notice = "The answer was cut off; ask a narrower question."
            return turn
        if finish == "content_filter":
            turn.stop = "refusal"
            turn.notice = f"{self.destination} declined to answer this request."
            return turn
        for _, name, arguments in slots:
            call = {"id": f"call_{new_id()}", "name": name, "args": {}}
            try:
                call["args"] = json.loads(arguments or "{}")
                if not isinstance(call["args"], dict):
                    raise ValueError
            except ValueError:
                call["args"] = {}
                call["bad"] = f"The arguments are not a JSON object: {arguments[:500]}"
            turn.calls.append(call)
        turn.stop = "tools" if turn.calls else "end"
        return turn

    @staticmethod
    def _collect(slots: list, part) -> None:
        """Add one streamed fragment of a call. Endpoints differ: some leave
        the index out, or give every call index 0 with its own id."""
        index = part.index if part.index is not None else -1
        name = (part.function.name if part.function else None) or ""
        text = (part.function.arguments if part.function else None) or ""
        slot = None
        if part.id:
            slot = next((s for s in slots if s[0] == part.id), None)
        elif not name and slots:
            slot = slots[index] if 0 <= index < len(slots) else slots[-1]
        if slot is None and 0 <= index < len(slots) and not part.id:
            slot = slots[index]
        if slot is None:
            slot = [part.id or "", "", ""]
            slots.append(slot)
        if name and slot[1] != name:
            slot[1] += name
        slot[2] += text
