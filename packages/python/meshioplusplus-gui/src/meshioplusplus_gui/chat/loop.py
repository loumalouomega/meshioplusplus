"""One question run to its end: answers, tool calls and their results.

:func:`run_turn` blocks, so the panel calls it on a worker thread. Everything
that belongs to the window (asking the user, running a command) goes through
the :class:`Host` it is given.
"""

from __future__ import annotations

import json
from collections import Counter
from typing import Protocol

from ..assistant import AssistantError
from .providers import Cancel, Turn
from .tools import MAX_RESULT, Tool, approval_key, check_call
from .transcript import Conversation

__all__ = ["Host", "RulesProvider", "disclosure", "run_turn"]

MAX_STEPS = 25
#: The same call with the same result this many times stops a turn.
REPEAT_LIMIT = 3

ALLOW, ALWAYS, DENY = "allow", "always", "deny"

DENIED = "The user denied this call. Do not try it another way; ask what they want."
STOPPED = "Stopped by the user before it ran."


class Host(Protocol):
    def emit(self, event: str, data) -> None:
        """Show progress: ``begin`` (an answer starts), ``text`` (a piece of
        it), ``entry`` (an entry was added), ``running`` (a call id) or
        ``usage`` (the conversation's totals)."""

    def approve(self, call: dict, tool: Tool) -> str:
        """Ask the user; ``allow``, ``always`` or ``deny``."""

    def run(self, call: dict, tool: Tool) -> dict:
        """Run a call: ``{"ok", "text"}`` and maybe ``"attachments"``."""


def disclosure(provider, chat: Conversation, start: int) -> str:
    """What a turn (the entries from ``start``) sent, and to whom."""
    sent = ["your message"]
    results: list = []
    for entry in chat.entries[start:]:
        if entry["kind"] == "user":
            if entry.get("context"):
                sent.append("a summary of the session (names and sizes)")
            sent += [a["name"] for a in entry["attachments"]]
        elif entry["kind"] == "result":
            if entry.get("attachments"):
                results.append("a picture of the view")
            elif entry["name"] not in results:
                results.append(entry["name"])
    if results:
        sent.append("results of " + ", ".join(results))
    if start:
        sent.append("the conversation so far")
    where = provider.destination
    if provider.local:
        where += " (stays on this machine)"
    return f"Sent to {provider.label}, {where}: {'; '.join(sent)}."


def _result(call: dict, ok: bool, text: str, attachments=()) -> dict:
    if len(text) > MAX_RESULT:
        text = text[:MAX_RESULT] + f"\n[cut: {len(text) - MAX_RESULT} more characters]"
    entry = {
        "kind": "result",
        "id": call["id"],
        "name": call["name"],
        "ok": ok,
        "text": text,
    }
    if attachments:
        entry["attachments"] = list(attachments)
    return entry


def _run_call(call: dict, tools: dict, chat, host: Host, cancel: Cancel) -> dict:
    tool = tools.get(call["name"])
    if tool is None:
        return _result(call, False, f"There is no tool named {call['name']!r}.")
    if call.get("bad"):
        return _result(call, False, call["bad"])
    try:
        check_call(tool, call["args"])
    except ValueError as exc:
        return _result(call, False, f"Not run: {exc}.")
    key = approval_key(tool, call["args"])
    if not tool.reads and key not in chat.allowed:
        answer = host.approve(call, tool)
        if cancel:
            return _result(call, False, STOPPED)
        if answer == ALWAYS:
            chat.allowed.add(key)
        elif answer != ALLOW:
            return _result(call, False, DENIED)
    host.emit("running", call["id"])
    try:
        out = host.run(call, tool)
    except Exception as exc:  # the model reads it and can correct the call
        return _result(call, False, f"{type(exc).__name__}: {exc}")
    return _result(call, out["ok"], out["text"], out.get("attachments", ()))


def run_turn(
    chat: Conversation,
    provider,
    system: str,
    tools: list,
    host: Host,
    cancel: Cancel,
    *,
    max_steps: int = MAX_STEPS,
) -> None:
    """Answer the last question of ``chat``, appending what happens to it."""
    by_name = {t.name: t for t in tools}
    start = max(
        (i for i, e in enumerate(chat.entries) if e["kind"] == "user"), default=0
    )
    seen: Counter = Counter()

    def add(entry):
        host.emit("entry", entry)

    def note(text, level="info"):
        add(chat.note(text, level))

    asked = False
    try:
        for _ in range(max_steps):
            host.emit("begin", None)
            asked = True
            turn: Turn = provider.stream_turn(
                chat, system, tools, lambda text: host.emit("text", text), cancel
            )
            chat.usage["input"] += turn.input_tokens
            chat.usage["output"] += turn.output_tokens
            host.emit("usage", dict(chat.usage))
            if turn.stop == "refusal":
                chat.skip_last_turn()
                note(turn.notice, "error")
                break
            if turn.text or turn.calls or turn.raw:
                entry = {
                    "kind": "assistant",
                    "text": turn.text,
                    "calls": turn.calls,
                    "raw": turn.raw,
                    "model": turn.model,
                }
                if turn.compacted:
                    entry["compacted"] = True
                add(chat.append(entry))
                if turn.compacted:
                    note("Earlier messages were summarised to save space.")
            if turn.notice:
                note(turn.notice, "error")
            if turn.stop == "stopped" or cancel:
                note("Stopped.")
                break
            if turn.stop == "pause":
                continue
            if not turn.calls:
                if turn.stop == "end" and not turn.text.strip():
                    note("The model gave an empty answer; ask again.", "error")
                break
            stuck = False
            for call in turn.calls:
                if cancel:
                    break
                result = _run_call(call, by_name, chat, host, cancel)
                add(chat.append(result))
                key = json.dumps(
                    [call["name"], call["args"], result["text"]],
                    sort_keys=True,
                    default=str,
                )
                seen[key] += 1
                stuck = stuck or seen[key] >= REPEAT_LIMIT
            if cancel:
                note("Stopped.")
                break
            if stuck:
                note(
                    "Stopped: the same call gave the same result "
                    f"{REPEAT_LIMIT} times.",
                    "error",
                )
                break
        else:
            note(f"Stopped after {max_steps} steps. Say “continue” to go on.")
    except AssistantError as exc:
        asked = False
        note(str(exc), "error")
    except Exception as exc:  # shown in the chat, never lost
        note(f"{type(exc).__name__}: {exc}", "error")
    finally:
        for entry in chat.close_open_calls(STOPPED):
            add(entry)
    if asked and provider.key != "rules":
        note(disclosure(provider, chat, start), "sent")


class RulesProvider:
    """The offline rules as a provider: one proposal, made on the thread that
    owns the session, whose lines become calls to allow like any other."""

    key = "rules"
    label = "Offline rules"
    destination = "this machine"
    local = True

    def __init__(self, proposal):
        self.proposal = proposal
        self._asked = False

    def stream_turn(self, chat, system, tools, emit, cancel) -> Turn:
        from .transcript import new_id

        if self._asked:
            results = [e for e in chat.entries if e["kind"] == "result"]
            results = results[-len(self.proposal.commands) :]
            done = sum(e["ok"] for e in results)
            text = f"Ran {done} of {len(results)} command(s)."
            emit(text)
            return Turn(text, model="rules")
        self._asked = True
        emit(self.proposal.explanation)
        calls = [
            {"id": f"call_{new_id()}", "name": "session_command", "args": {"line": c}}
            for c in self.proposal.commands
        ]
        return Turn(
            self.proposal.explanation,
            calls,
            model="rules",
            stop="tools" if calls else "end",
        )
