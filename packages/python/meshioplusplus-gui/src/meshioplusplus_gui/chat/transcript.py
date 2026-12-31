"""A conversation: the entries a chat panel shows and a provider replays.

An entry is a plain dictionary, so a conversation is its own JSON file:

- ``{"kind": "user", "text", "context", "attachments"}``: a question, the
  session summary sent with it, and its images and PDFs
- ``{"kind": "assistant", "text", "calls", "raw", "model"}``: one answer;
  ``calls`` are ``{"id", "name", "args"}``, ``raw`` is what the provider needs
  to replay the answer exactly
- ``{"kind": "result", "id", "name", "ok", "text"}``: what a tool call returned
- ``{"kind": "note", "level", "text"}``: shown, never sent

History is only appended to: current Claude models reject reasoning replayed
after an earlier message changed. The exceptions (dropping an old attachment to
stay in budget) raise :attr:`Conversation.edits`, which tells the Claude
provider to leave the reasoning from before them out.
"""

from __future__ import annotations

import secrets
import time
from dataclasses import dataclass, field

__all__ = ["ATTACHMENT_BUDGET", "Conversation", "new_id"]

#: Base64 characters of attachments one conversation keeps.
ATTACHMENT_BUDGET = 16 * 1024 * 1024

UNTITLED = "New chat"


def new_id() -> str:
    return secrets.token_hex(8)


@dataclass
class Conversation:
    id: str = field(default_factory=new_id)
    title: str = UNTITLED
    updated: float = field(default_factory=time.time)
    entries: list = field(default_factory=list)
    edits: int = 0
    usage: dict = field(default_factory=lambda: {"input": 0, "output": 0})
    #: Tools allowed without asking until the chat is closed; never saved.
    allowed: set = field(default_factory=set)

    def append(self, entry: dict) -> dict:
        self.entries.append(entry)
        self.updated = time.time()
        if entry["kind"] == "user" and self.title == UNTITLED:
            line = " ".join(entry["text"].split())
            self.title = (line[:57] + "…" if len(line) > 58 else line) or UNTITLED
        return entry

    def note(self, text: str, level: str = "info") -> dict:
        return self.append({"kind": "note", "level": level, "text": text})

    def add_user(self, text: str, context: str = "", attachments=()) -> dict:
        entry = {
            "kind": "user",
            "text": text,
            "context": self.context_to_send(context),
            "attachments": list(attachments),
        }
        entry["full_context"] = entry["context"] == context
        self.append(entry)
        self.trim_attachments()
        return entry

    def context_to_send(self, context: str) -> str:
        """``context``, or a short note when the model already has the same one."""
        for entry in reversed(self.entries):
            if entry["kind"] == "assistant" and entry.get("compacted"):
                break  # the earlier copy is now only in a summary
            if entry["kind"] == "user" and entry.get("full_context"):
                if entry["context"] == context and not entry.get("skip"):
                    return "Unchanged since the last summary."
                break
        return context

    def trim_attachments(self) -> None:
        """Drop the oldest attachments beyond :data:`ATTACHMENT_BUDGET`."""
        total = 0
        for entry in reversed(self.entries):
            for item in entry.get("attachments", ()):
                total += len(item.get("data") or "")
                if total > ATTACHMENT_BUDGET and item.get("data"):
                    total -= len(item["data"])
                    item["data"] = None
                    self.edits += 1

    def close_open_calls(self, reason: str) -> list:
        """Give every call without a result one, as providers require; the
        results added."""
        if not self.entries:
            return []
        done, open_calls = set(), []
        for entry in reversed(self.entries):
            if entry["kind"] == "result":
                done.add(entry["id"])
            elif entry["kind"] == "assistant":
                open_calls = [c for c in entry["calls"] if c["id"] not in done]
                break
            elif entry["kind"] == "user":
                break
        return [
            self.append(
                {
                    "kind": "result",
                    "id": call["id"],
                    "name": call["name"],
                    "ok": False,
                    "text": reason,
                }
            )
            for call in open_calls
        ]

    def skip_last_turn(self) -> None:
        """Leave the last question and what followed it out of later requests
        (a declined question would be declined again)."""
        for entry in reversed(self.entries):
            entry["skip"] = True
            if entry["kind"] == "user":
                break

    def sent(self) -> list:
        """The entries a provider replays."""
        return [e for e in self.entries if e["kind"] != "note" and not e.get("skip")]

    def to_json(self) -> dict:
        return {
            "version": 1,
            "id": self.id,
            "title": self.title,
            "updated": self.updated,
            "edits": self.edits,
            "usage": self.usage,
            "entries": self.entries,
        }

    @classmethod
    def from_json(cls, data: dict) -> "Conversation":
        """Read back :meth:`to_json`, leaving out entries of a wrong shape."""
        needed = {
            "user": {"text": str},
            "assistant": {"text": str, "calls": list},
            "result": {"id": str, "name": str, "text": str},
            "note": {"text": str},
        }
        entries = []
        for entry in data["entries"]:
            if not isinstance(entry, dict) or entry.get("kind") not in needed:
                continue
            keys = needed[entry["kind"]]
            if all(isinstance(entry.get(k), t) for k, t in keys.items()):
                entries.append(entry)
        usage = data.get("usage")
        conversation = cls(
            id=str(data["id"]),
            title=str(data.get("title") or UNTITLED),
            updated=float(data.get("updated") or 0),
            entries=entries,
            edits=int(data.get("edits") or 0) + (len(entries) != len(data["entries"])),
        )
        if isinstance(usage, dict):
            conversation.usage = {
                k: int(usage.get(k) or 0) for k in ("input", "output")
            }
        conversation.close_open_calls("Interrupted before it finished.")
        return conversation
