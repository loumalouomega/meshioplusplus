"""Saved conversations: one JSON file each, and an index for the history list.

A damaged conversation is skipped and a damaged index rebuilt, so a file cut
short by a crash never costs more than itself.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Optional

from ..project import atomic_write_text
from .transcript import Conversation

__all__ = ["ChatStore", "config_folder"]

KEEP = 50
_ID = re.compile(r"[0-9a-f]{16}")


def config_folder() -> Path:
    """The desktop GUI's settings folder (that of ``workspace_prefs.json``)."""
    import os

    base = os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config"
    return Path(base) / "meshioplusplus-gui"


class ChatStore:
    def __init__(self, folder: Optional[Path] = None, keep: int = KEEP):
        self.folder = Path(folder) if folder else config_folder() / "chats"
        self.keep = keep

    def _path(self, chat_id: str) -> Path:
        if not _ID.fullmatch(chat_id):
            raise ValueError(f"not a conversation id: {chat_id!r}")
        return self.folder / f"{chat_id}.json"

    @property
    def _index(self) -> Path:
        return self.folder / "index.json"

    def list(self) -> list:
        """``{"id", "title", "updated"}`` of each conversation, newest first."""
        try:
            rows = json.loads(self._index.read_text(encoding="utf-8"))
            rows = [
                {
                    "id": r["id"],
                    "title": str(r["title"]),
                    "updated": float(r["updated"]),
                }
                for r in rows
                if _ID.fullmatch(r["id"])
            ]
        except (OSError, ValueError, TypeError, KeyError):
            rows = []
        known = {r["id"] for r in rows}
        files = {p.stem for p in self.folder.glob("*.json") if _ID.fullmatch(p.stem)}
        rows = [r for r in rows if r["id"] in files]
        for chat_id in files - known:
            chat = self.load(chat_id)
            if chat is not None:
                rows.append(self._row(chat))
        return sorted(rows, key=lambda r: r["updated"], reverse=True)

    @staticmethod
    def _row(chat: Conversation) -> dict:
        return {"id": chat.id, "title": chat.title, "updated": chat.updated}

    def _write_index(self, rows: list) -> None:
        atomic_write_text(self._index, json.dumps(rows, indent=1) + "\n")

    def load(self, chat_id: str) -> Optional[Conversation]:
        """The conversation, or ``None`` if its file is missing or damaged."""
        path = self._path(chat_id)
        try:
            chat = Conversation.from_json(json.loads(path.read_text(encoding="utf-8")))
        except (OSError, ValueError, TypeError, KeyError, AttributeError):
            return None
        chat.id = chat_id
        return chat

    def save(self, chat: Conversation) -> None:
        if not chat.entries:
            return
        atomic_write_text(self._path(chat.id), json.dumps(chat.to_json()))
        rows = [r for r in self.list() if r["id"] != chat.id]
        rows = sorted(
            [self._row(chat), *rows], key=lambda r: r["updated"], reverse=True
        )
        for row in rows[self.keep :]:
            self._path(row["id"]).unlink(missing_ok=True)
        self._write_index(rows[: self.keep])

    def rename(self, chat_id: str, title: str) -> None:
        chat = self.load(chat_id)
        title = " ".join(title.split())[:120]
        if chat is not None and title:
            chat.title = title
            self.save(chat)

    def delete(self, chat_id: str) -> None:
        self._path(chat_id).unlink(missing_ok=True)
        self._write_index([r for r in self.list() if r["id"] != chat_id])
