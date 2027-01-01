"""The user's own instructions, skills and prompt templates.

Markdown files in the settings folder's ``assistant`` directory:

- ``instructions.md``: added to every chat
- ``skills/<name>/SKILL.md``: described to the model, read when it needs one
- ``prompts/<name>.md``: ``/<name> words`` in the composer sends the file with
  ``$ARGUMENTS`` replaced by the words

Only this folder is read, never one that came with a project.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .store import config_folder

__all__ = ["Definitions", "expand", "load_definitions"]

MAX_INSTRUCTIONS, MAX_SKILL, MAX_PROMPT, MAX_CATALOG = 6000, 32000, 8000, 5000
_NAME = re.compile(r"[a-z0-9][a-z0-9_-]{0,63}")

INSTRUCTIONS_TEMPLATE = """\
<!-- What the assistant should always know: units, naming, how you like answers. -->
"""


@dataclass
class Definitions:
    folder: Path
    instructions: str = ""
    skills: dict = field(default_factory=dict)  # name -> description
    prompts: dict = field(default_factory=dict)  # name -> text
    #: Files left out, and why.
    problems: list = field(default_factory=list)

    def system_text(self) -> str:
        """What is added to the instructions of every request."""
        parts = []
        if self.instructions:
            parts.append(f"The user's own instructions:\n{self.instructions}")
        if self.skills:
            rows = "\n".join(f"- {n}: {d}" for n, d in sorted(self.skills.items()))
            parts.append(
                "Skills the user wrote; read one with load_skill before doing "
                f"what it describes:\n{rows[:MAX_CATALOG]}"
            )
        return "\n\n".join(parts)

    def skill(self, name: str) -> str:
        if name not in self.skills:
            raise ValueError(f"no skill named {name!r}")
        return _read(self.folder / "skills" / name / "SKILL.md", MAX_SKILL)


def _read(path: Path, limit: int) -> str:
    with open(path, encoding="utf-8") as fh:
        text = fh.read(limit + 1)
    if len(text) > limit:
        raise ValueError(f"longer than {limit} characters")
    return text


def _description(text: str) -> str:
    """``description:`` of the front matter, else the first line of text."""
    match = re.match(r"---\r?\n(.*?)\r?\n---", text, re.S)
    if match:
        found = re.search(r"^description:\s*(.+)$", match.group(1), re.M)
        if found:
            return found.group(1).strip().strip("\"'")[:200]
        text = text[match.end() :]
    line = next((ln for ln in text.splitlines() if ln.strip()), "")
    return line.lstrip("# ").strip()[:200]


def load_definitions(folder: Optional[Path] = None) -> Definitions:
    out = Definitions(Path(folder) if folder else config_folder() / "assistant")

    def read(path: Path, limit: int) -> str:
        try:
            return _read(path, limit)
        except (OSError, ValueError) as exc:
            out.problems.append(f"{path.relative_to(out.folder)}: {exc}")
            return ""

    path = out.folder / "instructions.md"
    if path.is_file():
        text = re.sub(r"<!--.*?-->", "", read(path, MAX_INSTRUCTIONS), flags=re.S)
        out.instructions = text.strip()
    for path in sorted(out.folder.glob("skills/*/SKILL.md")):
        name = path.parent.name
        if not _NAME.fullmatch(name):
            out.problems.append(f"skills/{name}: use lower case, digits, - and _")
            continue
        text = read(path, MAX_SKILL)
        if text.strip():
            out.skills[name] = _description(text)
    for path in sorted(out.folder.glob("prompts/*.md")):
        if not _NAME.fullmatch(path.stem):
            out.problems.append(f"prompts/{path.name}: use lower case, digits, - and _")
            continue
        text = read(path, MAX_PROMPT)
        if text.strip():
            out.prompts[path.stem] = text.strip()
    return out


def expand(text: str, prompts: dict) -> str:
    """``/name words`` as its template with the words put in; ``//`` starts a
    message with a slash. :class:`ValueError` for an unknown name."""
    if text.startswith("//"):
        return text[1:]
    match = re.match(r"/([a-z0-9][a-z0-9_-]*)(?:\s+(.*))?$", text, re.S)
    if not match:
        return text
    name, words = match.group(1), (match.group(2) or "").strip()
    if name not in prompts:
        known = ", ".join(f"/{n}" for n in sorted(prompts)) or "none yet"
        raise ValueError(
            f"no template named /{name} (there are: {known}); start with // to "
            "send a slash"
        )
    template = prompts[name]
    if "$ARGUMENTS" in template:
        return template.replace("$ARGUMENTS", words)
    return f"{template}\n\n{words}".strip()
