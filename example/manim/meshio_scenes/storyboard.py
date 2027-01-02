"""The storyboard of an episode: a Markdown file that a person reviews and the
scenes read, so what is written there is what the video says.

``storyboards/NN_<slug>.md`` has a title, the shot that stands for the episode
(``Poster:``), a table of shots under ``## Shots``
(``Shot | Seconds | On screen | Caption | Code``) and, under ``## Code``, the lines
of Python its end card shows. A caption may hold ``{names}``, which the scene
fills with what it computed. A translation is another folder of these files
(``MESHIO_SCENES_STORYBOARDS``).
"""

import os
import pathlib
import re
from typing import NamedTuple

ROOT = pathlib.Path(__file__).resolve().parent.parent


class Row(NamedTuple):
    shot: str
    seconds: float
    on_screen: str
    caption: str
    code: str


class Storyboard(NamedTuple):
    title: str
    shots: dict  # shot name -> Row, in order
    code: str
    poster: str


def folder():
    return pathlib.Path(
        os.environ.get("MESHIO_SCENES_STORYBOARDS") or ROOT / "storyboards"
    )


def parse(text):
    """The storyboard in a Markdown text."""
    title = re.search(r"^# (.+)$", text, re.M).group(1).strip()
    shots = {}
    for line in text.split("## Shots", 1)[1].split("\n## ", 1)[0].splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) != 5 or cells[0] in ("Shot", "") or set(cells[0]) <= set("-: "):
            continue
        name = cells[0].strip("`")
        shots[name] = Row(name, float(cells[1]), *cells[2:4], cells[4].strip("`"))
    poster = re.search(r"^Poster: `(\w+)`", text, re.M).group(1)
    code = re.search(r"^## Code\s+```python\n(.*?)^```", text, re.M | re.S)
    return Storyboard(title, shots, code.group(1).rstrip() if code else "", poster)


def load(episode):
    """The storyboard of ``episodes/<episode>.py``."""
    return parse((folder() / f"{episode}.md").read_text(encoding="utf-8"))
