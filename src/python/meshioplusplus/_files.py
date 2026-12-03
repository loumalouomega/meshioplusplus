from __future__ import annotations

import os
import re
from collections.abc import Iterator
from contextlib import contextmanager
from typing import Any


def is_buffer(obj: object, mode: str) -> bool:
    return ("r" in mode and hasattr(obj, "read")) or (
        "w" in mode and hasattr(obj, "write")
    )


@contextmanager
def open_file(path_or_buf: Any, mode: str = "r", **kwargs: Any) -> Iterator[Any]:
    if is_buffer(path_or_buf, mode):
        yield path_or_buf
    else:
        with open(path_or_buf, mode, **kwargs) as f:
            yield f


# Z88's input and output files have fixed names; the ``.txt`` extension alone
# would pick the xyz reader.
_Z88_FILENAMES = ("z88i1.txt", "z88structure.txt", "z88o2.txt", "z88o3.txt")


def is_z88_filename(path: Any) -> bool:
    """Whether ``path``'s basename is one of Z88's fixed file names."""
    try:
        name = os.path.basename(os.fspath(path))
    except TypeError:
        return False
    return str(name).lower() in _Z88_FILENAMES


def is_d3plot_filename(path: Any) -> bool:
    """Whether ``path``'s basename is ``d3plot`` or ``d3part``, LS-DYNA's state
    databases."""
    try:
        name = os.path.basename(os.fspath(path))
    except TypeError:
        return False
    return str(name).lower() in ("d3plot", "d3part")


def is_binout_filename(path: Any) -> bool:
    """Whether ``path``'s basename is an LS-DYNA binout's: ``binout``, or an
    MPP run's ``binout0000``..."""
    try:
        name = str(os.path.basename(os.fspath(path))).lower()
    except TypeError:
        return False
    return name.startswith("binout") and (name[6:] == "" or name[6:].isdigit())


def is_d3plot_member(path: Any) -> bool:
    """Whether ``path`` is a numbered member (``d3plot01``... or ``d3part01``...)
    of a d3plot family whose base file sits beside it."""
    try:
        text = str(os.fspath(path))
    except TypeError:
        return False
    name = os.path.basename(text)
    lower = name.lower()
    if (
        len(lower) <= 6
        or lower[:6] not in ("d3plot", "d3part")
        or not lower[6:].isdigit()
    ):
        return False
    if not lower[6:].isascii():
        return False
    return os.path.isfile(os.path.join(os.path.dirname(text), name[:6]))


_NEMESIS_MEMBER = re.compile(r"(.*\.(?:e|exo|ex2|g|gen))\.(\d+)\.(\d+)", re.IGNORECASE)


def is_nemesis_member(path: Any) -> bool:
    """Whether ``path``'s basename is a Nemesis member's: ``<base>.<N>.<p>``, with
    ``<base>`` an Exodus name (``.e``, ``.exo``, ``.ex2``, ``.g``, ``.gen``). Twin of
    ``registry_is_nemesis_member``."""
    try:
        name = os.path.basename(str(os.fspath(path)))
    except TypeError:
        return False
    return _NEMESIS_MEMBER.fullmatch(name) is not None


def nemesis_family(path: Any) -> list[str]:
    """The members of the Nemesis family ``path`` names, in piece order, or ``[]``
    for a plain file: a member names its family, and so does a missing base whose
    ``<base>.<N>.<p>`` members sit beside it. Twin of ``exo_nemesis_family``."""
    from ._exceptions import ReadError

    try:
        text = str(os.fspath(path))
    except TypeError:
        return []
    name = os.path.basename(text)
    match = _NEMESIS_MEMBER.fullmatch(name)
    if match:
        base = match.group(1)
    elif not os.path.exists(text):
        base = name
    else:
        return []
    directory = os.path.dirname(text) or "."
    by_count: dict[int, dict[int, str]] = {}
    try:
        entries = os.listdir(directory)
    except OSError:
        return []
    for other in entries:
        m = _NEMESIS_MEMBER.fullmatch(other)
        if not m or m.group(1) != base or len(m.group(2)) > 9 or len(m.group(3)) > 9:
            continue
        by_count.setdefault(int(m.group(2)), {})[int(m.group(3))] = os.path.join(
            os.path.dirname(text), other
        )
    if not by_count:
        return []
    if match:
        count = int(match.group(2))
    elif len(by_count) > 1:
        raise ReadError(
            f"Exodus: '{text}' names several Nemesis families ({len(by_count)} "
            "piece counts); read one member"
        )
    else:
        count = next(iter(by_count))
    members = by_count.get(count, {})
    out = []
    for p in range(count):
        if p not in members:
            raise ReadError(
                f"Exodus: Nemesis family '{base}' has no member for piece {p} of {count}"
            )
        out.append(members[p])
    return out


def is_radioss_anim_filename(path: Any) -> bool:
    """Whether ``path``'s basename is an OpenRadioss animation file's: a stem,
    then ``A`` and three or more digits (``crashA001``)."""
    try:
        name = str(os.path.basename(os.fspath(path)))
    except TypeError:
        return False
    k = len(name)
    while k > 0 and name[k - 1].isdigit():
        k -= 1
    return len(name) - k >= 3 and k >= 2 and name[k - 1] == "A"


def is_radioss_th_filename(path: Any) -> bool:
    """Whether ``path``'s basename is an OpenRadioss time-history file's: a
    stem, then ``T`` and two digits (``crashT01``), no extension."""
    try:
        name = str(os.path.basename(os.fspath(path)))
    except TypeError:
        return False
    return (
        len(name) >= 4
        and "." not in name
        and name[-3] == "T"
        and name[-2:].isdigit()
        and name[-2:].isascii()
    )
