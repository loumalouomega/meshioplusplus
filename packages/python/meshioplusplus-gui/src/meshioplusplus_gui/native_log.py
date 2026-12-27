"""Collect the warnings the library writes to stderr while it runs. No Qt.

The C++ core logs straight to file descriptor 2, so the descriptor is pointed
at a temporary file for the duration and everything is written back afterwards.
"""

from __future__ import annotations

import contextlib
import os
import re
import sys
import tempfile
import threading

_NATIVE = re.compile(r"^meshio (warning|error) \[[^\]]*\] (.*)$")
_PYTHON = re.compile(r"^(Warning|Error): (.*)$")
_ANSI = re.compile(r"\x1b\[[0-9;]*m")
_lock = threading.Lock()


def parse_warnings(text: str) -> list:
    """The library's warning and error messages in captured stderr text."""
    found = []
    for line in text.splitlines():
        line = _ANSI.sub("", line).strip()
        match = _NATIVE.match(line) or _PYTHON.match(line)
        if match and match.group(2) not in found:
            found.append(match.group(2))
    return found


@contextlib.contextmanager
def capture_warnings():
    """Yield a list that holds the library's warnings after the block.

    Does nothing (the list stays empty) when stderr has no descriptor, as in a
    windowed Windows program, or while another capture is active.
    """
    found: list = []
    if not _lock.acquire(blocking=False):
        yield found
        return
    try:
        try:
            saved = os.dup(2)
        except OSError:
            yield found
            return
        with tempfile.TemporaryFile() as sink:
            _flush()
            os.dup2(sink.fileno(), 2)
            try:
                yield found
            finally:
                _flush()
                os.dup2(saved, 2)
                sink.seek(0)
                data = sink.read()
                if data:
                    with contextlib.suppress(OSError):
                        os.write(saved, data)
                found.extend(parse_warnings(data.decode("utf-8", "replace")))
                os.close(saved)
    finally:
        _lock.release()


def _flush() -> None:
    with contextlib.suppress(Exception):
        sys.stderr.flush()
