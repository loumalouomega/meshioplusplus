"""The instances of a STEP file (ISO 10303-21), the twin of
``detail/step_part21.cpp``.

A parameter reads as ``str``, ``int``, ``float``, ``None`` (``$`` and ``*``),
:class:`Ref`, :class:`Enum`, a ``list``, or, inside a type name
(``LENGTH_MEASURE(2.)``), as what the type name holds.
"""

from __future__ import annotations

import re

from .._exceptions import ReadError

PREFIX = "meshio++: step: "

# A comment ends at its first "*/". Written so that it cannot run past one: with a
# lazy ".*?" under a repetition, a run of comments matches in exponentially many ways.
_COMMENT = r"/\*[^*]*\*+(?:[^/*][^*]*\*+)*/"
_SKIP = rf"(?:\s|{_COMMENT})*"  # space and comments between two tokens

_END = re.compile(rf"'[^']*'|\"[^\"]*\"|{_COMMENT}|;")
_TOKEN = re.compile(
    _SKIP + r"(?:"
    r"(?P<string>'(?:[^']|'')*')"
    r"|\#(?P<ref>\d+)"
    r"|(?P<real>[+-]?\d*\.\d*(?:[eE][+-]?\d+)?(?![A-Za-z_]))"
    r"|(?P<int>[+-]?\d+(?:[eE][+-]?\d+)?)"
    r"|\.(?P<enum>\w+)\."
    r"|(?P<word>!?[A-Za-z_]\w*)"
    r"|(?P<binary>\"[^\"]*\")"
    r"|(?P<punct>[(),$*=;]))",
    re.S,
)
_ESCAPE = re.compile(
    r"''|\\\\|\\X2\\((?:[0-9A-Fa-f]{4})*)(?:\\X0\\)?"
    r"|\\X4\\((?:[0-9A-Fa-f]{8})*)(?:\\X0\\)?|\\X\\([0-9A-Fa-f]{2})|\\S\\(.)",
    re.S,
)


class Ref(int):
    """``#123``."""


class Enum(str):
    """``.NAME.``, without the dots."""


def _decode(text: str) -> str:
    def one(match):
        two, four, byte, shifted = match.groups()
        if two is not None:
            return bytes.fromhex(two).decode("utf-16-be", "replace")
        if four is not None:
            return bytes.fromhex(four).decode("utf-32-be", "replace")
        if byte is not None:
            return chr(int(byte, 16))
        if shifted is not None:
            return chr(ord(shifted) + 128)
        return match.group()[1]

    try:  # the file was read byte by byte
        text = text.encode("latin-1").decode("utf-8")
    except UnicodeDecodeError:
        pass
    return _ESCAPE.sub(one, text)


def _tokens(text: str):
    pos, end = 0, len(text)
    while pos < end:
        match = _TOKEN.match(text, pos)
        if match is None:
            if not re.sub(r"/\*.*?\*/", "", text[pos:], flags=re.S).strip():
                return
            raise ReadError(f"{PREFIX}cannot read {text[pos : pos + 20]!r}")
        pos = match.end()
        yield match.lastgroup, match.group(match.lastgroup)


def _values(tokens) -> list:
    """The parameters up to the closing parenthesis; nested lists as lists."""
    stack: list = [[]]
    types = [None]
    word = None
    for kind, text in tokens:
        if kind == "punct":
            if text == "(":
                stack.append([])
                types.append(word)
            elif text == ")":
                done, name = stack.pop(), types.pop()
                if not stack:
                    raise ReadError(f"{PREFIX}a parenthesis is not opened")
                if name is None:
                    stack[-1].append(done)
                else:  # a typed value, or a part of a complex instance
                    stack[-1].append((name, done))
                if len(stack) == 1:
                    return stack[0][0]
            elif text in "$*":
                stack[-1].append(None)
            word = None
            continue
        word = text if kind == "word" else None
        if kind == "string":
            stack[-1].append(_decode(text[1:-1]))
        elif kind == "ref":
            stack[-1].append(Ref(text))
        elif kind == "enum":
            stack[-1].append(Enum(text))
        elif kind == "real":
            stack[-1].append(float(text))
        elif kind == "int":
            stack[-1].append(float(text) if "e" in text.lower() else int(text))
    raise ReadError(f"{PREFIX}a parenthesis is not closed")


def _plain(value):
    """``value`` with every typed value replaced by what it holds."""
    if isinstance(value, tuple):
        inner = [_plain(v) for v in value[1]]
        return inner[0] if len(inner) == 1 else inner
    return [_plain(v) for v in value] if isinstance(value, list) else value


class StepFile:
    """The data sections of a file: ``parts(id)`` is ``{keyword: parameters}``."""

    def __init__(self, filename):
        with open(filename, "rb") as f:
            text = f.read().decode("latin-1")
        self.size = len(text)
        start = re.match(rf"(?:\s|{_COMMENT}|\xef\xbb\xbf)*", text).end()
        if not text.startswith("ISO-10303-21", start):
            raise ReadError(f"{PREFIX}the file does not start with ISO-10303-21")
        self._text: dict = {}
        head = re.compile(_SKIP + r"#(\d+)\s*=(.*)", re.S)
        for match in _END.finditer(text, start):
            if match.group() != ";":
                continue
            found = head.fullmatch(text, start, match.start())
            start = match.end()
            if found and "(" in found.group(2):
                self._text.setdefault(int(found.group(1)), found.group(2))
        self._parts: dict = {}

    def __iter__(self):
        return iter(self._text)

    def parts(self, ident) -> dict:
        if ident not in self._text:
            return {}
        if ident not in self._parts:
            tokens = _tokens(self._text[ident])
            kind, text = next(tokens, (None, ""))
            if kind == "word":
                parts = {text: _plain(_values(tokens))}
            else:  # `( A(...) B(...) )`
                parts = {
                    part[0]: _plain(part[1])
                    for part in _values(_chain((kind, text), tokens))
                    if isinstance(part, tuple)
                }
            self._parts[ident] = parts
        return self._parts[ident]

    def args(self, ident, keyword):
        """The parameters of ``keyword`` in an instance, or ``None``."""
        return self.parts(ident).get(keyword)

    def simple(self, ident) -> str:
        """The keyword of an instance that is not a complex one, else ``""``."""
        match = re.match(_SKIP + r"(\w*)", self._text.get(ident, ""))
        return match.group(1)


def _chain(first, rest):
    yield first
    yield from rest


def at(values, index, kind=object):
    """``values[index]`` when it is there and a ``kind``, else ``None``."""
    if values is None or index >= len(values):
        return None
    value = values[index]
    return value if isinstance(value, kind) else None


def refs(value) -> list:
    """The references of a list, nested ones included."""
    if not isinstance(value, list):
        return []
    out: list = []
    for v in value:
        if isinstance(v, Ref):
            out.append(v)
        elif isinstance(v, list):
            out.extend(refs(v))
    return out
