"""Link solver warnings to model objects (no Qt)."""

from __future__ import annotations

import re

LEVELS = ("error", "warning", "note")
_PATTERNS = {
    "element": re.compile(r"\b(?:element|elem|elset)s?\s+#?(\d+)", re.I),
    "node": re.compile(r"\b(?:node|nset)s?\s+#?(\d+)", re.I),
    "material": re.compile(r"\bmaterial\s+['\"]?(\w+)['\"]?", re.I),
}


def parse(text):
    """Diagnostics ``dict(level, line, text, objects)``; objects map kind to
    the IDs or names mentioned."""
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        low = line.lower()
        level = next((k for k in LEVELS if k in low), None)
        if level is None:
            continue
        objects = {k: p.findall(line) for k, p in _PATTERNS.items() if p.search(line)}
        out.append(dict(level=level, line=n, text=line.strip(), objects=objects))
    return out


def affected_cases(diagnostics, case_objects):
    """Cases whose objects appear in diagnostics: ``case_objects`` maps case
    -> {kind: set}. Only these need a retry after a fix."""
    hit = set()
    for d in diagnostics:
        for kind, ids in d["objects"].items():
            for case, objs in case_objects.items():
                if set(map(str, objs.get(kind, ()))) & set(ids):
                    hit.add(case)
    return sorted(hit)


def case_table(diagnostics, case_objects):
    """One row per case: error, warning and note counts of the diagnostics
    that mention its objects, and its ``status`` (``failed``, ``suspect``,
    ``clean``)."""
    rows = []
    for case in case_objects:
        mine = [
            d for d in diagnostics if affected_cases([d], {case: case_objects[case]})
        ]
        counts = summary(mine)
        status = (
            "failed" if counts["error"] else "suspect" if counts["warning"] else "clean"
        )
        rows.append(dict(case=case, status=status, **counts))
    return rows


def summary(diagnostics):
    return {k: sum(d["level"] == k for d in diagnostics) for k in LEVELS}


def parse_cases(text):
    """``name: kind id id; kind id`` lines -> ``{name: {kind: set(ids)}}``.

    Kinds are those a diagnostic can mention (``element``, ``node``,
    ``material``)."""
    cases = {}
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if ":" not in line:
            raise ValueError(f"line {n}: expected 'name: kind ids'")
        name, rest = (x.strip() for x in line.split(":", 1))
        if not name:
            raise ValueError(f"line {n}: the case needs a name")
        if name in cases:
            raise ValueError(f"line {n}: case {name!r} appears twice")
        objects = {}
        for group in rest.split(";"):
            words = group.split()
            if not words:
                continue
            if words[0] not in _PATTERNS:
                raise ValueError(
                    f"line {n}: unknown kind {words[0]!r} (use {', '.join(_PATTERNS)})"
                )
            if len(words) < 2:
                raise ValueError(f"line {n}: {words[0]} needs at least one id")
            objects.setdefault(words[0], set()).update(words[1:])
        cases[name] = objects
    if not cases:
        raise ValueError("no cases")
    return cases


def rerun_queue(rows, attempts=None, max_attempts=2, include_suspect=False):
    """Cases to rerun automatically from a :func:`case_table`.

    ``attempts`` maps case -> runs already made. A failed case (and a
    suspect one when ``include_suspect``) is queued while it has fewer than
    ``max_attempts``; the rest are listed in ``given_up`` so a persistent
    failure is handed to the user instead of looping."""
    if max_attempts < 1:
        raise ValueError("max_attempts must be at least 1")
    attempts = attempts or {}
    wanted = ("failed", "suspect") if include_suspect else ("failed",)
    queue, given_up = [], []
    for row in rows:
        if row["status"] not in wanted:
            continue
        (queue if attempts.get(row["case"], 1) < max_attempts else given_up).append(
            row["case"]
        )
    return dict(queue=queue, given_up=given_up)
