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


def summary(diagnostics):
    return {k: sum(d["level"] == k for d in diagnostics) for k in LEVELS}
