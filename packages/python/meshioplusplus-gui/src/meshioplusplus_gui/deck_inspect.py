"""Inspect keyword-style solver decks without running them (no Qt)."""

from __future__ import annotations


def parse(text):
    """Split a ``*KEYWORD, a=b`` deck into blocks with parameters and data
    lines. Comments start with ``**``."""
    blocks, cur = [], None
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("**"):
            continue
        if line.startswith("*"):
            parts = [p.strip() for p in line[1:].split(",")]
            params = {}
            for p in parts[1:]:
                k, _, v = p.partition("=")
                params[k.strip().upper()] = v.strip()
            cur = dict(keyword=parts[0].upper(), params=params, data=[], line=n)
            blocks.append(cur)
        elif cur is not None:
            cur["data"].append([x.strip() for x in line.split(",")])
    return blocks


def counts(blocks):
    out = {}
    for b in blocks:
        out[b["keyword"]] = out.get(b["keyword"], 0) + max(len(b["data"]), 1)
    return out


def names(blocks, keyword, param="NAME"):
    return [b["params"].get(param) for b in blocks if b["keyword"] == keyword]


def undefined_references(blocks, refs):
    """``refs``: {keyword: param} where the param names another block, e.g.
    {"SOLID SECTION": "MATERIAL"}. Returns (line, keyword, missing name)."""
    defined = {b["params"].get("NAME") for b in blocks}
    out = []
    for b in blocks:
        p = refs.get(b["keyword"])
        if p and b["params"].get(p) and b["params"][p] not in defined:
            out.append((b["line"], b["keyword"], b["params"][p]))
    return out


def normalise(blocks):
    """Canonical text: upper-case keywords, sorted parameters."""
    lines = []
    for b in blocks:
        head = "*" + b["keyword"]
        for k in sorted(b["params"]):
            head += f", {k}={b['params'][k]}" if b["params"][k] else f", {k}"
        lines.append(head)
        lines.extend(", ".join(d) for d in b["data"])
    return "\n".join(lines) + "\n"


def _plain(blocks):
    return [(x["keyword"], x["params"], x["data"]) for x in blocks]


def round_trips(text):
    """Whether parsing the normalised text gives the same blocks."""
    a = parse(text)
    b = parse(normalise(a))
    return _plain(a) == _plain(b)


def classify_records(blocks, editable_keywords):
    """Classify each deck block as 'editable' or 'preserved_verbatim' (20.30.3)."""
    editable = {str(k).upper() for k in editable_keywords}
    return [
        {
            "keyword": b["keyword"],
            "line": b["line"],
            "status": "editable" if b["keyword"] in editable else "preserved_verbatim",
        }
        for b in blocks
    ]


def semantic_diff(text_a, text_b, *, ignore_keywords=()):
    """Compare two keyword decks semantically ignoring whitespace/comments (20.30.4)."""
    skip = {str(k).upper() for k in ignore_keywords}

    def _canonical(text):
        out = {}
        for b in parse(text):
            if b["keyword"] in skip:
                continue
            key = (b["keyword"], tuple(sorted(b["params"].items())))
            out.setdefault(key, []).append(b["data"])
        return out

    ca, cb = _canonical(text_a), _canonical(text_b)
    added = sorted(k for k in cb if k not in ca)
    removed = sorted(k for k in ca if k not in cb)
    changed = sorted(k for k in ca if k in cb and ca[k] != cb[k])
    return {
        "added": [{"keyword": k[0], "params": dict(k[1])} for k in added],
        "removed": [{"keyword": k[0], "params": dict(k[1])} for k in removed],
        "changed": [{"keyword": k[0], "params": dict(k[1])} for k in changed],
    }
