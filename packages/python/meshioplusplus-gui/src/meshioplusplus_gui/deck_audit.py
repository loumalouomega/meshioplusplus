"""Include trees, record classification, semantic comparison and re-import
checks of keyword decks (roadmap 20.30).  No Qt."""

from __future__ import annotations

from pathlib import Path

from .deck_inspect import parse

#: keywords the case forms can edit
EDITABLE = {
    "NODE",
    "ELEMENT",
    "NSET",
    "ELSET",
    "MATERIAL",
    "ELASTIC",
    "DENSITY",
    "BOUNDARY",
    "CLOAD",
    "DLOAD",
    "STEP",
    "END STEP",
    "STATIC",
    "INCLUDE",
    "SOLID SECTION",
}


def include_tree(path, _seen=None) -> dict:
    """A case file with its includes, relative to its folder, and every record
    tagged with the file and line it came from."""
    path = Path(path).resolve()
    root = path.parent
    records = []

    def read(file, stack):
        if file in stack:
            raise ValueError(f"include cycle at {file.name}")
        children = []
        for block in parse(file.read_text(encoding="utf-8")):
            block["file"] = (
                file.relative_to(root).as_posix()
                if file.is_relative_to(root)
                else str(file)
            )
            if block["keyword"] == "INCLUDE":
                target = (file.parent / block["params"]["INPUT"]).resolve()
                if not target.is_file():
                    raise FileNotFoundError(
                        f"{block['file']}:{block['line']}: {target.name}"
                    )
                children.append(read(target, stack + [file]))
            else:
                records.append(block)
        name = (
            file.relative_to(root).as_posix()
            if file.is_relative_to(root)
            else str(file)
        )
        return dict(file=name, includes=children)

    tree = read(path, [])
    return dict(tree=tree, records=records)


def classify(records) -> list:
    """editable, preserved verbatim or unsupported (a known card with a
    parameter the forms cannot express); unknown cards stay identifiable."""
    out = []
    for r in records:
        if r["keyword"] in EDITABLE:
            status = "editable"
            if r["keyword"] == "ELASTIC" and r["params"].get("TYPE", "ISO") != "ISO":
                status = "unsupported"
        else:
            status = "preserved_verbatim"
        out.append(
            dict(
                keyword=r["keyword"], file=r.get("file"), line=r["line"], status=status
            )
        )
    return out


def _nodes(records) -> dict:
    out = {}
    for r in records:
        if r["keyword"] == "NODE":
            for row in r["data"]:
                out[int(row[0])] = tuple(round(float(v), 9) for v in row[1:4])
    return out


def entities(records) -> dict:
    """Mesh, sets and loads keyed by position, so numbering does not matter."""
    nodes = _nodes(records)
    elements, sets, other = {}, {}, {}
    for r in records:
        kind, params = r["keyword"], r["params"]
        if kind == "ELEMENT":
            for row in r["data"]:
                key = frozenset(nodes[int(n)] for n in row[1:] if n)
                elements[int(row[0])] = (params.get("TYPE"), key)
    for r in records:
        kind, params = r["keyword"], r["params"]
        if kind in ("NSET", "ELSET"):
            ids = [int(v) for row in r["data"] for v in row if v]
            members = (
                {nodes[i] for i in ids}
                if kind == "NSET"
                else {elements[i][1] for i in ids}
            )
            sets[(kind, params.get(kind, ""))] = frozenset(members)
        elif kind not in ("NODE", "ELEMENT"):
            rows = []
            for row in r["data"]:
                items = list(row)
                if kind in ("CLOAD", "BOUNDARY") and items and items[0].isdigit():
                    items[0] = str(nodes[int(items[0])])
                rows.append(",".join(items))
            key = (kind, tuple(sorted(params.items())))
            other.setdefault(key, []).extend(rows)
    return dict(
        nodes=set(nodes.values()),
        elements={v for v in elements.values()},
        sets=sets,
        other={k: sorted(v) for k, v in other.items()},
        numbering={i: p for i, p in nodes.items()},
    )


def compare(one, two, *, ignore_renumbering: bool = True) -> list:
    """Semantic changes between two record lists."""
    a, b = entities(one), entities(two)
    changes = []
    for label in ("nodes", "elements"):
        if a[label] != b[label]:
            changes.append(
                dict(
                    kind=label,
                    removed=len(a[label] - b[label]),
                    added=len(b[label] - a[label]),
                )
            )
    if not ignore_renumbering and a["numbering"] != b["numbering"]:
        changes.append(dict(kind="numbering"))
    for kind, x, y in (
        ("set", a["sets"], b["sets"]),
        ("record", a["other"], b["other"]),
    ):
        for key in sorted(set(x) | set(y), key=repr):
            if x.get(key) != y.get(key):
                changes.append(
                    dict(
                        kind=kind,
                        name=key[1] if kind == "set" else key[0],
                        before=x.get(key) if kind == "record" else len(x.get(key, ())),
                        after=y.get(key) if kind == "record" else len(y.get(key, ())),
                    )
                )
    return changes


def reimport_check(records, exported_records) -> list:
    """Discrepancies of an export, each with the form it comes from."""
    forms = {"nodes": "mesh", "elements": "mesh", "set": "sets", "record": "problem"}
    return [
        dict(c, form=forms.get(c["kind"], "mesh"))
        for c in compare(records, exported_records)
    ]


def link_line(records, file: str, line: int) -> dict:
    """The mesh ids a data line of a deck names."""
    for r in records:
        if r["file"] == file and r["line"] <= line < r["line"] + len(r["data"]) + 1:
            index = line - r["line"] - 1
            row = r["data"][index] if 0 <= index < len(r["data"]) else []
            ids = [int(v) for v in row if v.isdigit()]
            kind = "element" if r["keyword"] == "ELEMENT" else "node"
            if r["keyword"] == "ELEMENT":
                return dict(keyword=r["keyword"], element=ids[:1], nodes=ids[1:])
            return dict(
                keyword=r["keyword"],
                **{
                    kind
                    + "s": (
                        ids[:1]
                        if r["keyword"] in ("NODE", "CLOAD", "BOUNDARY")
                        else ids
                    )
                },
            )
    raise KeyError(f"no record at {file}:{line}")
