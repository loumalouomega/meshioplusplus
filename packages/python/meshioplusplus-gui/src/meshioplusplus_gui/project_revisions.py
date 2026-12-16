"""Revision branches and recovery comparison (no Qt)."""

from __future__ import annotations

import copy
import hashlib
import json


def fingerprint(state):
    return hashlib.sha256(
        json.dumps(state, sort_keys=True, default=str).encode()
    ).hexdigest()[:12]


class Revisions:
    """A tree of named snapshots. ``branch`` forks from the current head, so
    competing edits stay side by side until one is chosen."""

    def __init__(self, state, name="main"):
        self.nodes = {}
        self.heads = {}
        self.current = name
        self._add(name, None, state)

    def _add(self, branch, parent, state):
        rid = (
            f"{branch}-{len([k for k in self.nodes if k.startswith(branch + '-')]) + 1}"
        )
        self.nodes[rid] = dict(
            parent=parent,
            state=copy.deepcopy(state),
            branch=branch,
            fp=fingerprint(state),
        )
        self.heads[branch] = rid
        return rid

    def commit(self, state):
        return self._add(self.current, self.heads[self.current], state)

    def branch(self, name):
        if name in self.heads:
            raise ValueError(f"branch {name!r} exists")
        self.heads[name] = self.heads[self.current]
        self.current = name
        return name

    def switch(self, name):
        if name not in self.heads:
            raise KeyError(name)
        self.current = name
        return copy.deepcopy(self.nodes[self.heads[name]]["state"])

    def history(self, branch=None):
        rid = self.heads[branch or self.current]
        out = []
        while rid:
            out.append(rid)
            rid = self.nodes[rid]["parent"]
        return out

    def diff(self, a, b):
        """Keys changed between two branch heads: added, removed, changed."""
        sa = self.nodes[self.heads[a]]["state"]
        sb = self.nodes[self.heads[b]]["state"]
        return dict(
            added=sorted(set(sb) - set(sa)),
            removed=sorted(set(sa) - set(sb)),
            changed=sorted(k for k in set(sa) & set(sb) if sa[k] != sb[k]),
        )


def missing_dependencies(state, available_files):
    """Referenced files absent on this machine, before recovery replaces the
    working model."""
    have = set(available_files)
    return sorted(f for f in state.get("files", []) if f not in have)


def compare_recovery(manifest_path):
    """Compare the last complete save of a project with its autosave.

    Reads ``<name>.mioproj.json`` and the ``<name>.mioproj.autosave.json``
    beside it, without loading any mesh. Returns ``has_autosave``, the two
    ``saved_at`` stamps, whether the autosave is ``newer``, and the documents
    ``added`` to, ``removed`` from and ``changed`` in the autosave (by name
    and checksum) as well as the ``unchanged`` ones. Without an autosave the
    lists are empty. Raises ``FileNotFoundError`` for a missing save and
    ``ValueError`` for a manifest or autosave that is not valid JSON."""
    from pathlib import Path

    from .project import AUTOSAVE_SUFFIX

    path = Path(manifest_path)
    auto = path.with_name(path.stem + AUTOSAVE_SUFFIX)

    def load(p):
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise ValueError(f"{p.name} is not valid JSON: {exc}") from None

    saved = load(path)
    out = dict(
        has_autosave=auto.is_file(),
        saved_at=saved.get("saved_at"),
        autosave_at=None,
        newer=False,
        added=[],
        removed=[],
        changed=[],
        unchanged=[],
    )
    if not out["has_autosave"]:
        return out
    recovered = load(auto)
    out["autosave_at"] = recovered.get("saved_at")
    out["newer"] = bool(
        out["autosave_at"] and out["autosave_at"] > (out["saved_at"] or "")
    )
    old = {d["name"]: d.get("sha256") for d in saved.get("documents", [])}
    new = {d["name"]: d.get("sha256") for d in recovered.get("documents", [])}
    out["added"] = sorted(set(new) - set(old))
    out["removed"] = sorted(set(old) - set(new))
    for name in sorted(set(old) & set(new)):
        (out["unchanged"] if old[name] == new[name] else out["changed"]).append(name)
    return out


def pending_recoveries(paths):
    """Projects among ``paths`` whose autosave is newer than the last
    complete save, so a start page can offer them first.  Unreadable or
    missing manifests are skipped.  Returns ``(path, autosave_at)`` pairs."""
    out = []
    for path in paths:
        try:
            cmp = compare_recovery(path)
        except (OSError, ValueError):
            continue
        if cmp["has_autosave"] and cmp["newer"]:
            out.append((str(path), cmp["autosave_at"]))
    return out
