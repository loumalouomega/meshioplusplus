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
