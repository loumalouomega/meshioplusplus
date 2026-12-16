"""Workspace profiles, shortcut conflicts and import previews (no Qt)."""

from __future__ import annotations

import json
from dataclasses import dataclass, field

CONTEXTS = ("global", "viewport", "text", "sketch")
PRESETS = ("compact", "cad", "meshing", "results")


@dataclass
class Workspace:
    """Layout state keyed by stable action identifiers, never by labels."""

    name: str = "default"
    groups: list = field(default_factory=list)
    docks: dict = field(default_factory=dict)
    splitters: dict = field(default_factory=dict)
    viewport_layout: str = "single"
    active_tab: str = ""
    quick_access: list = field(default_factory=list)
    shortcuts: dict = field(default_factory=dict)  # (context, key) -> action

    def pin(self, action, position=None):
        if action in self.quick_access:
            self.quick_access.remove(action)
        self.quick_access.insert(
            len(self.quick_access) if position is None else position, action
        )

    def unpin(self, action):
        if action in self.quick_access:
            self.quick_access.remove(action)

    def reset_quick_access(self, defaults=()):
        self.quick_access = list(defaults)

    def to_json(self) -> str:
        d = dict(self.__dict__)
        d["shortcuts"] = [[c, k, a] for (c, k), a in sorted(self.shortcuts.items())]
        return json.dumps(d, sort_keys=True)

    @classmethod
    def from_json(cls, text: str) -> "Workspace":
        d = json.loads(text)
        d["shortcuts"] = {(c, k): a for c, k, a in d.get("shortcuts", [])}
        known = cls.__dataclass_fields__
        return cls(**{k: v for k, v in d.items() if k in known})


def _scopes(context):
    """Contexts that can receive a key typed in ``context``."""
    return {"global", context} if context != "global" else set(CONTEXTS)


def shortcut_conflicts(shortcuts: dict) -> list:
    """Pairs ``(key, (ctx_a, action_a), (ctx_b, action_b))`` where the same key
    is bound to different actions in contexts that can overlap. A global key
    overlaps every context; text entry and sketch capture shadow it."""
    items = sorted(shortcuts.items())
    out = []
    for i, ((ca, ka), aa) in enumerate(items):
        for (cb, kb), ab in items[i + 1 :]:
            if ka == kb and aa != ab and cb in _scopes(ca):
                out.append((ka, (ca, aa), (cb, ab)))
    return out


def preview_import(workspace: Workspace, available_actions) -> dict:
    """What an imported workspace would do: unavailable actions are kept (so
    a project round trip preserves them) but listed."""
    have = set(available_actions)
    used = list(workspace.quick_access) + list(workspace.groups)
    used += list(workspace.shortcuts.values())
    missing = sorted({a for a in used if a not in have})
    return dict(
        unavailable=missing,
        conflicts=shortcut_conflicts(workspace.shortcuts),
        usable_quick_access=[a for a in workspace.quick_access if a in have],
    )


def explain_unavailable(action: str, prerequisites: dict, state: dict) -> list:
    """Why a command cannot run: the unmet prerequisites, each with the step
    that fixes it. ``prerequisites`` maps action -> {name: hint}; ``state``
    maps name -> bool."""
    return [
        (name, hint)
        for name, hint in prerequisites.get(action, {}).items()
        if not state.get(name)
    ]


def reachable_after_hiding(workspace: Workspace, recovery="reset_workspace"):
    """The recovery command stays reachable even when every group is hidden."""
    return list(workspace.groups) + (
        [recovery] if recovery not in workspace.groups else []
    )


# Dock attribute names shown by each preset; every other dock is hidden.
PRESET_DOCKS = {
    "compact": ("documents_dock",),
    "cad": ("cad_dock", "documents_dock", "model_tree_dock", "measurement_dock"),
    "meshing": (
        "documents_dock",
        "model_tree_dock",
        "quality_dock",
        "mesh_edit_dock",
        "selection_dock",
        "workflow_dock",
    ),
    "results": (
        "documents_dock",
        "plot_dock",
        "results_table_dock",
        "field_dock",
        "envelope_dock",
        "events_dock",
        "analysis_dock",
    ),
}


def preset_visibility(preset, all_docks):
    """``{dock: visible}`` for a preset; unknown docks are hidden."""
    if preset not in PRESET_DOCKS:
        raise KeyError(f"unknown preset {preset!r}")
    shown = set(PRESET_DOCKS[preset])
    return {d: d in shown for d in all_docks}


def search_commands(entries, query):
    """Command-search results with the unavailable ones kept.

    ``entries`` are ``(key, label, enabled)`` triples; a command matches when
    the query appears in its label (case, underscores and ``&`` ignored).
    Available commands come first, then the unavailable ones, each group in
    the order given, so a command that cannot run is still found and can be
    explained instead of silently missing. Returns ``(key, label, enabled)``
    triples."""
    words = query.casefold().replace("_", " ").split()
    hits = []
    for key, label, enabled in entries:
        text = label.replace("&", "").replace("_", " ")
        folded = text.casefold()
        if all(w in folded for w in words):
            hits.append((key, text, bool(enabled)))
    return [h for h in hits if h[2]] + [h for h in hits if not h[2]]
