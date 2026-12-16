"""Extension diagnostics: shortcut conflicts and safe enabling (no Qt)."""

from __future__ import annotations


def conflicts(extensions: dict) -> list:
    """``extensions``: name -> {"shortcuts": {key: action}, "enabled": bool}.
    Returns ``(key, [(extension, action)...])`` for keys claimed by several
    enabled extensions, in a stable order."""
    claims = {}
    for name in sorted(extensions):
        ext = extensions[name]
        if ext.get("enabled", True):
            for key, action in ext.get("shortcuts", {}).items():
                claims.setdefault(key, []).append((name, action))
    return [(k, v) for k, v in sorted(claims.items()) if len(v) > 1]


def preview_enable(extensions, name):
    """Conflicts that enabling ``name`` would introduce."""
    trial = {k: dict(v) for k, v in extensions.items()}
    trial[name]["enabled"] = True
    before = {k for k, _ in conflicts(extensions)}
    return [
        c
        for c in conflicts(trial)
        if c[0] not in before or name in [n for n, _ in c[1]]
    ]


def preserve_settings(saved: dict, loaded: set):
    """Settings of extensions that are absent are kept untouched and listed
    as unavailable instead of being dropped."""
    return dict(saved), sorted(set(saved) - set(loaded))
