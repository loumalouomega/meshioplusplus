"""Check whether a run can restart from a parent's checkpoint (no Qt)."""

from __future__ import annotations

import hashlib
from pathlib import Path


def file_checksum(path):
    """SHA-256 of a model file, read in chunks."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_restart(parent, current, checkpoint_files=()):
    """Compare a ``parent`` run record with the ``current`` setup.

    Both are dicts with ``solver_version``, ``model_checksum`` and
    ``controls`` (a name -> value dict); ``checkpoint_files`` are the files
    the parent should have left. Returns ``problems`` (block a restart),
    ``changes`` (changed controls, allowed but reported) and ``can_restart``.
    A restart is always a fork: ``fork_label`` names the new run so the
    parent is never overwritten."""
    problems, changes = [], []
    if parent.get("solver_version") != current.get("solver_version"):
        problems.append(
            f"solver version changed from {parent.get('solver_version')!r} "
            f"to {current.get('solver_version')!r}"
        )
    if parent.get("model_checksum") != current.get("model_checksum"):
        problems.append("the model differs from the one the parent ran")
    missing = [str(f) for f in checkpoint_files if not Path(f).is_file()]
    empty = [
        str(f)
        for f in checkpoint_files
        if Path(f).is_file() and not Path(f).stat().st_size
    ]
    if not checkpoint_files:
        problems.append("the parent left no checkpoint")
    if missing:
        problems.append("missing checkpoint file(s): " + ", ".join(missing))
    if empty:
        problems.append("empty checkpoint file(s): " + ", ".join(empty))
    old, new = parent.get("controls", {}), current.get("controls", {})
    for key in sorted(set(old) | set(new)):
        if old.get(key) != new.get(key):
            changes.append(f"{key}: {old.get(key)!r} -> {new.get(key)!r}")
    return dict(
        can_restart=not problems,
        problems=problems,
        changes=changes,
        fork_label=f"{parent.get('label', 'run')} (restart)",
    )
