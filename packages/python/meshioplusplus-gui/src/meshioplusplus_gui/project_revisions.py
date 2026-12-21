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

    def divergence(self, a, b):
        """Where two branches part: ``(common ancestor id, ids only on a,
        ids only on b)``, newest first. The ancestor is ``None`` when the
        branches share no revision."""
        ha, hb = self.history(a), self.history(b)
        shared = [r for r in ha if r in set(hb)]
        base = shared[0] if shared else None
        only_a = [r for r in ha if r not in set(hb)]
        only_b = [r for r in hb if r not in set(ha)]
        return base, only_a, only_b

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
        operations=dict(new=[], diverged=False),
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
    out["operations"] = _recoverable_operations(
        saved.get("operations") or [], recovered.get("operations") or []
    )
    return out


def _recoverable_operations(saved, recovered):
    """Commands the autosave holds beyond the last complete save. When the
    autosave's log does not start with the saved one the two diverged and
    every command of the autosave is offered."""
    if recovered[: len(saved)] == saved:
        return dict(new=list(recovered[len(saved) :]), diverged=False)
    return dict(new=list(recovered), diverged=True)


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


def _sha256(path):
    import hashlib

    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def propose_relinks(issues, folders, max_files=5000):
    """Find replacements for missing project files without opening them.

    ``issues`` are ``MissingFileIssue`` records and ``folders`` the places to
    look (searched recursively, at most ``max_files`` files). A file whose
    SHA-256 equals the expected one is an exact match and goes to
    ``proposals``; a file that only shares the name goes to ``candidates``
    and is never proposed on its own, as it may be a different revision.
    Returns ``dict(proposals={asset_id: path}, candidates={asset_id: [paths]},
    unmatched=[asset_id])``."""
    from pathlib import Path

    files = []
    for folder in folders:
        for path in sorted(Path(folder).rglob("*")):
            if path.is_file():
                files.append(path)
                if len(files) >= max_files:
                    break
    by_name = {}
    for path in files:
        by_name.setdefault(path.name, []).append(path)
    proposals, candidates, unmatched = {}, {}, []
    for issue in issues:
        wanted = Path(issue.expected_path).name or issue.name
        named = by_name.get(wanted, [])
        exact = None
        if issue.expected_sha256:
            pool = named + [p for p in files if p not in named]
            for path in pool:
                try:
                    if _sha256(path) == issue.expected_sha256:
                        exact = path
                        break
                except OSError:
                    continue
        if exact is not None:
            proposals[issue.asset_id] = str(exact)
        elif named:
            candidates[issue.asset_id] = [str(p) for p in named]
        else:
            unmatched.append(issue.asset_id)
    return dict(proposals=proposals, candidates=candidates, unmatched=unmatched)


def directory_substitution(issues, old_dir, new_dir):
    """Preview moving a whole directory: each missing file whose expected
    path lies under ``old_dir`` is mapped to the same relative path under
    ``new_dir``. Returns ``(found, absent)`` as ``{asset_id: path}`` for those
    that exist at the new place and the list of asset ids that do not."""
    from pathlib import Path

    old, new = Path(old_dir), Path(new_dir)
    found, absent = {}, []
    for issue in issues:
        try:
            rel = Path(issue.expected_path).relative_to(old)
        except ValueError:
            continue
        target = new / rel
        if target.is_file():
            found[issue.asset_id] = str(target)
        else:
            absent.append(issue.asset_id)
    return found, absent


def preview_migration(manifest_path):
    """What opening a project would do to its manifest, without changing the
    file. Returns ``dict(version, supported, status, added, readable)``:
    ``status`` is ``current``, ``upgrade`` (an older manifest gains the keys
    in ``added`` when opened) or ``newer`` (written by a later version, which
    this one must not rewrite: open it read-only and save a recovered copy
    under another name). Raises ``ValueError`` for a manifest that is not
    valid JSON."""
    from pathlib import Path

    from .project import SCHEMA_VERSION, migrate_manifest

    path = Path(manifest_path)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path.name} is not valid JSON: {exc}") from None
    version = int(data.get("schema_version", 0))
    out = dict(version=version, supported=SCHEMA_VERSION, added=[], readable=True)
    if version > SCHEMA_VERSION:
        out.update(status="newer", readable=False)
        return out
    migrated = migrate_manifest(data)
    out["added"] = sorted(set(migrated) - set(data))
    out["status"] = "upgrade" if version < SCHEMA_VERSION or out["added"] else "current"
    return out


def recovered_copy_path(manifest_path):
    """Name for the save-as copy of a project that must not be overwritten:
    ``<name>.recovered.mioproj.json`` beside it, numbered if it exists."""
    from pathlib import Path

    p = Path(manifest_path)
    base = (
        p.name[: -len(".mioproj.json")] if p.name.endswith(".mioproj.json") else p.stem
    )
    cand = p.with_name(f"{base}.recovered.mioproj.json")
    n = 2
    while cand.exists():
        cand = p.with_name(f"{base}.recovered{n}.mioproj.json")
        n += 1
    return cand


def compare_meshes(a, b):
    """What differs between two versions of a mesh, by area (no Qt):
    ``geometry`` (point and cell counts, bounding boxes, whether the points
    match), ``fields`` (point, cell and field data names added, removed or
    changed) and ``sets`` (regions and cell sets added, removed or changed).
    Everything is read against ``a``: ``added`` exists only in ``b``."""
    import numpy as np

    def box(m):
        p = np.asarray(m.points, float)
        return (p.min(axis=0).tolist(), p.max(axis=0).tolist()) if len(p) else None

    def cells(m):
        return sum(len(c.data) for c in m.cells)

    same_points = np.shape(a.points) == np.shape(b.points) and np.array_equal(
        a.points, b.points
    )
    out = dict(
        geometry=dict(
            points=(len(a.points), len(b.points)),
            cells=(cells(a), cells(b)),
            box=(box(a), box(b)),
            same_points=bool(same_points),
            same_connectivity=[(c.type, np.asarray(c.data).tolist()) for c in a.cells]
            == [(c.type, np.asarray(c.data).tolist()) for c in b.cells],
        )
    )

    def diff(da, db):
        da, db = dict(da or {}), dict(db or {})
        changed = [
            k
            for k in sorted(set(da) & set(db))
            if not np.array_equal(np.asarray(da[k]), np.asarray(db[k]))
        ]
        return dict(
            added=sorted(set(db) - set(da)),
            removed=sorted(set(da) - set(db)),
            changed=changed,
        )

    def flat(d):
        return {f"{k}[{i}]": v for k, vs in (d or {}).items() for i, v in enumerate(vs)}

    out["fields"] = dict(
        point=diff(a.point_data, b.point_data),
        cell=diff(flat(a.cell_data), flat(b.cell_data)),
        field=diff(a.field_data, b.field_data),
    )
    out["sets"] = dict(
        point_sets=diff(a.point_sets, b.point_sets),
        cell_sets=diff(flat(a.cell_sets), flat(b.cell_sets)),
    )
    return out


def _as_problem_dict(problem):
    if problem is None:
        return {}
    if hasattr(problem, "to_dict"):
        return problem.to_dict()
    if isinstance(problem, dict):
        return problem
    return {}


def _diff_mapping(da, db):
    da, db = dict(da or {}), dict(db or {})
    changed = [
        k
        for k in sorted(set(da) & set(db))
        if json.dumps(da[k], sort_keys=True, default=str)
        != json.dumps(db[k], sort_keys=True, default=str)
    ]
    return dict(
        added=sorted(set(db) - set(da)),
        removed=sorted(set(da) - set(db)),
        changed=changed,
    )


def _index_by_name(items):
    out = {}
    for idx, item in enumerate(items or ()):
        if isinstance(item, dict):
            key = item.get("name")
            if not key and item.get("property_id") is not None:
                key = f"{item.get('region', 'section')}#{item['property_id']}"
            key = str(key or item.get("region") or f"#{idx}")
        else:
            key = getattr(item, "name", None)
            if not key and getattr(item, "property_id", None) is not None:
                key = f"{getattr(item, 'region', 'section')}#{item.property_id}"
            key = str(key or f"#{idx}")
        if key in out:
            n = 2
            while f"{key}#{n}" in out:
                n += 1
            key = f"{key}#{n}"
        out[key] = item
    return out


def compare_problems(a, b):
    """Compare boundary assignments and solver run inputs of two case setups.

    Returns ``assignments`` (``conditions``, ``sections``) and ``run_inputs``
    (``settings``, ``stages``, ``materials``, ``time_functions``), each with
    ``added``, ``removed`` and ``changed`` name lists relative to ``a``.
    """
    da, db = _as_problem_dict(a), _as_problem_dict(b)
    setting_keys = ("problem_type", "length_unit", "force_unit", "time_unit")
    sa = {k: da[k] for k in setting_keys if k in da}
    sb = {k: db[k] for k in setting_keys if k in db}
    return dict(
        assignments=dict(
            conditions=_diff_mapping(
                _index_by_name(da.get("conditions")),
                _index_by_name(db.get("conditions")),
            ),
            sections=_diff_mapping(
                _index_by_name(da.get("sections")),
                _index_by_name(db.get("sections")),
            ),
        ),
        run_inputs=dict(
            settings=_diff_mapping(sa, sb),
            stages=_diff_mapping(
                _index_by_name(da.get("stages")),
                _index_by_name(db.get("stages")),
            ),
            materials=_diff_mapping(da.get("materials"), db.get("materials")),
            time_functions=_diff_mapping(
                da.get("time_functions"), db.get("time_functions")
            ),
        ),
    )
