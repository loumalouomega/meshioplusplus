"""Portable studies, versioned project manifests and crash recovery (18.1.1).

Nothing here imports Qt or VTK. A project is a declarative JSON manifest
(``project.mioproj.json``) or a portable zip archive (``.mioproj``) with
relative paths and SHA-256 checksums. Opening a project never executes embedded
scripts or macros; they are stored as inert metadata until explicitly run.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import tempfile
import uuid
import zipfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

from . import solid

SCHEMA_VERSION = 1
OPERATION_LIMIT = 500
MANIFEST_FILENAME = "project.mioproj.json"
AUTOSAVE_SUFFIX = ".autosave.json"


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of ``path``."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_write_text(path: Path, text: str, encoding: str = "utf-8") -> None:
    """Write ``text`` to ``path`` atomically via a sibling temp file + replace."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent)
    )
    try:
        with os.fdopen(fd, "w", encoding=encoding) as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


@dataclass
class AssetRef:
    """One file referenced by a study (geometry, mesh revision, result companion)."""

    id: str
    kind: str  # "geometry", "mesh", "series", "case", "run", "result"
    name: str
    rel_path: str
    sha256: Optional[str] = None
    linked: bool = False
    original_path: Optional[str] = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "kind": self.kind,
            "name": self.name,
            "rel_path": self.rel_path,
            "sha256": self.sha256,
            "linked": self.linked,
            "original_path": self.original_path,
            "metadata": dict(self.metadata),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> AssetRef:
        return cls(
            id=str(data["id"]),
            kind=str(data.get("kind", "mesh")),
            name=str(data.get("name", "")),
            rel_path=str(data.get("rel_path", "")),
            sha256=data.get("sha256"),
            linked=bool(data.get("linked", False)),
            original_path=data.get("original_path"),
            metadata=dict(data.get("metadata") or {}),
        )


@dataclass
class MissingFileIssue:
    """A missing or checksum-mismatched asset found while inspecting/opening."""

    asset_id: str
    name: str
    kind: str
    expected_path: str
    reason: str  # "missing" or "checksum_mismatch"
    expected_sha256: Optional[str] = None
    actual_sha256: Optional[str] = None


@dataclass
class ProjectInspection:
    """Read-only summary returned by :func:`inspect_project`."""

    schema_version: int
    project_id: str
    title: str
    root: Path
    manifest_path: Path
    portable: bool
    documents: list[dict[str, Any]]
    companions: list[AssetRef]
    missing: list[MissingFileIssue]
    embedded_scripts: dict[str, str]
    has_autosave: bool
    read_only: bool = True

    @property
    def intact(self) -> bool:
        return not self.missing


def migrate_manifest(data: dict[str, Any]) -> dict[str, Any]:
    """Upgrade an older manifest dict to :data:`SCHEMA_VERSION`."""
    version = int(data.get("schema_version", 0))
    if version > SCHEMA_VERSION:
        raise ValueError(
            f"project schema_version {version} is newer than supported {SCHEMA_VERSION}"
        )
    migrated = dict(data)
    if version == 0:
        migrated["schema_version"] = 1
        migrated.setdefault("project_id", uuid.uuid4().hex[:12])
        migrated.setdefault("title", "Untitled Study")
        migrated.setdefault("documents", [])
        migrated.setdefault("companions", [])
        migrated.setdefault("view_presets", {})
        migrated.setdefault("cameras", {})
        migrated.setdefault("embedded_scripts", {})
    migrated.setdefault("companions", [])
    migrated.setdefault("view_presets", {})
    migrated.setdefault("cameras", {})
    migrated.setdefault("embedded_scripts", {})
    migrated.setdefault("problem", None)
    migrated.setdefault("runs", [])
    return migrated


def _resolve_manifest_path(path: str | Path) -> tuple[Path, Path]:
    """Return ``(root_dir, manifest_path)`` for a project dir or manifest file."""
    p = Path(path)
    if p.is_dir():
        return p, p / MANIFEST_FILENAME
    if p.name == MANIFEST_FILENAME or p.suffix == ".json":
        return p.parent, p
    return p, p / MANIFEST_FILENAME


def _view_to_dict(view) -> dict[str, Any]:
    return {
        "color_by": view.color_by,
        "kind": view.kind,
        "show_edges": view.show_edges,
        "cmap": view.cmap,
        "visible": view.visible,
        "range": list(view.range) if view.range is not None else None,
        "representation": view.representation,
        "opacity": view.opacity,
        "color": list(view.color) if getattr(view, "color", None) is not None else None,
        "edge_color": (
            list(view.edge_color)
            if getattr(view, "edge_color", None) is not None
            else None
        ),
        "locked": bool(getattr(view, "locked", False)),
        **{key: getattr(view, key) for key in _RESULT_VIEW_KEYS if hasattr(view, key)},
    }


#: Results-display view settings stored as they are (checked against the mesh
#: on load).
_RESULT_VIEW_KEYS = (
    "component",
    "warp_field",
    "warp_scale",
    "show_undeformed",
    "show_extrema",
    "labels",
    "shrink",
    "mesh_check",
    "field_filter",
)


def _apply_view_dict(doc, data: dict[str, Any]) -> None:
    view = doc.view
    for key in (
        "kind",
        "show_edges",
        "cmap",
        "visible",
        "representation",
        "opacity",
        "locked",
    ):
        if key in data and hasattr(view, key):
            setattr(view, key, data[key])
    if data.get("range") is not None:
        view.range = tuple(float(v) for v in data["range"])
    if data.get("color") is not None and hasattr(view, "color"):
        view.color = tuple(float(v) for v in data["color"])
    if data.get("edge_color") is not None and hasattr(view, "edge_color"):
        view.edge_color = tuple(float(v) for v in data["edge_color"])
    color_by = data.get("color_by")
    if color_by and (color_by in doc.field_names() or color_by.startswith("part:")):
        view.color_by = color_by
    for key in _RESULT_VIEW_KEYS:
        if key in data and hasattr(view, key):
            setattr(view, key, data[key])
    from .session import _revalidate_view

    _revalidate_view(doc)
    if view.field_filter is not None:
        from .results_display import field_filter_spec

        view.field_filter = field_filter_spec(view.color_by, view.field_filter)


def _sanitize_slug(name: str) -> str:
    safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in name).strip("_")
    return safe or "item"


def _doc_id(doc) -> str:
    doc_id = getattr(doc, "doc_id", None)
    if not doc_id:
        doc_id = uuid.uuid4().hex[:12]
        doc.doc_id = doc_id
    return doc_id


def _write_branch_assets(session, root: Path, doc_entries) -> dict:
    """Write the meshes of checkpoints no open document still matches under
    ``branch_assets/`` so another branch can be switched to after a reload.
    Returns ``{checkpoint digest: {rel_path, sha256}}``; empty when nothing
    is kept apart or a mesh cannot be written."""
    meshes = getattr(session, "_branch_meshes", None) or {}
    live = {session._branch_digest(d.mesh) for d in session.documents.values()}
    out = {}
    for digest, mesh in sorted(meshes.items()):
        if digest in live:
            continue
        target = root / "branch_assets" / f"{digest}.vtu"
        try:
            target.parent.mkdir(parents=True, exist_ok=True)
            written = solid.write_asset(target, mesh)
            out[digest] = dict(
                rel_path=written.relative_to(root).as_posix(),
                sha256=sha256_file(written),
            )
        except Exception:  # NOSONAR: a branch that cannot be stored stays missing
            continue
    return out


def read_branch_assets(root: Path, entries) -> dict:
    """Read the meshes written by :func:`_write_branch_assets`; an entry whose
    file is missing or whose SHA-256 differs is left out."""
    out = {}
    for digest, e in (entries or {}).items():
        try:
            f = Path(root) / e["rel_path"]
            if f.is_file() and sha256_file(f) == e["sha256"]:
                out[digest] = solid.read_asset(f)
        except Exception:  # NOSONAR: a damaged branch asset stays missing
            continue
    return out


def save_project(
    session,
    path: str | Path,
    *,
    portable: bool = True,
    title: Optional[str] = None,
    companions: Optional[list[AssetRef]] = None,
    embedded_scripts: Optional[dict[str, str]] = None,
    cameras: Optional[dict[str, dict[str, Any]]] = None,
    autosave: bool = False,
    archive: bool = False,
    _record: bool = True,
) -> dict[str, Any]:
    """Persist ``session`` as a versioned project directory or portable ``.zip``.

    When ``portable=True``, meshes are written inside ``<root>/assets/`` with
    unique ID-prefixed filenames (so two identically named meshes never collide)
    and SHA-256 checksums. When ``portable=False``, existing source files are
    referenced by relative path when possible (falling back to writing an asset
    for in-memory meshes).
    """
    target = Path(path)
    held = getattr(session, "read_only_project", None)
    if held and not autosave and Path(held).resolve() == target.resolve():
        raise PermissionError(
            f"{target.name} was written by a newer version and is open read-only; "
            "save a recovered copy under another name"
        )
    if archive or target.suffix == ".zip":
        with tempfile.TemporaryDirectory(prefix="mioproj_") as tmpdir:
            tmp_root = Path(tmpdir)
            manifest = save_project(
                session,
                tmp_root,
                portable=True,
                title=title,
                companions=companions,
                embedded_scripts=embedded_scripts,
                cameras=cameras,
                autosave=False,
                archive=False,
                _record=False,
            )
            target.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp_zip = tempfile.mkstemp(
                prefix=f".{target.name}.", suffix=".tmp", dir=str(target.parent)
            )
            os.close(fd)
            try:
                with zipfile.ZipFile(
                    tmp_zip, "w", compression=zipfile.ZIP_DEFLATED
                ) as zf:
                    for file_path in sorted(tmp_root.rglob("*")):
                        if file_path.is_file():
                            zf.write(
                                file_path,
                                file_path.relative_to(tmp_root).as_posix(),
                            )
                os.replace(tmp_zip, target)
            except Exception:
                try:
                    os.unlink(tmp_zip)
                except OSError:
                    pass
                raise
            # The archive, not the temporary folder it was staged in, is the project.
            session.project_path = str(target)
            if _record:
                record_recent_project(target, title=manifest["title"])
            return manifest

    root, manifest_path = _resolve_manifest_path(target)
    root.mkdir(parents=True, exist_ok=True)
    assets_dir = root / "assets"
    assets_dir.mkdir(parents=True, exist_ok=True)

    project_id = getattr(session, "project_id", None) or uuid.uuid4().hex[:12]
    session.project_id = project_id
    doc_entries = []
    for name, doc in session.documents.items():
        did = _doc_id(doc)
        slug = _sanitize_slug(name)
        use_linked = (
            solid.model(doc.mesh) is None
            and not portable
            and doc.source is not None
            and Path(doc.source).is_file()
            and doc.series is None
        )
        if use_linked:
            src_path = Path(doc.source).resolve()
            try:
                rel_path = os.path.relpath(src_path, root.resolve())
            except ValueError:
                rel_path = str(src_path)
            digest = sha256_file(src_path)
            linked = True
        else:
            ext = ".vtu"
            if doc.source:
                src_ext = Path(doc.source).suffix.lower()
                if src_ext in (".vtu", ".msh", ".mdpa", ".vtk", ".obj", ".stl"):
                    ext = src_ext
            asset_file = assets_dir / f"{did}_{slug}{ext}"
            asset_file = solid.write_asset(asset_file, doc.mesh)
            rel_path = asset_file.relative_to(root).as_posix()
            digest = sha256_file(asset_file)
            linked = False
        doc_entries.append(
            {
                "id": did,
                "name": name,
                "rel_path": rel_path,
                "sha256": digest,
                "linked": linked,
                "original_path": doc.source,
                "view": _view_to_dict(doc.view),
                "selection": {
                    "faces": sorted(doc.selection.get("faces", ())),
                    "edges": sorted(doc.selection.get("edges", ())),
                },
                "probes": [
                    {
                        "start": list(p.start),
                        "end": list(p.end),
                        "n": p.n,
                        "field": p.field,
                    }
                    for p in doc.probes
                ],
                # Curves already read: reopening does not re-read every step.
                "event_settings": doc.event_settings,
                "histories": [dict(h) for h in doc.histories],
                "pinned_profiles": doc.pinned_profiles,
                "step": doc.step,
                "envelope": doc.envelope_info,
                "field_units": doc.field_units,
            }
        )

    companion_list = list(
        companions if companions is not None else getattr(session, "companions", [])
    )
    serialized_companions = []
    for comp in companion_list:
        ref = comp if isinstance(comp, AssetRef) else AssetRef.from_dict(comp)
        if portable and ref.original_path and Path(ref.original_path).is_file():
            src = Path(ref.original_path)
            dest = assets_dir / f"{ref.id}_{src.name}"
            if src.resolve() != dest.resolve():
                shutil.copy2(src, dest)
            ref = AssetRef(
                id=ref.id,
                kind=ref.kind,
                name=ref.name,
                rel_path=dest.relative_to(root).as_posix(),
                sha256=sha256_file(dest),
                linked=False,
                original_path=ref.original_path,
                metadata=ref.metadata,
            )
        serialized_companions.append(ref.to_dict())

    scripts = dict(embedded_scripts or {})
    if session.log and "session_log.py" not in scripts:
        scripts["session_log.py"] = "\n".join(session.log) + "\n"

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "project_id": project_id,
        "title": title or root.name,
        "saved_at": _utc_now(),
        "portable": portable,
        "active": session.active,
        "documents": doc_entries,
        "plugin_settings": dict(getattr(session, "plugin_settings", {})),
        "companions": serialized_companions,
        "view_presets": dict(getattr(session, "view_presets", {})),
        "display_groups": {
            k: v.to_dict() if hasattr(v, "to_dict") else dict(v)
            for k, v in getattr(session, "display_groups", {}).items()
        },
        "selection_sets": {
            k: v.to_dict() if hasattr(v, "to_dict") else dict(v)
            for k, v in getattr(session, "selection_sets", {}).items()
        },
        "dimensions": [
            d.to_dict() if hasattr(d, "to_dict") else dict(d)
            for d in getattr(session, "dimensions", [])
        ],
        "cameras": dict(
            cameras if cameras is not None else getattr(session, "cameras", {})
        ),
        "problem": (
            session.problem.to_dict()
            if getattr(session, "problem", None) is not None
            else None
        ),
        "runs": [
            r.to_dict() if hasattr(r, "to_dict") else dict(r)
            for r in getattr(session, "runs", [])
        ],
        # Embedded scripts are stored purely as inert text; load_project never executes them.
        "embedded_scripts": scripts,
        # The commands run so far, so an autosave can show what a recovery
        # would bring back beyond the last complete save. Text only; never run.
        "operations": [str(c) for c in getattr(session, "log", [])][-OPERATION_LIMIT:],
        "branches": (
            session.branches_to_dict() if hasattr(session, "branches_to_dict") else None
        ),
        "branch_assets": _write_branch_assets(session, root, doc_entries),
    }

    text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    out_path = (
        manifest_path.with_name(manifest_path.stem + AUTOSAVE_SUFFIX)
        if autosave
        else manifest_path
    )
    atomic_write_text(out_path, text)
    write_thumbnail(session, out_path)
    if not autosave:
        session.project_path = str(root)
        if _record:
            record_recent_project(root, title=manifest["title"])
    return manifest


def thumbnail_path(manifest_path: str | Path) -> Path:
    """Where the thumbnail of a manifest or autosave file is kept: the same
    name with ``.thumb.png`` in place of ``.json``."""
    p = Path(manifest_path)
    return p.with_name(p.stem + ".thumb.png")


def write_thumbnail(session, manifest_path: str | Path) -> bool:
    """Save the window's current view beside a manifest so recovery and the
    start page can show it. Best effort: without a window (no screenshot
    provider) or when the capture fails, nothing is written and False is
    returned; saving a project never fails because of it."""
    if getattr(session, "screenshot_provider", None) is None:
        return False
    target = thumbnail_path(manifest_path)
    try:
        session.screenshot(str(target))
    except (RuntimeError, OSError, ValueError):
        return False
    return target.is_file()


def _check_asset(
    root: Path,
    asset_id: str,
    name: str,
    kind: str,
    rel_path: str,
    expected_sha: Optional[str],
) -> Optional[MissingFileIssue]:
    full = (root / rel_path) if not Path(rel_path).is_absolute() else Path(rel_path)
    if not full.is_file():
        return MissingFileIssue(
            asset_id=asset_id,
            name=name,
            kind=kind,
            expected_path=str(full),
            reason="missing",
            expected_sha256=expected_sha,
        )
    if expected_sha:
        actual = sha256_file(full)
        if actual != expected_sha:
            return MissingFileIssue(
                asset_id=asset_id,
                name=name,
                kind=kind,
                expected_path=str(full),
                reason="checksum_mismatch",
                expected_sha256=expected_sha,
                actual_sha256=actual,
            )
    return None


def inspect_project(path: str | Path) -> ProjectInspection:
    """Inspect a project manifest without mutating files or running scripts."""
    p = Path(path)
    if p.is_file() and p.suffix == ".zip":
        with zipfile.ZipFile(p, "r") as zf:
            raw = json.loads(zf.read(MANIFEST_FILENAME).decode("utf-8"))
        manifest = migrate_manifest(raw)
        return ProjectInspection(
            schema_version=manifest["schema_version"],
            project_id=manifest["project_id"],
            title=manifest["title"],
            root=p.parent,
            manifest_path=p,
            portable=True,
            documents=manifest["documents"],
            companions=[AssetRef.from_dict(c) for c in manifest["companions"]],
            missing=[],
            embedded_scripts=dict(manifest.get("embedded_scripts") or {}),
            has_autosave=False,
        )

    root, manifest_path = _resolve_manifest_path(p)
    if not manifest_path.is_file():
        raise FileNotFoundError(f"no project manifest at {manifest_path}")
    raw = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest = migrate_manifest(raw)
    missing: list[MissingFileIssue] = []
    for doc_entry in manifest["documents"]:
        issue = _check_asset(
            root,
            doc_entry["id"],
            doc_entry["name"],
            "mesh",
            doc_entry["rel_path"],
            doc_entry.get("sha256"),
        )
        if issue is not None:
            missing.append(issue)
    companions = [AssetRef.from_dict(c) for c in manifest["companions"]]
    for comp in companions:
        issue = _check_asset(
            root, comp.id, comp.name, comp.kind, comp.rel_path, comp.sha256
        )
        if issue is not None:
            missing.append(issue)
    autosave_path = manifest_path.with_name(manifest_path.stem + AUTOSAVE_SUFFIX)
    return ProjectInspection(
        schema_version=manifest["schema_version"],
        project_id=manifest["project_id"],
        title=manifest["title"],
        root=root,
        manifest_path=manifest_path,
        portable=bool(manifest.get("portable", True)),
        documents=manifest["documents"],
        companions=companions,
        missing=missing,
        embedded_scripts=dict(manifest.get("embedded_scripts") or {}),
        has_autosave=autosave_path.is_file(),
    )


def load_project(
    session,
    path: str | Path,
    *,
    relinks: Optional[dict[str, str | Path]] = None,
    use_autosave: bool = False,
    allow_missing: bool = True,
    read_only: bool = False,
) -> ProjectInspection:
    """Restore a study into ``session`` without executing any embedded scripts.

    A manifest written by a newer schema is refused unless ``read_only`` is
    set: it is then read on a best-effort basis (keys this version does not
    know are ignored) and the session refuses to save over it, so only a
    recovered copy under another name can be written.

    ``relinks`` maps an ``asset_id`` to a replacement file path on disk.
    Returns the :class:`ProjectInspection` (listing any remaining missing files).
    """
    p = Path(path)
    if p.is_file() and p.suffix == ".zip":
        extract_dir = Path(tempfile.mkdtemp(prefix="mioproj_open_"))
        with zipfile.ZipFile(p, "r") as zf:
            zf.extractall(extract_dir)
        inspection = load_project(
            session,
            extract_dir,
            relinks=relinks,
            use_autosave=use_autosave,
            allow_missing=allow_missing,
            read_only=read_only,
        )
        if getattr(session, "read_only_project", None):
            session.read_only_project = str(p)
        # Saving again rewrites the archive, not the folder it was unpacked to.
        session.project_path = str(p)
        return inspection

    root, manifest_path = _resolve_manifest_path(p)
    if use_autosave:
        autosave_path = manifest_path.with_name(manifest_path.stem + AUTOSAVE_SUFFIX)
        if autosave_path.is_file():
            manifest_path = autosave_path
    if not manifest_path.is_file():
        raise FileNotFoundError(f"no project manifest at {manifest_path}")
    raw = json.loads(manifest_path.read_text(encoding="utf-8"))
    session.read_only_project = None
    if read_only and int(raw.get("schema_version", 0)) > SCHEMA_VERSION:
        raw["schema_version"] = SCHEMA_VERSION
        session.read_only_project = str(root)
    manifest = migrate_manifest(raw)
    relinks = {k: Path(v) for k, v in (relinks or {}).items()}

    # Clear existing documents cleanly.
    for existing in list(session.documents):
        session.close(existing)
    session.project_id = manifest["project_id"]
    session.project_path = str(root)
    session.plugin_settings.clear()
    session.plugin_settings.update(manifest.get("plugin_settings") or {})
    session.embedded_scripts = dict(manifest.get("embedded_scripts") or {})
    session.view_presets = dict(manifest.get("view_presets") or {})
    session.cameras = dict(manifest.get("cameras") or {})

    missing: list[MissingFileIssue] = []
    for doc_entry in manifest["documents"]:
        did = doc_entry["id"]
        rel_path = doc_entry["rel_path"]
        file_path = relinks.get(did)
        if file_path is None:
            file_path = (
                (root / rel_path)
                if not Path(rel_path).is_absolute()
                else Path(rel_path)
            )
        if not file_path.is_file():
            issue = MissingFileIssue(
                asset_id=did,
                name=doc_entry["name"],
                kind="mesh",
                expected_path=str(file_path),
                reason="missing",
                expected_sha256=doc_entry.get("sha256"),
            )
            missing.append(issue)
            if not allow_missing:
                raise FileNotFoundError(
                    f"missing mesh asset {doc_entry['name']!r}: {file_path}"
                )
            continue
        mesh = solid.read_asset(file_path)
        doc = session.add(mesh, doc_entry["name"], source=str(file_path))
        doc.doc_id = did
        _apply_view_dict(doc, doc_entry.get("view") or {})
        sel = doc_entry.get("selection") or {}
        doc.selection["faces"] = {int(i) for i in sel.get("faces", ())}
        doc.selection["edges"] = {int(i) for i in sel.get("edges", ())}
        doc.envelope_info = doc_entry.get("envelope")
        doc.field_units = doc_entry.get("field_units") or {}
        doc.step = int(doc_entry.get("step", 0))
        if doc_entry.get("probes"):
            from .probe import ProbeSpec

            doc.probes = [
                ProbeSpec(
                    tuple(pr["start"]),
                    tuple(pr["end"]),
                    int(pr.get("n", 200)),
                    pr.get("field"),
                )
                for pr in doc_entry["probes"]
            ]
        doc.pinned_profiles = list(doc_entry.get("pinned_profiles") or [])
        if isinstance(doc_entry.get("event_settings"), dict):
            doc.event_settings = doc_entry["event_settings"]
        doc.histories = [dict(h) for h in doc_entry.get("histories") or ()]

    companions: list[AssetRef] = []
    for comp_dict in manifest.get("companions", []):
        ref = AssetRef.from_dict(comp_dict)
        if ref.id in relinks:
            new_path = relinks[ref.id]
            try:
                rel = os.path.relpath(new_path.resolve(), root.resolve())
            except ValueError:
                rel = str(new_path)
            ref.rel_path = rel
            ref.original_path = str(new_path)
            if new_path.is_file():
                ref.sha256 = sha256_file(new_path)
        companions.append(ref)
        issue = _check_asset(root, ref.id, ref.name, ref.kind, ref.rel_path, ref.sha256)
        if issue is not None:
            missing.append(issue)
    session.companions = companions

    # Restore display groups, selection sets, dimensions, problem if present.
    if manifest.get("display_groups"):
        from .layers import DisplayGroup

        session.display_groups = {
            k: DisplayGroup.from_dict(v) for k, v in manifest["display_groups"].items()
        }
    if manifest.get("selection_sets"):
        from .selections import SelectionSet

        session.selection_sets = {
            k: SelectionSet.from_dict(v) for k, v in manifest["selection_sets"].items()
        }
    if manifest.get("dimensions"):
        from .measurements import Dimension

        session.dimensions = [Dimension.from_dict(d) for d in manifest["dimensions"]]
        for name in session.documents:
            session.validate_dimensions(name)
    if hasattr(session, "restore_branches"):
        session.restore_branches(
            manifest.get("branches"),
            meshes=read_branch_assets(root, manifest.get("branch_assets")),
        )
    if manifest.get("problem") is not None:
        from .problem import ProblemDefinition

        session.problem = ProblemDefinition.from_dict(manifest["problem"])

    active = manifest.get("active")
    if active and active in session.documents:
        session.activate(active)

    return ProjectInspection(
        schema_version=manifest["schema_version"],
        project_id=manifest["project_id"],
        title=manifest["title"],
        root=root,
        manifest_path=manifest_path,
        portable=bool(manifest.get("portable", True)),
        documents=manifest["documents"],
        companions=companions,
        missing=missing,
        embedded_scripts=dict(manifest.get("embedded_scripts") or {}),
        has_autosave=manifest_path.with_name(
            manifest_path.stem + AUTOSAVE_SUFFIX
        ).is_file(),
        read_only=False,
    )


def _recent_file() -> Path:
    config = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    return config / "meshioplusplus-gui" / "recent.json"


def recent_projects(limit: int = 12) -> list[dict[str, str]]:
    """Return recently opened/saved projects (most recent first)."""
    path = _recent_file()
    if not path.is_file():
        return []
    try:
        items = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return []
    return list(items[:limit])


def record_recent_project(
    path: str | Path, *, title: Optional[str] = None, limit: int = 12
) -> None:
    """Record ``path`` at the top of the recent projects list."""
    p = str(Path(path).resolve())
    items = [it for it in recent_projects(limit * 2) if it.get("path") != p]
    items.insert(
        0,
        {
            "path": p,
            "title": title or Path(path).name,
            "opened_at": _utc_now(),
        },
    )
    try:
        atomic_write_text(_recent_file(), json.dumps(items[:limit], indent=2) + "\n")
    except OSError:
        pass
