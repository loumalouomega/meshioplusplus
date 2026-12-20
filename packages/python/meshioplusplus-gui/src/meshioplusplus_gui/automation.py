"""Multi-document operation queues, desktop extensions and headless runner (18.5.5).

Nothing here imports Qt or VTK. Provides an editable operation queue with
dry-run checks, generated Python diffing, and pipeline-compatibility reporting;
a versioned extension contract with safe mode that preserves absent plugin
settings without running code; and a headless study validator/reporter that
requires explicit opt-in before running macros or solvers.
"""

from __future__ import annotations

import difflib
import inspect
from dataclasses import dataclass, field
from pathlib import Path
from time import perf_counter
from typing import Any, Callable, Optional

from .operations import pipeline_document
from .project import inspect_project
from .session import Session, call_text

EXTENSION_API_VERSION = 1


@dataclass
class QueueStep:
    """One editable step in a multi-document operation queue."""

    step_id: str
    method: str  # e.g. "open", "apply", "transfer", "save"
    args: list[Any] = field(default_factory=list)
    kwargs: dict[str, Any] = field(default_factory=dict)
    enabled: bool = True

    def to_python(self) -> str:
        return call_text("session", self.method, *self.args, **self.kwargs)


class OperationQueue:
    """Editable multi-document workflow queue with dry-run, Python diff and pipeline export."""

    def __init__(self, steps: Optional[list[QueueStep]] = None):
        self.steps: list[QueueStep] = list(steps or [])
        self._last_python: str = ""

    def add(self, step_id: str, method: str, *args, **kwargs) -> QueueStep:
        step = QueueStep(step_id, method, list(args), dict(kwargs))
        self.steps.append(step)
        return step

    def generate_python(self) -> str:
        lines = [s.to_python() for s in self.steps if s.enabled]
        return "\n".join(lines) + ("\n" if lines else "")

    def python_diff(self) -> str:
        cur = self.generate_python()
        delta = "".join(
            difflib.unified_diff(
                self._last_python.splitlines(True),
                cur.splitlines(True),
                fromfile="previous.py",
                tofile="current.py",
            )
        )
        self._last_python = cur
        return delta

    def dry_run(self) -> list[dict[str, Any]]:
        """Validate step syntax and pipeline compatibility without executing."""
        report: list[dict[str, Any]] = []
        opens = 0
        for s in self.steps:
            if not s.enabled:
                continue
            compatible = True
            reason = "ok"
            if s.method == "open":
                opens += 1
                if opens > 1:
                    compatible = False
                    reason = "pipeline supports one input mesh; multi-document open is incompatible"
            elif s.method == "apply":
                if s.kwargs.get("as_new") or s.kwargs.get("document"):
                    compatible = False
                    reason = "multi-document or as_new step cannot export to single-mesh pipeline"
            elif s.method not in ("save", "set_view", "show_layers"):
                compatible = False
                reason = f"method {s.method!r} has no single-mesh pipeline equivalent"
            report.append(
                {
                    "step_id": s.step_id,
                    "code": s.to_python(),
                    "pipeline_compatible": compatible,
                    "reason": reason,
                }
            )
        return report

    def export_pipeline(
        self, input_path: Optional[str] = None, output_path: Optional[str] = None
    ) -> dict[str, Any]:
        """Export single-mesh steps to pipeline JSON; raises naming the first incompatible step."""
        checks = self.dry_run()
        for item in checks:
            if not item["pipeline_compatible"]:
                raise ValueError(
                    f"step {item['step_id']!r} incompatible with pipeline: {item['reason']} ({item['code']})"
                )
        lines = [s.to_python() for s in self.steps if s.enabled]
        return pipeline_document(lines, input_path=input_path, output_path=output_path)

    def execute(self, session: Session) -> None:
        for s in self.steps:
            if s.enabled:
                session.execute(s.to_python())


@dataclass
class DesktopExtension:
    """Versioned desktop extension descriptor."""

    name: str
    version: str
    api_version: int = EXTENSION_API_VERSION
    commands: dict[str, Callable] = field(default_factory=dict)
    enabled: bool = True
    docks: dict[str, Callable] = field(default_factory=dict)  # name -> factory
    listener: Optional[Callable] = None  # (event, name) session listener
    edit: Optional[Callable] = None  # (session) -> None, one undoable edit

    dependencies: tuple[str, ...] = ()
    location: Optional[str] = None
    shortcuts: dict[str, str] = field(default_factory=dict)
    workspace_changes: tuple[str, ...] = ()


class ExtensionRegistry:
    """Manages desktop extensions, safe mode and absent-plugin settings preservation."""

    def __init__(self, *, safe_mode: bool = False):
        self.safe_mode = bool(safe_mode)
        self.extensions: dict[str, DesktopExtension] = {}
        self.startup_ms: dict[str, float] = {}
        self.built: set[str] = set()
        self.stored_settings: dict[str, dict[str, Any]] = {}

    def load(self, build: Callable[[], DesktopExtension]) -> Optional[DesktopExtension]:
        """Time construction and registration together, skipping factories in safe mode."""
        if self.safe_mode:
            return None
        start = perf_counter()
        ext = build()
        if not ext.location:
            try:
                path = inspect.getsourcefile(build)
            except TypeError:
                path = None
            if path and Path(path).is_file():
                ext.location = str(Path(path).resolve())
        self.register(ext)
        self.startup_ms[ext.name] = (perf_counter() - start) * 1000
        self.built.add(ext.name)
        return ext

    def register(self, ext: DesktopExtension) -> None:
        start = perf_counter()
        if ext.api_version != EXTENSION_API_VERSION:
            raise ValueError(
                f"extension {ext.name!r} api_version {ext.api_version} != {EXTENSION_API_VERSION}"
            )
        self.extensions[ext.name] = ext
        self.built.discard(ext.name)
        self.startup_ms[ext.name] = (perf_counter() - start) * 1000

    def active_extensions(self) -> list[DesktopExtension]:
        if self.safe_mode:
            return []
        return [e for e in self.extensions.values() if e.enabled]

    def load_project_plugin_settings(
        self, plugin_settings: dict[str, dict[str, Any]]
    ) -> dict[str, Any]:
        """Preserve settings for both installed and absent plugins without executing code."""
        self.stored_settings.update({k: dict(v) for k, v in plugin_settings.items()})
        absent = [k for k in plugin_settings if k not in self.extensions]
        return {
            "preserved": sorted(self.stored_settings),
            "absent_plugins": sorted(absent),
        }


def run_headless_study(
    project_path: str | Path,
    *,
    allow_macros: bool = False,
    allow_solver: bool = False,
) -> dict[str, Any]:
    """Validate and inspect a project headlessly with explicit opt-in for code/solver execution."""
    insp = inspect_project(project_path)
    session = Session()
    open_insp = session.open_project(str(project_path))
    preflight_issues = []
    if session.problem is not None and session.document() is not None:
        preflight_issues = [
            {"severity": i.severity, "code": i.code, "message": i.message}
            for i in session.preflight()
        ]
    return {
        "project_id": insp.project_id,
        "title": insp.title,
        "intact": open_insp.intact,
        "missing_files": [m.asset_id for m in open_insp.missing],
        "documents": list(session.documents),
        "embedded_scripts_inert": not allow_macros,
        "solver_launch_permitted": bool(allow_solver),
        "preflight_issues": preflight_issues,
    }
