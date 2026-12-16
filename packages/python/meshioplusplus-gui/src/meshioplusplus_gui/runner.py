"""Local solver run manager, log convergence parser and frame watcher (18.5.1–18.5.2).

Nothing here imports Qt or VTK. Each run receives an immutable snapshot of its
input directory and a fresh output directory, streams stdout and stderr to
separate files, persists run state across restarts, validates expected outputs
even on a zero exit code, and parses segmented convergence histories with
source log line references.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import threading
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional

from .project import atomic_write_text


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


@dataclass
class SolverProfile:
    """Named executable profile for a local solver."""

    name: str
    executable: str
    args: list[str] = field(default_factory=list)
    env: dict[str, str] = field(default_factory=dict)
    threads: Optional[int] = None
    version_args: list[str] = field(default_factory=lambda: ["--version"])

    def build_command(
        self, input_dir: Path, output_dir: Path, extra_args: Optional[list[str]] = None
    ) -> list[str]:
        subst = {"input_dir": str(input_dir), "output_dir": str(output_dir)}
        cmd = [self.executable]
        for arg in self.args:
            cmd.append(arg.format(**subst))
        if extra_args:
            cmd.extend(extra_args)
        return cmd

    def build_env(self) -> dict[str, str]:
        env = dict(os.environ)
        env.update(self.env)
        if self.threads is not None:
            env["OMP_NUM_THREADS"] = str(int(self.threads))
        return env

    def check_version(self, timeout: float = 5.0) -> str:
        proc = subprocess.run(
            [self.executable, *self.version_args],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        return (proc.stdout or proc.stderr).strip()

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "executable": self.executable,
            "args": list(self.args),
            "env": dict(self.env),
            "threads": self.threads,
            "version_args": list(self.version_args),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SolverProfile:
        return cls(**data)


@dataclass
class RunRecord:
    """Persistent state of one solver execution."""

    run_id: str
    profile_name: str
    command: list[str]
    input_snapshot: str
    output_dir: str
    stdout_path: str
    stderr_path: str
    expected_outputs: list[str] = field(default_factory=list)
    status: str = "queued"  # queued, running, complete, incomplete, failed, cancelled
    exit_code: Optional[int] = None
    progress: float = 0.0
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    missing_outputs: list[str] = field(default_factory=list)
    solver_convergence: str = "unknown"  # "converged", "diverged", "unknown"
    engineering_acceptance: str = "unknown"  # "accepted", "rejected", "unknown"

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "profile_name": self.profile_name,
            "command": list(self.command),
            "input_snapshot": self.input_snapshot,
            "output_dir": self.output_dir,
            "stdout_path": self.stdout_path,
            "stderr_path": self.stderr_path,
            "expected_outputs": list(self.expected_outputs),
            "status": self.status,
            "exit_code": self.exit_code,
            "progress": self.progress,
            "started_at": self.started_at,
            "finished_at": self.finished_at,
            "missing_outputs": list(self.missing_outputs),
            "solver_convergence": self.solver_convergence,
            "engineering_acceptance": self.engineering_acceptance,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> RunRecord:
        return cls(**data)


# -- 18.5.2 Convergence log parser & frame watcher ----------------------------
_RE_ITER = re.compile(
    r"(?:iter(?:ation)?|it)\s*[=:]?\s*(\d+).*?(?:res(?:idual)?|err(?:or)?)\s*[=:]?\s*([0-9eE.+\-]+)",
    re.I,
)
_RE_STEP = re.compile(r"(?:step|time)\s*[=:]?\s*([0-9eE.+\-]+)", re.I)
_RE_CUTBACK = re.compile(r"\b(cutback|reducing time step|step rejected)\b", re.I)
_RE_RESTART = re.compile(r"\b(restart|restarting|resuming from)\b", re.I)
_RE_CONVERGED = re.compile(r"\b(converged|convergence achieved)\b", re.I)
_RE_DIVERGED = re.compile(r"\b(diverged|failed to converge|not converged)\b", re.I)
_RE_PROGRESS = re.compile(r"progress\s*[=:]?\s*(\d+(?:\.\d+)?)\s*%", re.I)


@dataclass
class ConvergencePoint:
    """One parsed residual point retaining its source log line number."""

    segment: int
    iteration: int
    residual: float
    line_number: int
    raw_line: str
    step_value: Optional[float] = None


@dataclass
class ConvergenceReport:
    """Segmented convergence history parsed from a solver log."""

    segments: list[list[ConvergencePoint]]
    cutbacks: list[tuple[int, str]]
    warnings: list[tuple[int, str]]
    solver_convergence: str  # "converged", "diverged", "unknown"

    @property
    def total_points(self) -> int:
        return sum(len(s) for s in self.segments)


def parse_convergence_log(text: str) -> ConvergenceReport:
    """Parse iterations, residuals, cutbacks and restarts into segmented histories.

    A restart line or a non-monotonic drop in iteration number starts a new
    segment so histories with repeated iteration numbers stay cleanly separated.
    """
    segments: list[list[ConvergencePoint]] = []
    current: list[ConvergencePoint] = []
    cutbacks: list[tuple[int, str]] = []
    warnings: list[tuple[int, str]] = []
    last_iter: Optional[int] = None
    last_step: Optional[float] = None
    status = "unknown"

    for lineno, raw in enumerate(text.splitlines(), start=1):
        if _RE_RESTART.search(raw):
            if current:
                segments.append(current)
                current = []
            last_iter = None
        if _RE_CUTBACK.search(raw):
            cutbacks.append((lineno, raw.strip()))
        if "warning" in raw.casefold():
            warnings.append((lineno, raw.strip()))
        if _RE_DIVERGED.search(raw):
            status = "diverged"
        elif _RE_CONVERGED.search(raw) and status != "diverged":
            status = "converged"
        m_step = _RE_STEP.search(raw)
        if m_step:
            try:
                last_step = float(m_step.group(1))
            except ValueError:
                pass
        m_it = _RE_ITER.search(raw)
        if m_it:
            it_num = int(m_it.group(1))
            try:
                res = float(m_it.group(2))
            except ValueError:
                continue
            if last_iter is not None and it_num <= last_iter:
                if current:
                    segments.append(current)
                    current = []
            current.append(
                ConvergencePoint(
                    segment=len(segments),
                    iteration=it_num,
                    residual=res,
                    line_number=lineno,
                    raw_line=raw.strip(),
                    step_value=last_step,
                )
            )
            last_iter = it_num

    if current:
        segments.append(current)

    return ConvergenceReport(
        segments=segments,
        cutbacks=cutbacks,
        warnings=warnings,
        solver_convergence=status,
    )


def scan_completed_frames(
    output_dir: str | Path,
    pattern: str = "*.vtu",
    *,
    validator: Optional[Callable[[Path], bool]] = None,
) -> tuple[list[Path], list[Path]]:
    """Return ``(complete_frames, incomplete_frames)`` in ``output_dir``.

    Ignores ``.tmp``/``.part`` files and checks each candidate frame (default:
    validates XML closing tag for ``.vtu`` or JSON parse for ``.json``, or uses
    ``validator``) so navigation never exposes a half-written frame.
    """
    root = Path(output_dir)
    if not root.is_dir():
        return [], []
    complete: list[Path] = []
    incomplete: list[Path] = []
    for path in sorted(root.glob(pattern)):
        if not path.is_file() or path.suffix in (".tmp", ".part"):
            continue
        if validator is not None:
            ok = validator(path)
        else:
            ok = _default_frame_complete(path)
        (complete if ok else incomplete).append(path)
    return complete, incomplete


def _default_frame_complete(path: Path) -> bool:
    try:
        size = path.stat().st_size
        if size == 0:
            return False
        ext = path.suffix.lower()
        if ext in (".vtu", ".vtp", ".vts", ".vtr", ".vti", ".pvd", ".xdmf"):
            tail = path.read_bytes()[-256:]
            return b"</VTKFile>" in tail or b"</Xdmf>" in tail
        if ext == ".json":
            json.loads(path.read_text(encoding="utf-8"))
            return True
        return True
    except Exception:
        return False


class LocalRunManager:
    """Manage local solver runs with snapshots, streaming logs, cancellation and state persistence."""

    def __init__(self, workspace_dir: str | Path):
        self.workspace = Path(workspace_dir)
        self.workspace.mkdir(parents=True, exist_ok=True)
        self._state_path = self.workspace / "runs.json"
        self.profiles: dict[str, SolverProfile] = {}
        self.runs: dict[str, RunRecord] = {}
        self._procs: dict[str, subprocess.Popen] = {}
        self._threads: dict[str, threading.Thread] = {}
        self._lock = threading.RLock()
        self._load_state()

    def register_profile(self, profile: SolverProfile) -> None:
        with self._lock:
            self.profiles[profile.name] = profile
            self._save_state()

    def preview_command(
        self,
        profile_name: str,
        input_dir: str | Path,
        *,
        extra_args: Optional[list[str]] = None,
    ) -> list[str]:
        profile = self.profiles[profile_name]
        return profile.build_command(
            Path(input_dir), self.workspace / "<run_id>" / "output", extra_args
        )

    def submit(
        self,
        profile_name: str,
        input_dir: str | Path,
        *,
        expected_outputs: Optional[list[str]] = None,
        extra_args: Optional[list[str]] = None,
        run_id: Optional[str] = None,
    ) -> RunRecord:
        """Create an immutable input snapshot and launch the solver process."""
        if profile_name not in self.profiles:
            raise KeyError(f"unknown solver profile {profile_name!r}")
        profile = self.profiles[profile_name]
        rid = run_id or f"run_{uuid.uuid4().hex[:8]}"
        run_root = self.workspace / rid
        snap_dir = run_root / "input"
        out_dir = run_root / "output"
        out_dir.mkdir(parents=True, exist_ok=True)
        src = Path(input_dir)
        if src.is_dir():
            ws_resolved = self.workspace.resolve()

            def _ignore(cur_dir, names):
                cur = Path(cur_dir).resolve()
                return [n for n in names if (cur / n).resolve() == ws_resolved]

            shutil.copytree(src, snap_dir, ignore=_ignore)
        else:
            snap_dir.mkdir(parents=True, exist_ok=True)
            if src.is_file():
                shutil.copy2(src, snap_dir / src.name)

        cmd = profile.build_command(snap_dir, out_dir, extra_args)
        rec = RunRecord(
            run_id=rid,
            profile_name=profile_name,
            command=cmd,
            input_snapshot=str(snap_dir),
            output_dir=str(out_dir),
            stdout_path=str(run_root / "stdout.log"),
            stderr_path=str(run_root / "stderr.log"),
            expected_outputs=list(expected_outputs or []),
            status="queued",
        )
        with self._lock:
            self.runs[rid] = rec
            self._save_state()

        t = threading.Thread(target=self._execute, args=(rec, profile), daemon=True)
        self._threads[rid] = t
        t.start()
        return rec

    def _execute(self, rec: RunRecord, profile: SolverProfile) -> None:
        with self._lock:
            rec.status = "running"
            rec.started_at = _utc_now()
            self._save_state()

        try:
            with (
                open(rec.stdout_path, "w", encoding="utf-8") as out_fh,
                open(rec.stderr_path, "w", encoding="utf-8") as err_fh,
            ):
                proc = subprocess.Popen(
                    rec.command,
                    cwd=rec.output_dir,
                    env=profile.build_env(),
                    stdout=subprocess.PIPE,
                    stderr=err_fh,
                    text=True,
                )
                with self._lock:
                    self._procs[rec.run_id] = proc
                assert proc.stdout is not None
                for line in proc.stdout:
                    out_fh.write(line)
                    out_fh.flush()
                    m = _RE_PROGRESS.search(line)
                    if m:
                        with self._lock:
                            rec.progress = min(100.0, max(0.0, float(m.group(1))))
                rc = proc.wait()
        except Exception as exc:
            with self._lock:
                rec.status = "failed"
                rec.finished_at = _utc_now()
                Path(rec.stderr_path).write_text(str(exc) + "\n", encoding="utf-8")
                self._save_state()
            return
        finally:
            with self._lock:
                self._procs.pop(rec.run_id, None)

        stdout_text = (
            Path(rec.stdout_path).read_text(encoding="utf-8", errors="replace")
            if Path(rec.stdout_path).is_file()
            else ""
        )
        conv = parse_convergence_log(stdout_text)

        with self._lock:
            rec.exit_code = int(rc)
            rec.finished_at = _utc_now()
            rec.solver_convergence = conv.solver_convergence
            if rec.status == "cancelled":
                pass
            elif rc != 0:
                rec.status = "failed"
            else:
                out_root = Path(rec.output_dir)
                missing = [
                    rel
                    for rel in rec.expected_outputs
                    if not (out_root / rel).is_file()
                ]
                rec.missing_outputs = missing
                if missing:
                    rec.status = "incomplete"
                else:
                    rec.status = "complete"
                    rec.progress = 100.0
            self._save_state()

    def relaunch(
        self, run_id: str, *, extra_args: Optional[list[str]] = None
    ) -> RunRecord:
        """Start a new run from the same input and profile as ``run_id``.

        The parent keeps its record, snapshot and logs: the new run gets its
        own id (``<original>_retryN``) and a fresh copy of the parent's input."""
        root = run_id.split("_retry", 1)[0]
        with self._lock:
            parent = self.runs[run_id]
            n = 1
            while f"{root}_retry{n}" in self.runs:
                n += 1
        return self.submit(
            parent.profile_name,
            parent.input_snapshot,
            expected_outputs=list(parent.expected_outputs),
            extra_args=extra_args,
            run_id=f"{root}_retry{n}",
        )

    def rerun_failed(self, max_attempts: int = 2) -> list[str]:
        """Relaunch each failed run that has no retry yet, up to
        ``max_attempts`` runs in total per original run.

        A run counts as a retry of ``<id>`` when its id is ``<id>_retryN``;
        only the newest run of a chain is considered, so a chain that already
        used its attempts is left for the user. Returns the new run ids."""
        if max_attempts < 1:
            raise ValueError("max_attempts must be at least 1")
        with self._lock:
            runs = dict(self.runs)
        chains: dict[str, list[str]] = {}
        for rid in runs:
            root = rid.split("_retry", 1)[0]
            chains.setdefault(root, []).append(rid)
        started = []
        for root, ids in sorted(chains.items()):
            newest = max(
                ids, key=lambda r: int(r.split("_retry")[1]) if "_retry" in r else 0
            )
            if runs[newest].status == "failed" and len(ids) < max_attempts:
                started.append(self.relaunch(newest).run_id)
        return started

    def cancel(self, run_id: str) -> None:
        with self._lock:
            rec = self.runs[run_id]
            proc = self._procs.get(run_id)
            if proc is not None and proc.poll() is None:
                rec.status = "cancelled"
                proc.terminate()
                try:
                    proc.wait(timeout=3.0)
                except subprocess.TimeoutExpired:
                    proc.kill()
            elif rec.status in ("queued", "running"):
                rec.status = "cancelled"
            self._save_state()

    def wait(self, run_id: str, timeout: Optional[float] = None) -> RunRecord:
        t = self._threads.get(run_id)
        if t is not None:
            t.join(timeout=timeout)
        return self.runs[run_id]

    def can_open_results(self, run_id: str) -> bool:
        rec = self.runs[run_id]
        return rec.status == "complete" and not rec.missing_outputs

    def _save_state(self) -> None:
        payload = {
            "profiles": {k: p.to_dict() for k, p in self.profiles.items()},
            "runs": {k: r.to_dict() for k, r in self.runs.items()},
        }
        atomic_write_text(self._state_path, json.dumps(payload, indent=2) + "\n")

    def _load_state(self) -> None:
        if not self._state_path.is_file():
            return
        try:
            data = json.loads(self._state_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return
        for k, v in (data.get("profiles") or {}).items():
            self.profiles[k] = SolverProfile.from_dict(v)
        for k, v in (data.get("runs") or {}).items():
            self.runs[k] = RunRecord.from_dict(v)
