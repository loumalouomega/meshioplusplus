"""Remote and scheduled job profiles, scheduler adapters and reconnect (18.5.3).

Nothing here imports Qt or VTK. Credentials/authentication are never stored in
project files (only platform-managed auth references such as SSH agent or key
names). Supports submission previews, checksum-verified staging, reconnect
recovery by stored scheduler ID without resubmission, partial download resume,
and explicit ``unknown`` status when a scheduler is unreachable.
"""

from __future__ import annotations

import json
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from .project import atomic_write_text, sha256_file


@dataclass
class RemoteProfile:
    """Opt-in remote execution profile (never embeds secrets or passwords)."""

    name: str
    host: str
    remote_dir: str
    scheduler: str = "slurm"  # "slurm", "pbs", "simulated"
    queue: str = "default"
    wall_time: str = "01:00:00"
    memory_gb: int = 8
    mpi_ranks: int = 1
    auth_mode: str = "ssh_agent"  # platform-managed outside project files

    def preview_submission(self, job_name: str, command: str) -> str:
        return (
            f"#!/{self.scheduler}\n"
            f"#SBATCH --job-name={job_name}\n"
            f"#SBATCH --partition={self.queue}\n"
            f"#SBATCH --time={self.wall_time}\n"
            f"#SBATCH --mem={self.memory_gb}G\n"
            f"#SBATCH --ntasks={self.mpi_ranks}\n"
            f"cd {self.remote_dir}\n"
            f"{command}\n"
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "host": self.host,
            "remote_dir": self.remote_dir,
            "scheduler": self.scheduler,
            "queue": self.queue,
            "wall_time": self.wall_time,
            "memory_gb": self.memory_gb,
            "mpi_ranks": self.mpi_ranks,
            "auth_mode": self.auth_mode,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> RemoteProfile:
        return cls(**data)


@dataclass
class RemoteJobRecord:
    """Persistent state of a remote scheduled job."""

    local_id: str
    profile_name: str
    scheduler_id: Optional[str] = None
    status: str = (
        "staged"  # staged, queued, running, complete, failed, cancelled, unknown
    )
    staged_checksums: dict[str, str] = field(default_factory=dict)
    remote_artifacts: dict[str, str] = field(default_factory=dict)  # rel_path -> sha256
    downloaded_files: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "local_id": self.local_id,
            "profile_name": self.profile_name,
            "scheduler_id": self.scheduler_id,
            "status": self.status,
            "staged_checksums": dict(self.staged_checksums),
            "remote_artifacts": dict(self.remote_artifacts),
            "downloaded_files": list(self.downloaded_files),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> RemoteJobRecord:
        return cls(**data)


class SimulatedSchedulerAdapter:
    """Deterministic in-process scheduler adapter for testing disconnect/reconnect and resume."""

    def __init__(self, remote_root: Path):
        self.remote_root = Path(remote_root)
        self.remote_root.mkdir(parents=True, exist_ok=True)
        self.reachable: bool = True
        self.jobs: dict[str, dict[str, Any]] = {}
        self.submit_count: int = 0

    def submit(self, job_name: str, staged_files: dict[str, Path]) -> str:
        if not self.reachable:
            raise ConnectionError("scheduler unreachable")
        self.submit_count += 1
        sid = f"sim_{self.submit_count:04d}_{uuid.uuid4().hex[:6]}"
        jdir = self.remote_root / sid
        jdir.mkdir(parents=True, exist_ok=True)
        for rel, src in staged_files.items():
            dest = jdir / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(src.read_bytes())
        self.jobs[sid] = {
            "name": job_name,
            "status": "queued",
            "dir": jdir,
            "outputs": {},
        }
        return sid

    def complete_job(self, scheduler_id: str, outputs: dict[str, bytes]) -> None:
        jdir = self.jobs[scheduler_id]["dir"]
        out_hashes: dict[str, str] = {}
        for rel, payload in outputs.items():
            p = jdir / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(payload)
            out_hashes[rel] = sha256_file(p)
        self.jobs[scheduler_id]["outputs"] = out_hashes
        self.jobs[scheduler_id]["status"] = "complete"

    def query(self, scheduler_id: str) -> tuple[str, dict[str, str]]:
        if not self.reachable:
            return "unknown", {}
        if scheduler_id not in self.jobs:
            return "unknown", {}
        return self.jobs[scheduler_id]["status"], dict(
            self.jobs[scheduler_id]["outputs"]
        )

    def cancel(self, scheduler_id: str) -> str:
        if not self.reachable:
            return "unknown"
        if scheduler_id in self.jobs:
            self.jobs[scheduler_id]["status"] = "cancelled"
        return "cancelled"

    def fetch_range(self, scheduler_id: str, rel_path: str, offset: int = 0) -> bytes:
        if not self.reachable:
            raise ConnectionError("scheduler unreachable")
        p = self.jobs[scheduler_id]["dir"] / rel_path
        data = p.read_bytes()
        return data[offset:]


class RemoteJobManager:
    """Persist remote job IDs, reconcile after disconnect, and resume partial downloads."""

    def __init__(self, state_dir: str | Path, adapter: SimulatedSchedulerAdapter):
        self.state_dir = Path(state_dir)
        self.state_dir.mkdir(parents=True, exist_ok=True)
        self._state_file = self.state_dir / "remote_jobs.json"
        self.adapter = adapter
        self.jobs: dict[str, RemoteJobRecord] = {}
        self._load()

    def submit(
        self,
        profile: RemoteProfile,
        input_dir: str | Path,
        *,
        local_id: Optional[str] = None,
    ) -> RemoteJobRecord:
        lid = local_id or f"rjob_{uuid.uuid4().hex[:8]}"
        # Never resubmit if a scheduler_id already exists for this local_id!
        if lid in self.jobs and self.jobs[lid].scheduler_id:
            return self.reconcile(lid)
        src = Path(input_dir)
        staged = {
            p.relative_to(src).as_posix(): p
            for p in sorted(src.rglob("*"))
            if p.is_file()
        }
        checksums = {rel: sha256_file(p) for rel, p in staged.items()}
        rec = RemoteJobRecord(
            local_id=lid,
            profile_name=profile.name,
            staged_checksums=checksums,
        )
        sid = self.adapter.submit(lid, staged)
        rec.scheduler_id = sid
        rec.status = "queued"
        self.jobs[lid] = rec
        self._save()
        return rec

    def reconcile(self, local_id: str) -> RemoteJobRecord:
        rec = self.jobs[local_id]
        if not rec.scheduler_id:
            rec.status = "unknown"
            return rec
        status, artifacts = self.adapter.query(rec.scheduler_id)
        rec.status = status
        if artifacts:
            rec.remote_artifacts = artifacts
        self._save()
        return rec

    def download_artifact(
        self, local_id: str, rel_path: str, dest_dir: str | Path
    ) -> Path:
        """Resume any partial local file and verify its SHA-256 against the remote manifest."""
        rec = self.reconcile(local_id)
        if not rec.scheduler_id:
            raise RuntimeError("job has no scheduler_id")
        target = Path(dest_dir) / rel_path
        target.parent.mkdir(parents=True, exist_ok=True)
        offset = target.stat().st_size if target.is_file() else 0
        chunk = self.adapter.fetch_range(rec.scheduler_id, rel_path, offset=offset)
        with open(target, "ab") as fh:
            fh.write(chunk)
        expected = rec.remote_artifacts.get(rel_path)
        actual = sha256_file(target)
        if expected and actual != expected:
            raise ValueError(
                f"checksum mismatch after resuming {rel_path!r}: expected {expected}, got {actual}"
            )
        if rel_path not in rec.downloaded_files:
            rec.downloaded_files.append(rel_path)
        self._save()
        return target

    def _save(self) -> None:
        atomic_write_text(
            self._state_file,
            json.dumps({k: v.to_dict() for k, v in self.jobs.items()}, indent=2) + "\n",
        )

    def _load(self) -> None:
        if not self._state_file.is_file():
            return
        try:
            raw = json.loads(self._state_file.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return
        for k, v in raw.items():
            self.jobs[k] = RemoteJobRecord.from_dict(v)
