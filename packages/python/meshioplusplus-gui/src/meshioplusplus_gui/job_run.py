"""A dependency-aware run of stages with blocking, retry and recovery
(roadmap 20.31).  No Qt."""

from __future__ import annotations

from .job_graph import load_queue_state, order, parse_jobs, save_queue_state


class Orchestrator:
    """``runner(name)`` starts a stage and returns ``True`` on success."""

    def __init__(self, text: str, runner=None):
        self.jobs = order(parse_jobs(text))
        self.runner = runner or (lambda name: True)
        self.status = {j["name"]: "waiting" for j in self.jobs}
        self.launches: dict = {j["name"]: 0 for j in self.jobs}

    def held(self) -> dict:
        """Why each unfinished job waits."""
        out = {}
        for j in self.jobs:
            if self.status[j["name"]] in ("waiting", "blocked"):
                bad = [d for d in j["needs"] if self.status[d] == "failed"]
                todo = [d for d in j["needs"] if self.status[d] != "complete"]
                if bad:
                    out[j["name"]] = "blocked by failed " + ", ".join(bad)
                elif todo:
                    out[j["name"]] = "waits for " + ", ".join(todo)
        return out

    def run(self) -> dict:
        """Run everything that can; independent work continues after a failure."""
        progress = True
        while progress:
            progress = False
            for j in self.jobs:
                name = j["name"]
                if self.status[name] not in ("waiting", "blocked"):
                    continue
                if any(self.status[d] != "complete" for d in j["needs"]):
                    bad = any(
                        self.status[d] in ("failed", "blocked") for d in j["needs"]
                    )
                    self.status[name] = "blocked" if bad else "waiting"
                    continue
                self.launches[name] += 1
                self.status[name] = "complete" if self.runner(name) else "failed"
                progress = True
        return dict(self.status)

    def retry(self, name: str) -> dict:
        if self.status.get(name) != "failed":
            raise ValueError(f"{name!r} did not fail")
        self.status[name] = "waiting"
        for j, state in list(self.status.items()):
            if state == "blocked":
                self.status[j] = "waiting"
        return self.run()

    def save(self, path, external=None):
        return save_queue_state(path, self.status, {"external": external or {}})

    def restore(self, path, confirm=None) -> list:
        """Reload; a running job is resumed only if ``confirm(name, id)`` says
        the external id is the same job."""
        state = load_queue_state(path)
        external = state["metadata"].get("external", {})
        lost = []
        for name, value in state["statuses"].items():
            if value == "running" and not (
                confirm and confirm(name, external.get(name))
            ):
                value = "failed"
                lost.append(name)
            if name in self.status:
                self.status[name] = value
        return lost
