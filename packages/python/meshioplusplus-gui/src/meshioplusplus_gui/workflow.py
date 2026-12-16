"""Parameterised workflows promoted from the command log (no Qt)."""

from __future__ import annotations

import copy
import hashlib
import re
from dataclasses import dataclass, field

import numpy as np

# Calls that wait for a person: a recipe cannot run them unattended unless a
# saved selection is bound in their place.
INTERACTIVE = ("select(", "pick", "query_at", "set_pick_mode")


def mesh_digest(mesh) -> str:
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(mesh.points, dtype=float).tobytes())
    for block in mesh.cells:
        h.update(block.type.encode())
        try:
            h.update(np.ascontiguousarray(block.data).tobytes())
        except (TypeError, ValueError):
            h.update(repr(block.data).encode())
    return h.hexdigest()[:16]


@dataclass
class Step:
    template: str
    needs_pick: bool = False
    check: str = ""  # optional name of a declared check (see Workflow.checks)


@dataclass
class Workflow:
    """Steps with ``{role}`` placeholders for document names. ``checks`` maps
    a name to ``fn(session, document) -> bool``; a failing check stops that
    input's branch."""

    steps: list = field(default_factory=list)
    roles: dict = field(default_factory=dict)  # role -> recorded document name
    checks: dict = field(default_factory=dict)

    @classmethod
    def from_log(cls, log, indices=None, documents=()):
        """Promote log lines. Quoted recorded document names become roles."""
        lines = list(log) if indices is None else [log[i] for i in indices]
        roles = {f"doc{k + 1}": name for k, name in enumerate(documents)}
        steps = []
        for line in lines:
            text = line.replace("{", "{{").replace("}", "}}")
            for role, name in roles.items():
                text = re.sub(
                    rf"(['\"]){re.escape(name)}\1",
                    lambda m, r=role: f"{m[1]}{{{r}}}{m[1]}",
                    text,
                )
            steps.append(Step(text, any(k in line for k in INTERACTIVE)))
        return cls(steps, roles)

    def resolve(self, bindings=None):
        """Code per step with roles filled (defaults to the recorded names)."""
        values = {**self.roles, **(bindings or {})}
        return [s.template.format(**values) for s in self.steps]

    def dry_run(self, bindings=None):
        """Resolved order, interactive steps and a rough cost (step count)."""
        return dict(
            order=self.resolve(bindings),
            interactive=[i for i, s in enumerate(self.steps) if s.needs_pick],
            cost=len(self.steps),
        )

    def validate(self, available_roles=None):
        """Problems found without running: unbound roles, interactive steps."""
        out = []
        for i, s in enumerate(self.steps):
            if s.needs_pick:
                out.append(
                    f"step {i + 1} needs an interactive pick; bind a saved selection"
                )
            for role in re.findall(r"\{(\w+)\}", s.template):
                if role not in self.roles and role not in (available_roles or ()):
                    out.append(f"step {i + 1} uses unbound role {role!r}")
        return out


class StepCache:
    """Deterministic steps cached by code, input digest and provider version."""

    def __init__(self):
        self._store = {}
        self.hits = self.misses = 0

    def key(self, code, digest, version=""):
        return (code, digest, version)

    def get(self, key):
        if key in self._store:
            self.hits += 1
            return copy.deepcopy(self._store[key])
        self.misses += 1
        return None

    def put(self, key, mesh):
        self._store[key] = copy.deepcopy(mesh)

    def invalid_reason(self, code, digest, version=""):
        """Why a step would rerun: unseen code, new input or new provider."""
        if self.key(code, digest, version) in self._store:
            return None
        if any(k[0] == code and k[1] == digest for k in self._store):
            return "provider version changed"
        if any(k[0] == code for k in self._store):
            return "input changed"
        return "not cached"


def run(
    workflow,
    fixtures,
    make_session,
    load,
    *,
    cache=None,
    bindings=None,
    version="",
    policy="stop",
):
    """Replay on every fixture; one failure never stops the others.

    ``load(session, fixture)`` adds the input and returns the document name,
    ``policy`` is ``"stop"`` (a failing step ends that fixture) or
    ``"continue"``. Returns ``{fixture: dict(status, ran, cached, error)}``."""
    cache = cache if cache is not None else StepCache()
    report = {}
    for fixture in fixtures:
        session = make_session()
        info = dict(status="ok", ran=0, cached=0, error=None)
        report[fixture] = info
        try:
            name = load(session, fixture)
            codes = workflow.resolve({**(bindings or {}), "input": name})
        except Exception as exc:
            info.update(status="failed", error=f"load: {exc}")
            continue
        for step, code in zip(workflow.steps, codes):
            doc = session.document()
            key = cache.key(code, mesh_digest(doc.mesh), version)
            hit = cache.get(key)
            try:
                if hit is not None:
                    session.namespace["mesh"] = hit
                    session.adopt_namespace_mesh()
                    info["cached"] += 1
                else:
                    session.execute(code, record=False)
                    cache.put(key, session.document().mesh)
                    info["ran"] += 1
                if step.check and not workflow.checks[step.check](
                    session, session.document()
                ):
                    raise RuntimeError(f"check {step.check!r} failed")
            except Exception as exc:
                info.update(status="failed", error=str(exc))
                if policy == "stop":
                    break
    return report


def recipe(workflow, fixtures, bindings=None):
    """A headless script for the supported subset plus the steps that still
    need the desktop."""
    codes = workflow.resolve(bindings)
    desktop = [i + 1 for i, s in enumerate(workflow.steps) if s.needs_pick]
    lines = [
        "import meshioplusplus as mio",
        "from meshioplusplus_gui.session import Session",
        "",
        f"FIXTURES = {list(map(str, fixtures))!r}",
        "for path in FIXTURES:",
        "    session = Session()",
        "    session.add(mio.read(path), 'input')",
    ]
    for i, code in enumerate(codes):
        if i + 1 in desktop:
            lines.append(f"    # step {i + 1} needs the desktop: {code!r}")
        else:
            lines.extend("    " + c for c in code.splitlines())
    return "\n".join(lines) + "\n", desktop
