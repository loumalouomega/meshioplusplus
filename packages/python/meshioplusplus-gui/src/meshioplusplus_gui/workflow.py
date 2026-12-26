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


INPUT_TYPES = ("surface", "volume", "points")


def input_problem(mesh, kind):
    """Why ``mesh`` is not a ``kind`` input (``surface``: triangle or quad
    cells only, ``volume``: some 3-D cells, ``points``: no cells at all), or
    ``None`` when it is. An empty ``kind`` accepts anything."""
    if not kind:
        return None
    if kind not in INPUT_TYPES:
        raise ValueError(f"input type must be one of {', '.join(INPUT_TYPES)}")
    dims = {b.dim for b in mesh.cells if len(b.data)}
    top = max(dims) if dims else 0
    if kind == "surface" and top != 2:
        return f"a surface mesh is needed (highest cell dimension is {top})"
    if kind == "volume" and top != 3:
        return f"a volume mesh is needed (highest cell dimension is {top})"
    if kind == "points" and dims:
        return "a point cloud is needed, but the input has cells"
    return None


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


def result_digest(mesh):
    """Geometry, connectivity and result arrays at their stored precision."""

    digest = hashlib.sha256(mesh_digest(mesh).encode())
    for group, fields in enumerate((mesh.point_data, mesh.cell_data)):
        digest.update(str(group).encode())
        for name, data in sorted(fields.items()):
            digest.update(name.encode())
            blocks = data if isinstance(data, list) else [data]
            for values in blocks:
                array = np.ascontiguousarray(values)
                digest.update(str((array.dtype, array.shape)).encode())
                digest.update(
                    repr(array.tolist()).encode()
                    if array.dtype.hasobject
                    else array.tobytes()
                )
    return digest.hexdigest()


@dataclass
class Step:
    template: str
    needs_pick: bool = False
    check: str = ""  # optional name of a declared check (see Workflow.checks)
    each: bool = False  # run once per part, with ``{part}`` the document name
    result_type: str = ""  # kind the active mesh must have after this step


@dataclass
class Workflow:
    """Steps with ``{role}`` placeholders for document names. ``checks`` maps
    a name to ``fn(session, document) -> bool``; a failing check stops that
    input's branch."""

    steps: list = field(default_factory=list)
    roles: dict = field(default_factory=dict)  # role -> recorded document name
    checks: dict = field(default_factory=dict)
    input_type: str = ""  # "", "surface", "volume" or "points": what an input must be
    output_type: str = ""  # the same kinds, required of the result after the last step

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

    def expand(self, step, bindings=None, parts=()):
        """The code lines of one step: a single line, or for a per-part step
        (``each``) one per name in ``parts`` with ``{part}`` filled in."""
        values = {**self.roles, **(bindings or {})}
        if not step.each:
            return [step.template.format(**values)]
        return [step.template.format(**values, part=p) for p in parts]

    def resolve(self, bindings=None, parts=()):
        """Code per step with roles filled (defaults to the recorded names);
        a per-part step contributes one line for each of ``parts``."""
        return [c for s in self.steps for c in self.expand(s, bindings, parts)]

    def dry_run(self, bindings=None, parts=()):
        """Resolved order, interactive steps and a rough cost (line count)."""
        order = self.resolve(bindings, parts)
        return dict(
            order=order,
            interactive=[i for i, s in enumerate(self.steps) if s.needs_pick],
            cost=len(order),
        )

    def bind_selection(self, index, cell_ids):
        """Replace the interactive step ``index`` (0-based) by selecting the
        fixed element ids of a saved set, so a replay needs no pick. Raises
        ``ValueError`` for a missing step, one that needs no pick, or ids that
        are not non-negative integers."""
        if not 0 <= index < len(self.steps):
            raise ValueError(f"step {index + 1} does not exist")
        step = self.steps[index]
        if not step.needs_pick:
            raise ValueError(f"step {index + 1} does not need a pick")
        try:
            ids = sorted({int(c) for c in cell_ids})
        except (TypeError, ValueError):
            raise ValueError("a saved selection holds integer ids") from None
        if not ids or ids[0] < 0:
            raise ValueError("a saved selection needs non-negative ids")
        step.template = f"session.select_cells({ids!r})"
        step.needs_pick = False

    def validate(self, available_roles=None):
        """Problems found without running: unbound roles, interactive steps."""
        out = []
        for i, s in enumerate(self.steps):
            if s.needs_pick:
                out.append(
                    f"step {i + 1} needs an interactive pick; bind a saved selection"
                )
            for role in re.findall(r"\{(\w+)\}", s.template):
                if role == "part" and s.each:
                    continue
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


def _writes(code: str) -> bool:
    """Whether a command has an effect outside the mesh, which a cache hit
    would silently skip."""
    return re.search(r"\b(write|save|export)\w*\(", code) is not None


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
            problem = input_problem(session.document(name).mesh, workflow.input_type)
            if problem:
                raise ValueError(problem)
            values = {**(bindings or {}), "input": name}
        except Exception as exc:
            info.update(status="failed", error=f"load: {exc}")
            continue
        for step in workflow.steps:
            try:
                codes = workflow.expand(step, values, list(session.documents))
            except Exception as exc:
                info.update(status="failed", error=str(exc))
                if policy == "stop":
                    break
                continue
            stop = False
            for code in codes:
                doc = session.document()
                key = cache.key(code, mesh_digest(doc.mesh), version)
                hit = cache.get(key)
                try:
                    if hit is not None and not _writes(code):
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
                    wrong = input_problem(session.document().mesh, step.result_type)
                    if wrong:
                        raise RuntimeError(f"result: {wrong}")
                except Exception as exc:
                    info.update(status="failed", error=str(exc))
                    if policy == "stop":
                        stop = True
                        break
            if stop:
                break
        else:
            if workflow.output_type and info["status"] == "ok":
                problem = input_problem(session.document().mesh, workflow.output_type)
                if problem:
                    info.update(status="failed", error=f"output: {problem}")
    return report


def recipe(workflow, fixtures, bindings=None, expected=None):
    """A headless script for the supported subset plus the steps that still
    need the desktop. ``expected`` maps fixtures to :func:`result_digest`
    values that the script asserts."""
    values = {**workflow.roles, **(bindings or {})}
    codes = [
        (
            s.template.format(**values, part="__PART__")
            if s.each
            else s.template.format(**values)
        )
        for s in workflow.steps
    ]
    desktop = [i + 1 for i, s in enumerate(workflow.steps) if s.needs_pick]
    lines = [
        "import meshioplusplus as mio",
        "from meshioplusplus_gui.session import Session",
        "from meshioplusplus_gui.workflow import result_digest",
        "",
        f"FIXTURES = {list(map(str, fixtures))!r}",
        f"EXPECTED = {dict((str(k), v) for k, v in (expected or {}).items())!r}",
        "for path in FIXTURES:",
        "    session = Session()",
        "    session.add(mio.read(path), 'input')",
    ]
    for i, code in enumerate(codes):
        if i + 1 in desktop:
            lines.append(f"    # step {i + 1} needs the desktop: {code!r}")
        elif workflow.steps[i].each:
            lines.append("    for part in list(session.documents):")
            lines.append(f"        exec({code!r}.replace('__PART__', part))")
        else:
            lines.extend("    " + c for c in code.splitlines())
    lines.append("    if path in EXPECTED:")
    lines.append(
        "        assert result_digest(session.document().mesh) == EXPECTED[path], path"
    )
    return "\n".join(lines) + "\n", desktop
