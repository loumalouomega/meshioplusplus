"""The assistant's engines, with no Qt: an offline rule matcher and an
optional Claude backend, both proposing ``session.*`` lines to preview.

Nothing either engine proposes runs by itself. :func:`check_command` admits a
line only if it is one call of an allowed session method (no file, project,
macro or CLI access) whose arguments are plain literals, and whose operation,
for ``session.apply`` and ``session.preview_operation``, is one the forms
offer. The window then runs each admitted line through the logged command path,
so an applied proposal is undoable and replays from the session history like
any other action.

The Claude backend needs the ``anthropic`` package (``pip install
"meshioplusplus-gui[assistant]"``) and credentials: ``ant auth login`` or
``ANTHROPIC_API_KEY``. It sends a summary of the open documents (names, sizes,
cell types, field, region and selection-set names, the problem's items: never
coordinates or field values) with each question.
"""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import re
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any, Optional

from .diagnostics import diagnose_mesh
from .quality import BUILTIN_PROFILES, review_quality

#: Model the Claude backend asks; ``MESHIOPLUSPLUS_GUI_ASSISTANT_MODEL`` overrides it.
DEFAULT_MODEL = "claude-opus-5-5"

#: Session methods a proposal may call: they change documents, views,
#: selections or the problem in memory, all undoable or harmless. Reading or
#: writing files, projects, macros, the CLI and arbitrary code are left out.
ALLOWED_METHODS = frozenset(
    {
        "activate",
        "add_condition",
        "add_dimension",
        "add_material",
        "apply",
        "apply_preview",
        "assign_section",
        "boundary_layer",
        "calculate_field",
        "cancel_preview",
        "checkpoint",
        "clear_probes",
        "clear_selection",
        "color_by",
        "combine_selections",
        "compare_documents",
        "define_selection",
        "delete_selection",
        "mesh_surface",
        "mesh_volume",
        "new_problem",
        "preflight",
        "preview_operation",
        "probe",
        "promote_selection_to_region",
        "recall_camera",
        "redo",
        "reduce_field",
        "remove_problem_item",
        "review_quality",
        "select",
        "set_step",
        "set_view",
        "show_layers",
        "store_camera",
        "undo",
    }
)

#: Methods whose first argument names a ``meshioplusplus`` operation.
_OPERATION_METHODS = ("apply", "preview_operation")

#: Parameter names that make an operation touch the file system.
_FILE_PARAMS = ("path", "filename", "file", "directory")


class AssistantError(RuntimeError):
    """A question the backend could not answer (no credentials, no network)."""


@dataclass
class AssistantProposal:
    """A previewable answer: an explanation and the ``session.*`` lines to run."""

    prompt: str
    explanation: str
    commands: list[str] = field(default_factory=list)
    mcp_tools_referenced: list[str] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    #: Lines the engine proposed that :func:`check_command` refused, with why.
    rejected: list[str] = field(default_factory=list)
    #: Which engine answered: ``"rules"`` or the model that served the answer.
    backend: str = "rules"


@lru_cache(maxsize=1)
def assistant_operations() -> dict[str, str]:
    """Operations a proposal may run, by name, with their one-line summaries:
    the forms' catalogue less any operation that takes a file path."""
    from .operations import catalogue

    return {
        name: spec.summary
        for name, spec in catalogue().items()
        if not any(p.name in _FILE_PARAMS for p in spec.params)
    }


def check_command(code: str) -> str:
    """Return ``code`` if it is one allowed ``session.<method>(literal, ...)``
    call; raise :class:`ValueError` saying why not otherwise."""
    text = code.strip()
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"not a Python expression: {exc.msg}") from None
    call = tree.body
    if not (
        isinstance(call, ast.Call)
        and isinstance(call.func, ast.Attribute)
        and isinstance(call.func.value, ast.Name)
        and call.func.value.id == "session"
    ):
        raise ValueError("only session.<method>(...) calls can be applied")
    method = call.func.attr
    if method not in ALLOWED_METHODS:
        raise ValueError(f"session.{method} is not one the assistant may call")
    values = []
    for node in call.args:
        if isinstance(node, ast.Starred):
            raise ValueError("*args are not allowed")
        values.append(_literal(node))
    for keyword in call.keywords:
        if keyword.arg is None:
            raise ValueError("**kwargs are not allowed")
        _literal(keyword.value)
    if method in _OPERATION_METHODS:
        if not values or not isinstance(values[0], str):
            raise ValueError(f"session.{method} needs an operation name first")
        if values[0] not in assistant_operations():
            raise ValueError(f"{values[0]!r} is not an operation the assistant may run")
    return text


def _literal(node):
    try:
        return ast.literal_eval(node)
    except (ValueError, SyntaxError, TypeError):
        raise ValueError(
            f"argument {ast.unparse(node)!r} is not a plain literal"
        ) from None


def mcp_tool_names() -> list[str]:
    """Names of the ``meshioplusplus.mcp`` tools (empty without the MCP extra)."""
    try:
        from meshioplusplus.mcp import _tools
    except ImportError:
        return []
    return sorted(
        name[5:]
        for name in dir(_tools)
        if name.startswith("tool_") and callable(getattr(_tools, name))
    )


def _referenced_operations(commands: list[str]) -> list[str]:
    """The operations ``commands`` run that are also MCP tools."""
    tools = set(mcp_tool_names())
    used = set()
    for line in commands:
        match = re.match(r"session\.(?:apply|preview_operation)\(\s*['\"](\w+)", line)
        if match and match.group(1) in tools:
            used.add(match.group(1))
    return sorted(used)


# -- context -----------------------------------------------------------------------
def mesh_context(session) -> dict[str, Any]:
    """What the assistant is told about the session: names, sizes and kinds,
    never coordinates or field values. Call it on the thread that owns the
    session."""
    documents = []
    for name, doc in session.documents.items():
        mesh = doc.mesh
        documents.append(
            {
                "name": name,
                "points": int(len(mesh.points)),
                "dimension": int(mesh.points.shape[1]) if len(mesh.points) else 0,
                "cell_blocks": [
                    {"type": b.type, "cells": int(len(b))} for b in mesh.cells
                ],
                "point_data": sorted(mesh.point_data),
                "cell_data": sorted(mesh.cell_data),
                "regions": session.region_names(name),
                "visible": bool(doc.view.visible),
                "time_steps": len(doc.series) if doc.series is not None else 0,
            }
        )
    context: dict[str, Any] = {
        "active_document": session.active,
        "documents": documents,
        "selection_sets": {
            name: {"target": sel.target, "mode": sel.mode, "query": sel.query}
            for name, sel in session.selection_sets.items()
        },
    }
    problem = getattr(session, "problem", None)
    if problem is not None:
        context["problem"] = {
            "name": problem.name,
            "problem_type": problem.problem_type,
            "materials": sorted(problem.materials),
            "sections": [
                {"region": s.region, "material": s.material} for s in problem.sections
            ],
            "conditions": [c.name for c in problem.conditions],
        }
    return context


# -- offline rules -------------------------------------------------------------------
def propose_with_rules(session, prompt: str) -> AssistantProposal:
    """The offline engine: keyword matching, no AI. It recognises asks to check
    quality, clean or repair, smooth, extract a surface or skin, and flip
    normals."""
    text = prompt.strip()
    low = text.lower()
    doc = session.document()
    mcp_tools = set(mcp_tool_names())

    diag_summary: dict[str, Any] = {}
    commands: list[str] = []
    notes: list[str] = []

    if doc is None:
        return AssistantProposal(
            prompt=text,
            explanation="No document is open. Open a mesh first (File > Open).",
        )

    n_pts = len(doc.mesh.points)
    n_cells = sum(len(b) for b in doc.mesh.cells)
    diag_summary.update(document=doc.name, points=n_pts, cells=n_cells)

    if any(
        k in low for k in ("diagnos", "quality", "sliver", "check", "inspect", "defect")
    ):
        qrev = review_quality(doc.mesh, profile=BUILTIN_PROFILES["structural"])
        drep = diagnose_mesh(doc.mesh)
        diag_summary["quality_passed"] = qrev.passed
        diag_summary["quality_failures"] = len(qrev.failures)
        diag_summary["diagnostic_findings"] = [
            {"kind": f.kind, "count": f.count, "severity": f.severity}
            for f in drep.findings
        ]
        verdict = "PASS" if qrev.passed else f"FAIL ({len(qrev.failures)} issues)"
        notes.append(
            f"Active mesh {doc.name!r} ({n_pts} pts, {n_cells} cells): "
            f"quality={verdict}, {len(drep.findings)} diagnostic finding group(s)."
        )

    if any(k in low for k in ("clean", "repair", "stitch", "weld", "sliver", "fix")):
        commands.append("session.apply('clean', weld=True)")
        notes.append(
            "Proposed vertex welding and degenerate cleanup: clean(weld=True)."
        )

    if "smooth" in low:
        m = re.search(r"(\d+)\s*iter", low)
        iters = int(m.group(1)) if m else 5
        commands.append(f"session.apply('smooth', iterations={iters})")
        notes.append(f"Proposed mesh smoothing ({iters} iterations).")

    if "surface" in low or "skin" in low:
        op = "extract_skin" if "skin" in low else "extract_surface"
        commands.append(f"session.apply({op!r}, as_new={f'{doc.name}_{op}'!r})")
        notes.append(f"Proposed boundary extraction with {op}.")

    if "flip" in low or "normal" in low:
        commands.append("session.apply('flip_normals')")
        notes.append("Proposed flipping the cell orientation.")

    if not notes:
        notes.append(
            f"Active mesh {doc.name!r} has {n_pts} points and {n_cells} cells. "
            "The offline rules recognise: check quality, clean or repair, smooth, "
            "extract surface or skin, flip normals. Switch to Claude for anything else."
        )

    return AssistantProposal(
        prompt=text,
        explanation=" ".join(notes),
        commands=commands,
        mcp_tools_referenced=sorted(
            {op for op in _referenced_operations(commands) if op in mcp_tools}
        ),
        diagnostics=diag_summary,
    )


# -- Claude ------------------------------------------------------------------------
_SCHEMA = {
    "type": "object",
    "properties": {
        "explanation": {
            "type": "string",
            "description": "What you found and what the commands will do, for the user.",
        },
        "commands": {
            "type": "array",
            "items": {"type": "string"},
            "description": "session.<method>(...) lines, one call each, in order.",
        },
    },
    "required": ["explanation", "commands"],
    "additionalProperties": False,
}

_SYSTEM = """\
You are the assistant inside the meshio++ desktop GUI, a viewer and editor for \
scientific meshes. The user asks about the meshes open in their session; you \
answer by explaining and, when the ask needs it, proposing Python lines that \
call the GUI's `session` object. The user previews your lines, may edit them, \
and applies them; each applied line is logged and undoable.

Each user turn starts with a JSON summary of the session (documents with their \
sizes, cell types, data field names, region names; selection sets; the problem \
definition). It never contains coordinates or values: when an answer depends on \
them, propose a line that computes them (for example session.review_quality() \
or session.reduce_field(...)) and say so.

Rules for `commands`:
- One call per line, of the form session.<method>(...), with only literal \
arguments (strings, numbers, booleans, None, lists, tuples, dicts). No other \
code, no variables, no imports.
- Allowed methods: {methods}. Anything else is refused when the user applies it.
- session.apply('<operation>', *args, document=None, as_new=None, **kwargs) runs \
meshioplusplus.<operation>(mesh, *args, **kwargs) on the active document (or \
`document`); a returned mesh replaces it, or becomes a new document named \
`as_new`. session.preview_operation(...) takes the same arguments and shows the \
result before session.apply_preview() keeps it.
- Selection sets: session.define_selection(name, target='element'|'node', \
mode='fixed', ids=[...]) or mode='query' with query={{'kind': K, ...}}, K one \
of bbox (bbox=[xmin, ymin, zmin, xmax, ymax, zmax]), field_range (field, lo, \
hi), material (material, field), region (name), block (index or cell_type), \
connected (seed), adjacent_ring (seeds, rings), feature_angle (seed, \
angle_deg). session.combine_selections(name, a, b, op='union'|'intersection'|\
'subtract'|'invert'); session.promote_selection_to_region(name) makes an \
element set a region.
- Problem setup: session.new_problem(name), session.add_material(name, \
{{'E': 2.1e11, 'nu': 0.3}}), session.assign_section(region, material), \
session.add_condition(name, kind, region, value), session.preflight().
- Use only operations from the list below, with parameters you are sure of. \
When unsure, or when the ask needs nothing run, return no commands and explain.
- Leave `commands` empty for questions that only need an answer.

Operations (name: summary):
{operations}
"""


def _system_prompt() -> str:
    operations = "\n".join(
        f"- {name}: {summary}" for name, summary in assistant_operations().items()
    )
    return _SYSTEM.format(
        methods=", ".join(sorted(ALLOWED_METHODS)), operations=operations
    )


def claude_available() -> bool:
    """Whether the ``anthropic`` package is installed."""
    return importlib.util.find_spec("anthropic") is not None


class ClaudeAssistant:
    """Ask Claude for a proposal. Keeps the conversation, so follow-up questions
    see earlier answers; :meth:`reset` starts a new one."""

    def __init__(
        self, model: Optional[str] = None, client=None, effort: str = "medium"
    ):
        self.model = model or os.environ.get(
            "MESHIOPLUSPLUS_GUI_ASSISTANT_MODEL", DEFAULT_MODEL
        )
        self.effort = effort
        self._client = client
        self.messages: list[dict] = []

    def reset(self) -> None:
        self.messages = []

    def _get_client(self):
        if self._client is None:
            import anthropic

            try:
                self._client = anthropic.Anthropic()
            except anthropic.AnthropicError as exc:
                raise AssistantError(_SIGN_IN + f" ({exc})") from None
        return self._client

    def propose(self, context: dict[str, Any], prompt: str) -> AssistantProposal:
        """Ask about ``prompt`` given the session summary ``context`` (from
        :func:`mesh_context`). Safe to call off the GUI thread."""
        import anthropic

        client = self._get_client()
        question = {
            "role": "user",
            "content": (
                f"Session:\n```json\n{json.dumps(context, default=str)}\n```\n\n"
                f"{prompt.strip()}"
            ),
        }
        try:
            response = client.beta.messages.create(
                model=self.model,
                max_tokens=16000,
                # A declined request is retried on the model the API picks for
                # the refusal's category, inside the same call.
                betas=["server-side-fallback-2026-07-01"],
                fallbacks="default",
                system=[
                    {
                        "type": "text",
                        "text": _system_prompt(),
                        "cache_control": {"type": "ephemeral"},
                    }
                ],
                messages=[*self.messages, question],
                output_config={
                    "effort": self.effort,
                    "format": {"type": "json_schema", "schema": _SCHEMA},
                },
            )
        except anthropic.AuthenticationError:
            raise AssistantError(_SIGN_IN) from None
        except anthropic.PermissionDeniedError as exc:
            raise AssistantError(
                f"Claude refused the credentials: {exc.message}"
            ) from None
        except anthropic.RateLimitError:
            raise AssistantError("Claude is rate limited; try again shortly.") from None
        except anthropic.APIStatusError as exc:
            raise AssistantError(
                f"Claude API error {exc.status_code}: {exc.message}"
            ) from None
        except anthropic.APIConnectionError:
            raise AssistantError("Could not reach the Claude API (network).") from None

        served_by = getattr(response, "model", self.model)
        if response.stop_reason == "refusal":
            # A declined turn is not kept, so the next question starts clean.
            return AssistantProposal(
                prompt=prompt,
                explanation="Claude declined to answer this request.",
                backend=served_by,
            )
        if response.stop_reason == "max_tokens":
            raise AssistantError(
                "Claude's answer was cut off; ask a narrower question."
            )
        texts = [b.text for b in response.content if getattr(b, "type", "") == "text"]
        try:
            answer = json.loads(texts[-1])
        except (IndexError, json.JSONDecodeError) as exc:
            raise AssistantError(f"Claude's answer was not readable: {exc}") from None
        # Keep the turn as the API returned it, thinking blocks included.
        self.messages += [question, {"role": "assistant", "content": response.content}]

        commands, rejected = [], []
        for line in answer.get("commands", []):
            try:
                commands.append(check_command(line))
            except ValueError as exc:
                rejected.append(f"{line}  # refused: {exc}")
        return AssistantProposal(
            prompt=prompt,
            explanation=str(answer.get("explanation", "")),
            commands=commands,
            mcp_tools_referenced=_referenced_operations(commands),
            diagnostics={"document": context.get("active_document")},
            rejected=rejected,
            backend=served_by,
        )


_SIGN_IN = (
    "Claude needs credentials: run `ant auth login` in a terminal, or set "
    "ANTHROPIC_API_KEY, then ask again."
)
