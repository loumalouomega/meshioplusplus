"""What the assistant may do and is told, with no Qt: the session methods it may
call, the summary of the session, and the offline rules.

Nothing is run here. :func:`check_command` admits a line only if it is one call
of an allowed session method (no file, project, macro or CLI access) whose
arguments are plain literals, and whose operation, for ``session.apply`` and
``session.preview_operation``, is one the forms offer. The window runs an
admitted line through the logged command path once the user allowed it, so it
is undoable and replays from the session history like any other action.

The conversation with a model is :mod:`.chat`. It gets :func:`mesh_context`
with each question (names, sizes, cell types, field, region and selection-set
names, the problem's items: never coordinates or field values).
"""

from __future__ import annotations

import ast
import re
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any

from .diagnostics import diagnose_mesh
from .quality import BUILTIN_PROFILES, review_quality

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
    """A question a model could not answer (no credentials, no network)."""


@dataclass
class AssistantProposal:
    """A previewable answer: an explanation and the ``session.*`` lines to run."""

    prompt: str
    explanation: str
    commands: list[str] = field(default_factory=list)
    mcp_tools_referenced: list[str] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)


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
            "extract surface or skin, flip normals. Pick a model for anything else."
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
