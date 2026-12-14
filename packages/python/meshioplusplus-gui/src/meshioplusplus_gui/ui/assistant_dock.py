"""Embedded AI / MCP assistant dock with previewable, replayable commands (19.4.2)."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Callable, Optional

from PySide6.QtWidgets import (
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from ..diagnostics import diagnose_mesh
from ..quality import BUILTIN_PROFILES, review_quality
from ..session import Session


@dataclass
class AssistantProposal:
    """Previewable recommendation produced by the embedded MCP/session assistant."""

    prompt: str
    explanation: str
    commands: list[str] = field(default_factory=list)
    mcp_tools_referenced: list[str] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)


def _available_mcp_tool_names() -> list[str]:
    try:
        from meshioplusplus.mcp import _tools

        return sorted(
            name[5:]
            for name in dir(_tools)
            if name.startswith("tool_") and callable(getattr(_tools, name))
        )
    except Exception:
        return []


def propose_for_prompt(session: Session, prompt: str) -> AssistantProposal:
    """Analyze ``session`` and synthesize previewable Python commands for ``prompt``."""
    text = prompt.strip()
    low = text.lower()
    doc = session.document()
    mcp_tools = set(_available_mcp_tool_names())

    diag_summary: dict[str, Any] = {}
    commands: list[str] = []
    tools_used: list[str] = []
    notes: list[str] = []

    if doc is None:
        return AssistantProposal(
            prompt=text,
            explanation="No active document is loaded. Open a mesh first with session.open('<path>').",
            commands=[],
            mcp_tools_referenced=[],
        )

    n_pts = len(doc.mesh.points)
    n_cells = sum(len(b) for b in doc.mesh.cells)
    diag_summary["document"] = doc.name
    diag_summary["points"] = n_pts
    diag_summary["cells"] = n_cells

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
        notes.append(
            f"Active mesh {doc.name!r} ({n_pts} pts, {n_cells} cells): "
            f"quality={'PASS' if qrev.passed else f'FAIL ({len(qrev.failures)} issues)'}, "
            f"{len(drep.findings)} diagnostic finding group(s)."
        )
        if "compute_quality" in mcp_tools:
            tools_used.append("compute_quality")

    if any(k in low for k in ("clean", "repair", "stitch", "weld", "sliver", "fix")):
        commands.append("session.apply('clean', weld=True)")
        if "clean" in mcp_tools:
            tools_used.append("clean")
        notes.append(
            "Proposed vertex welding and degenerate cleanup via clean(weld=True)."
        )

    if "smooth" in low:
        m = re.search(r"(\d+)\s*iter", low)
        iters = int(m.group(1)) if m else 5
        commands.append(f"session.apply('smooth', iterations={iters})")
        if "smooth" in mcp_tools:
            tools_used.append("smooth")
        notes.append(f"Proposed mesh smoothing ({iters} iterations).")

    if "surface" in low or "skin" in low:
        op = "extract_skin" if "skin" in low else "extract_surface"
        commands.append(f"session.apply({op!r}, as_new={f'{doc.name}_{op}'!r})")
        if op in mcp_tools:
            tools_used.append(op)
        notes.append(f"Proposed boundary extraction via {op}.")

    if "flip" in low or "normal" in low:
        commands.append("session.apply('flip_normals')")
        if "flip_normals" in mcp_tools:
            tools_used.append("flip_normals")
        notes.append("Proposed normal orientation flip.")

    if not notes:
        notes.append(
            f"Active mesh {doc.name!r} has {n_pts} points and {n_cells} cells. "
            f"{len(mcp_tools)} MCP tools are available; ask to inspect quality, clean/repair, "
            "smooth, extract surface/skin, or flip normals."
        )

    return AssistantProposal(
        prompt=text,
        explanation=" ".join(notes),
        commands=commands,
        mcp_tools_referenced=sorted(set(tools_used)),
        diagnostics=diag_summary,
    )


class AssistantDock(QDockWidget):
    """Chat-style MCP assistant dock that previews commands before executing them on Session."""

    def __init__(
        self,
        session: Session,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("AI / MCP Assistant", parent)
        self.setObjectName("assistantDock")
        self.session = session
        self._on_render = on_render
        self.last_proposal: Optional[AssistantProposal] = None

        body = QWidget(self)
        root = QVBoxLayout(body)

        self.transcript = QPlainTextEdit()
        self.transcript.setReadOnly(True)
        self.transcript.setPlaceholderText(
            "Ask about mesh quality, defects, or operations (e.g. 'check quality and clean slivers')."
        )
        root.addWidget(self.transcript, 2)

        root.addWidget(
            QLabel("Proposed replayable Python commands (preview before apply):")
        )
        self.preview_box = QPlainTextEdit()
        self.preview_box.setMaximumHeight(90)
        root.addWidget(self.preview_box, 1)

        input_row = QHBoxLayout()
        self.prompt_edit = QLineEdit()
        self.prompt_edit.setPlaceholderText("Describe a mesh task…")
        self.prompt_edit.returnPressed.connect(self.ask_from_ui)
        self.ask_btn = QPushButton("Ask")
        self.ask_btn.clicked.connect(self.ask_from_ui)
        self.apply_btn = QPushButton("Apply Proposed")
        self.apply_btn.setEnabled(False)
        self.apply_btn.clicked.connect(self.apply_proposed)
        input_row.addWidget(self.prompt_edit, 1)
        input_row.addWidget(self.ask_btn)
        input_row.addWidget(self.apply_btn)
        root.addLayout(input_row)

        self.setWidget(body)

    def ask(self, prompt: str) -> AssistantProposal:
        proposal = propose_for_prompt(self.session, prompt)
        self.last_proposal = proposal
        self.transcript.appendPlainText(f"> {proposal.prompt}")
        self.transcript.appendPlainText(proposal.explanation)
        if proposal.mcp_tools_referenced:
            self.transcript.appendPlainText(
                f"  [MCP tools: {', '.join(proposal.mcp_tools_referenced)}]"
            )
        self.preview_box.setPlainText("\n".join(proposal.commands))
        self.apply_btn.setEnabled(bool(proposal.commands))
        return proposal

    def ask_from_ui(self) -> Optional[AssistantProposal]:
        text = self.prompt_edit.text().strip()
        if not text:
            return None
        self.prompt_edit.clear()
        return self.ask(text)

    def apply_proposed(self) -> int:
        """Execute the previewed commands in the session namespace so they log & undo cleanly."""
        lines = [
            ln.strip()
            for ln in self.preview_box.toPlainText().splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        ]
        if not lines:
            return 0
        ns = self.session.namespace
        executed = 0
        for line in lines:
            exec(compile(line, "<assistant>", "exec"), ns, ns)
            self.session.log.append(line)
            executed += 1
        self.transcript.appendPlainText(f"Applied {executed} command(s).")
        self.apply_btn.setEnabled(False)
        if self._on_render is not None:
            self._on_render()
        return executed
