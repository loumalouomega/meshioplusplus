"""The assistant dock: ask in words, preview ``session.*`` lines, apply them.

Two engines answer (see :mod:`..assistant`): Claude, when the ``anthropic``
package is installed and signed in, and the offline rules, a keyword matcher
that needs nothing. The dock says which one answered. Claude is asked on a
worker thread, so the window stays responsive; every line, edited or not, is
checked by :func:`~..assistant.check_command` and run through the window's
logged command path when applied.
"""

from __future__ import annotations

from typing import Callable, Optional

from PySide6.QtCore import QObject, QRunnable, QThreadPool, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from ..assistant import (
    AssistantError,
    AssistantProposal,
    ClaudeAssistant,
    check_command,
    claude_available,
    mcp_tool_names,
    mesh_context,
    propose_with_rules,
)
from ..session import Session

__all__ = [
    "AssistantDock",
    "AssistantProposal",
    "propose_for_prompt",
]

#: The offline engine, under its earlier name.
propose_for_prompt = propose_with_rules
_available_mcp_tool_names = mcp_tool_names

#: Backend keys, as :attr:`AssistantDock.backend` reports them.
CLAUDE, RULES = "claude", "rules"


class _Signals(QObject):
    done = Signal(object)
    failed = Signal(str)


class _Ask(QRunnable):
    def __init__(self, engine: ClaudeAssistant, context: dict, prompt: str):
        super().__init__()
        self.engine, self.context, self.prompt = engine, context, prompt
        self.signals = _Signals()

    def run(self):
        try:
            self.signals.done.emit(self.engine.propose(self.context, self.prompt))
        except AssistantError as exc:
            self.signals.failed.emit(str(exc))
        except Exception as exc:  # surfaced in the transcript, never lost
            self.signals.failed.emit(f"{type(exc).__name__}: {exc}")


def _signed_in_hint() -> bool:
    """Whether credentials are likely set up, to pick the default engine."""
    import os
    from pathlib import Path

    if os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("ANTHROPIC_AUTH_TOKEN"):
        return True
    config = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    return (config / "anthropic").is_dir()


class AssistantDock(QDockWidget):
    """Ask, preview and apply; see the module docstring."""

    def __init__(
        self,
        session: Session,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
        *,
        run: Optional[Callable[[str], None]] = None,
        backend: str = "auto",
        claude: Optional[ClaudeAssistant] = None,
    ):
        super().__init__("Assistant", parent)
        self.setObjectName("assistantDock")
        self.session = session
        self._on_render = on_render
        self._run_command = run
        self.claude = claude or ClaudeAssistant()
        self.last_proposal: Optional[AssistantProposal] = None
        self._pending: Optional[_Ask] = None

        body = QWidget(self)
        root = QVBoxLayout(body)

        engine_row = QHBoxLayout()
        engine_row.addWidget(QLabel("Engine"))
        self.backend_box = QComboBox()
        self.backend_box.addItem(f"Claude ({self.claude.model})", CLAUDE)
        self.backend_box.addItem("Offline rules (keyword matching, no AI)", RULES)
        installed = claude is not None or claude_available()
        if not installed:
            item = self.backend_box.model().item(0)
            item.setEnabled(False)
            item.setToolTip(
                'Install it with pip install "meshioplusplus-gui[assistant]"'
            )
        if backend == "auto":
            backend = CLAUDE if installed and (claude or _signed_in_hint()) else RULES
        self.backend_box.setCurrentIndex(0 if backend == CLAUDE and installed else 1)
        self.backend_box.setToolTip(
            "Claude reads a summary of the open documents (names, sizes, field and "
            "region names; no coordinates or values) with each question. Sign in "
            "with `ant auth login` or set ANTHROPIC_API_KEY."
        )
        self.new_btn = QPushButton("New chat")
        self.new_btn.setToolTip("Forget the conversation so far")
        self.new_btn.clicked.connect(self.new_conversation)
        engine_row.addWidget(self.backend_box, 1)
        engine_row.addWidget(self.new_btn)
        root.addLayout(engine_row)

        self.transcript = QPlainTextEdit()
        self.transcript.setReadOnly(True)
        self.transcript.setPlaceholderText(
            "Ask about the open meshes, e.g. 'check quality and clean slivers', "
            "'select the cells above z = 0.5 and make them a region'."
        )
        root.addWidget(self.transcript, 2)

        root.addWidget(QLabel("Proposed commands (edit, then apply; each is logged):"))
        self.preview_box = QPlainTextEdit()
        self.preview_box.setMaximumHeight(110)
        root.addWidget(self.preview_box, 1)

        input_row = QHBoxLayout()
        self.prompt_edit = QLineEdit()
        self.prompt_edit.setPlaceholderText("Describe a mesh task...")
        self.prompt_edit.returnPressed.connect(self.ask_from_ui)
        self.ask_btn = QPushButton("Ask")
        self.ask_btn.clicked.connect(self.ask_from_ui)
        self.apply_btn = QPushButton("Apply")
        self.apply_btn.setEnabled(False)
        self.apply_btn.clicked.connect(self.apply_proposed)
        input_row.addWidget(self.prompt_edit, 1)
        input_row.addWidget(self.ask_btn)
        input_row.addWidget(self.apply_btn)
        root.addLayout(input_row)

        self.setWidget(body)

    @property
    def backend(self) -> str:
        return self.backend_box.currentData()

    def new_conversation(self) -> None:
        self.claude.reset()
        self.transcript.clear()
        self.preview_box.clear()
        self.apply_btn.setEnabled(False)

    # -- asking -------------------------------------------------------------------
    def ask(self, prompt: str) -> Optional[AssistantProposal]:
        """Ask synchronously (tests, scripts); returns the proposal, or ``None``
        when Claude could not answer (the reason is in the transcript)."""
        self.transcript.appendPlainText(f"> {prompt.strip()}")
        if self.backend == RULES:
            return self._show(propose_with_rules(self.session, prompt))
        try:
            proposal = self.claude.propose(mesh_context(self.session), prompt)
        except AssistantError as exc:
            self._fail(str(exc))
            return None
        return self._show(proposal)

    def ask_from_ui(self) -> None:
        text = self.prompt_edit.text().strip()
        if not text or self._pending is not None:
            return
        self.prompt_edit.clear()
        if self.backend == RULES:
            self.ask(text)
            return
        self.transcript.appendPlainText(f"> {text}")
        self.transcript.appendPlainText("  (asking Claude...)")
        self._set_busy(True)
        job = _Ask(self.claude, mesh_context(self.session), text)
        job.signals.done.connect(self._show)
        job.signals.failed.connect(self._fail)
        self._pending = job
        QThreadPool.globalInstance().start(job)

    def _set_busy(self, busy: bool) -> None:
        for widget in (self.ask_btn, self.prompt_edit, self.backend_box, self.new_btn):
            widget.setEnabled(not busy)

    def _fail(self, message: str) -> None:
        self._pending = None
        self._set_busy(False)
        self.transcript.appendPlainText(f"  ! {message}")

    def _show(self, proposal: AssistantProposal) -> AssistantProposal:
        self._pending = None
        self._set_busy(False)
        self.last_proposal = proposal
        engine = "offline rules" if proposal.backend == RULES else proposal.backend
        self.transcript.appendPlainText(f"[{engine}] {proposal.explanation}")
        if proposal.mcp_tools_referenced:
            self.transcript.appendPlainText(
                f"  (MCP tools: {', '.join(proposal.mcp_tools_referenced)})"
            )
        for line in proposal.rejected:
            self.transcript.appendPlainText(f"  ! {line}")
        self.preview_box.setPlainText("\n".join(proposal.commands))
        self.apply_btn.setEnabled(bool(proposal.commands))
        return proposal

    # -- applying -----------------------------------------------------------------
    def apply_proposed(self) -> int:
        """Check every previewed line, then run them all through the logged
        command path; runs none if any is refused. Returns the count run."""
        lines = [
            ln.strip()
            for ln in self.preview_box.toPlainText().splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        ]
        refused = []
        for line in lines:
            try:
                check_command(line)
            except ValueError as exc:
                refused.append(f"{line}: {exc}")
        if refused:
            for reason in refused:
                self.transcript.appendPlainText(f"  ! not applied: {reason}")
            return 0
        for line in lines:
            if self._run_command is not None:
                self._run_command(line)
            else:
                self.session.execute(line)
        if lines:
            self.transcript.appendPlainText(f"Applied {len(lines)} command(s).")
        self.apply_btn.setEnabled(False)
        if self._on_render is not None:
            self._on_render()
        return len(lines)
