"""The assistant dock: a chat about the open meshes.

The engine is :mod:`..chat`: it streams the answer and runs the model's tool
calls on a worker thread. This module shows them, asks before a call that
changes the session or sends a picture, and carries such calls out on the
window's logged command path, so each is undoable and replayable.
"""

from __future__ import annotations

import json
import threading
import time
from pathlib import Path
from typing import Callable, Optional

from PySide6.QtCore import QObject, Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices, QImage
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QPushButton,
    QStackedWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..assistant import mesh_context, propose_with_rules
from ..chat import attachments as files
from ..chat import keys
from ..chat.definitions import INSTRUCTIONS_TEMPLATE, expand, load_definitions
from ..chat.loop import DENIED, RulesProvider, run_turn
from ..chat.mcp_servers import ServerManager
from ..chat.providers import (
    CLAUDE_MODELS,
    Cancel,
    ClaudeProvider,
    OpenAIProvider,
    claude_model,
    installed,
    signed_in_hint,
)
from ..chat.store import ChatStore
from ..chat.tools import BACKGROUND, builtin_tools, command_method, system_prompt
from ..chat.transcript import Conversation
from ..meshy import mood_after
from ..session import Session
from .appearance import themed_icon, token
from .chat_pages import ExtensionsPage, HistoryPage
from .chat_widgets import (
    Answer,
    Chip,
    Composer,
    Meshy,
    Note,
    ToolCard,
    Transcript,
    UserBubble,
    image_bytes,
)

__all__ = ["AssistantDock", "openai_key", "openai_key_name"]

RULES = "rules"
_ADD = "add"

_INTRO = (
    "Ask about the open meshes, or say what to do with them. For example:\n\n"
    "•  Is this mesh good enough for a structural analysis?\n"
    "•  Smooth it and show me what changed.\n"
    "•  Make a region from the cells above z = 0.5.\n\n"
    "With each question the model gets a summary of the session: names, sizes and "
    "kinds. It can compute quality figures and field ranges, never read "
    "coordinates or whole arrays. You are asked before anything changes or a "
    "picture is sent."
)
_NO_MODEL = (
    "\n\nThe offline rules know a few requests (check quality, clean, smooth, "
    "extract the surface, flip normals). For more, pick a model below: sign in to "
    "Claude with `ant auth login`, or add an endpoint."
)
_INSTALL = 'pip install "meshioplusplus-gui[assistant]"'


def openai_key_name(url: str) -> str:
    from urllib.parse import urlsplit

    return f"openai:{urlsplit(url).netloc}"


def openai_key(url: str) -> Optional[str]:
    """The key saved for an endpoint; ``OPENAI_API_KEY`` counts for OpenAI's
    own address only."""
    import os

    key = keys.get_key(openai_key_name(url))
    if key is None and openai_key_name(url) == "openai:api.openai.com":
        key = os.environ.get("OPENAI_API_KEY") or None
    return key


class _Bridge(QObject):
    """Carries what the worker reports, and asks, to the Qt thread."""

    event = Signal(str, object)
    request = Signal(object)
    finished = Signal()
    servers = Signal()


class _Request:
    """Something the worker needs from the window, and waits for."""

    def __init__(self, kind: str, call: dict, tool, cancel: Cancel):
        self.kind, self.call, self.tool = kind, call, tool
        self.cancel = cancel
        self.value = None
        self._event = threading.Event()

    def reply(self, value) -> None:
        self.value = value
        self._event.set()

    def wait(self):
        while not self._event.wait(0.05):
            if self.cancel:
                return None
        return self.value


class _Host:
    """The worker's side: see :class:`..chat.loop.Host`."""

    def __init__(self, bridge, cancel, servers, save):
        self.bridge, self.cancel, self.servers = bridge, cancel, servers
        self.save, self._saved = save, time.monotonic()

    def emit(self, event, data):
        self.bridge.event.emit(event, data)
        if event == "entry" and time.monotonic() - self._saved > 5:
            self.save()
            self._saved = time.monotonic()

    def _ask(self, kind, call, tool):
        request = _Request(kind, call, tool, self.cancel)
        self.bridge.request.emit(request)
        return request.wait()

    def approve(self, call, tool):
        return self._ask("approve", call, tool) or "deny"

    def run(self, call, tool):
        if tool.server:
            return self.servers.call(tool, call["args"], self.cancel)
        out = self._ask("run", call, tool)
        if out is None:
            return {
                "ok": False,
                "text": "Stopped by the user; the command may still finish.",
            }
        if isinstance(out, Exception):
            raise out
        # A read tool's computation runs here, off the window's thread.
        return {"ok": True, "text": out()} if callable(out) else out


class AssistantDock(QDockWidget):
    """The chat panel; see the module docstring.

    ``run`` is the window's ``run_command`` and ``picture`` returns a PNG of
    the 3D view; without them commands run on ``session`` directly and no
    picture can be sent.
    """

    preferences_requested = Signal()

    def __init__(
        self,
        session: Session,
        parent: Optional[QWidget] = None,
        *,
        run: Optional[Callable] = None,
        picture: Optional[Callable[[], bytes]] = None,
        choice: str = "",
        store: Optional[ChatStore] = None,
        servers: Optional[ServerManager] = None,
        folder: Optional[Path] = None,
    ):
        super().__init__("Assistant", parent)
        self.setObjectName("assistantDock")
        self.session = session
        self._run_command, self._picture = run, picture
        self.theme = "dark"
        self.chat = Conversation()
        self.store = store or ChatStore()
        self.definitions = load_definitions(folder)
        self.pending: list = []  # attachments of the next message
        self._settings = {
            "choice": choice,
            "effort": "",
            "url": "",
            "models": [],
            "meshy": True,
        }
        self._providers: dict = {}
        self._cards: dict = {}
        self._answer: Optional[Answer] = None
        self._cancel: Optional[Cancel] = None
        self._thread: Optional[threading.Thread] = None
        self._closed = False

        self._bridge = _Bridge()
        self._bridge.event.connect(self._on_event)
        self._bridge.request.connect(self._on_request)
        self._bridge.finished.connect(self._on_finished)
        self._bridge.servers.connect(self._on_servers)
        self.servers = servers or ServerManager()
        self.servers.on_change = self._bridge.servers.emit

        self._build()
        self._fill_models()
        self.set_theme(self.theme)
        self._show_chat()
        self._on_servers()

    # -- layout -----------------------------------------------------------------
    def _button(self, glyph: str, tip: str, slot, checkable=False) -> QToolButton:
        button = QToolButton()
        button.setToolTip(tip)
        button.setAccessibleName(tip)
        button.setCheckable(checkable)
        button.setProperty("glyph", glyph)
        button.clicked.connect(slot)
        return button

    def _build(self) -> None:
        body = QWidget(self)
        body.setMinimumWidth(290)
        root = QVBoxLayout(body)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        header = QWidget()
        header.setObjectName("chatHeader")
        header.setAttribute(Qt.WA_StyledBackground)
        row = QHBoxLayout(header)
        row.setContentsMargins(10, 5, 6, 5)
        self.title = QLabel()
        self.title.setObjectName("chatTitle")
        self.title.setTextFormat(Qt.PlainText)
        self.dots = QLabel()
        self.usage = QLabel()
        self.usage.setObjectName("chatMeta")
        self.extensions_btn = self._button(
            "extensions",
            "Extensions: MCP servers, instructions, skills and templates",
            lambda: self._show_page(1),
            True,
        )
        self.history_btn = self._button(
            "chat_history", "Earlier chats", lambda: self._show_page(2), True
        )
        self.new_btn = self._button(
            "plus", "New chat (this one is saved)", self.new_chat
        )
        row.addWidget(self.title, 1)
        row.addWidget(self.dots)
        row.addWidget(self.usage)
        for button in (self.extensions_btn, self.history_btn, self.new_btn):
            row.addWidget(button)
        root.addWidget(header)

        self.pages = QStackedWidget()
        root.addWidget(self.pages, 1)
        self.setWidget(body)

        chat = QWidget()
        column = QVBoxLayout(chat)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(0)
        self.transcript = Transcript()
        column.addWidget(self.transcript, 1)
        strip = QHBoxLayout()
        strip.setContentsMargins(10, 2, 10, 2)
        self.meshy = Meshy()
        self.progress = QLabel()
        self.progress.setObjectName("chatBubble")
        self.progress.hide()
        strip.addWidget(self.meshy)
        strip.addWidget(self.progress, 0, Qt.AlignVCenter)
        strip.addStretch(1)
        column.addLayout(strip)
        self.hint = QLabel()
        self.hint.setObjectName("chatError")
        self.hint.setTextFormat(Qt.PlainText)
        self.hint.setWordWrap(True)
        self.hint.setContentsMargins(12, 2, 12, 4)
        self.hint.hide()
        column.addWidget(self.hint)

        composer = QWidget()
        composer.setObjectName("chatComposer")
        box = QVBoxLayout(composer)
        box.setContentsMargins(8, 4, 8, 8)
        box.setSpacing(6)
        self.templates = QListWidget()
        self.templates.setAccessibleName("Prompt templates")
        self.templates.setMaximumHeight(110)
        self.templates.itemClicked.connect(self._take_template)
        self.templates.hide()
        box.addWidget(self.templates)
        self.chips = QWidget()
        self.chips_row = QVBoxLayout(self.chips)
        self.chips_row.setContentsMargins(0, 0, 0, 0)
        self.chips_row.setSpacing(3)
        self.chips.hide()
        box.addWidget(self.chips)

        pickers = QHBoxLayout()
        self.model_box = QComboBox()
        self.model_box.setAccessibleName("Model")
        self.model_box.setToolTip("The model of the next message")
        self.model_box.setMinimumContentsLength(12)
        self.model_box.setSizeAdjustPolicy(
            QComboBox.AdjustToMinimumContentsLengthWithIcon
        )
        self.model_box.activated.connect(self._picked_model)
        self.effort_box = QComboBox()
        self.effort_box.setAccessibleName("Thinking")
        self.effort_box.setToolTip("How long the model thinks before it answers")
        self.effort_box.activated.connect(self._picked_effort)
        pickers.addWidget(self.model_box, 1)
        pickers.addWidget(self.effort_box)
        box.addLayout(pickers)

        row = QHBoxLayout()
        self.input = Composer()
        self.input.setPlaceholderText(
            "Ask about the open meshes… (Enter sends, Shift+Enter: new line)"
        )
        self.input.send.connect(self.send)
        self.input.files.connect(self.attach_files)
        self.input.picture.connect(self.attach_image)
        self.input.complete.connect(self._take_template)
        self.input.textChanged.connect(self._typed)
        side = QVBoxLayout()
        self.attach_btn = self._button(
            "attach", "Attach pictures or PDFs", self._choose_files
        )
        self.send_btn = QPushButton("Send")
        self.send_btn.setObjectName("chatPrimary")
        self.send_btn.clicked.connect(self.send)
        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setObjectName("chatStop")
        self.stop_btn.clicked.connect(self.stop)
        self.stop_btn.hide()
        side.addStretch(1)
        side.addWidget(self.attach_btn, 0, Qt.AlignRight)
        side.addWidget(self.send_btn)
        side.addWidget(self.stop_btn)
        row.addWidget(self.input, 1)
        row.addLayout(side)
        box.addLayout(row)
        column.addWidget(composer)

        self.extensions = ExtensionsPage(self.servers)
        self.extensions.closed.connect(lambda: self._show_page(0))
        self.extensions.open_folder.connect(self._open_folder)
        self.history = HistoryPage(self.store)
        self.history.closed.connect(lambda: self._show_page(0))
        self.history.opened.connect(self.open_chat)
        self.history.renamed.connect(self._renamed)
        self.history.deleted.connect(self._deleted)
        for page in (chat, self.extensions, self.history):
            self.pages.addWidget(page)

    def set_theme(self, theme: str) -> None:
        self.theme = theme
        for button in self.findChildren(QToolButton):
            if button.property("glyph"):
                button.setIcon(themed_icon(button.property("glyph"), theme))
        for part in (*self.findChildren(ToolCard), *self.findChildren(Answer)):
            part.set_theme(theme)
        self.extensions.set_theme(theme)
        self._on_servers()

    def _show_page(self, index: int) -> None:
        if index == self.pages.currentIndex():
            index = 0
        if index == 1:
            self.definitions = load_definitions(self.definitions.folder)
            self.extensions.show_definitions(self.definitions)
            self.servers.start_enabled()
        elif index == 2:
            self._save()
            self.history.refresh(self.chat.id)
        self.pages.setCurrentIndex(index)
        self.extensions_btn.setChecked(index == 1)
        self.history_btn.setChecked(index == 2)
        if index == 0:
            self.input.setFocus()

    def showEvent(self, event):
        super().showEvent(event)
        self.servers.start_enabled()

    # -- settings and models ------------------------------------------------------
    def settings(self) -> dict:
        """What is kept with the workspace: never a key."""
        return dict(self._settings)

    def apply_settings(self, values) -> None:
        """Take over :meth:`settings` of an earlier run, or the Preferences;
        ignores values of a wrong shape."""
        values = values if isinstance(values, dict) else {}
        for key in ("choice", "effort", "url"):
            if isinstance(values.get(key), str):
                self._settings[key] = values[key]
        if isinstance(values.get("models"), list):
            self._settings["models"] = [str(m) for m in values["models"] if m][:50]
        if isinstance(values.get("meshy"), bool):
            self._settings["meshy"] = values["meshy"]
        self.meshy.setVisible(self._settings["meshy"])
        self._providers.clear()  # a key or an address may have changed
        self._fill_models()

    def _fill_models(self) -> None:
        wanted = self._settings["choice"]
        box = self.model_box
        box.clear()
        models = dict(CLAUDE_MODELS)
        models.setdefault(claude_model(), claude_model())
        kind, _, name = wanted.partition(":")
        if kind == "claude" and name:
            models.setdefault(name, name)
        for model, label in models.items():
            box.addItem(label, f"claude:{model}")
            if not installed("anthropic"):
                self._disable_last(f"Install it with {_INSTALL}")
        if self._settings["url"]:
            for model in self._settings["models"]:
                box.addItem(model, f"openai:{model}")
                box.setItemData(box.count() - 1, self._settings["url"], Qt.ToolTipRole)
                if not installed("openai"):
                    self._disable_last(f"Install it with {_INSTALL}")
        box.addItem("Offline rules (no AI)", RULES)
        box.addItem("Add an endpoint…", _ADD)
        if not wanted:
            ready = installed("anthropic") and signed_in_hint()
            wanted = f"claude:{claude_model()}" if ready else RULES
        index = box.findData(wanted)
        if index < 0 or not box.model().item(index).isEnabled():
            index = box.findData(RULES)
        box.setCurrentIndex(index)
        self._fill_efforts()

    def _disable_last(self, why: str) -> None:
        item = self.model_box.model().item(self.model_box.count() - 1)
        item.setEnabled(False)
        item.setToolTip(why)

    def _fill_efforts(self) -> None:
        kind = self.choice.partition(":")[0]
        offered = {"claude": ClaudeProvider, "openai": OpenAIProvider}.get(kind)
        self.effort_box.clear()
        self.effort_box.setVisible(offered is not None)
        for value, label in (offered.efforts if offered else {}).items():
            self.effort_box.addItem(f"Thinking: {label}", value)
        self.effort_box.setCurrentIndex(
            max(0, self.effort_box.findData(self._settings["effort"]))
        )

    @property
    def choice(self) -> str:
        """``claude:<model>``, ``openai:<model>`` or ``rules``."""
        return self.model_box.currentData() or RULES

    def choose(self, choice: str) -> None:
        self._settings["choice"] = choice
        self._fill_models()

    def _picked_model(self, _index: int) -> None:
        if self.choice == _ADD:
            self._fill_models()  # back to the one before
            self.preferences_requested.emit()
            return
        self._settings["choice"] = self.choice
        self._fill_efforts()

    def _picked_effort(self, _index: int) -> None:
        self._settings["effort"] = self.effort_box.currentData() or ""

    def _provider(self, text: str):
        """The provider of the next message."""
        kind, _, model = self.choice.partition(":")
        if kind == RULES:
            return RulesProvider(propose_with_rules(self.session, text))
        provider = self._providers.get(self.choice)
        if provider is None:
            if kind == "claude":
                provider = ClaudeProvider(model)
            else:
                url = self._settings["url"]
                provider = OpenAIProvider(model, url, openai_key(url))
            self._providers[self.choice] = provider
        provider.effort = self.effort_box.currentData() or ""
        return provider

    # -- conversations ------------------------------------------------------------
    @property
    def running(self) -> bool:
        return self._thread is not None

    def new_chat(self) -> None:
        if self.running:
            return
        self._save()
        self.chat = Conversation()
        self._show_chat()

    def open_chat(self, chat_id: str) -> None:
        if self.running:
            return
        self._save()
        chat = self.store.load(chat_id)
        if chat is None:
            self._say("This chat could not be read.")
            return
        self.chat = chat
        self._show_chat()

    def _renamed(self, chat_id: str, title: str) -> None:
        if chat_id == self.chat.id:
            self.chat.title = title
            self._show_title()

    def _deleted(self, chat_id: str) -> None:
        if chat_id == self.chat.id:
            self.chat = Conversation()
            self._show_chat(keep_page=True)

    def _save(self) -> None:
        try:
            self.store.save(self.chat)
        except OSError as exc:
            self._say(f"The chat could not be saved: {exc}")

    def _save_quietly(self) -> None:
        """As the worker saves between steps; a failure shows at the end."""
        try:
            self.store.save(self.chat)
        except OSError:
            pass

    def _show_title(self) -> None:
        metrics = self.title.fontMetrics()
        self.title.setToolTip(self.chat.title)
        self.title.setText(metrics.elidedText(self.chat.title, Qt.ElideRight, 170))

    def _show_usage(self) -> None:
        total = sum(self.chat.usage.values())
        self.usage.setVisible(total > 0)
        short = f"{total / 1000:.1f}k" if total < 1e6 else f"{total / 1e6:.2f}M"
        self.usage.setText(f"{short if total >= 1000 else total} tokens")
        self.usage.setToolTip(
            f"Tokens of this chat: {self.chat.usage['input']:,} read, "
            f"{self.chat.usage['output']:,} written"
        )

    def _show_chat(self, keep_page: bool = False) -> None:
        self.transcript.clear()
        self._cards, self._answer = {}, None
        self._say("")
        self.meshy.set_mood("idle")
        if not self.chat.entries:
            intro = Note(_INTRO + (_NO_MODEL if self.choice == RULES else ""))
            intro.setObjectName("chatIntro")
            self.transcript.add(intro)
        for entry in self.chat.entries:
            self._add_entry(entry)
        self._show_title()
        self._show_usage()
        self.transcript.to_end()
        if not keep_page:
            self.pages.setCurrentIndex(1)  # so that page 0 counts as a change
            self._show_page(0)

    def _add_entry(self, entry: dict) -> None:
        kind = entry["kind"]
        if kind == "user":
            self.transcript.add(UserBubble(entry["text"], entry["attachments"]))
        elif kind == "assistant":
            if self._answer is not None:
                self._answer.set_text(entry["text"])
            elif entry["text"].strip():
                self.transcript.add(Answer(entry["text"], self.theme))
            self._answer = None
            for call in entry["calls"]:
                card = ToolCard(call["name"], call["args"], self.theme)
                self._cards[call["id"]] = self.transcript.add(card)
        elif kind == "result":
            card = self._cards.get(entry["id"])
            if card is not None:
                denied = entry["text"] == DENIED  # worded for the model
                card.finish(
                    entry["ok"], "You denied this call." if denied else entry["text"]
                )
        else:
            self.transcript.add(Note(entry["text"], entry.get("level", "info")))

    # -- composing ----------------------------------------------------------------
    def _say(self, text: str) -> None:
        self.hint.setText(text)
        self.hint.setVisible(bool(text))

    def _typed(self) -> None:
        self._say("")
        text = self.input.toPlainText()
        names = []
        if text.startswith("/") and not text.startswith("//") and " " not in text:
            names = [n for n in self.definitions.prompts if n.startswith(text[1:])]
        self.templates.clear()
        self.templates.addItems([f"/{n}" for n in names])
        self.templates.setVisible(bool(names))
        if names:
            self.templates.setCurrentRow(0)

    def _take_template(self, item=None) -> None:
        item = item or self.templates.currentItem()
        if item is None:
            return
        self.input.setPlainText(item.text() + " ")
        self.input.moveCursor(self.input.textCursor().MoveOperation.End)
        self.input.setFocus()

    def _choose_files(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self,
            "Attach",
            "",
            "Pictures and PDFs (*.png *.jpg *.jpeg *.webp *.gif *.pdf)",
        )
        self.attach_files(paths)

    def attach_files(self, paths) -> None:
        for path in paths:
            path = Path(path)
            try:
                if path.stat().st_size > files.MAX_FILE_BYTES:
                    raise ValueError(f"{path.name} is too large")
                data = path.read_bytes()
                if files.sniff(data).startswith("image/"):
                    image = QImage.fromData(data)
                    if image.isNull():
                        raise ValueError(f"{path.name} could not be read")
                    large = max(image.width(), image.height()) > files.MAX_IMAGE_SIDE
                    if large or len(data) > files.MAX_IMAGE_BYTES:
                        data = image_bytes(image)
                self._attach(files.attach(path.name, data))
            except (OSError, ValueError) as exc:
                self._say(f"Not attached: {exc}.")

    def attach_image(self, image: QImage) -> None:
        data = image_bytes(image)
        if data is None:
            return
        try:
            self._attach(files.attach("pasted picture", data))
        except ValueError as exc:
            self._say(f"Not attached: {exc}.")

    def _attach(self, item: dict) -> None:
        files.check_count([*self.pending, item])
        self.pending.append(item)
        self._show_chips()

    def _detach(self, item: dict) -> None:
        self.pending = [p for p in self.pending if p is not item]
        self._show_chips()

    def _show_chips(self) -> None:
        while self.chips_row.count():
            widget = self.chips_row.takeAt(0).widget()
            widget.hide()
            widget.deleteLater()
        for item in self.pending:
            chip = Chip(item["name"])
            chip.removed.connect(lambda i=item: self._detach(i))
            self.chips_row.addWidget(chip)
        self.chips.setVisible(bool(self.pending))

    def _open_folder(self) -> None:
        folder = self.definitions.folder
        try:
            for name in ("skills", "prompts"):
                (folder / name).mkdir(parents=True, exist_ok=True)
            path = folder / "instructions.md"
            if not path.exists():
                path.write_text(INSTRUCTIONS_TEMPLATE, encoding="utf-8")
        except OSError as exc:
            self._say(f"The folder could not be made: {exc}")
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))

    # -- a turn ---------------------------------------------------------------------
    def send(self) -> None:
        """Send what the composer holds."""
        text = self.input.toPlainText().strip()
        if self.running or not (text or self.pending):
            return
        self.definitions = load_definitions(self.definitions.folder)
        try:
            text = expand(text, self.definitions.prompts)
        except ValueError as exc:
            self._say(str(exc))
            return
        rules = self.choice == RULES
        if rules and self.pending:
            self._say("The offline rules cannot read attachments; pick a model.")
            return
        provider = self._provider(text)
        context = "" if rules else json.dumps(mesh_context(self.session), default=str)
        if not self.chat.entries:
            self.transcript.clear()  # the introduction
        entry = self.chat.add_user(text, context, self.pending)
        self.input.clear()
        self.pending = []
        self._show_chips()
        self._add_entry(entry)
        self._show_title()
        self.transcript.to_end()

        definitions = self.definitions
        skills = definitions.skill if definitions.skills else None
        tools = builtin_tools(skills)
        if self._picture is None:
            tools = [t for t in tools if t.name != "viewport_picture"]
        tools += self.servers.tools()
        self._cancel = Cancel()
        host = _Host(self._bridge, self._cancel, self.servers, self._save_quietly)
        arguments = (
            self.chat,
            provider,
            system_prompt(definitions.system_text()),
            tools,
            host,
            self._cancel,
        )

        def work():
            try:
                run_turn(*arguments)
            finally:
                self._bridge.finished.emit()

        self._label = provider.label
        self._thread = threading.Thread(target=work, name="assistant", daemon=True)
        self._set_running(True)
        self._thread.start()

    def stop(self) -> None:
        """Stop the running answer; what it already did stays."""
        if self._cancel is not None:
            self._cancel.set()
            self._set_status("Stopping…", "idle")

    def _set_running(self, on: bool, mood: str = "thinking") -> None:
        self.send_btn.setVisible(not on)
        self.stop_btn.setVisible(on)
        for widget in (self.new_btn, self.history_btn, self.model_box, self.effort_box):
            widget.setEnabled(not on)
        self._set_status("Thinking…" if on else "", mood)

    def _set_status(self, text: str, mood: str) -> None:
        """Say what the assistant is doing, and have Meshy show it."""
        self.meshy.set_mood(mood)
        self.progress.setText(text)
        self.progress.setVisible(bool(text))

    def _on_event(self, event: str, data) -> None:
        if self._closed:
            return
        if event == "begin":
            self._answer = None
            self._set_status("Thinking…", "thinking")
        elif event == "text":
            if self._answer is None:
                self._answer = self.transcript.add(Answer("", self.theme))
                self._set_status("Writing…", "writing")
            self._answer.add(data)
        elif event == "entry":
            self._add_entry(data)
        elif event == "running":
            card = self._cards.get(data)
            if card is not None:
                card.set_state("running")
                self._set_status(f"Running {card.name}…", "working")
        elif event == "usage":
            self._show_usage()

    def _on_finished(self) -> None:
        mood = mood_after(self.chat.entries, bool(self._cancel))
        self._thread = self._cancel = None
        self._answer = None
        if self._closed:
            return
        self._set_running(False, mood)
        self._save()

    # -- what the worker asks -------------------------------------------------------
    def _on_request(self, request: _Request) -> None:
        if self._closed or request.cancel:  # stopped on its way here
            request.reply(None)
            return
        try:
            if request.kind == "approve":
                self._approve(request)
            else:
                self._execute(request)
        except Exception as exc:  # goes to the model as the call's result
            request.reply(exc if request.kind == "run" else "deny")

    def _approve(self, request: _Request) -> None:
        call, tool = request.call, request.tool
        always = "Do not ask again for this tool until the chat is closed"
        if tool.server:
            server = tool.server.split("/", 1)[0]
            question = f"Your server “{server}” would run this. Allow it?"
        elif tool.name == "viewport_picture":
            question = f"Send a picture of the 3D view to {self._label}?"
        else:
            question = "Run this on your session? It is logged and can be undone."
            method = command_method(call["args"]["line"])
            always = f"Do not ask again for session.{method} until the chat is closed"
        card = self._cards[call["id"]]
        card.answered.connect(request.reply)
        card.ask(question, always)
        self._set_status("Waiting for your answer", "asking")

    def _execute(self, request: _Request) -> None:
        call, tool = request.call, request.tool
        if tool.prepare is not None:
            request.reply(tool.prepare(self.session, call["args"]))
            return
        if tool.name == "viewport_picture":
            data = image_bytes(QImage.fromData(self._picture()))
            picture = files.attach("view.png", data)
            request.reply({"ok": True, "text": "The view:", "attachments": [picture]})
            return
        line = call["args"]["line"].strip()

        def done(error: Optional[Exception]) -> None:
            request.reply(error or {"ok": True, "text": self._outcome()})

        if self._run_command is None:
            self.session.execute(line)
            done(None)
        else:
            self._run_command(
                line, background=command_method(line) in BACKGROUND, done=done
            )

    def _outcome(self) -> str:
        doc = self.session.document()
        if doc is None:
            return "Done. No document is open."
        cells = sum(len(b) for b in doc.mesh.cells)
        return (
            f"Done. Active document {doc.name!r}: {len(doc.mesh.points)} points, "
            f"{cells} cells. Open documents: {', '.join(self.session.documents)}."
        )

    # -- servers and closing --------------------------------------------------------
    def _on_servers(self) -> None:
        if self._closed:
            return
        dots, lines = [], []
        for server in self.servers.servers.values():
            if not server.enabled:
                continue
            state, _, tools = self.servers.status(server.id)
            color = {"ready": "ok", "failed": "bad"}.get(state, "disabled")
            dots.append(f'<span style="color:{token(color, self.theme)}">●</span>')
            lines.append(
                f"{server.id}: {state}"
                + (f", {len(tools)} tools" if state == "ready" else "")
            )
        self.dots.setText("".join(dots))
        self.dots.setToolTip("\n".join(["MCP servers", *lines]))
        self.dots.setVisible(bool(dots))
        self.extensions.show_servers()

    def shutdown(self) -> None:
        """Stop the answer and the servers (the window closes)."""
        if self._closed:
            return
        self._closed = True
        thread = self._thread
        if self._cancel is not None:
            self._cancel.set()
        if thread is not None:
            thread.join(2)
        self._save_quietly()
        self.servers.shutdown()
