"""The assistant's other pages: its extensions (MCP servers, instructions,
skills, templates) and the earlier chats."""

from __future__ import annotations

import time
from typing import Optional

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from ..chat.keys import keychain
from ..chat.mcp_servers import Server, ServerManager
from .appearance import token

__all__ = ["ExtensionsPage", "HistoryPage", "ServerDialog"]


def _label(text: str, name: str = "", wrap: bool = True) -> QLabel:
    label = QLabel()
    label.setTextFormat(Qt.PlainText)
    label.setText(text)
    label.setWordWrap(wrap)
    if name:
        label.setObjectName(name)
    return label


def _head(title: str, close) -> QHBoxLayout:
    row = QHBoxLayout()
    row.addWidget(_label(title, "chatTitle", wrap=False), 1)
    button = QPushButton("Back to the chat")
    button.clicked.connect(close)
    row.addWidget(button)
    return row


class ServerDialog(QDialog):
    """Add or change one MCP server."""

    def __init__(self, parent=None, server: Optional[Server] = None):
        super().__init__(parent)
        self.setWindowTitle("MCP server")
        self.resize(460, 0)
        self.server = server
        form = QFormLayout(self)
        form.addRow(
            _label(
                "A server gives the assistant more tools. It is a program that runs "
                "with your rights, or an address that receives what the assistant "
                "sends it: add only ones you trust.",
                "chatHint",
            )
        )
        self.name = QLineEdit(server.id if server else "")
        self.name.setEnabled(server is None)
        self.name.setPlaceholderText("my-server")
        form.addRow("Name", self.name)
        self.kind = QComboBox()
        self.kind.addItem("Program on this computer", "stdio")
        self.kind.addItem("Address (HTTP)", "http")
        form.addRow("Kind", self.kind)
        self.command = QLineEdit(server.command if server else "")
        self.command.setPlaceholderText("Program, such as uvx or a full path")
        self.arguments = QPlainTextEdit("\n".join(server.args) if server else "")
        self.arguments.setPlaceholderText("One argument per line")
        self.arguments.setMaximumHeight(80)
        self.arguments.setTabChangesFocus(True)
        self.env = QPlainTextEdit()
        self.env.setMaximumHeight(80)
        self.env.setTabChangesFocus(True)
        names = ", ".join(server.env_names) if server else ""
        self.env.setPlaceholderText(
            f"Saved: {names}. Leave empty to keep them."
            if names
            else "NAME=value, one per line"
        )
        self.url = QLineEdit(server.url if server else "")
        self.url.setPlaceholderText("https://example.com/mcp")
        self.token = QLineEdit()
        self.token.setEchoMode(QLineEdit.Password)
        self.token.setPlaceholderText(
            "Leave empty to keep the saved one" if server else "If it needs one"
        )
        self.rows = {
            "stdio": (self.command, self.arguments, self.env),
            "http": (self.url, self.token),
        }
        form.addRow("Program", self.command)
        form.addRow("Arguments", self.arguments)
        form.addRow("Environment", self.env)
        form.addRow("Address", self.url)
        form.addRow("Bearer token", self.token)
        where = (
            "Values and tokens are kept in the system keychain."
            if keychain()
            else "No system keychain was found: values and tokens are forgotten when "
            "the program closes."
        )
        form.addRow(_label(where, "chatHint"))
        self.problem = _label("", "chatError")
        self.problem.hide()
        form.addRow(self.problem)
        buttons = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)
        self._form = form
        self.kind.currentIndexChanged.connect(self._show_kind)
        if server is not None:
            self.kind.setCurrentIndex(self.kind.findData(server.transport))
        self._show_kind()

    def _show_kind(self) -> None:
        for kind, fields in self.rows.items():
            for field in fields:
                on = kind == self.kind.currentData()
                field.setVisible(on)
                self._form.labelForField(field).setVisible(on)

    def value(self) -> tuple:
        """``(server, env or None, token or None)``; :class:`ValueError` if a
        field is wrong."""
        old = self.server
        server = Server(
            self.name.text().strip(),
            transport=self.kind.currentData(),
            enabled=old.enabled if old else True,
            env_names=list(old.env_names) if old else [],
            read_only=list(old.read_only) if old else [],
            read_only_for=old.read_only_for if old else "",
        )
        env = secret = None
        if server.transport == "stdio":
            server.command = self.command.text().strip()
            server.args = [
                ln for ln in self.arguments.toPlainText().splitlines() if ln.strip()
            ]
            lines = [ln for ln in self.env.toPlainText().splitlines() if ln.strip()]
            if lines:
                env = {}
                for line in lines:
                    name, sign, text = line.partition("=")
                    if not sign or not name.strip().isidentifier():
                        raise ValueError("environment lines are NAME=value")
                    env[name.strip()] = text
        else:
            server.url = self.url.text().strip()
            secret = self.token.text().strip() or None
        server.check()
        return server, env, secret

    def accept(self) -> None:
        try:
            self.value()
        except ValueError as exc:
            self.problem.setText(str(exc).capitalize())
            self.problem.show()
            return
        super().accept()


class ExtensionsPage(QWidget):
    closed = Signal()
    open_folder = Signal()

    def __init__(self, servers: ServerManager):
        super().__init__()
        self.setObjectName("chatPage")
        self.servers = servers
        self.theme = "dark"
        root = QVBoxLayout(self)
        root.setContentsMargins(10, 8, 10, 8)
        root.addLayout(_head("Extensions", self.closed))
        area = QScrollArea()
        area.setWidgetResizable(True)
        area.setFrameShape(QFrame.NoFrame)
        area.setObjectName("chatScroll")
        area.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        root.addWidget(area, 1)
        body = QWidget()
        column = QVBoxLayout(body)
        column.setContentsMargins(0, 0, 0, 0)
        area.setWidget(body)

        column.addWidget(_label("MCP SERVERS", "chatHeading"))
        column.addWidget(
            _label(
                "More tools for the assistant. You are asked before each call, "
                "unless you mark a tool as only reading.",
                "chatHint",
            )
        )
        self.cards = QVBoxLayout()
        column.addLayout(self.cards)
        self.add_btn = QPushButton("Add server…")
        self.add_btn.setObjectName("chatPrimary")
        self.add_btn.clicked.connect(lambda: self.edit())
        column.addWidget(self.add_btn, 0, Qt.AlignLeft)

        column.addWidget(_label("INSTRUCTIONS, SKILLS AND TEMPLATES", "chatHeading"))
        column.addWidget(
            _label(
                "Your own Markdown files: instructions.md goes with every chat, a "
                "skill is read when it is needed, and /name in the message box "
                "sends a template. They never change what a tool may do.",
                "chatHint",
            )
        )
        self.definition_rows = QVBoxLayout()
        column.addLayout(self.definition_rows)
        folder = QPushButton("Open folder…")
        folder.clicked.connect(self.open_folder)
        column.addWidget(folder, 0, Qt.AlignLeft)
        column.addStretch(1)

    def set_theme(self, theme: str) -> None:
        self.theme = theme
        self.show_servers()

    @staticmethod
    def _clear(layout) -> None:
        while layout.count():
            widget = layout.takeAt(0).widget()
            if widget is not None:
                widget.hide()
                widget.deleteLater()

    def _card(self, title: str, side: str, text: str, dot: str = "") -> QFrame:
        card = QFrame()
        card.setObjectName("chatCard")
        column = QVBoxLayout(card)
        column.setContentsMargins(9, 6, 9, 7)
        column.setSpacing(3)
        row = QHBoxLayout()
        if dot:
            mark = QLabel("●")
            mark.setStyleSheet(
                f"color:{token(dot, self.theme)}; background:transparent"
            )
            row.addWidget(mark)
        row.addWidget(_label(title, "chatTitle", wrap=False), 1)
        row.addWidget(_label(side, "chatMeta", wrap=False))
        column.addLayout(row)
        if text:
            column.addWidget(_label(text, "chatMeta"))
        return card

    def show_servers(self) -> None:
        self._clear(self.cards)
        for server in self.servers.servers.values():
            state, message, tools = self.servers.status(server.id)
            if not server.enabled:
                state = "off"
            color = {"ready": "ok", "failed": "bad", "starting": "warn"}
            side = f"{len(tools)} tools" if state == "ready" else state
            card = self._card(
                server.id, side, server.describe(), color.get(state, "disabled")
            )
            if message:
                card.layout().addWidget(_label(message, "chatError"))
            row = QHBoxLayout()
            on = QCheckBox("On")
            on.setChecked(server.enabled)
            on.toggled.connect(
                lambda value, i=server.id: self.servers.set_enabled(i, value)
            )
            row.addWidget(on)
            if state == "ready":
                button = QPushButton("Tools")
                button.setToolTip("Tick a tool that only reads: it then never asks")
                menu = QMenu(button)
                for tool in tools:
                    action = menu.addAction(tool)
                    action.setCheckable(True)
                    action.setChecked(tool in server.read_only)
                    action.toggled.connect(
                        lambda value, i=server.id, t=tool: self.servers.set_read_only(
                            i, t, value
                        )
                    )
                button.setMenu(menu)
                row.addWidget(button)
            if server.enabled:
                restart = QPushButton("Restart")
                restart.clicked.connect(
                    lambda _=False, i=server.id: self.servers.restart(i)
                )
                row.addWidget(restart)
            edit = QPushButton("Edit…")
            edit.clicked.connect(lambda _=False, s=server: self.edit(s))
            row.addWidget(edit)
            remove = QPushButton("Remove")
            remove.setObjectName("chatDeny")
            remove.clicked.connect(lambda _=False, i=server.id: self.remove(i))
            row.addWidget(remove)
            row.addStretch(1)
            card.layout().addLayout(row)
            self.cards.addWidget(card)

    def edit(self, server: Optional[Server] = None) -> None:
        dialog = ServerDialog(self, server)
        if dialog.exec() == QDialog.Accepted:
            value, env, secret = dialog.value()
            if server is None and value.id in self.servers.servers:
                QMessageBox.warning(
                    self, "MCP server", f"There is already a server {value.id!r}."
                )
            else:
                try:
                    self.servers.put(value, env, secret)
                except (OSError, ValueError) as exc:
                    QMessageBox.warning(self, "MCP server", str(exc))
        dialog.deleteLater()

    def remove(self, server_id: str) -> None:
        answer = QMessageBox.question(
            self, "MCP server", f"Remove the server {server_id!r} and its secrets?"
        )
        if answer == QMessageBox.Yes:
            self.servers.remove(server_id)

    def show_definitions(self, found) -> None:
        self._clear(self.definition_rows)

        def add(widget):
            self.definition_rows.addWidget(widget)

        size = len(found.instructions)
        add(
            _label(
                f"Instructions: {size} characters" if size else "No instructions yet.",
                "chatMeta",
            )
        )
        for name, text in sorted(found.skills.items()):
            add(self._card(name, "skill", text))
        for name, text in sorted(found.prompts.items()):
            line = " ".join(text.split())
            add(self._card(f"/{name}", "template", line[:160]))
        for problem in found.problems:
            add(_label(f"Left out: {problem}", "chatError"))


class HistoryPage(QWidget):
    closed = Signal()
    opened = Signal(str)
    renamed = Signal(str, str)
    deleted = Signal(str)

    def __init__(self, store):
        super().__init__()
        self.setObjectName("chatPage")
        self.store = store
        root = QVBoxLayout(self)
        root.setContentsMargins(10, 8, 10, 8)
        root.addLayout(_head("Earlier chats", self.closed))
        self.list = QListWidget()
        self.list.setAccessibleName("Earlier chats")
        self.list.itemActivated.connect(lambda _item: self._open())
        self.list.currentRowChanged.connect(self._enable)
        root.addWidget(self.list, 1)
        root.addWidget(
            _label(
                "The last 50 chats are kept on this computer, with their attachments.",
                "chatHint",
            )
        )
        row = QHBoxLayout()
        self.open_btn = QPushButton("Open")
        self.open_btn.setObjectName("chatPrimary")
        self.rename_btn = QPushButton("Rename…")
        self.delete_btn = QPushButton("Delete")
        self.delete_btn.setObjectName("chatDeny")
        for button, slot in (
            (self.open_btn, self._open),
            (self.rename_btn, self._rename),
            (self.delete_btn, self._delete),
        ):
            button.clicked.connect(lambda _=False, s=slot: s())
            row.addWidget(button)
        row.addStretch(1)
        root.addLayout(row)
        self._current = ""

    def refresh(self, current: str = "") -> None:
        self._current = current or self._current
        self.list.clear()
        for row in self.store.list():
            when = time.strftime("%Y-%m-%d %H:%M", time.localtime(row["updated"]))
            item = QListWidgetItem(f"{row['title']}\n{when}")
            item.setData(Qt.UserRole, row["id"])
            item.setData(Qt.UserRole + 1, row["title"])
            self.list.addItem(item)
            if row["id"] == self._current:
                self.list.setCurrentItem(item)
        if self.list.currentRow() < 0:
            self.list.setCurrentRow(0)
        self._enable()

    def _enable(self, *_args) -> None:
        for button in (self.open_btn, self.rename_btn, self.delete_btn):
            button.setEnabled(self.list.currentItem() is not None)

    def _selected(self) -> str:
        item = self.list.currentItem()
        return item.data(Qt.UserRole) if item is not None else ""

    def _open(self) -> None:
        if self._selected():
            self.opened.emit(self._selected())

    def _rename(self) -> None:
        item = self.list.currentItem()
        title, ok = QInputDialog.getText(
            self, "Rename chat", "Title", text=item.data(Qt.UserRole + 1)
        )
        if ok and title.strip():
            chat_id = self._selected()
            self.store.rename(chat_id, title)
            self.renamed.emit(chat_id, " ".join(title.split())[:120])
            self.refresh()

    def _delete(self) -> None:
        item = self.list.currentItem()
        answer = QMessageBox.question(
            self, "Delete chat", f"Delete “{item.data(Qt.UserRole + 1)}” for good?"
        )
        if answer == QMessageBox.Yes:
            chat_id = self._selected()
            self.store.delete(chat_id)
            self.deleted.emit(chat_id)
            self.refresh()
