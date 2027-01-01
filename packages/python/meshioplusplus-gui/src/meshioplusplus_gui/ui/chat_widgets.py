"""What the assistant's transcript is made of: bubbles, answers, tool cards,
the composer's text box and the attachment chips. No session and no provider:
:mod:`.assistant_dock` fills them."""

from __future__ import annotations

import json
import random
import time
from typing import Optional

from PySide6.QtCore import QBuffer, QIODevice, QSize, Qt, QTimer, Signal
from PySide6.QtGui import (
    QColor,
    QDesktopServices,
    QFontDatabase,
    QImage,
    QPainter,
    QTextBlockFormat,
    QTextCharFormat,
    QTextCursor,
    QTextDocument,
    QTextFormat,
    QTextFrameFormat,
    QTextTable,
)
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (
    QFrame,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QTextBrowser,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..chat.attachments import MAX_IMAGE_BYTES, MAX_IMAGE_SIDE
from ..meshy import draw
from .appearance import token

__all__ = [
    "Answer",
    "Composer",
    "Meshy",
    "Note",
    "ToolCard",
    "Transcript",
    "UserBubble",
]

_MARKDOWN = (
    QTextDocument.MarkdownFeature.MarkdownDialectGitHub
    | QTextDocument.MarkdownFeature.MarkdownNoHTML
)


def _plain_label(text: str = "", name: str = "") -> QLabel:
    """A wrapping, selectable label that shows ``text`` as it is."""
    label = QLabel()
    label.setTextFormat(Qt.PlainText)
    label.setText(text)
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextSelectableByMouse)
    label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Minimum)
    if name:
        label.setObjectName(name)
    return label


class UserBubble(QWidget):
    """The user's message, on the right."""

    def __init__(self, text: str, attachments=()):
        super().__init__()
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 4, 0, 4)
        self.frame = QFrame()
        self.frame.setObjectName("chatUser")
        inside = QVBoxLayout(self.frame)
        inside.setContentsMargins(11, 8, 11, 8)
        self.label = QLabel()
        self.label.setTextFormat(Qt.PlainText)
        self.label.setText(text)
        self.label.setWordWrap(True)
        self.label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.label.setVisible(bool(text))
        inside.addWidget(self.label)
        for item in attachments:
            name = QLabel()
            name.setTextFormat(Qt.PlainText)
            name.setText(
                item["name"] if item.get("data") else f"{item['name']} (dropped)"
            )
            inside.addWidget(name)
        row.addStretch(1)
        row.addWidget(self.frame)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        # A short message keeps its width; a long one wraps before the edge.
        limit = max(60, int(self.width() * 0.86) - 22)
        metrics = self.label.fontMetrics()
        widest = max(
            (metrics.horizontalAdvance(ln) for ln in self.label.text().splitlines()),
            default=0,
        )
        self.label.setFixedWidth(min(limit, widest + 4))


class Answer(QTextBrowser):
    """An answer in Markdown, as tall as its text.

    Nothing is ever fetched: pictures are left out, HTML is shown as text and
    a link opens in the web browser only when clicked.
    """

    def __init__(self, text: str = "", theme: str = "dark"):
        super().__init__()
        self.theme = theme
        self.setObjectName("chatAnswer")
        self.setFrameShape(QFrame.NoFrame)
        self.setOpenLinks(False)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.document().setDocumentMargin(2)
        self.document().setIndentWidth(20)
        self.anchorClicked.connect(self._open)
        self.highlighted.connect(lambda url: self.setToolTip(url.toString()))
        self._text = ""
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(60)
        self._timer.timeout.connect(self._show)
        if text:
            self.set_text(text)

    def text(self) -> str:
        return self._text

    def add(self, piece: str) -> None:
        """Append streamed text; it is drawn a few times per second."""
        self._text += piece
        if not self._timer.isActive():
            self._timer.start()

    def set_text(self, text: str) -> None:
        self._text = text
        self._timer.stop()
        self._show()

    def loadResource(self, _kind, _url):
        return None

    @staticmethod
    def _open(url) -> None:
        if url.scheme() in ("http", "https", "mailto"):
            QDesktopServices.openUrl(url)

    def _show(self) -> None:
        document = self.document()
        document.setMarkdown(self._text, _MARKDOWN)
        self._colour(document)
        for frame in document.rootFrame().childFrames():
            if isinstance(frame, QTextTable):
                form = frame.format()
                form.setBorder(1)
                form.setBorderStyle(QTextFrameFormat.BorderStyle_Solid)
                form.setBorderCollapse(True)
                form.setCellPadding(4)
                frame.setFormat(form)
        self._fit()

    def _colour(self, document) -> None:
        """The theme's colours for links and code, which Markdown gives none."""
        link, code = QTextCharFormat(), QTextBlockFormat()
        link.setForeground(QColor(token("accent", self.theme)))
        code.setBackground(QColor(token("alt", self.theme)))
        code.setLeftMargin(4)
        cursor = QTextCursor(document)
        block = document.begin()
        while block.isValid():
            if block.blockFormat().hasProperty(QTextFormat.BlockCodeFence):
                cursor.setPosition(block.position())
                cursor.mergeBlockFormat(code)
            spans = block.begin()
            while not spans.atEnd():
                fragment = spans.fragment()
                if fragment.charFormat().isAnchor():
                    cursor.setPosition(fragment.position())
                    cursor.setPosition(
                        fragment.position() + fragment.length(), QTextCursor.KeepAnchor
                    )
                    cursor.mergeCharFormat(link)
                spans += 1
            block = block.next()

    def set_theme(self, theme: str) -> None:
        self.theme = theme
        self._show()

    def _fit(self) -> None:
        self.document().setTextWidth(self.viewport().width())
        bar = self.horizontalScrollBar()
        extra = bar.sizeHint().height() if bar.maximum() > 0 else 0
        self.setFixedHeight(int(self.document().size().height()) + 4 + extra)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()

    def wheelEvent(self, event):
        event.ignore()  # the transcript scrolls, not the answer


class Note(QLabel):
    """A line that is not part of the conversation: an error, what was sent."""

    def __init__(self, text: str, level: str = "info"):
        super().__init__()
        self.setTextFormat(Qt.PlainText)
        self.setText(text)
        self.setWordWrap(True)
        self.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.setObjectName("chatError" if level == "error" else "chatNote")
        if level != "error":
            font = self.font()
            font.setPointSizeF(max(7.0, font.pointSizeF() * 0.88))
            self.setFont(font)


#: ``{state: (glyph, colour, spoken)}`` of a tool call.
_STATES = {
    "waiting": ("?", "warn", "waiting for your answer"),
    "running": ("…", "accent", "running"),
    "ok": ("✓", "ok", "done"),
    "failed": ("✕", "bad", "failed"),
}
_SHOWN = 1200  # characters of a result before it is cut in the card


class ToolCard(QFrame):
    """A tool call: what is called, the question whether it may, its result."""

    answered = Signal(str)  # allow, always or deny

    def __init__(self, name: str, args: dict, theme: str = "dark"):
        super().__init__()
        self.setObjectName("chatCard")
        self.name, self.args, self.theme = name, args, theme
        self.state = "running"
        mono = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        root = QVBoxLayout(self)
        root.setContentsMargins(1, 1, 1, 1)
        root.setSpacing(0)

        head = QHBoxLayout()
        head.setContentsMargins(9, 6, 5, 6)
        self.glyph = QLabel()
        self.glyph.setFixedWidth(16)
        self.title = QLabel()
        self.title.setTextFormat(Qt.PlainText)
        self.title.setText(name)
        self.title.setFont(mono)
        self.title.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.toggle = QToolButton()
        self.toggle.setCheckable(True)
        self.toggle.setAutoRaise(True)
        self.toggle.setToolTip("Show or hide the details")
        self.toggle.setAccessibleName(f"Details of {name}")
        self.toggle.toggled.connect(self._expand)
        head.addWidget(self.glyph)
        head.addWidget(self.title, 1)
        head.addWidget(self.toggle)
        root.addLayout(head)

        self._rules = []

        def section(widget):
            rule = QFrame()
            rule.setObjectName("chatRule")
            rule.setFixedHeight(1)
            root.addWidget(rule)
            root.addWidget(widget)
            self._rules.append((rule, widget))
            return widget

        line = args.get("line") if name == "session_command" else None
        shown = line or json.dumps(args, indent=2, ensure_ascii=False)
        self.arguments = section(_plain_label(shown))
        self.arguments.setFont(mono)
        self.arguments.setContentsMargins(9, 6, 9, 6)
        self.arguments.setMaximumWidth(16777215)
        self.question = section(QWidget())
        ask = QVBoxLayout(self.question)
        ask.setContentsMargins(9, 6, 9, 8)
        self.prompt = _plain_label("", "chatWarn")
        ask.addWidget(self.prompt)
        buttons = QHBoxLayout()
        self.allow = QPushButton("Allow")
        self.allow.setObjectName("chatPrimary")
        self.always = QPushButton("Always in this chat")
        self.always.setObjectName("chatAlways")
        self.deny = QPushButton("Deny")
        self.deny.setObjectName("chatDeny")
        for button, answer in (
            (self.allow, "allow"),
            (self.always, "always"),
            (self.deny, "deny"),
        ):
            button.clicked.connect(lambda _=False, a=answer: self._answer(a))
            buttons.addWidget(button)
        buttons.addStretch(1)
        ask.addLayout(buttons)
        self.result = section(_plain_label())
        self.result.setFont(mono)
        self.result.setContentsMargins(9, 6, 9, 6)
        self.has_arguments = bool(args)
        self.set_state("running")
        self._expand(False)

    def set_state(self, state: str) -> None:
        self.state = state
        glyph, color, spoken = _STATES[state]
        self.glyph.setText(glyph)
        self.glyph.setStyleSheet(
            f"color:{token(color, self.theme)}; font-weight:bold; background:transparent"
        )
        self.glyph.setToolTip(spoken.capitalize())
        self.setAccessibleName(f"{self.name}, {spoken}")

    def set_theme(self, theme: str) -> None:
        self.theme = theme
        self.set_state(self.state)

    def _expand(self, on: bool) -> None:
        self.toggle.setText("▾" if on else "▸")
        waiting = self.state == "waiting"
        # A command stays readable; other details open on request.
        command = self.name == "session_command"
        for (rule, widget), shown in zip(
            self._rules,
            (
                self.has_arguments and (on or waiting or command),
                waiting,
                bool(self.result.text())
                and not waiting
                and (on or self.state == "failed"),
            ),
        ):
            rule.setVisible(shown)
            widget.setVisible(shown)

    def ask(self, question: str, always: str) -> None:
        """Ask whether the call may run; ``answered`` carries the answer."""
        self.prompt.setText(question)
        self.always.setToolTip(always)
        self.set_state("waiting")
        self._expand(self.toggle.isChecked())

    def _answer(self, answer: str) -> None:
        if self.state != "waiting":
            return
        self.set_state("running")
        self._expand(self.toggle.isChecked())
        self.answered.emit(answer)

    def finish(self, ok: bool, text: str) -> None:
        if len(text) > _SHOWN:
            text = text[:_SHOWN] + f"\n… {len(text) - _SHOWN} more characters"
        self.result.setText(text)
        self.set_state("ok" if ok else "failed")
        self._expand(self.toggle.isChecked())


class Meshy(QWidget):
    """The mascot, showing the mood it is given. It moves only while it is on
    the screen, and not at all with :attr:`reduce_motion`."""

    def __init__(self):
        super().__init__()
        self.setFixedSize(76, 73)
        self.setAccessibleName("Meshy, the assistant's mascot")
        self.mood = "idle"
        self.reduce_motion = False
        self._since = time.monotonic()
        self._look, self._next_look = 0.0, 4.0
        self._svg = QSvgRenderer(self)
        self._timer = QTimer(self)
        self._timer.timeout.connect(self._tick)
        self._rest = QTimer(self)
        self._rest.setSingleShot(True)
        self._rest.setInterval(4000)
        self._rest.timeout.connect(lambda: self.set_mood("idle"))
        self._draw()

    def set_mood(self, mood: str) -> None:
        """Show ``mood``; ``done`` goes back to ``idle`` after a while."""
        if mood == self.mood:
            return
        self.mood = mood
        self._since = time.monotonic()
        self._look, self._next_look = 0.0, 4.0
        if mood == "done":
            self._rest.start()
        else:
            self._rest.stop()
        self._run()

    def set_reduce_motion(self, on: bool) -> None:
        self.reduce_motion = on
        self._run()

    def moving(self) -> bool:
        return self._timer.isActive()

    def _run(self) -> None:
        if self.isVisible() and not self.reduce_motion:
            self._timer.start(80 if self.mood == "idle" else 45)
        else:
            self._timer.stop()
        self._draw()

    def _tick(self) -> None:
        since = time.monotonic() - self._since
        if self.mood == "idle" and since > self._next_look:
            self._look = random.choice((-1.0, 0.0, 1.0))
            self._next_look = since + random.uniform(3, 8)
        self._draw()

    def _draw(self) -> None:
        since = None if self.reduce_motion else time.monotonic() - self._since
        self._svg.load(draw(self.mood, since, self._look).encode())
        self.update()

    def showEvent(self, event):
        super().showEvent(event)
        self._run()

    def hideEvent(self, event):
        super().hideEvent(event)
        self._run()

    def paintEvent(self, _event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing)
        self._svg.render(painter)


class Transcript(QScrollArea):
    """The scrolling column of messages. It follows new text while its end is
    in view, and stays put when the user has scrolled up."""

    def __init__(self):
        super().__init__()
        self.setWidgetResizable(True)
        self.setFrameShape(QFrame.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setAccessibleName("Conversation")
        self.setObjectName("chatScroll")
        self.body = QWidget()
        self.column = QVBoxLayout(self.body)
        self.column.setContentsMargins(10, 8, 10, 8)
        self.column.setSpacing(8)
        self.column.addStretch(1)
        self.setWidget(self.body)
        self._follow = True
        bar = self.verticalScrollBar()
        bar.rangeChanged.connect(lambda _low, high: self._follow and bar.setValue(high))
        bar.valueChanged.connect(self._moved)

    def _moved(self, value: int) -> None:
        self._follow = value >= self.verticalScrollBar().maximum() - 24

    def add(self, widget: QWidget) -> QWidget:
        self.column.insertWidget(self.column.count() - 1, widget)
        return widget

    def to_end(self) -> None:
        self._follow = True
        bar = self.verticalScrollBar()
        bar.setValue(bar.maximum())

    def widgets(self) -> list:
        return [self.column.itemAt(i).widget() for i in range(self.column.count() - 1)]

    def clear(self) -> None:
        for widget in self.widgets():
            self.column.removeWidget(widget)
            widget.hide()
            widget.deleteLater()
        self._follow = True


class Composer(QPlainTextEdit):
    """The message box: Enter sends, Shift+Enter starts a new line; pictures
    and files can be pasted or dropped."""

    send = Signal()
    files = Signal(list)  # paths
    picture = Signal(object)  # QImage
    complete = Signal()  # Tab on a template name

    def __init__(self):
        super().__init__()
        self.setTabChangesFocus(True)
        self.setAccessibleName("Message to the assistant")
        self.setMinimumHeight(66)
        self.setMaximumHeight(140)

    def sizeHint(self) -> QSize:
        return QSize(200, 74)

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key_Return, Qt.Key_Enter) and not (
            event.modifiers() & (Qt.ShiftModifier | Qt.ControlModifier)
        ):
            self.send.emit()
            return
        if event.key() == Qt.Key_Tab and self.toPlainText().startswith("/"):
            self.complete.emit()
            return
        super().keyPressEvent(event)

    def canInsertFromMimeData(self, source) -> bool:
        return source.hasImage() or source.hasUrls() or source.hasText()

    def insertFromMimeData(self, source) -> None:
        paths = [u.toLocalFile() for u in source.urls() if u.isLocalFile()]
        if paths:
            self.files.emit(paths)
        elif source.hasImage() and not source.hasText():
            self.picture.emit(QImage(source.imageData()))
        else:
            self.insertPlainText(source.text())


class Chip(QFrame):
    """An attachment waiting to be sent."""

    removed = Signal()

    def __init__(self, name: str):
        super().__init__()
        self.setObjectName("chatChip")
        row = QHBoxLayout(self)
        row.setContentsMargins(8, 2, 2, 2)
        label = QLabel()
        label.setTextFormat(Qt.PlainText)
        label.setText(name if len(name) < 28 else name[:12] + "…" + name[-12:])
        label.setToolTip(name)
        row.addWidget(label)
        remove = QToolButton()
        remove.setText("✕")
        remove.setAutoRaise(True)
        remove.setToolTip(f"Remove {name}")
        remove.setAccessibleName(f"Remove {name}")
        remove.clicked.connect(self.removed)
        row.addWidget(remove)


def image_bytes(image: QImage) -> Optional[bytes]:
    """``image`` as PNG, or JPEG where that is much smaller, scaled down to
    what a model looks at. ``None`` for an empty image."""
    if image.isNull():
        return None
    if max(image.width(), image.height()) > MAX_IMAGE_SIDE:
        image = image.scaled(
            MAX_IMAGE_SIDE, MAX_IMAGE_SIDE, Qt.KeepAspectRatio, Qt.SmoothTransformation
        )
    for form, quality in (("PNG", -1), ("JPEG", 85), ("JPEG", 60)):
        buffer = QBuffer()
        buffer.open(QIODevice.WriteOnly)
        image.save(buffer, form, quality)
        data = bytes(buffer.data())
        if len(data) <= MAX_IMAGE_BYTES:
            return data
    return data
