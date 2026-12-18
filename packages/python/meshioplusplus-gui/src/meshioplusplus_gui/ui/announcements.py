"""Accessible workspace messages and a short, window-local review history."""

from collections import deque
from heapq import nsmallest

from PySide6 import QtGui
from PySide6.QtCore import QObject, QTimer
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QPlainTextEdit,
    QVBoxLayout,
)

from .. import results_display as rd
from ..readout import _locate


def selection_summary(doc, cells):
    """Report a few original IDs without concatenating all cell data blocks."""
    groups = []
    if cells:
        # A series step can replace the mesh while a working set still exists.
        if cells[-1] >= sum(len(block) for block in doc.mesh.cells):
            return f"{doc.name}: Selection outside the current mesh"
        key = rd.id_source(doc.mesh, "cell")
        ids = []
        for index in cells[:5]:
            if key is None:
                ids.append(index + 1)
            else:
                block, local = _locate(doc.mesh, index)
                ids.append(int(doc.mesh.cell_data[key][block][local]))
        groups.append(("cell", len(cells), ids))
    for kind in ("face", "edge"):
        selected = doc.selection[kind + "s"]
        if selected:
            groups.append((kind, len(selected), nsmallest(5, selected)))
    parts = []
    for kind, count, ids in groups:
        label = kind if count == 1 else f"{count} {kind}s"
        more = f" and {count - len(ids)} more" if count > len(ids) else ""
        parts.append(f"{label} {', '.join(map(str, ids))}{more}")
    return f"{doc.name}: " + (", ".join(parts) if parts else "Selection cleared")


class Announcements(QObject):
    """Keep rapid frame changes and repeated progress events out of speech."""

    def __init__(self, window):
        super().__init__(window)
        self.history = deque(maxlen=100)
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.timeout.connect(self._flush)
        self.pending = None
        self._progress = None

    def cancel_frame(self):
        self.timer.stop()
        self.pending = None

    def frame(self, message, final):
        if final:
            self.post(message)
        else:
            self.pending = message
            self.timer.start(600)

    def _flush(self):
        if self.pending:
            self.post(self.pending)

    def progress(self, stage, fraction):
        percent = None if fraction < 0 else min(100, int(fraction * 100))
        bucket = None if percent is None else percent // 10
        if self._progress != (stage, bucket):
            self._progress = (stage, bucket)
            self.post(stage if percent is None else f"{stage} {percent}%")

    def post(self, message, *, alert=True):
        self.cancel_frame()
        if not message or (self.history and self.history[0] == message):
            return
        self.history.appendleft(message)
        status = self.parent().statusBar()
        status.setAccessibleDescription(message)
        if not alert or not QtGui.QAccessible.isActive():
            return
        if hasattr(QtGui, "QAccessibleAnnouncementEvent"):
            event = QtGui.QAccessibleAnnouncementEvent(status, message)
        else:  # Qt before 6.8
            event = QtGui.QAccessibleEvent(status, QtGui.QAccessible.Event.Alert)
        QtGui.QAccessible.updateAccessibility(event)

    def review(self):
        dialog = QDialog(self.parent())
        dialog.setWindowTitle("Recent messages")
        dialog.resize(560, 360)
        layout = QVBoxLayout(dialog)
        hint = QLabel("Newest first   ·   Ctrl+C copies selected text")
        hint.setWordWrap(True)
        layout.addWidget(hint)
        log = QPlainTextEdit(dialog)
        log.setAccessibleName("Recent messages, newest first")
        log.setReadOnly(True)
        log.setPlaceholderText("No messages yet")
        log.setPlainText("\n\n".join(self.history))
        layout.addWidget(log)
        buttons = QDialogButtonBox(QDialogButtonBox.Close)
        close = buttons.button(QDialogButtonBox.Close)
        close.setIcon(QtGui.QIcon())
        close.setDefault(True)
        buttons.rejected.connect(dialog.reject)
        clear = buttons.addButton("Clear history", QDialogButtonBox.ResetRole)
        clear.setAutoDefault(False)
        clear.setEnabled(bool(self.history))
        clear.clicked.connect(self.history.clear)
        clear.clicked.connect(log.clear)
        clear.clicked.connect(lambda: clear.setEnabled(False))
        layout.addWidget(buttons)
        log.setFocus()
        dialog.exec()
        dialog.deleteLater()
