"""Keyboard cues and dialog focus for one desktop workbench."""

from PySide6.QtCore import QEvent, QObject, Qt, QTimer
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox


class Navigation(QObject):
    def __init__(self, window):
        super().__init__(window)
        self.window = window
        self.invokers = {}
        window.installEventFilter(self)

    def eventFilter(self, obj, event):
        kind = event.type()
        if obj is self.window and kind == QEvent.Show:
            QApplication.instance().installEventFilter(self)
        elif obj is self.window and kind == QEvent.Hide:
            QApplication.instance().removeEventFilter(self)
            self.invokers.clear()
        elif kind in (QEvent.KeyPress, QEvent.KeyRelease) and event.key() == Qt.Key_Alt:
            if self.window.isActiveWindow() and not event.isAutoRepeat():
                self.window.ribbon.show_hints(kind == QEvent.KeyPress)
        elif kind == QEvent.WindowDeactivate and obj is self.window:
            self.window.ribbon.show_hints(False)
        elif kind == QEvent.Show and isinstance(obj, QDialog) and obj.isModal():
            parent = obj.parentWidget()
            if parent and (parent is self.window or self.window.isAncestorOf(parent)):
                if isinstance(obj, QMessageBox) and obj.icon() in (
                    QMessageBox.Warning,
                    QMessageBox.Critical,
                ):
                    # The modal dialog itself is already announced by Qt.
                    self.window.messages.post(
                        f"{obj.windowTitle()}: {obj.text()}", alert=False
                    )
                control = parent.window().focusWidget()
                if control is not None:
                    self.invokers[obj] = control
        elif kind == QEvent.Hide and isinstance(obj, QDialog):
            control = self.invokers.pop(obj, None)
            if control is not None:
                # The original control may be deleted as a consequence of
                # accepting. The timer belongs to it and dies with it.
                QTimer.singleShot(0, control, lambda: self.restore(control))
        return False

    @staticmethod
    def restore(control):
        if (
            control.isEnabled()
            and control.isVisible()
            and control.window().isActiveWindow()
        ):
            control.setFocus(Qt.OtherFocusReason)
