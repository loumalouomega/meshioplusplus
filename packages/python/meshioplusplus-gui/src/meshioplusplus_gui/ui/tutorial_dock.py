"""Step-by-step offline tutorials that follow the model's state."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import tutorials


class TutorialDock(QDockWidget):
    _ping = Signal()

    def __init__(self, window):
        super().__init__("Tutorials", window)
        self.setObjectName("tutorialDock")
        self.window = window
        self.progress = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.choice = QComboBox()
        self.choice.setAccessibleName("Tutorial")
        for t in tutorials.TUTORIALS:
            self.choice.addItem(t.title, t.key)
        layout.addWidget(self.choice)
        self.start_button = QPushButton("Start")
        self.start_button.clicked.connect(self.start)
        layout.addWidget(self.start_button)
        self.steps = QListWidget()
        self.steps.setAccessibleName("Tutorial steps")
        self.steps.setWordWrap(True)
        self.steps.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        layout.addWidget(self.steps)
        self.hint = QLabel()
        self.hint.setWordWrap(True)
        self.hint.setTextFormat(Qt.PlainText)
        layout.addWidget(self.hint)
        self.clean_button = QPushButton("Remove tutorial data")
        self.clean_button.clicked.connect(self.cleanup)
        layout.addWidget(self.clean_button)
        self._ping.connect(self._changed)  # queued onto the GUI thread
        window.session.subscribe(lambda *_: self._ping.emit())
        window.session.subscribe_log(self._ping.emit)

    def _changed(self):
        if self.progress is not None:
            self.refresh()

    def start(self):
        self.progress = tutorials.start(self.choice.currentData(), self.window.session)
        self.refresh()

    def saved_progress(self):
        """Where the person is, as plain data for the workspace, or ``None``."""
        return None if self.progress is None else self.progress.to_dict()

    def resume(self, data):
        """Pick a tutorial up after a restart. The disposable model is added
        again when the session no longer has it; steps already done stay done.
        Returns ``True`` when something was resumed."""
        try:
            progress = tutorials.Progress.from_dict(data)
        except (KeyError, TypeError, ValueError):
            return False
        key = progress.tutorial.key
        session = self.window.session
        if key != "sensor" and f"tutorial-{key}" not in session.documents:
            session.add(progress.tutorial.make_fixture(), f"tutorial-{key}")
        self.progress = progress
        index = self.choice.findData(key)
        if index >= 0:
            self.choice.setCurrentIndex(index)
        self.refresh()
        return True

    def refresh(self):
        p = self.progress
        if p is None:
            return
        p.update(self.window.session)
        self.steps.clear()
        for i, step in enumerate(p.tutorial.steps):
            mark = "✔" if i < p.done else "▶" if i == p.done else "○"
            cmd = f" (command: {step.command})" if step.command else ""
            self.steps.addItem(QListWidgetItem(f"{mark} {step.text}{cmd}"))
        if p.finished:
            self.hint.setText("Tutorial complete")
        else:
            self.hint.setText(p.blocked(self.window.session) or p.current.text)

    def cleanup(self):
        names = tutorials.remove_tutorial_data(self.window.session)
        self.hint.setText(f"Removed {len(names)} tutorial document(s)")
        return names
