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
        self.command_button = QPushButton("Use step command")
        self.command_button.clicked.connect(self.trigger_step)
        layout.addWidget(self.command_button)
        self.example_button = QPushButton("Use offline sensor data")
        self.example_button.clicked.connect(self.sensor_step)
        self.example_button.hide()
        layout.addWidget(self.example_button)
        self.command_button.setEnabled(False)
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
        self.progress = None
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
        if key != "sensor":
            doc = next(
                (
                    d
                    for d in session.documents.values()
                    if getattr(d, "tutorial_key", None) == key
                ),
                None,
            )
            if doc is None:
                doc = tutorials.add_fixture(progress.tutorial, session)
            else:
                session.activate(doc.name)
            progress.document_id = doc.doc_id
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
        self.example_button.setVisible(p.tutorial.key == "sensor" and not p.finished)
        self.command_button.setEnabled(
            not p.finished
            and not p.blocked(self.window.session)
            and p.current.command in getattr(self.window, "commands", {})
        )
        self.command_button.setText(
            f"Use step command · {p.current.command}"
            if p.current
            else "Use step command"
        )
        if p.finished:
            self.hint.setText("Tutorial complete")
        else:
            self.hint.setText(p.blocked(self.window.session) or p.current.text)

    def trigger_step(self):
        if self.progress and self.progress.current:
            step = self.progress.current
            action = self.window.commands.get(step.command)
            if action is None or not action.isEnabled():
                self.hint.setText(step.needs or "Command unavailable")
            else:
                action.trigger()

    def sensor_step(self):
        tutorials.sensor_example(self.window.session, self.progress)
        self.refresh()

    def cleanup(self):
        self.progress = None
        self.command_button.setEnabled(False)
        self.example_button.hide()
        self.steps.clear()
        names = tutorials.remove_tutorial_data(self.window.session)
        self.hint.setText(f"Removed {len(names)} tutorial document(s)")
        return names
