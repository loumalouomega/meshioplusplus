"""Start page, recent projects and missing-file resolver dialogs (18.1.1.2)."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..project import MissingFileIssue, recent_projects
from ..project_revisions import pending_recoveries
from ..tutorials import TUTORIALS
from .appearance import themed_icon


class MissingFileResolverDialog(QDialog):
    """Interactive resolver mapping missing/corrupt asset IDs to replacement paths."""

    def __init__(self, issues: list[MissingFileIssue], parent=None):
        super().__init__(parent)
        self.setWindowTitle("Resolve missing project files")
        self.resize(680, 340)
        self.issues = list(issues)
        self.relinks: dict[str, str] = {}

        theme = getattr(parent, "theme", "dark")
        layout = QVBoxLayout(self)
        note = QLabel(
            "One or more study files are missing or changed. "
            "Select a replacement file for each entry, or continue without relinking."
        )
        note.setWordWrap(True)
        layout.addWidget(note)

        self.table = QTableWidget(len(self.issues), 4)
        self.table.setHorizontalHeaderLabels(
            ["Name", "Reason", "Expected path", "Replacement"]
        )
        self.table.setAccessibleName("Missing project files")
        for row, iss in enumerate(self.issues):
            self.table.setItem(row, 0, QTableWidgetItem(f"{iss.name} ({iss.kind})"))
            self.table.setItem(row, 1, QTableWidgetItem(iss.reason))
            self.table.setItem(row, 2, QTableWidgetItem(iss.expected_path))
            btn = QPushButton("Browse...")
            btn.setIcon(themed_icon("open", theme))
            btn.clicked.connect(
                lambda _=False, r=row, aid=iss.asset_id: self._browse(r, aid)
            )
            self.table.setCellWidget(row, 3, btn)
        self.table.resizeColumnsToContents()
        layout.addWidget(self.table, 1)

        find = QPushButton("Find exact matches in a folder...")
        find.setIcon(themed_icon("search", theme))
        find.clicked.connect(lambda: self.propose())
        layout.addWidget(find)
        self.note = QLabel("")
        self.note.setWordWrap(True)
        layout.addWidget(self.note)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def propose(self, folder=None):
        """Search ``folder`` (asked for when omitted) for files whose checksum
        equals the expected one and use only those; files that merely share
        a name are listed, not applied."""
        from ..project_revisions import propose_relinks

        if folder is None:
            folder = QFileDialog.getExistingDirectory(self, "Search folder")
            if not folder:
                return None
        found = propose_relinks(self.issues, [folder])
        for asset_id, path in found["proposals"].items():
            self.set_relink(asset_id, path)
        names = {i.asset_id: i.name for i in self.issues}
        parts = [f"{len(found['proposals'])} exact match(es) applied"]
        if found["candidates"]:
            parts.append(
                "same name but different content, not applied: "
                + ", ".join(names[a] for a in found["candidates"])
            )
        if found["unmatched"]:
            parts.append(
                "not found: " + ", ".join(names[a] for a in found["unmatched"])
            )
        self.note.setText("; ".join(parts))
        return found

    def _browse(self, row: int, asset_id: str) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Locate missing file")
        if path:
            self.set_relink(asset_id, path, row=row)

    def set_relink(
        self, asset_id: str, path: str, *, row: Optional[int] = None
    ) -> None:
        self.relinks[asset_id] = str(path)
        if row is None:
            for i, iss in enumerate(self.issues):
                if iss.asset_id == asset_id:
                    row = i
                    break
        if row is not None:
            widget = self.table.cellWidget(row, 3)
            if isinstance(widget, QPushButton):
                widget.setText(Path(path).name)
                widget.setToolTip(str(path))


class EmptyView(QWidget):
    """Keep opening a mesh discoverable when the startup dialog is disabled."""

    def __init__(self, window):
        super().__init__(window)
        self.setObjectName("emptyView")
        self.setAttribute(Qt.WA_StyledBackground)
        layout = QVBoxLayout(self)
        layout.setAlignment(Qt.AlignCenter)
        layout.setSpacing(12)
        self.mark = QLabel()
        self.mark.setAlignment(Qt.AlignCenter)
        layout.addWidget(self.mark)
        title = QLabel("Drop a mesh here")
        title.setAlignment(Qt.AlignCenter)
        title.setObjectName("welcomeTitle")
        layout.addWidget(title)
        actions = QHBoxLayout()
        for key, label in (
            ("open", "Open mesh"),
            ("series", "Time series"),
            ("open_project", "Project"),
        ):
            button = QToolButton()
            button.setDefaultAction(window.commands[key])
            button.setText(label)
            button.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
            button.setIconSize(QSize(22, 22))
            button.setFocusPolicy(Qt.StrongFocus)
            actions.addWidget(button)
        layout.addLayout(actions)
        samples = QPushButton("Browse sample gallery")
        samples.setFlat(True)
        samples.clicked.connect(window.gallery_dock.show)
        layout.addWidget(samples)
        self.set_theme(window.theme)

    def set_theme(self, theme):
        self.mark.setPixmap(themed_icon("wire", theme).pixmap(60, 60))


class StartPageDialog(QDialog):
    """Start page: recent projects and the ways to begin. Opening a project
    leaves its embedded scripts inert.

    The *Open mesh*, *Open series* and *Open project* buttons close the page
    and emit their signal, so the window runs its own dialog for them.
    """

    tutorial_requested = Signal(str)
    project_chosen = Signal(str)
    open_mesh_requested = Signal()
    open_series_requested = Signal()
    open_project_requested = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("meshio++ — Start")
        self.resize(680, 460)
        self.selected_project: Optional[str] = None

        theme = getattr(parent, "theme", "dark")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(22, 18, 22, 18)
        layout.setSpacing(10)
        heading = QLabel("meshio++")
        heading.setObjectName("welcomeTitle")
        layout.addWidget(heading)
        begin = QHBoxLayout()
        for text, signal, symbol in (
            ("Open mesh...", self.open_mesh_requested, "wire"),
            ("Open series...", self.open_series_requested, "series"),
            ("Open project...", self.open_project_requested, "project"),
        ):
            button = QPushButton(text)
            button.setIcon(themed_icon(symbol, theme))
            button.setIconSize(QSize(21, 21))
            button.clicked.connect(lambda _=False, sig=signal: self._begin(sig))
            begin.addWidget(button)
        layout.addLayout(begin)

        recent = recent_projects()
        self.recoverable = pending_recoveries([i.get("path", "") for i in recent])
        self.recovery_note = QLabel()
        self.recovery_note.setWordWrap(True)
        self.recovery_note.setVisible(bool(self.recoverable))
        if self.recoverable:
            self.recovery_note.setText(
                "Newer autosave found for: "
                + ", ".join(Path(p).name for p, _ in self.recoverable)
                + ". Open Window → Project recovery to compare it with the last save."
            )
        layout.addWidget(self.recovery_note)

        title = QLabel("Recent projects")
        title.setObjectName("section")
        layout.addWidget(title)

        self.recent_list = QListWidget()
        self.recent_list.setAccessibleName("Recent projects")
        marked = {p for p, _ in self.recoverable}
        for item in recent:
            flag = "  [newer autosave]" if item.get("path") in marked else ""
            entry = QListWidgetItem(
                f"{item.get('title', '')}  —  {item.get('path', '')}{flag}"
            )
            entry.setIcon(themed_icon("project", theme))
            entry.setData(Qt.UserRole, item.get("path", ""))
            self.recent_list.addItem(entry)
        self.recent_list.itemDoubleClicked.connect(self._accept_selected)
        if not recent:
            title.setText("Recent projects will appear here when you save a project.")
            title.setObjectName("caption")
            self.recent_list.hide()
        layout.addWidget(self.recent_list, 2)

        tut_title = QLabel("Tutorials")
        tut_title.setObjectName("section")
        layout.addWidget(tut_title)
        self.tutorial_list = QListWidget()
        self.tutorial_list.setAccessibleName("Tutorials")
        for tutorial in TUTORIALS:
            item = QListWidgetItem(themed_icon("play", theme), tutorial.title)
            item.setData(Qt.UserRole, tutorial.key)
            self.tutorial_list.addItem(item)
        self.tutorial_list.setCurrentRow(0)
        self.tutorial_list.itemActivated.connect(self._start_tutorial)
        self.tutorial_list.setMinimumHeight(
            self.tutorial_list.sizeHintForRow(0) * len(TUTORIALS) + 4
        )
        layout.addWidget(self.tutorial_list, 1)

        self.show_at_startup = QCheckBox("Show this page at startup")
        self.show_at_startup.setChecked(True)

        row = QHBoxLayout()
        row.addWidget(self.show_at_startup)
        open_btn = QPushButton("Open selected project")
        open_btn.setVisible(bool(recent))
        open_btn.setEnabled(False)
        self.recent_list.currentRowChanged.connect(
            lambda row: open_btn.setEnabled(row >= 0)
        )
        open_btn.setProperty("primaryTool", True)
        open_btn.clicked.connect(self._accept_selected)
        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.reject)
        row.addStretch()
        start = QPushButton("Start tutorial")
        start.setAutoDefault(False)
        start.clicked.connect(
            lambda: self._start_tutorial(self.tutorial_list.currentItem())
        )
        row.addWidget(start)
        row.addWidget(open_btn)
        row.addWidget(close_btn)
        layout.addLayout(row)

    def _start_tutorial(self, item):
        if item is not None:
            self.reject()
            self.tutorial_requested.emit(item.data(Qt.UserRole))

    def _begin(self, signal) -> None:
        # Close first: the window's file dialog must not open over this one.
        self.reject()
        signal.emit()

    def _accept_selected(self) -> None:
        item = self.recent_list.currentItem()
        if item is not None:
            self.selected_project = str(item.data(Qt.UserRole))
            self.project_chosen.emit(self.selected_project)
            self.accept()
