"""Portable, declarative workspace presets. Native window geometry stays local."""

import json
from math import isfinite
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from ..workspace import Workspace, preview_import
from .appearance import themed_icon
from .ribbon import PAGES


def snapshot(window):
    ribbon = window.ribbon
    grid = window.viewport_grid
    return dict(
        mode=grid.layout_model.mode,
        splitters=grid.splitter_ratios(),
        tab=list(PAGES)[ribbon.tabs.currentIndex()],
        hidden=[key for key, box in ribbon.groups.items() if box.isHidden()],
        compact=ribbon.compact.isChecked(),
        quick_access=list(window.quick_workspace.quick_access),
    )


def restore(window, view):
    ribbon = window.ribbon
    grid = window.viewport_grid
    mode = view.get("mode")
    if mode in ("1_pane", "2_pane", "4_pane"):
        if grid.layout_model.mode != mode:
            grid.set_mode(mode)
        grid.set_splitter_ratios(view.get("splitters", []))
    if "quick_access" in view:
        window.quick_workspace.quick_access = list(view["quick_access"])
        window._rebuild_quick_access()
    if view.get("tab") in PAGES:
        ribbon.tabs.setCurrentIndex(list(PAGES).index(view["tab"]))
    if "compact" in view:
        ribbon.compact.setChecked(view["compact"])
    ribbon.set_hidden_groups(view.get("hidden", []))


def portable(window):
    return dict(
        version=1,
        view=snapshot(window),
        docks=[
            name for name, dock in window._dock_widgets().items() if not dock.isHidden()
        ],
    )


def review(window, data):
    if (
        not isinstance(data, dict)
        or data.get("version") != 1
        or not isinstance(data.get("view"), dict)
    ):
        raise ValueError("Expected a version 1 desktop layout.")
    view = data["view"]
    if (
        view.get("mode") not in ("1_pane", "2_pane", "4_pane")
        or view.get("tab") not in PAGES
        or not isinstance(view.get("compact"), bool)
    ):
        raise ValueError("Unknown viewport or ribbon settings.")
    for keys in (data.get("docks"), view.get("hidden"), view.get("quick_access")):
        if not isinstance(keys, list) or not all(isinstance(k, str) for k in keys):
            raise ValueError("Expected lists of panel, group and command names.")
    ratios = view.get("splitters")
    if not isinstance(ratios, list) or not all(
        isinstance(row, list)
        and all(
            isinstance(x, (int, float)) and isfinite(x) and 0 <= x <= 1 for x in row
        )
        for row in ratios
    ):
        raise ValueError("Invalid splitter ratios.")
    missing = preview_import(
        Workspace(quick_access=view["quick_access"]), window.commands
    )["unavailable"]
    missing += sorted(set(data["docks"]) - window._dock_widgets().keys())
    missing += sorted(set(view["hidden"]) - window.ribbon.groups.keys())
    shown = [
        dock.windowTitle()
        for name, dock in window._dock_widgets().items()
        if name in data["docks"]
    ]
    return "\n".join(
        [
            f"Tab · {view['tab']}     Panes · {view['mode'][0]}",
            "Panels · " + (", ".join(shown) or "None"),
            "Hidden groups · " + (", ".join(view["hidden"]) or "None"),
            "Quick access · " + (", ".join(view["quick_access"]) or "None"),
            "Unavailable · " + (", ".join(missing) or "None"),
        ]
    )


def exchange(window, loading):
    try:
        if loading:
            path, _ = QFileDialog.getOpenFileName(
                window, "Import layout", filter="Layouts (*.json)"
            )
            if not path:
                return
            data = json.loads(Path(path).read_text(encoding="utf-8"))
            details = review(window, data)
            if (
                QMessageBox.question(
                    window,
                    "Apply this layout?",
                    details,
                    QMessageBox.Apply | QMessageBox.Cancel,
                    QMessageBox.Cancel,
                )
                != QMessageBox.Apply
            ):
                return
            restore(window, data["view"])
            for name, dock in window._dock_widgets().items():
                dock.setVisible(name in data["docks"])
        else:
            path, _ = QFileDialog.getSaveFileName(
                window, "Export layout", "layout.json", "Layouts (*.json)"
            )
            if path:
                Path(path).write_text(
                    json.dumps(portable(window), indent=2) + "\n", encoding="utf-8"
                )
    except (ValueError, OSError, OverflowError) as exc:
        QMessageBox.warning(window, "Workspace layout", str(exc))


class GroupEditor(QDialog):
    def __init__(self, ribbon):
        super().__init__(ribbon)
        self.setWindowTitle("Customise ribbon")
        self.resize(450, 530)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Choose groups to show on each tab."))
        self.search = QLineEdit()
        self.search.setPlaceholderText("Filter tabs and groups…")
        self.search.setAccessibleName("Filter ribbon groups")
        self.search.setClearButtonEnabled(True)
        self.search.addAction(
            themed_icon("search", ribbon.theme), QLineEdit.LeadingPosition
        )
        self.search.textChanged.connect(self.filter_groups)
        layout.addWidget(self.search)
        self.groups = QListWidget()
        self.groups.setAccessibleName("Ribbon groups")
        layout.addWidget(self.groups)
        for key, widget in ribbon.groups.items():
            item = QListWidgetItem(key.replace("/", "  /  "), self.groups)
            item.setData(Qt.UserRole, key)
            item.setCheckState(Qt.Unchecked if widget.isHidden() else Qt.Checked)
        buttons = QDialogButtonBox(
            QDialogButtonBox.Ok | QDialogButtonBox.Cancel | QDialogButtonBox.Reset
        )
        buttons.button(QDialogButtonBox.Reset).clicked.connect(self.reset)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def filter_groups(self, text):
        for index in range(self.groups.count()):
            item = self.groups.item(index)
            item.setHidden(text.casefold().strip() not in item.text().casefold())

    def reset(self):
        for i in range(self.groups.count()):
            self.groups.item(i).setCheckState(Qt.Checked)

    def hidden(self):
        return [
            self.groups.item(i).data(Qt.UserRole)
            for i in range(self.groups.count())
            if self.groups.item(i).checkState() == Qt.Unchecked
        ]


class QuickEditor(QDialog):
    """Edit a copy of the strip, keeping commands from absent providers."""

    def __init__(self, window):
        super().__init__(window)
        self.setWindowTitle("Customise quick access")
        self.resize(540, 570)
        layout = QVBoxLayout(self)
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search by command or identifier…")
        self.search.setAccessibleName("Find a command to pin")
        layout.addWidget(self.search)
        self.search.setClearButtonEnabled(True)
        self.available = QListWidget()
        self.available.setAccessibleName("Available commands")
        layout.addWidget(self.available)
        self.pins = QListWidget()
        self.pins.setAccessibleName("Pinned commands in toolbar order")
        controls = QHBoxLayout()
        layout.addLayout(controls)
        for label, slot, glyph in (
            ("Pin", self.pin, "pin"),
            ("Unpin", self.unpin, "close"),
            ("Move up", lambda: self.move(-1), "up"),
            ("Move down", lambda: self.move(1), "down"),
        ):
            button = QPushButton(label)
            button.setIcon(themed_icon(glyph, window.theme))
            button.clicked.connect(slot)
            controls.addWidget(button)
        layout.addWidget(self.pins)
        buttons = QDialogButtonBox(
            QDialogButtonBox.Ok | QDialogButtonBox.Cancel | QDialogButtonBox.Reset
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        buttons.button(QDialogButtonBox.Reset).clicked.connect(
            lambda: self.populate(window.QUICK_ACCESS_DEFAULTS)
        )
        layout.addWidget(buttons)
        for key in sorted(window.commands):
            self.add_item(self.available, key)
        self.populate(window.quick_workspace.quick_access)
        self.available.itemActivated.connect(self.pin)
        self.search.textChanged.connect(self.filter_items)

    def add_item(self, box, key):
        action = self.parent().commands.get(key)
        if action is None:
            item = QListWidgetItem("Unavailable · " + key, box)
        else:
            item = QListWidgetItem(
                action.icon(), action.text().replace("&", "") + "    ·    " + key, box
            )
        item.setData(Qt.UserRole, key)

    def populate(self, keys):
        self.pins.clear()
        for key in keys:
            self.add_item(self.pins, key)
        self.pins.setCurrentRow(0)

    def filter_items(self, query):
        self.available.setCurrentRow(-1)
        for i in range(self.available.count()):
            item = self.available.item(i)
            item.setHidden(query.casefold() not in item.text().casefold())
            if not item.isHidden() and self.available.currentRow() < 0:
                self.available.setCurrentRow(i)

    def keys(self):
        return [self.pins.item(i).data(Qt.UserRole) for i in range(self.pins.count())]

    def pin(self, *_):
        item = self.available.currentItem()
        if item and not item.isHidden():
            key = item.data(Qt.UserRole)
            if key not in self.keys():
                self.add_item(self.pins, key)
            self.pins.setCurrentRow(self.keys().index(key))

    def unpin(self):
        self.pins.takeItem(self.pins.currentRow())

    def move(self, delta):
        row = self.pins.currentRow()
        if row >= 0 and 0 <= row + delta < self.pins.count():
            self.pins.insertItem(row + delta, self.pins.takeItem(row))
            self.pins.setCurrentRow(row + delta)
