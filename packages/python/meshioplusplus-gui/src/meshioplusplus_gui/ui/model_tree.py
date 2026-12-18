"""Model hierarchy, per-document styling and saved scenes."""

from __future__ import annotations

from PySide6.QtCore import QSignalBlocker, Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QColorDialog,
    QDockWidget,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QPushButton,
    QSlider,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..session import call_text
from .appearance import icon, themed_icon


class ModelTreeDock(QDockWidget):
    """Keep the hierarchy and scene controls in sync with the session."""

    document_selected = Signal(str)
    field_selected = Signal(str, str)
    command = Signal(str)
    frame_requested = Signal()
    camera_requested = Signal(dict)

    def __init__(self, session, parent=None, *, scene=None):
        super().__init__("Model Tree", parent)
        self.setObjectName("model_tree_dock")
        self.setAccessibleName("Model tree panel")
        self.session = session
        self.scene = scene
        self.theme = "dark"
        self._icons = {}
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(8, 8, 8, 8)
        self.search = QLineEdit()
        self.search.setClearButtonEnabled(True)
        self.search.setPlaceholderText("Filter documents, regions and fields")
        self.search.setAccessibleName("Filter model tree")
        self.search.textChanged.connect(self.refresh)
        layout.addWidget(self.search)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Entity", "Count"])
        self.tree.setAccessibleName("Model hierarchy")
        header = self.tree.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.tree.setTextElideMode(Qt.ElideMiddle)
        self.tree.setIndentation(14)
        self.tree.currentItemChanged.connect(self._on_current_changed)
        self.tree.itemChanged.connect(self._checked)
        self.tree.itemDoubleClicked.connect(self._double_click)
        layout.addWidget(self.tree, 3)
        self.breadcrumb = QLabel()
        self.breadcrumb.setObjectName("caption")
        self.breadcrumb.setTextFormat(Qt.PlainText)
        self.breadcrumb.setWordWrap(True)
        layout.addWidget(self.breadcrumb)

        self.controls = QWidget()
        controls = QVBoxLayout(self.controls)
        controls.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        for label, symbol, slot in (
            ("Frame", "frame", lambda: self.frame_requested.emit()),
            ("Solo", "isolate", lambda: self._run("show_layers", isolate=True)),
            ("Show all", "layers", lambda: self._run("show_layers")),
        ):
            button = QPushButton(icon(symbol), label)
            self._icons[button] = symbol
            button.clicked.connect(slot)
            row.addWidget(button)
        controls.addLayout(row)
        row = QHBoxLayout()
        row.addWidget(QLabel("Opacity"))
        self.opacity = QSlider(Qt.Horizontal)
        self.opacity.setRange(0, 100)
        self.opacity.setAccessibleName("Active document opacity")
        self.opacity.setTracking(False)
        self.percent = QLabel()
        self.opacity.sliderMoved.connect(lambda v: self.percent.setText(f"{v}%"))
        self.opacity.valueChanged.connect(
            lambda v: self._run("set_view", opacity=v / 100)
        )
        row.addWidget(self.opacity, 1)
        row.addWidget(self.percent)
        controls.addLayout(row)
        row = QHBoxLayout()
        self.colours = {}
        self._swatches = {}
        for key, label in (("color", "Solid"), ("edge_color", "Edges")):
            button = QPushButton(label)
            button.clicked.connect(lambda checked=False, k=key: self._colour(k))
            row.addWidget(button)
            self.colours[key] = button
        reset = QPushButton("Defaults")
        reset.setToolTip("Reset solid and edge colours and opacity")
        reset.clicked.connect(
            lambda: self._run("set_view", color=None, edge_color=None, opacity=1.0)
        )
        row.addWidget(reset)
        controls.addLayout(row)
        layout.addWidget(self.controls)

        row = QHBoxLayout()
        heading = QLabel("SAVED SCENES")
        heading.setObjectName("caption")
        row.addWidget(heading, 1)
        self.save = QPushButton(icon("bookmark"), "Save scene")
        self._icons[self.save] = "bookmark"
        self.save.clicked.connect(self._save)
        row.addWidget(self.save)
        layout.addLayout(row)
        self.scenes = QListWidget()
        self.scenes.setAccessibleName("Saved scenes")
        self.scenes.setMinimumHeight(80)
        self.scenes.setIconSize(self.save.iconSize())
        self.scenes.setToolTip("Double-click a scene or press Enter to restore it")
        self.scenes.currentRowChanged.connect(self._scene_selected)
        self.scenes.itemActivated.connect(lambda *_: self._restore())
        layout.addWidget(self.scenes, 1)
        self.details = QLabel()
        self.details.setTextFormat(Qt.PlainText)
        self.details.setObjectName("caption")
        self.details.setWordWrap(True)
        layout.addWidget(self.details)
        row = QHBoxLayout()
        self.restore = QPushButton("Restore")
        self.restore.clicked.connect(self._restore)
        row.addWidget(self.restore)
        self.camera_only = QPushButton("Camera only")
        self.camera_only.clicked.connect(self._camera_only)
        row.addWidget(self.camera_only)
        self.more = QToolButton()
        self.more.setText("•••")
        self.more.setToolTip("Replace, rename or delete the selected scene")
        self.more.setAccessibleName("Manage selected scene")
        menu = QMenu(self.more)
        menu.addAction("Replace with current view…", self._replace)
        menu.addAction("Rename…", self._rename)
        menu.addAction("Delete…", self._delete)
        self.more.setMenu(menu)
        self.more.setPopupMode(QToolButton.InstantPopup)
        row.addWidget(self.more)
        layout.addLayout(row)
        self.setWidget(body)
        self.set_theme(self.theme)

    def set_theme(self, theme):
        self.theme = theme
        self.node_icons = {
            kind: themed_icon(symbol, theme)
            for kind, symbol in {
                "document": "volume",
                "blocks": "layers",
                "block": "edges",
                "regions": "selection",
                "region": "faces",
                "fields": "swatch",
                "field": "wave",
                "series": "series",
                "groups": "tree",
                "group": "layers",
            }.items()
        }
        self.refresh()
        for button, symbol in self._icons.items():
            button.setIcon(themed_icon(symbol, theme))
        for i in range(self.scenes.count()):
            self.scenes.item(i).setIcon(themed_icon("scenes", theme))

    def _run(self, method, *args, **kwargs):
        self.command.emit(call_text("session", method, *args, **kwargs))

    def refresh(self):
        doc = self.session.document()
        self.controls.setEnabled(doc is not None)
        self.save.setEnabled(doc is not None)
        with QSignalBlocker(self.tree):
            self._sync_branch(
                self.tree.invisibleRootItem(),
                self.session.model_tree(search=self.search.text()),
                0,
            )
            current = self.tree.currentItem()
            if (
                current is not None
                and current.data(0, Qt.UserRole).document != self.session.active
            ):
                self.tree.setCurrentItem(None)
        self.breadcrumb.setText(doc.name if doc else "Open a document to begin")
        if doc:
            with QSignalBlocker(self.opacity):
                self.opacity.setValue(round(doc.view.opacity * 100))
            self.percent.setText(f"{self.opacity.value()}%")
            for key, default in (
                ("color", (0.28, 0.61, 0.95)),
                ("edge_color", (0, 0, 0)),
            ):
                colour = QColor.fromRgbF(*(getattr(doc.view, key) or default))
                if self._swatches.get(key) != colour.name():
                    self._swatches[key] = colour.name()
                    self.colours[key].setIcon(icon("swatch", colour.name()))
        self.refresh_scenes()

    def _sync_branch(self, parent, nodes, depth):
        # Reuse items so view changes preserve scroll, focus and expansion.
        for i, node in enumerate(nodes):
            item = parent.child(i)
            if item is None or item.data(0, Qt.UserRole).key != node.key:
                item = QTreeWidgetItem()
                parent.insertChild(i, item)
                item.setExpanded(depth < 2)
            item.setText(0, node.label)
            item.setIcon(0, self.node_icons[node.kind])
            item.setTextAlignment(1, Qt.AlignRight | Qt.AlignVCenter)
            item.setText(1, f"{node.count:,}" if node.count else "")
            item.setData(0, Qt.UserRole, node)
            item.setToolTip(0, node.breadcrumb)
            if node.kind == "document":
                item.setCheckState(0, Qt.Checked if node.visible else Qt.Unchecked)
                font = item.font(0)
                font.setBold(node.document == self.session.active)
                item.setFont(0, font)
            self._sync_branch(item, node.children, depth + 1)
            if self.search.text().strip():
                item.setExpanded(True)
        while parent.childCount() > len(nodes):
            parent.takeChild(len(nodes))

    def _checked(self, item, column):
        node = item.data(0, Qt.UserRole)
        if node.kind == "document":
            self._run(
                "set_view",
                document=node.document,
                visible=item.checkState(0) == Qt.Checked,
            )

    def _double_click(self, item, column):
        node = item.data(0, Qt.UserRole)
        if node.kind == "document":
            self.document_selected.emit(node.document)
            self.frame_requested.emit()

    def _on_current_changed(self, current, _previous):
        if current is None:
            return
        node = current.data(0, Qt.UserRole)
        if node.document and node.kind in ("document", "field"):
            self.document_selected.emit(node.document)
            if node.kind == "field":
                self.field_selected.emit(node.document, node.label)
        self.breadcrumb.setText(node.breadcrumb)

    def _colour(self, key):
        value = getattr(self.session.document().view, key)
        initial = (
            QColor.fromRgbF(*value)
            if value
            else QColor("#479cf2" if key == "color" else "#000000")
        )
        colour = QColorDialog.getColor(initial, self, "Choose layer colour")
        if colour.isValid():
            changes = {"color_by": None} if key == "color" else {"show_edges": True}
            self._run("set_view", **{key: colour.getRgbF()[:3]}, **changes)

    def refresh_scenes(self, selected=None):
        names = list(self.session.view_presets)
        selected = selected or self._name()
        if names != [self.scenes.item(i).text() for i in range(self.scenes.count())]:
            with QSignalBlocker(self.scenes):
                self.scenes.clear()
                for name in names:
                    QListWidgetItem(
                        themed_icon("scenes", self.theme), name, self.scenes
                    )
        for control in (self.scenes, self.restore, self.camera_only, self.more):
            control.setVisible(bool(names))
        if names:
            self.scenes.setCurrentRow(names.index(selected) if selected in names else 0)
        self._scene_selected()

    def _name(self):
        item = self.scenes.currentItem()
        return item.text() if item else None

    def _scene_selected(self):
        scene = self.session.view_presets.get(self._name())
        self.restore.setEnabled(bool(scene and self.session.documents))
        self.more.setEnabled(bool(scene))
        self.camera_only.setEnabled(bool(scene and scene.get("camera")))
        if not scene:
            self.details.setText("Save the camera, layers and results in your project.")
            return
        if "camera" not in scene:
            self.details.setText("Visibility preset")
            return
        layers = scene["documents"]
        active = scene["active"]
        layer = layers[active]
        visible = sum(d["view"]["visible"] for d in layers.values())
        parts = [
            active,
            layer["view"]["color_by"] or "Solid",
            f"{visible}/{len(layers)} visible",
        ]
        if scene.get("clip"):
            parts.append(scene["clip"]["mode"].title())
        if layer["time"] is not None:
            parts.append(f't = {layer["time"]:g}')
        missing = [
            name
            for name, saved in layers.items()
            if name not in self.session.documents
            or self.session.documents[name].doc_id != saved["id"]
        ]
        if missing:
            parts.append("Missing or replaced: " + ", ".join(missing))
            self.restore.setEnabled(False)
        self.details.setText("  ·  ".join(parts))

    def _save(self):
        number = 1
        while f"Scene {number}" in self.session.view_presets:
            number += 1
        name, ok = QInputDialog.getText(
            self, "Save scene", "Scene name", text=f"Scene {number}"
        )
        if ok and name.strip():
            self._snapshot(name.strip())

    def _snapshot(self, name, replace=False):
        self._run(
            "save_scene",
            name,
            camera=self.scene.camera_state() if self.scene else None,
            clip=self.scene.clip_plane_state() if self.scene else None,
            replace=replace,
        )

    def _restore(self):
        if self.restore.isEnabled() and self._name():
            self._run("apply_view_preset", self._name())

    def _camera_only(self):
        self.camera_requested.emit(self.session.view_presets[self._name()]["camera"])

    def _rename(self):
        name = self._name()
        target, ok = QInputDialog.getText(self, "Rename scene", "Scene name", text=name)
        if ok and target.strip() and target.strip() != name:
            self._run("rename_scene", name, target.strip())

    def _confirm(self, verb):
        return (
            QMessageBox.question(
                self, "Saved scenes", f"{verb} scene “{self._name()}”?"
            )
            == QMessageBox.Yes
        )

    def _replace(self):
        if self._confirm("Replace"):
            self._snapshot(self._name(), replace=True)

    def _delete(self):
        if self._confirm("Delete"):
            self._run("delete_scene", self._name())
