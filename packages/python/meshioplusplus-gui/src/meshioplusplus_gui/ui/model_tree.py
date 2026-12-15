"""Searchable hierarchical model tree dock (18.1.2)."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDockWidget,
    QLabel,
    QLineEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)


class ModelTreeDock(QDockWidget):
    """Tree of documents, blocks, nested regions, fields, time steps and display groups."""

    document_selected = Signal(str)
    field_selected = Signal(str, str)  # document, field_name

    def __init__(self, session, parent=None):
        super().__init__("Model Tree", parent)
        self.setObjectName("model_tree_dock")
        self.setAccessibleName("Model tree panel")
        self.session = session
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(6, 6, 6, 6)
        self.search = QLineEdit()
        self.search.setPlaceholderText("Filter model tree...")
        self.search.setAccessibleName("Filter model tree")
        self.search.textChanged.connect(self.refresh)
        self.breadcrumb = QLabel()
        self.breadcrumb.setObjectName("caption")
        self.breadcrumb.setWordWrap(True)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Entity", "Count"])
        self.tree.setAccessibleName("Model hierarchy")
        self.tree.currentItemChanged.connect(self._on_current_changed)
        layout.addWidget(self.search)
        layout.addWidget(self.breadcrumb)
        layout.addWidget(self.tree, 1)
        self.setWidget(body)

    def refresh(self) -> None:
        self.tree.clear()
        nodes = self.session.model_tree(search=self.search.text())
        for node in nodes:
            self.tree.addTopLevelItem(self._make_item(node))
        self.tree.expandToDepth(1)
        self.tree.resizeColumnToContents(0)  # names, not "Cla..."

    def _make_item(self, node) -> QTreeWidgetItem:
        item = QTreeWidgetItem([node.label, f"{node.count:,}" if node.count else ""])
        item.setData(0, Qt.UserRole, node)
        for child in node.children:
            item.addChild(self._make_item(child))
        return item

    def _on_current_changed(self, current, _previous) -> None:
        if current is None:
            self.breadcrumb.setText("")
            return
        node = current.data(0, Qt.UserRole)
        if node is None:
            return
        self.breadcrumb.setText(node.breadcrumb)
        if node.kind == "document" and node.document:
            self.document_selected.emit(node.document)
        elif node.kind == "field" and node.document:
            self.field_selected.emit(node.document, node.label)
