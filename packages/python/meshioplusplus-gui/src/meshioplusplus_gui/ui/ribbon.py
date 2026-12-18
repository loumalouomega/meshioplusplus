"""Task tabs backed by the same QActions as the menus and keyboard."""

from PySide6.QtCore import QEvent, QSize, Qt, Signal
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QScrollArea,
    QSizePolicy,
    QStackedWidget,
    QTabBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..operations import catalogue
from ..workspace import search_commands
from .appearance import _THEME_TOKENS, icon, themed_icon

# Each group lists action keys. Repeated commands share state across pages.
PAGES = {
    "Home": {
        "File": "open save",
        "Camera": "reset frame front back left right top bottom ortho bookmark restore",
        "Display": "edges wire points translucent clip split_view axes theme presentation",
        "Layers": "scenes isolate show_all",
        "Capture": "capture",
    },
    "CAD": {
        "Model": "cad_new cad_open cad_save",
        "Create": "cad_Box cad_Cylinder cad_Sphere",
        "Profile": "cad_Sketch cad_Revolve",
        "Features": "cad_Combine cad_Hole cad_Extrude cad_Fillet",
        "Transform": "cad_Move cad_Rotate",
        "Pattern": "cad_Linear",
        "Pick": "off faces pick_edges",
        "History": "undo redo",
        "Mesh": "cad_surface",
    },
    "Mesh": {
        "History": "undo redo",
        "Edit": "clean surface skin flip local_edit operation",
        "CAD meshing": "mesh_surface volume layers",
        "Selection": "off faces pick_edges clear_selection",
    },
    "Solve": {
        "Problem": "new_problem problem",
        "Setup": "add_material assign_section add_condition",
        "Check": "preflight",
        "Solver case": "export_case import_case",
        "Runs": "runs studies",
    },
    "Results": {
        "Time series": "series",
        "Colour": "explore solid range auto range_steps style",
        "Shape": "deform ghost extrema",
        "Extract": "history import_history envelope events analysis workflow_tools workflow_builder results_table compare",
        "Line samples": "pick_probe probe clear_probes plots calculator",
        "Solver": "runs",
        "Output": "capture save",
    },
    "Inspect": {
        "Picking": "off faces pick_edges query clear_selection",
        "Sets": "selections",
        "Model": "entities find node_ids cell_ids shrink free_edges non_manifold",
        "Analysis": "quality quality_dock measure probe plots",
        "Layers": "documents tree frame isolate show_all",
    },
    "Tools": {
        "Documents": "start_page open series save save_project open_project close",
        "Automation": "run macro pipeline graph assistant studies",
        "Workspace": "documents tree cad_model problem selections console plots clip quality_dock measure calculator style runs local_edit",
    },
}

_BUTTON_MENUS = {
    "range": ("range_data", "range_visible"),
    "cad_Box": ("cad_Prism",),
    "cad_Cylinder": ("cad_Cone",),
    "cad_Sphere": ("cad_Torus",),
    "cad_Sketch": ("cad_Slot",),
    "cad_Hole": ("cad_Counterbore",),
    "cad_Fillet": ("cad_Chamfer",),
    "cad_Move": ("cad_Scale", "cad_Mirror"),
    "cad_Linear": ("cad_Circular",),
}

_SYMBOLS = {
    "cad_new": "project",
    "cad_model": "tree",
    "cad_open": "open",
    "cad_save": "save",
    "cad_surface": "surface",
    "restore": "recall",
    "translucent": "xray",
    "show_all": "layers",
    "solid": "volume",
    "clear_probes": "close",
    "pick_edges": "edges",
    "clear_selection": "close",
    "quality": "plots",
    "quality_dock": "quality_check",
    "measure": "ruler",
    "clip": "slice",
    "split_view": "split",
    "calculator": "operation",
    "entities": "table",
    "style": "palette",
    "runs": "run",
    "graph": "pipeline",
    "assistant": "search",
    "studies": "plots",
    "local_edit": "operation",
    "range_steps": "range",
    "range_visible": "range",
    "range_data": "range",
    "results_table": "table",
    "compare": "compare",
    "find": "search",
    "node_ids": "ids",
    "cell_ids": "ids",
    "non_manifold": "free_edges",
    "documents": "layers",
    "mesh_surface": "surface",
    "macro": "save",
    "save_project": "project",
    "open_project": "open",
    "start_page": "start",
    "new_problem": "problem",
    "add_material": "material",
    "assign_section": "layers",
    "add_condition": "force",
    "preflight": "quality_check",
    "export_case": "export",
    "import_history": "import",
    "import_case": "import",
    "selections": "selection",
}


class Ribbon(QWidget):
    operation_requested = Signal(str)

    def __init__(self, actions, parent):
        super().__init__(parent)
        self.setObjectName("ribbon")
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.actions_by_key = actions
        self.prerequisites = {}
        self.theme = "dark"
        self._icons = {}
        self.directions = []
        self.views = QToolButton()
        self.views.setText("Views")
        self.views.setToolTip("Front, back, left, right, top and bottom views")
        self.views.setIconSize(QSize(20, 20))
        self.views.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        self.views.setPopupMode(QToolButton.InstantPopup)
        self.views.setMenu(QMenu(self.views))
        self.views.hide()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        header = QHBoxLayout()
        layout.addLayout(header)
        self.tabs = QTabBar()
        self.tabs.setIconSize(QSize(16, 16))
        self.tabs.setExpanding(False)
        self.tabs.setDrawBase(False)
        header.addWidget(self.tabs)
        self.panels = QToolButton()
        self.panels.setText("Panels")
        self.panels.setAccessibleName("Panels for the current tab")
        self.panels.setToolTip("Open a panel for this task")
        self.panels.setPopupMode(QToolButton.InstantPopup)
        self.panels.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.panels.setFocusPolicy(Qt.StrongFocus)
        header.addWidget(self.panels)
        self.panels.setVisible(False)
        groups = {
            "CAD": ("Geometry",),
            "Mesh": ("Mesh",),
            "Solve": ("Materials and loads", "Solver and studies"),
            "Results": ("Results and plots",),
            "Tools": ("Workflows and learning",),
        }
        self.task_menus = {}
        available = getattr(parent, "panel_menus", {})
        for page, titles in groups.items():
            popup = QMenu(self.panels)
            for title in titles:
                if title in available:
                    if popup.actions():
                        popup.addSeparator()
                    for action in available[title].actions():
                        popup.addAction(action)
            if popup.actions():
                self.task_menus[page] = popup
        self.tabs.currentChanged.connect(self._task_panels)
        header.addStretch()
        console = QToolButton()
        console.setDefaultAction(actions["console"])
        console.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        header.addWidget(console)
        self.search = search = QAction("Find command", self)
        search.setShortcut("Ctrl+Shift+P")
        search.triggered.connect(self.find_command)
        self.addAction(search)
        button = QToolButton()
        button.setDefaultAction(search)
        button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        header.addWidget(button)
        self.compact = QAction("Icons only", self)
        self.compact.setCheckable(True)
        self.compact.toggled.connect(self._compact)
        button = QToolButton()
        button.setDefaultAction(self.compact)
        header.addWidget(button)
        self.fold = QAction(self)
        self.fold.setShortcut("Ctrl+F1")
        self.fold.triggered.connect(self.toggle)
        self.addAction(self.fold)
        button = QToolButton()
        button.setDefaultAction(self.fold)
        header.addWidget(button)
        self.stack = QStackedWidget()
        self.scroll = QScrollArea()
        self.scroll.setFrameShape(QScrollArea.NoFrame)
        self.scroll.setWidgetResizable(True)
        self.scroll.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.scroll.setWidget(self.stack)
        layout.addWidget(self.scroll)
        self.groups = {}
        self.tab_keys = []
        for title, groups in PAGES.items():
            index = self.tabs.addTab(title)
            shortcut = f"Alt+{index + 1}"
            self.tabs.setTabToolTip(
                index, f"{title} ({shortcut}) · Down to enter tools"
            )
            action = QAction(f"{title} tab", self)
            action.setShortcut(shortcut)
            action.triggered.connect(lambda checked=False, i=index: self._focus_tab(i))
            self.addAction(action)
            self.tab_keys.append(action)
            page = QWidget()
            row = QHBoxLayout(page)
            row.setContentsMargins(4, 3, 4, 4)
            self.stack.addWidget(page)
            for name, keys in groups.items():
                group = QWidget()
                self.groups[f"{title}/{name}"] = group
                group.setObjectName("group")
                column = QVBoxLayout(group)
                column.setContentsMargins(2, 0, 6, 0)
                column.setSpacing(1)
                buttons = QHBoxLayout()
                buttons.setSpacing(2)
                column.addLayout(buttons)
                for key in keys.split():
                    action = actions[key]
                    self._icons[action] = _SYMBOLS.get(key, key)
                    button = QToolButton()
                    button.setDefaultAction(action)
                    if key in _BUTTON_MENUS:
                        menu = QMenu(button)
                        menu.addAction(action)
                        for extra in _BUTTON_MENUS[key]:
                            self._icons[actions[extra]] = _SYMBOLS.get(extra, extra)
                            menu.addAction(actions[extra])
                        button.setMenu(menu)
                        button.setPopupMode(QToolButton.MenuButtonPopup)
                    button.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
                    button.setIconSize(QSize(20, 20))
                    if key in ("front", "back", "left", "right", "top", "bottom"):
                        if not self.directions:
                            buttons.addWidget(self.views)
                        self.directions.append(button)
                        self.views.menu().addAction(action)
                    buttons.addWidget(button)
                caption = QLabel(name)
                caption.setAlignment(Qt.AlignCenter)
                caption.setObjectName("caption")
                column.addWidget(caption)
                row.addWidget(group)
            row.addStretch()
        for tool in self.stack.findChildren(QToolButton):
            tool.setFocusPolicy(Qt.StrongFocus)
            tool.installEventFilter(self)
        self.tabs.setAccessibleName("Ribbon tabs")
        self.tabs.installEventFilter(self)
        self.tabs.currentChanged.connect(self.stack.setCurrentIndex)
        self.tabs.currentChanged.connect(self._fit)
        self.tabs.tabBarClicked.connect(self._select)
        self.tabs.tabBarDoubleClicked.connect(self.toggle)
        self._icons.update({self.search: "search", self.compact: "points"})
        self._task_panels(self.tabs.currentIndex())
        self.set_theme("dark")

    def show_hints(self, visible):
        for i, title in enumerate(PAGES):
            self.tabs.setTabText(i, f"{i + 1}  {title}" if visible else title)

    def _focus_tab(self, index):
        self.show_hints(False)
        self.tabs.setCurrentIndex(index)
        self._select(index)
        self.tabs.setFocus(Qt.ShortcutFocusReason)

    def _task_panels(self, index):
        popup = self.task_menus.get(list(PAGES)[index])
        self.panels.setMenu(popup)
        self.panels.setVisible(popup is not None)

    def eventFilter(self, widget, event):
        if event.type() == QEvent.KeyPress and event.modifiers() == Qt.NoModifier:
            key = event.key()
            if widget is self.tabs:
                if key != Qt.Key_Down:
                    return False
                self._collapse(False)
            elif key == Qt.Key_Up:
                self.tabs.setFocus()
                return True
            elif key not in (Qt.Key_Left, Qt.Key_Right, Qt.Key_Home, Qt.Key_End):
                return False
            tools = [
                t
                for t in self.stack.currentWidget().findChildren(QToolButton)
                if t.isVisible() and t.isEnabled()
            ]
            if tools:
                index = 0
                if key == Qt.Key_End:
                    index = -1
                elif widget in tools and key != Qt.Key_Home:
                    forward = (key == Qt.Key_Right) != self.isRightToLeft()
                    index = (tools.index(widget) + (1 if forward else -1)) % len(tools)
                tools[index].setFocus(Qt.TabFocusReason)
                self.scroll.ensureWidgetVisible(tools[index])
                return True
        return super().eventFilter(widget, event)

    def set_theme(self, theme):
        self.theme = theme
        for i, symbol in enumerate(
            ("start", "volume", "edges", "run", "plots", "query", "operation")
        ):
            self.tabs.setTabIcon(i, icon(symbol, _THEME_TOKENS[theme]["icon_stroke"]))
        self.panels.setIcon(themed_icon("layers", theme))
        self.views.setIcon(themed_icon("volume", theme))
        for action, symbol in self._icons.items():
            action.setIcon(themed_icon(symbol, theme))
        self._collapse(self.scroll.isHidden())
        self._fit()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()

    def _compact(self, on):
        for button in self.stack.findChildren(QToolButton):
            button.setToolButtonStyle(
                Qt.ToolButtonIconOnly if on else Qt.ToolButtonTextUnderIcon
            )
        for label in self.stack.findChildren(QLabel, "caption"):
            label.setVisible(not on)
        self._fit()

    def _fit(self):
        # Size to the active page, even if a hidden page has stale layout hints.
        page = self.stack.currentWidget()
        home = self.stack.currentIndex() == 0
        if home:
            self.views.hide()
            for button in self.directions:
                button.show()

        def measure():
            for group in page.findChildren(QWidget, "group"):
                group.layout().activate()
            page.layout().activate()
            return page.sizeHint()

        def size_buttons(icons_only):
            for button in page.findChildren(QToolButton):
                button.setToolButtonStyle(
                    Qt.ToolButtonIconOnly if icons_only else Qt.ToolButtonTextUnderIcon
                )
                button.setMinimumWidth(34 if icons_only else 44)
            return measure()

        size = size_buttons(self.compact.isChecked())
        if home and size.width() > self.width():
            for button in self.directions:
                button.hide()
            self.views.show()
            size = measure()
        # Keep group captions as landmarks when labels would force scrolling.
        if size.width() > self.width() and not self.compact.isChecked():
            size = size_buttons(True)
        self.stack.setFixedSize(size)
        extra = (
            self.scroll.horizontalScrollBar().sizeHint().height()
            if self.width() < size.width()
            else 0
        )
        self.scroll.setFixedHeight(size.height() + extra)

    def _select(self, index):
        self._collapse(False)
        self.scroll.horizontalScrollBar().setValue(0)

    def toggle(self):
        self._collapse(not self.scroll.isHidden())

    def _collapse(self, collapsed):
        self.scroll.setVisible(not collapsed)
        self.fold.setIcon(
            themed_icon("expand" if collapsed else "collapse", self.theme)
        )
        self.fold.setText("Expand ribbon" if collapsed else "Collapse ribbon")

    def set_hidden_groups(self, hidden):
        for key, box in self.groups.items():
            box.setVisible(key not in hidden)
        self._fit()

    def customise(self):
        from .workspace_profiles import GroupEditor

        dialog = GroupEditor(self)
        if dialog.exec():
            self.set_hidden_groups(dialog.hidden())
        dialog.deleteLater()

    def find_command(self):
        dialog = QDialog(self)
        dialog.setWindowTitle("Find command")
        dialog.resize(640, 430)
        layout = QVBoxLayout(dialog)
        edit = QLineEdit()
        edit.setPlaceholderText("Search commands…")
        edit.addAction(themed_icon("search", self.theme), QLineEdit.LeadingPosition)
        edit.setClearButtonEnabled(True)
        results = QListWidget()
        layout.addWidget(edit)
        layout.addWidget(results)
        edit.setAccessibleName("Find command")
        results.setAccessibleName("Matching commands")
        results.setWordWrap(True)

        operations = catalogue() if self.actions_by_key["operation"].isEnabled() else ()

        def filter_commands(query):
            query = query.casefold().replace("_", " ").strip()
            results.clear()
            entries = [
                (key, f"{a.text()} {a.iconText()}", a.isEnabled())
                for key, a in self.actions_by_key.items()
            ]
            offered = set()
            for key, _label, enabled in search_commands(entries, query):
                action = self.actions_by_key[key]
                label = action.text().replace("&", "").replace("_", " ")
                if enabled and not action.shortcut().isEmpty():
                    label += "    " + action.shortcut().toString()
                if not enabled:
                    label += "  ·  " + (
                        action.statusTip() or action.toolTip() or "Unavailable"
                    )
                item = QListWidgetItem(action.icon(), label)
                item.setData(Qt.UserRole, key)
                if not enabled:
                    item.setFlags(item.flags() & ~Qt.ItemIsEnabled)
                    item.setToolTip(
                        action.statusTip()
                        or action.toolTip()
                        or "Not available with the current state"
                    )
                results.addItem(item)
                if not enabled and query:
                    fix = self.prerequisites.get(key)
                    other = self.actions_by_key.get(fix)
                    if other and other.isEnabled() and fix not in offered:
                        offered.add(fix)
                        link = QListWidgetItem(
                            other.icon(), "    → " + other.text().replace("&", "")
                        )
                        link.setData(Qt.UserRole, fix)
                        results.addItem(link)
            for name in operations:
                if query in name.replace("_", " "):
                    item = QListWidgetItem("Operation  ·  " + name)
                    item.setData(Qt.UserRole, "op:" + name)
                    results.addItem(item)
            results.setCurrentRow(0)

        filter_commands("")
        edit.textChanged.connect(filter_commands)
        edit.returnPressed.connect(dialog.accept)
        results.itemActivated.connect(dialog.accept)
        if dialog.exec() and results.currentItem():
            key = results.currentItem().data(Qt.UserRole)
            if key.startswith("op:"):
                self.operation_requested.emit(key[3:])
            elif self.actions_by_key[key].isEnabled():
                self.actions_by_key[key].trigger()
        dialog.deleteLater()
