"""Always available document, camera and field controls for the viewport."""

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QSizePolicy,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
    QWidgetAction,
)

from ..results_display import format_value, is_part
from .appearance import colour_strip, themed_icon


class ViewBar(QWidget):
    def __init__(self, window):
        super().__init__(window)
        self.setAttribute(Qt.WA_StyledBackground)
        self.setObjectName("viewBar")
        self.setAccessibleName("Viewport controls")
        row = QHBoxLayout(self)
        row.setContentsMargins(6, 4, 6, 4)
        row.setSpacing(4)
        self.document = self._selector("Switch document", window.switch_menu)
        # Only the middle tools overflow. Both selectors remain reachable.
        tools = QToolBar("View and selection")
        tools.setIconSize(QSize(17, 17))
        tools.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        row.addWidget(tools, 1)
        for key in ("frame", "ortho"):
            tools.addAction(window.commands[key])
        tools.addSeparator()
        for key in ("off", "faces", "pick_edges", "query", "clear_selection"):
            tools.addAction(window.commands[key])
        tools.addSeparator()
        tools.addAction(window.commands["clip"])
        self.fields = QMenu(self)
        self.fields.aboutToShow.connect(self._populate)
        self.field = self._selector("Colour by", self.fields)
        self.field_box = window.field_box
        explore = QToolButton()
        explore.setDefaultAction(window.commands["explore"])
        row.addWidget(explore)
        self.set_theme(window.theme)

    def _selector(self, label, menu):
        button = QToolButton()
        button.setProperty("selector", True)
        button.setAccessibleName(label)
        button.setPopupMode(QToolButton.InstantPopup)
        button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        button.setMenu(menu)
        button.setFocusPolicy(Qt.StrongFocus)
        self.layout().addWidget(button)
        return button

    def resizeEvent(self, event):
        super().resizeEvent(event)
        for button in (self.document, self.field):
            button.setToolButtonStyle(
                Qt.ToolButtonIconOnly
                if self.width() < 570
                else Qt.ToolButtonTextBesideIcon
            )

    def _populate(self):
        # The Documents panel already knows which fields and groupings apply.
        self.fields.clear()
        search = QLineEdit()
        search.setPlaceholderText("Filter fields…")
        search.setAccessibleName("Filter colour fields")
        search.setClearButtonEnabled(True)
        edit = QWidgetAction(self.fields)
        edit.setDefaultWidget(search)
        self.fields.addAction(edit)
        choices = []
        for index in range(self.field_box.count()):
            text = self.field_box.itemText(index)
            action = self.fields.addAction(text.replace("&", "&&"))
            choices.append((text.casefold(), action))
            action.setCheckable(True)
            action.setChecked(index == self.field_box.currentIndex())
            action.triggered.connect(
                lambda checked=False, value=text: self.field_box.setCurrentText(value)
            )

        def filter_fields(text):
            for name, action in choices:
                action.setVisible(text.casefold() in name)

        def choose_first():
            for _, action in choices:
                if action.isVisible():
                    self.fields.close()
                    action.trigger()
                    break

        search.textChanged.connect(filter_fields)
        search.returnPressed.connect(choose_first)
        search.setFocus()

    def refresh(self, doc):
        for button, text in (
            (self.document, doc.name if doc else "No document"),
            (self.field, doc.view.color_by if doc and doc.view.color_by else "Solid"),
        ):
            button.setEnabled(doc is not None)
            button.setToolTip(f"{button.accessibleName()} · {text}")
            short = button.fontMetrics().elidedText(text, Qt.ElideMiddle, 145)
            button.setText(short.replace("&", "&&"))

    def set_theme(self, theme):
        self.document.setIcon(themed_icon("volume", theme))
        self.field.setIcon(themed_icon("swatch", theme))


class ColourScale(QWidget):
    """Show the active mapper's limits, including linked ranges and discrete bands."""

    def __init__(self, window):
        super().__init__()
        self.setObjectName("colourScale")
        self.setAttribute(Qt.WA_StyledBackground)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 8)
        row = QHBoxLayout()
        layout.addLayout(row)
        row.addWidget(QLabel("Colour range"), 1)
        self.mode = QLabel()
        self.mode.setObjectName("rangeMode")
        row.addWidget(self.mode)
        self.position = QToolButton()
        self.position.setAccessibleName("Move colour legend")
        self.position.setFocusPolicy(Qt.StrongFocus)
        self.position.clicked.connect(window.toggle_legend_position)
        row.addWidget(self.position)
        self.strip = QLabel()
        self.strip.setFixedHeight(10)
        self.strip.setScaledContents(True)
        self.strip.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        layout.addWidget(self.strip)
        ends = QHBoxLayout()
        self.low = QLabel()
        self.high = QLabel()
        ends.addWidget(self.low)
        ends.addStretch()
        ends.addWidget(self.high)
        layout.addLayout(ends)
        buttons = QHBoxLayout()
        for key in ("auto", "range_data", "range"):
            button = QToolButton()
            button.setDefaultAction(window.commands[key])
            button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
            button.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            button.setFocusPolicy(Qt.StrongFocus)
            buttons.addWidget(button)
        layout.addLayout(buttons)

    def refresh(self, scene, doc):
        entry = scene._entries.get(doc.name) if doc else None
        if not (
            entry
            and doc.view.visible
            and doc.view.color_by
            and not is_part(doc.view.color_by)
            and entry.mapper.GetScalarVisibility()
        ):
            self.hide()
            return
        view = doc.view
        horizontal = scene.scalar_bar.GetOrientation() == 0
        self.position.setArrowType(Qt.RightArrow if horizontal else Qt.DownArrow)
        self.position.setToolTip(
            "Move legend to right" if horizontal else "Move legend to bottom"
        )
        mode = "Automatic"
        if view.range is not None:
            mode = "Fixed"
        elif (view.color_by, view.component) in scene.shared_ranges:
            mode = "Linked"
        lut = entry.mapper.GetLookupTable()
        self.mode.setText(mode + (" · Log" if lut.GetScale() else ""))
        for label, value in zip((self.low, self.high), entry.mapper.GetScalarRange()):
            label.setText(format_value(value))
            label.setToolTip(str(value))
        key = (view.cmap, lut.GetNumberOfTableValues())
        if key != getattr(self, "_strip_key", None):
            self.strip.setPixmap(colour_strip(lut))
            self._strip_key = key
        self.show()
