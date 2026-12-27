"""One editor for desktop preferences. Changes are staged until acceptance."""

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .appearance import THEMES, themed_icon

# default, minimum, maximum, unit
LIMITS = {
    "autosave_minutes": (5, 0, 1440, " min"),
    "recent_limit": (12, 0, 100, " files"),
    "brush_radius": (20, 1, 500, " px"),
    "xray_opacity": (35, 1, 99, " %"),
    "playback_fps": (4, 1, 30, " fps"),
    "text_percent": (100, 100, 200, " %"),
}


def read_options(prefs):
    """Ignore individual malformed settings from older or edited files."""
    values = {}
    for key, (default, low, high, _) in LIMITS.items():
        value = prefs.get(key)
        values[key] = value if type(value) is int and low <= value <= high else default
    values["reduce_motion"] = prefs.get("reduce_motion") is True
    return values


class Preferences(QDialog):
    def __init__(self, window):
        super().__init__(window)
        self.setWindowTitle("Preferences")
        self.setObjectName("preferences")
        self.resize(490, 340)
        layout = QVBoxLayout(self)
        tabs = QTabWidget()
        layout.addWidget(tabs)
        self.fields = {}

        def page(title, glyph, description):
            panel = QWidget()
            form = QFormLayout(panel)
            form.setContentsMargins(18, 18, 18, 18)
            form.setVerticalSpacing(14)
            form.setRowWrapPolicy(QFormLayout.WrapLongRows)
            hint = QLabel(description)
            hint.setObjectName("caption")
            hint.setWordWrap(True)
            form.addRow(hint)
            tabs.addTab(panel, themed_icon(glyph, window.theme), title)
            return form

        def number(form, key, label):
            _, low, high, suffix = LIMITS[key]
            spin = self.fields[key] = QSpinBox()
            spin.setRange(low, high)
            spin.setButtonSymbols(QSpinBox.PlusMinus)
            spin.setSuffix(suffix)
            if low == 0:
                spin.setSpecialValueText("Off")
            form.addRow(label, spin)

        display = page(
            "Appearance", "palette", "Choose how the desktop and viewport look."
        )
        self.theme = QComboBox()
        for key in THEMES:
            self.theme.addItem(key.replace("_", " ").capitalize(), key)
        display.addRow("&Theme", self.theme)
        self.white = QCheckBox("Keep the viewport white across themes")
        self.compact = QCheckBox("Show only icons in the ribbon")
        self.motion = QCheckBox("Reduce motion when arranging panels")
        for field in (self.white, self.compact, self.motion):
            display.addRow(field)
        number(display, "text_percent", "Te&xt size")

        tools = page(
            "Interaction",
            "query",
            "Set tool defaults for this workspace. X-ray opacity takes effect the next time you enable X-ray.",
        )
        number(tools, "brush_radius", "Selection &brush radius")
        number(tools, "xray_opacity", "&X-ray opacity")
        number(tools, "playback_fps", "&Playback speed")

        files = page(
            "Files",
            "open",
            "Autosave applies to project folders. Lowering the recent file limit removes older entries from the menu.",
        )
        self.start = QCheckBox("Show the start page at launch")
        files.addRow(self.start)
        number(files, "autosave_minutes", "&Autosave interval")
        number(files, "recent_limit", "&Recent meshes")
        buttons = QDialogButtonBox(
            QDialogButtonBox.Ok
            | QDialogButtonBox.Cancel
            | QDialogButtonBox.RestoreDefaults
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        buttons.button(QDialogButtonBox.RestoreDefaults).clicked.connect(
            lambda: self.load({})
        )
        layout.addWidget(buttons)
        self.load(
            dict(
                window.options,
                theme=window.theme,
                white=window.white_canvas.isChecked(),
                compact=window.ribbon.compact.isChecked(),
                start=window.start_page_at_launch,
                playback_fps=window.time_bar.fps.value(),
            )
        )

    def load(self, values):
        self.theme.setCurrentIndex(self.theme.findData(values.get("theme", "dark")))
        self.white.setChecked(values.get("white", False))
        self.compact.setChecked(values.get("compact", False))
        self.start.setChecked(values.get("start", True))
        options = read_options(values)
        self.motion.setChecked(options["reduce_motion"])
        for key, field in self.fields.items():
            field.setValue(options[key])

    def apply(self, window):
        window.set_theme(self.theme.currentData())
        window.white_canvas.setChecked(self.white.isChecked())
        window.ribbon.compact.setChecked(self.compact.isChecked())
        window.start_page_at_launch = self.start.isChecked()
        options = {key: field.value() for key, field in self.fields.items()}
        window.apply_options(dict(options, reduce_motion=self.motion.isChecked()))
