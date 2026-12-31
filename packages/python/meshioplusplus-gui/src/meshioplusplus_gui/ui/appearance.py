"""Small line icons and a window-local dark palette for the mesh workbench."""

from PySide6.QtCore import QByteArray, Qt
from PySide6.QtGui import QColor, QIcon, QImage, QPainter, QPalette, QPixmap
from PySide6.QtSvg import QSvgRenderer

_CUBE = "M3 7l9-5 9 5v10l-9 5-9-5z M3 7l9 5 9-5 M12 12v10"
_PATHS = {
    "split": "M2 4h20v16H2zM12 4v16M12 12h10",
    "xray": "M3 8l9-5 9 5-9 5zM3 8v8l9 5 9-5V8M12 13v8M3 16l9-5 9 5",
    "recall": "M6 11V3h12v8M4 16h11a4 4 0 0 0 4-4M9 11l-5 5 5 5",
    "ruler": "M2 16L16 2l6 6L8 22zM6 12l3 3M10 8l2 2M14 4l3 3",
    "palette": "M3 4h18v16H3zM9 4v16M15 4v16M3 12h18",
    "up": "M12 20V4m-7 7 7-7 7 7",
    "down": "M12 4v16m-7-7 7 7 7-7",
    "copy": "M8 8h13v13H8zM15 5V3H3v12h2",
    "keyboard": "M2 5h20v14H2zM5 9h1m3 0h1m3 0h1m3 0h1M5 12h1m3 0h1m3 0h1m3 0h1M8 15h8",
    "info": "M22 12a10 10 0 1 1-20 0 10 10 0 0 1 20 0M10 10h2v7M10 17h4M12 6.5v.5",
    "fluid": "M12 2C10 6 5 10 5 14a7 7 0 0 0 14 0c0-4-5-8-7-12zM8 14q0 3 3 4",
    "force": "M4 20L19 5M9 5h10v10M3 16v5h5",
    "material": "M3 8l9-5 9 5-9 5zM3 12l9 5 9-5M3 16l9 5 9-5",
    "pattern": "M21 12a9 9 0 1 1-18 0 9 9 0 0 1 18 0M8 8h1v1H8zM15 8h1v1h-1zM8 15h1v1H8zM15 15h1v1h-1z",
    "heat": "M9 14V5a3 3 0 0 1 6 0v9a5 5 0 1 1-6 0M12 9v9M18 5h3M18 9h2",
    "link": "M9 14l6-6M7 10l-3 3a5 5 0 0 0 7 7l3-3M10 7l3-3a5 5 0 0 1 7 7l-3 3",
    "quality_check": "M4 3h16v18H4zM7 12l3 3 7-7",
    "flow": "M2 6c10 0 10 12 20 12M2 12c8 0 8 9 15 9M7 3c7 0 7 9 15 9M18 7l4 5-6 1",
    "wave": "M2 12c4-26 6 26 10 0s6 26 10 0",
    "beam": "M4 3h16v3h-6v12h6v3H4v-3h6V6H4z",
    "frame": "M3 9V3h6 M15 3h6v6 M21 15v6h-6 M9 21H3v-6 M8 8h8v8H8z",
    "scenes": "M3 6h15v14H3z M6 16l4-5 3 3 2-2 3 4 M7 3h14v14",
    "swatch": "M3 4h18v16H3z M6 7h12M6 9h12M6 11h12M6 13h12M6 15h12M6 17h12",
    "explore": "M2 21h20M4 18v-5h3v5M10 18V4h3v14M16 18V9h3v9",
    "open": "M2 19V5h7l3 3h7v3 M2 19l3-8h17l-3 8z",
    "play": "M6 4l13 8L6 20z",
    "pause": "M6 4h4v16H6z M14 4h4v16h-4z",
    "first": "M5 4v16 M19 4L8 12l11 8z",
    "last": "M19 4v16 M5 4l11 8-11 8z",
    "previous": "M16 5l-8 7 8 7",
    "next": "M8 5l8 7-8 7",
    "reverse": "M3 12l8-7v14z M12 12l8-7v14z",
    "pin": "M10 3h10v10l-4-1-4 4-1 5-8-8 5-1 4-4z M7 17l-5 5",
    "series": "M3 5h14v10H3z M7 19h14V9 M9 8l3 2-3 2z",
    "save": "M3 3h14l4 4v14H3z M7 3v6h9V3 M7 21v-8h10v8",
    "capture": "M2 7h5l2-3h6l2 3h5v13H2z M16 13a4 4 0 1 1-8 0 4 4 0 0 1 8 0",
    "close": "M6 6l12 12M6 18L18 6",
    "undo": "M9 5l-6 6 6 6 M3 11h11q7 0 7 8",
    "clean": "M14 9l6-6 M10 8l6 6-5 7H2l3-9z M6 12l7 6",
    "surface": "M2 13l9-6 11 4-9 6z M11 7l2 10 M2 13l20-2",
    "skin": _CUBE + " M3 17l9-5 9 5",
    "flip": "M6 17V3l-4 4M6 3l4 4 M18 7v14l-4-4M18 21l4-4",
    "operation": "M3 6h5m4 0h9M3 17h10m4 0h4 M8 3h4v6H8z M13 14h4v6h-4z",
    "pipeline": "M2 3h7v6H2z M15 15h7v6h-7z M9 6h9v5m-3-3 3 3 3-3",
    "volume": _CUBE,
    "layers": "M2 7l10-5 10 5-10 5z M2 12l10 5 10-5 M2 17l10 5 10-5",
    "pick_probe": "M2 19a3 3 0 1 0 6 0a3 3 0 1 0 -6 0 M16 5a3 3 0 1 0 6 0a3 3 0 1 0 -6 0 M7 17L17 7 M3 12V3h9 M3 10l4-4 3 2 3-4",
    "probe": "M3 16h5v5H3z M16 3h5v5h-5z M8 16l8-8 M11 10l3 3",
    "range": "M7 4H3v16h4M17 4h4v16h-4M7 12h10M10 9l-3 3 3 3M14 9l3 3-3 3",
    "auto": "M3 18l10-10 3 3L6 21zM6 3v6M3 6h6M18 14v6m-3-3h6M18 2v4m-2-2h4",
    "reset": "M3 9V3m0 6h6M3 9a9 9 0 1 1 1 9",
    "chat": "M4 4h16v12H11l-5 5v-5H4z M8 8h8M8 12h5",
    "extensions": "M3 4h18v7H3z M3 14h18v7H3z M7 7.5h1M7 17.5h1",
    "chat_history": "M3 9V4m0 5h5M3 9a9 9 0 1 1 1 7 M12 7v5l4 2",
    "plus": "M12 4v16M4 12h16",
    "attach": "M20 11l-8 8a5 5 0 0 1-7-7l9-9a3.5 3.5 0 0 1 5 5l-9 9a2 2 0 0 1-3-3l8-8",
    "send": "M3 11L21 3l-7 18-3-8z M11 13L21 3",
    "stop": "M6 6h12v12H6z",
    "nav_cube": "M5 9l7-4 7 4v7l-7 4-7-4z M5 9l7 4 7-4 M12 13v7 M9 2h6 M2 10v5 M22 10v5",
    "axes": "M6 3v15h15 M6 18L18 6 M3 6l3-3 3 3 M18 15l3 3-3 3",
    "ortho": "M3 3h13v13H3z M8 8h13v13H8z",
    "front": "M4 4h16v16H4z M8 16V8h8M8 12h6",
    "top": "M4 4h16v16H4z M8 8h8m-4 0v9",
    "right": "M4 4h16v16H4z M8 12h8l-4-4m4 4-4 4",
    "wire": _CUBE + " M3 7l9 15 9-15 M3 17L12 2l9 15",
    "edges": "M3 20L10 3l11 17z M3 20l9-6 9 6 M12 14L10 3",
    "points": " ".join(f"M{x} {y}h1v1h-1z" for x in (4, 11, 18) for y in (4, 11, 18)),
    "off": "M5 3l15 10-8 1-3 7z",
    "faces": "M3 7l9-5 9 5-9 5z M3 7v10l9 5V12 M6 10v8m3-6v8",
    "console": "M2 4h20v16H2z M6 9l3 3-3 3M12 15h5",
    "plots": "M3 3v18h18M6 15l4-6 4 4 7-9",
    "run": "M6 3l15 9-15 9z",
    "search": "M17 10a7 7 0 1 1-14 0 7 7 0 0 1 14 0M15 15l6 6",
    "collapse": "M5 15l7-7 7 7",
    "expand": "M5 9l7 7 7-7",
    "bookmark": "M6 3h12v18l-6-5-6 5z",
    "isolate": "M2 12Q12 -3 22 12Q12 27 2 12zM15 12a3 3 0 1 1-6 0 3 3 0 0 1 6 0",
    "redo": "M15 5l6 6-6 6 M21 11H10q-7 0-7 8",
    "back": "M4 4h16v16H4z M8 8h6a2 2 0 0 1 0 4H8m0 0h7a2 2 0 0 1 0 4H8V8",
    "bottom": "M4 4h16v16H4z M8 16h8m-4-8v8",
    "left": "M4 4h16v16H4z M16 12H8l4-4m-4 4 4 4",
    "tree": "M4 4h6v4H4z M12 10h8v4h-8z M12 16h8v4h-8z M7 8v10h5 M7 12h5",
    "theme": "M12 3a9 9 0 1 0 9 9 7 7 0 0 1-9-9z",
    "presentation": "M3 4h18v12H3z M8 20h8 M12 16v4",
    "project": "M3 5h7l2 2h9v12H3z M8 13h8 M12 9v8",
    "query": "M12 2v6M12 16v6M2 12h6M16 12h6 M15 12a3 3 0 1 1-6 0 3 3 0 0 1 6 0",
    "problem": "M8 3h8v4H8z M5 5h3m8 0h3v16H5V5 M8 11h8M8 15h5",
    "export": "M12 15V3m-4 4 4-4 4 4 M4 13v8h16v-8",
    "import": "M12 3v12m-4-4 4 4 4-4 M4 13v8h16v-8",
    "selection": "M3 3h4M10 3h4M17 3h4v4M21 10v4M21 17v4h-4M14 21h-4M7 21H3v-4M3 14v-4M3 7V3",
    "start": "M3 11l9-8 9 8 M5 9v12h14V9 M10 21v-6h4v6",
    "deform": "M2 4h20v4H2z M2 13q10 7 20 0 M2 13v4q10 7 20 0v-4",
    "ghost": "M3 5h4M10 5h4M17 5h4M3 19h4M10 19h4M17 19h4M3 9v2M3 13v2M21 9v2M21 13v2",
    "extrema": "M12 2l5 7H7z M12 22l-5-7h10z M12 10v4",
    "ids": "M9 3L7 21M17 3l-2 18M4 9h17M3 15h17",
    "shrink": "M3 3h7v7H3z M14 3h7v7h-7z M3 14h7v7H3z M14 14h7v7h-7z",
    "free_edges": "M3 20V4h12 M21 9v11H9 M18 4l3 3",
    "compare": "M3 4h7v16H3z M14 4h7v16h-7z M12 2v20",
    "table": "M3 4h18v16H3z M3 9h18M3 14h18M9 4v16",
    "workflow_builder": "M4 6h6v4H4zM14 14h6v4h-6zM7 10v4h7M10 8h4",
    "workflow_tools": "M4 20h16M7 20V10M12 20V4M17 20v-7",
    "analysis": "M3 3v18h18M6 15c2-8 4-8 6 0s4 8 6 0",
    "events": "M3 3v18h18M6 16h4V8h4v8h4M3 12h18",
    "envelope": "M3 3v18h18M5 10l5-6 5 4 6-5M5 18l5-5 5 4 6-6M10 4v9M15 8v9",
    "history": "M3 3v18h18M6 17c3-8 5-8 7-3s4 1 7-9M13 3v18",
    "slice": "M3 7l9-5 9 5-9 5z M3 7v10l9 5 9-5V7 M2 14l10-4 10 4",
}

THEMES = ("dark", "light", "high_contrast")

_THEME_TOKENS = {
    "dark": {
        "window": "#1e232d",
        "text": "#e4eaf3",
        "button": "#2b3342",
        "base": "#181d26",
        "alt": "#283243",
        "highlight": "#25588b",
        "hi_text": "#ffffff",
        "placeholder": "#a7b3bf",
        "disabled": "#87929f",
        "bar": "#151922",
        "border": "#394455",
        "accent": "#71bcff",
        "dock": "#252c39",
        "caption": "#a4b3c7",
        "summary": "#c1d7f0",
        "section": "#86c4ff",
        "icon_stroke": "#c2d4eb",
        "ok": "#6fd394",
        "bad": "#ff8b80",
        "warn": "#e8c14f",
    },
    "light": {
        "window": "#f3f5f8",
        "text": "#1b222c",
        "button": "#ffffff",
        "base": "#ffffff",
        "alt": "#eef1f5",
        "highlight": "#1668b3",
        "hi_text": "#ffffff",
        "placeholder": "#5c6673",
        "disabled": "#7c8794",
        "bar": "#e4e8ee",
        "border": "#bcc4d0",
        "accent": "#1668b3",
        "dock": "#dfe4ec",
        "caption": "#44505f",
        "summary": "#1e3a5f",
        "section": "#13528c",
        "icon_stroke": "#16548a",
        "ok": "#1b7a3d",
        "bad": "#b3261e",
        "warn": "#8a5d00",
    },
    "high_contrast": {
        "window": "#000000",
        "text": "#ffffff",
        "button": "#111111",
        "base": "#000000",
        "alt": "#161616",
        "highlight": "#ffdd00",
        "hi_text": "#000000",
        "placeholder": "#d4d4d4",
        "disabled": "#9e9e9e",
        "bar": "#000000",
        "border": "#ffffff",
        "accent": "#ffdd00",
        "dock": "#1c1c1c",
        "caption": "#ffffff",
        "summary": "#ffdd00",
        "section": "#ffdd00",
        "icon_stroke": "#ffdd00",
        "ok": "#3dff7f",
        "bad": "#ff8080",
        "warn": "#ffdd00",
    },
}


def colour_strip(lut, simulation=None):
    """Sample a rendered colour scale, preserving discrete bands."""
    from ..accessibility import simulate

    count = lut.GetNumberOfTableValues()
    strip = QImage(256, 1, QImage.Format_RGB32)
    for x in range(strip.width()):
        rgb = lut.GetTableValue(x * count // strip.width())[:3]
        if simulation:
            rgb = simulate(rgb, simulation)
        strip.setPixelColor(x, 0, QColor.fromRgbF(*rgb))
    return QPixmap.fromImage(strip.scaled(256, 10))


def gradient_icon(name):
    """Sample the renderer's RGB strip, including reversed maps."""
    from ..render import COLORMAP_SIZE, _colormap_table

    data = _colormap_table(name)
    strip = QImage(data, COLORMAP_SIZE, 1, 3 * COLORMAP_SIZE, QImage.Format_RGB888)
    return QIcon(QPixmap.fromImage(strip.scaled(96, 20)))


def icon(name, stroke: str = "#c2d4eb"):
    if name.startswith("cad_"):
        from pathlib import Path

        from ..solid import ICONS

        path = Path(__file__).with_name("cad_icons") / (ICONS[name[4:]] + ".svg")
        svg = (
            path.read_text(encoding="utf-8")
            .replace("rgb(0%, 0%, 0%)", stroke)
            .replace("rgb(0%, 0%, 100%)", "#338bdb")
        )
    else:
        svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24">
    <path d="{_PATHS[name]}" fill="none" stroke="{stroke}" stroke-width="1.65"
          stroke-linejoin="round" stroke-linecap="round"/></svg>"""
    pixmap = QPixmap(64, 64)
    pixmap.fill(Qt.transparent)
    painter = QPainter(pixmap)
    QSvgRenderer(QByteArray(svg.encode())).render(painter)
    painter.end()
    return QIcon(pixmap)


def token(name, theme) -> str:
    """A colour of ``theme``, such as ``"ok"`` or ``"caption"``."""
    return _THEME_TOKENS[theme][name]


def themed_icon(name, theme):
    """Use contrasting strokes on both plain and highlighted controls."""
    palette = _THEME_TOKENS[theme]
    result = icon(name, palette["icon_stroke"])
    if theme != "dark":
        selected = icon(name, palette["hi_text"]).pixmap(64, 64)
        for mode in (QIcon.Normal, QIcon.Active, QIcon.Selected):
            result.addPixmap(selected, mode, QIcon.On)
        result.addPixmap(selected, QIcon.Selected, QIcon.Off)
    return result


def style_window(window, theme: str = "dark"):
    if theme not in _THEME_TOKENS:
        raise ValueError(f"theme must be one of {THEMES}, got {theme!r}")
    t = _THEME_TOKENS[theme]
    palette = QPalette()
    for role, color in {
        QPalette.Window: t["window"],
        QPalette.WindowText: t["text"],
        QPalette.Button: t["button"],
        QPalette.ButtonText: t["text"],
        QPalette.Base: t["base"],
        QPalette.AlternateBase: t["alt"],
        QPalette.Text: t["text"],
        QPalette.Highlight: t["highlight"],
        QPalette.HighlightedText: t["hi_text"],
        QPalette.PlaceholderText: t["placeholder"],
    }.items():
        palette.setColor(role, QColor(color))
    for role in (QPalette.Text, QPalette.WindowText, QPalette.ButtonText):
        palette.setColor(QPalette.Disabled, role, QColor(t["disabled"]))
    window.setWindowIcon(icon("wire", stroke=t["icon_stroke"]))
    window.setStyleSheet(
        f"""
        QWidget {{ color:{t["text"]}; background-color:{t["window"]}; selection-background-color:{t["highlight"]}; selection-color:{t["hi_text"]}; }}
        QWidget:disabled {{ color:{t["disabled"]}; }}
        QToolButton, QLabel, QCheckBox, QTabBar, QMenuBar::item {{ background:transparent; }}
        QMenu, QListWidget, QTreeWidget, QLineEdit, QAbstractItemView, QSpinBox, QDoubleSpinBox, QPlainTextEdit {{ background:{t["base"]}; }}
        QTableView, #model_tree_dock QTreeWidget {{ alternate-background-color:{t["alt"]}; }}
        #curveSamples {{ border:1px solid {t["border"]}; border-radius:4px; }}
        #curveSamples::item {{ padding-right:8px; }}
        #curveSamples::item:focus {{ border:1px solid {t["accent"]}; }}
        #model_tree_dock QTreeWidget::item {{ padding:3px 0; }}
        #model_tree_dock QListWidget::item {{ padding:4px; }}
        #timeline QSlider::groove:horizontal, #model_tree_dock QSlider::groove:horizontal {{ height:5px; background:{t["border"]}; border-radius:2px; }}
        #timeline QSlider::sub-page:horizontal, #model_tree_dock QSlider::sub-page:horizontal {{ background:{t["highlight"]}; }}
        #timeline QSlider::handle:horizontal, #model_tree_dock QSlider::handle:horizontal {{ background:{t["accent"]}; width:12px; margin:-4px 0; border-radius:6px; }}
        QComboBox, QPushButton {{ background:{t["button"]}; border:1px solid {t["border"]}; border-radius:4px; padding:5px; }}
        QPushButton:hover, QComboBox:hover {{ border-color:{t["accent"]}; }}
        QMainWindow::separator {{ background:{t["bar"]}; width:3px; height:3px; }}
        QMenuBar, QStatusBar {{ background:{t["bar"]}; }}
        QMenuBar::item {{ padding:4px 10px; }}
        QMenuBar::item:selected, QMenu::item:selected {{ background:{t["highlight"]}; color:{t["hi_text"]}; }}
        QDockWidget::title {{ background:{t["dock"]}; padding:8px 10px; font-weight:bold; }}
        QToolBar {{ border:0; spacing:2px; }}
        #ribbon {{ border-bottom:1px solid {t["border"]}; }}
        #preferences QTabBar::tab {{ padding:9px 13px; border-bottom:2px solid transparent; }}
        #preferences QTabBar::tab:selected {{ border-bottom-color:{t["accent"]}; color:{t["accent"]}; }}
        #preferences QTabWidget::pane {{ border:1px solid {t["border"]}; border-radius:5px; }}
        #preferences #caption {{ color:{t["caption"]}; }}
        #preferences QCheckBox, #selection_dock QCheckBox {{ spacing:9px; padding:3px 0; }}
        #preferences QCheckBox::indicator, #selection_dock QCheckBox::indicator {{ width:14px; height:14px; border:1px solid {t["caption"]}; border-radius:3px; background:{t["base"]}; }}
        #preferences QCheckBox::indicator:checked, #selection_dock QCheckBox::indicator:checked {{ background:{t["accent"]}; border:3px double {t["base"]}; width:10px; height:10px; }}
        #preferences QCheckBox:focus, #selection_dock QCheckBox:focus {{ color:{t["accent"]}; text-decoration:underline; }}
        #preferences QPushButton:default {{ background:{t["highlight"]}; color:{t["hi_text"]}; }}
        #ribbon QTabBar::tab {{ padding:7px 11px; border-bottom:2px solid transparent; }}
        #ribbon QTabBar::tab:selected {{ color:{t["accent"]}; border-bottom-color:{t["accent"]}; }}
        #ribbon QToolButton {{ border:1px solid transparent; border-radius:4px; padding:3px; }}
        #timeline QToolButton:hover, #ribbon QToolButton:hover, #ribbon QTabBar::tab:hover {{ background:{t["alt"]}; }}
        #timeline QToolButton:checked, #ribbon QToolButton:checked {{ background:{t["highlight"]}; color:{t["hi_text"]}; border-color:{t["accent"]}; }}
        #ribbon QToolButton:focus {{ border-color:{t["accent"]}; }}
        #group {{ border-right:1px solid {t["border"]}; }}
        #caption {{ color:{t["caption"]}; font-size:11px; }}
        #summary {{ background:{t["base"]}; color:{t["summary"]}; padding:8px; border-radius:4px; }}
        #section {{ color:{t["section"]}; font-weight:bold; padding-top:6px; }}
        QListWidget, QTreeWidget {{ border:1px solid {t["border"]}; border-radius:4px; outline:0; }}
        QListWidget::item {{ padding:6px; }}
        QListWidget::item:selected, QTreeWidget::item:selected {{ background:{t["highlight"]}; color:{t["hi_text"]}; }}
        QComboBox, QLineEdit, QSpinBox, QDoubleSpinBox {{ padding:4px; }}
        #parameterHelp {{ border:1px solid transparent; border-radius:10px; padding:1px; }}
        #parameterHelp:focus, #parameterHelp:hover {{ background:{t["base"]}; border-color:{t["accent"]}; }}
        #parameterHeading {{ color:{t["accent"]}; font-weight:bold; padding:4px 0; }}
        #toolGuide {{ color:{t["summary"]}; background:transparent; padding:6px; }}
        #toolBadge {{ background:{t["base"]}; border-radius:6px; padding:7px; }}
        #toolSection {{ text-align:left; background:{t["dock"]}; border:1px solid {t["border"]}; border-radius:4px; padding:6px; font-weight:bold; }}
        #toolSection:checked {{ color:{t["accent"]}; }}
        QPushButton[primaryTool="true"]:enabled {{ background:{t["highlight"]}; color:{t["hi_text"]}; font-weight:bold; padding:7px; }}
        #toolSection:hover, #toolSection:focus, QPushButton:focus, QPushButton[primaryTool="true"]:hover {{ border:1px solid {t["accent"]}; }}
        QTableWidget {{ alternate-background-color:{t["alt"]}; border:1px solid {t["border"]}; }}
        QHeaderView::section {{ background:{t["dock"]}; padding:5px; border:0; border-right:1px solid {t["border"]}; }}
        #emptyView {{ background:{t["base"]}; }}
        #welcomeTitle {{ color:{t["text"]}; font-size:22px; font-weight:bold; padding:6px; }}
        #emptyView QToolButton {{ background:{t["dock"]}; border:1px solid {t["border"]}; border-radius:7px; padding:12px; min-width:78px; }}
        #emptyView QToolButton:hover, #emptyView QToolButton:focus {{ background:{t["alt"]}; border-color:{t["accent"]}; }}
        #emptyView QPushButton {{ color:{t["accent"]}; background:transparent; border:0; }}
        #emptyView QPushButton:hover, #emptyView QPushButton:focus {{ background:{t["alt"]}; }}
        #brand {{ color:{t["accent"]}; font-size:15px; font-weight:bold; padding:5px 16px; }}
        #shortcuts, #quick_access, #shortcuts QToolButton {{ background:{t["bar"]}; }}
        #quick_access {{ border-right:1px solid {t["border"]}; padding-right:6px; }}
        #shortcuts QToolButton, #viewBar QToolButton {{ padding:5px; border:1px solid transparent; border-radius:5px; }}
        #viewBar, #viewBar QToolBar {{ background:{t["dock"]}; }}
        #viewBar QToolButton[selector="true"] {{ background:{t["base"]}; padding-right:14px; }}
        #viewBar QToolButton:checked, #shortcuts QToolButton:hover, #viewBar QToolButton:hover {{ background:{t["highlight"]}; color:{t["hi_text"]}; }}
        #viewBar QToolButton:focus, #shortcuts QToolButton:focus {{ border-color:{t["accent"]}; }}
        #layerTools QToolButton {{ border:1px solid transparent; padding:4px; border-radius:4px; }}
        #layerTools QToolButton:checked {{ background:{t["highlight"]}; }}
        #layerTools QToolButton:hover, #layerTools QToolButton:focus {{ background:{t["alt"]}; border-color:{t["accent"]}; }}
        #colourScale {{ background:{t["base"]}; border:1px solid {t["border"]}; border-radius:6px; }}
        #rangeMode {{ color:{t["accent"]}; font-weight:bold; }}
        #colourScale QToolButton, #pickMode {{ background:{t["dock"]}; border:1px solid {t["border"]}; padding:4px; border-radius:4px; }}
        #pickMode {{ color:{t["accent"]}; padding-right:16px; }}
        #colourScale QToolButton:hover, #colourScale QToolButton:focus, #pickMode:hover, #pickMode:focus {{ border-color:{t["accent"]}; }}
        QMenu {{ border:1px solid {t["border"]}; padding:4px; }}
        QMenu::item {{ padding:5px 24px; border-radius:3px; }}
        QMenu::separator {{ height:1px; background:{t["border"]}; margin:4px; }}
        #meshStats {{ padding:5px 10px; color:{t["summary"]}; }}
        QLineEdit, QSpinBox, QDoubleSpinBox {{ border:1px solid {t["border"]}; border-radius:4px; }}
        QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {{ border-color:{t["accent"]}; }}
        #chatScroll QScrollBar:vertical {{ background:transparent; width:9px; margin:0; }}
        #chatScroll QScrollBar::handle:vertical {{ background:{t["border"]}; border-radius:4px; min-height:28px; }}
        #chatScroll QScrollBar::handle:vertical:hover {{ background:{t["accent"]}; }}
        #chatScroll QScrollBar::add-line, #chatScroll QScrollBar::sub-line, #chatScroll QScrollBar::add-page, #chatScroll QScrollBar::sub-page {{ background:transparent; height:0; }}
        #chatHeader {{ border-bottom:1px solid {t["border"]}; }}
        #chatTitle {{ font-weight:bold; }}
        #chatHint, #chatNote, #chatMeta {{ color:{t["caption"]}; }}
        #chatError {{ color:{t["bad"]}; }}
        #chatWarn {{ color:{t["warn"]}; }}
        #chatHeading {{ color:{t["caption"]}; font-weight:bold; padding-top:8px; }}
        #chatHeader QToolButton, #chatComposer QToolButton, #chatPage QToolButton {{ border:1px solid transparent; border-radius:4px; padding:4px; }}
        #chatHeader QToolButton:hover, #chatComposer QToolButton:hover, #chatPage QToolButton:hover {{ background:{t["alt"]}; }}
        #chatHeader QToolButton:checked {{ background:{t["highlight"]}; }}
        #chatHeader QToolButton:focus, #chatComposer QToolButton:focus, #chatPage QToolButton:focus {{ border-color:{t["accent"]}; }}
        #chatUser {{ background:{t["highlight"]}; border-radius:8px; }}
        #chatUser QLabel {{ color:{t["hi_text"]}; }}
        #chatAnswer {{ background:transparent; border:0; }}
        #chatCard {{ background:{t["dock"]}; border:1px solid {t["border"]}; border-radius:7px; }}
        #chatCard QLabel, #chatCard QWidget {{ background:transparent; }}
        #chatCard #chatRule {{ background:{t["border"]}; }}
        #chatCard QToolButton {{ border:1px solid transparent; border-radius:4px; }}
        #chatCard QToolButton:focus {{ border-color:{t["accent"]}; }}
        #chatBubble {{ background:{t["dock"]}; border:1px solid {t["border"]}; border-radius:8px; padding:5px 9px; }}
        #chatChip {{ background:{t["dock"]}; border:1px solid {t["border"]}; border-radius:6px; }}
        #chatComposer QPlainTextEdit {{ background:{t["base"]}; border:1px solid {t["border"]}; border-radius:6px; padding:4px; }}
        #chatComposer QPlainTextEdit:focus {{ border-color:{t["accent"]}; }}
        #chatPrimary {{ background:{t["highlight"]}; color:{t["hi_text"]}; font-weight:bold; padding:6px 12px; }}
        #chatPrimary:disabled {{ background:{t["button"]}; color:{t["disabled"]}; }}
        #chatCard #chatPrimary {{ background:{t["highlight"]}; }}
        #chatCard #chatAlways {{ background:{t["button"]}; padding:6px 10px; }}
        #chatStop {{ background:#b3261e; color:#ffffff; font-weight:bold; padding:6px 12px; }}
        #chatCard #chatDeny, #chatDeny {{ background:transparent; color:{t["bad"]}; border:1px solid transparent; padding:6px 10px; }}
        #chatDeny:hover, #chatDeny:focus {{ border-color:{t["bad"]}; }}
        QMainWindow::separator:hover {{ background:{t["accent"]}; }}
        QStatusBar::item {{ border:0; }}
    """
    )
    window.setPalette(palette)
