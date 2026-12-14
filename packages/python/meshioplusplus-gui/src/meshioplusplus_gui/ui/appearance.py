"""Small line icons and a window-local dark palette for the mesh workbench."""

from PySide6.QtCore import QByteArray, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPalette, QPixmap
from PySide6.QtSvg import QSvgRenderer

_CUBE = "M3 7l9-5 9 5v10l-9 5-9-5z M3 7l9 5 9-5 M12 12v10"
_PATHS = {
    "open": "M2 19V5h7l3 3h7v3 M2 19l3-8h17l-3 8z",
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
    "probe": "M3 16h5v5H3z M16 3h5v5h-5z M8 16l8-8 M11 10l3 3",
    "range": "M7 4H3v16h4M17 4h4v16h-4M7 12h10M10 9l-3 3 3 3M14 9l3 3-3 3",
    "auto": "M3 18l10-10 3 3L6 21zM6 3v6M3 6h6M18 14v6m-3-3h6M18 2v4m-2-2h4",
    "reset": "M3 9V3m0 6h6M3 9a9 9 0 1 1 1 9",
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
}


def icon(name):
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24">
    <path d="{_PATHS[name]}" fill="none" stroke="#bce0ff" stroke-width="1.65"
          stroke-linejoin="round" stroke-linecap="round"/></svg>"""
    pixmap = QPixmap(64, 64)
    pixmap.fill(Qt.transparent)
    painter = QPainter(pixmap)
    QSvgRenderer(QByteArray(svg.encode())).render(painter)
    painter.end()
    return QIcon(pixmap)


def style_window(window):
    palette = QPalette()
    for role, color in {
        QPalette.Window: "#25282d",
        QPalette.WindowText: "#e1e6ed",
        QPalette.Button: "#343942",
        QPalette.ButtonText: "#e1e6ed",
        QPalette.Base: "#1d2025",
        QPalette.AlternateBase: "#292e35",
        QPalette.Text: "#e1e6ed",
        QPalette.Highlight: "#145f98",
        QPalette.HighlightedText: "#ffffff",
        QPalette.PlaceholderText: "#a7b3bf",
    }.items():
        palette.setColor(role, QColor(color))
    for role in (QPalette.Text, QPalette.WindowText, QPalette.ButtonText):
        palette.setColor(QPalette.Disabled, role, QColor("#89939f"))
    window.setWindowIcon(icon("wire"))
    window.setStyleSheet("""
        QWidget { color:#e1e6ed; background-color:#25282d; selection-background-color:#145f98; selection-color:white; }
        QWidget:disabled { color:#87929f; }
        QToolButton, QLabel, QCheckBox, QTabBar, QMenuBar::item { background:transparent; }
        QMenu, QListWidget, QLineEdit, QAbstractItemView, QSpinBox, QDoubleSpinBox, QPlainTextEdit { background:#1d2025; }
        QComboBox, QPushButton { background:#343942; border:1px solid #49515d; border-radius:4px; padding:5px; }
        QPushButton:hover, QComboBox:hover { border-color:#81caff; }
        QMainWindow::separator { background:#15181c; width:3px; height:3px; }
        QMenuBar, QStatusBar { background:#1b1e23; }
        QMenuBar::item { padding:4px 10px; }
        QMenuBar::item:selected, QMenu::item:selected { background:#145f98; }
        QDockWidget::title { background:#30353d; padding:7px; font-weight:bold; }
        QToolBar { border:0; spacing:2px; }
        #ribbon { border-bottom:1px solid #111419; }
        #ribbon QTabBar::tab { padding:6px 15px; border-bottom:2px solid transparent; }
        #ribbon QTabBar::tab:selected { color:#91d2ff; border-bottom-color:#55b7ff; }
        #ribbon QToolButton { border:1px solid transparent; border-radius:4px; padding:4px; }
        #ribbon QToolButton:hover, #ribbon QTabBar::tab:hover { background:#393f48; }
        #ribbon QToolButton:checked { background:#115b90; border-color:#3588c2; }
        #ribbon QToolButton:focus { border-color:#91d2ff; }
        #group { border-right:1px solid #434850; }
        #caption { color:#aab7c6; font-size:11px; }
        #summary { background:#1d2025; color:#bcd3ec; padding:8px; border-radius:4px; }
        #section { color:#98cfff; font-weight:bold; padding-top:6px; }
        QListWidget { border:1px solid #3c424c; border-radius:4px; outline:0; }
        QListWidget::item { padding:6px; }
        QListWidget::item:selected { background:#174f78; color:white; }
        QComboBox, QLineEdit, QSpinBox, QDoubleSpinBox { padding:4px; }
        QStatusBar::item { border:0; }
    """)
    window.setPalette(palette)
