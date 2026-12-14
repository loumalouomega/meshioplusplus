"""The main window: a VTK viewport, a document panel and the IPython console.

The window never changes a document itself. Each action builds the Python
line it stands for and runs it through :meth:`MainWindow.run_command`, which
executes it in the session namespace (on a worker thread for operations, so
the window keeps drawing while the core works with the GIL released), echoes
it in the console and leaves it in the session log.
"""

from __future__ import annotations

import ast
from typing import Optional

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QInputDialog,
    QListWidget,
    QMainWindow,
    QMessageBox,
    QVBoxLayout,
    QWidget,
)
from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera

from meshioplusplus._colormap import NAMES as COLORMAPS

from ..render import Scene
from ..session import Session, call_text, find_macros
from .console import Console


class _Bridge(QObject):
    """Carries session events and worker results to the Qt thread."""

    event = Signal(str, object)
    finished = Signal(str, object)  # code, exception or None


class _Job(QRunnable):
    def __init__(self, session: Session, code: str, bridge: _Bridge):
        super().__init__()
        self.session, self.code, self.bridge = session, code, bridge

    def run(self):
        try:
            self.session.execute(self.code)
        except Exception as exc:  # reported in the window, not swallowed
            self.bridge.finished.emit(self.code, exc)
        else:
            self.bridge.finished.emit(self.code, None)


class MainWindow(QMainWindow):
    def __init__(self, session: Optional[Session] = None):
        super().__init__()
        self.setWindowTitle("meshio++")
        self.resize(1400, 900)
        self.session = session or Session()
        self._busy = False
        self._pool = QThreadPool.globalInstance()
        self._bridge = _Bridge()
        self._bridge.event.connect(self._on_event)
        self._bridge.finished.connect(self._on_finished)
        self.session.subscribe(lambda event, name: self._bridge.event.emit(event, name))

        self.vtk_widget = QVTKRenderWindowInteractor(self)
        self.setCentralWidget(self.vtk_widget)
        self.scene = Scene(self.session)
        window = self.vtk_widget.GetRenderWindow()
        window.AddRenderer(self.scene.renderer)
        self.vtk_widget.SetInteractorStyle(vtkInteractorStyleTrackballCamera())

        self.console = Console(self.session, self)
        dock = QDockWidget("Console", self)
        dock.setWidget(self.console)
        self.addDockWidget(Qt.BottomDockWidgetArea, dock)

        self._build_panel()
        self._build_menus()
        self.vtk_widget.Initialize()
        self.statusBar().showMessage("Ready")

    # -- widgets --------------------------------------------------------------
    def _build_panel(self):
        panel = QWidget()
        layout = QVBoxLayout(panel)
        self.doc_list = QListWidget()
        self.doc_list.currentTextChanged.connect(self._on_doc_selected)
        layout.addWidget(self.doc_list)
        form = QFormLayout()
        self.field_box = QComboBox()
        self.field_box.currentTextChanged.connect(
            lambda text: self._set_view(
                color_by=None if text in ("", "(solid)") else text
            )
        )
        self.kind_box = QComboBox()
        self.kind_box.addItems(["volume", "surface"])
        self.kind_box.currentTextChanged.connect(lambda text: self._set_view(kind=text))
        self.cmap_box = QComboBox()
        self.cmap_box.addItems(COLORMAPS)
        self.cmap_box.currentTextChanged.connect(lambda text: self._set_view(cmap=text))
        self.edges_box = QCheckBox()
        self.edges_box.toggled.connect(lambda on: self._set_view(show_edges=on))
        form.addRow("Colour by", self.field_box)
        form.addRow("Draw", self.kind_box)
        form.addRow("Colour map", self.cmap_box)
        form.addRow("Edges", self.edges_box)
        layout.addLayout(form)
        dock = QDockWidget("Documents", self)
        dock.setWidget(panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)
        self._refresh_panel()

    def _build_menus(self):
        def action(menu, text, slot, shortcut=None):
            act = QAction(text, self)
            act.triggered.connect(slot)
            if shortcut:
                act.setShortcut(QKeySequence(shortcut))
            menu.addAction(act)
            return act

        file_menu = self.menuBar().addMenu("&File")
        action(file_menu, "&Open...", self._open_dialog, QKeySequence.Open)
        action(file_menu, "Save &as...", self._save_dialog, QKeySequence.SaveAs)
        action(file_menu, "Save &screenshot...", self._screenshot_dialog)
        file_menu.addSeparator()
        action(
            file_menu, "&Close document", lambda: self.run_command("session.close()")
        )
        action(file_menu, "&Quit", self.close, QKeySequence.Quit)

        edit_menu = self.menuBar().addMenu("&Edit")
        action(
            edit_menu,
            "&Undo",
            lambda: self.run_command("session.undo()"),
            QKeySequence.Undo,
        )

        ops_menu = self.menuBar().addMenu("&Operations")
        for op in ("clean", "extract_surface", "extract_skin", "flip_normals"):
            action(
                ops_menu,
                op,
                lambda _=False, op=op: self.run_command(
                    call_text("session", "apply", op), True
                ),
            )
        ops_menu.addSeparator()
        action(ops_menu, "Run operation...", self._operation_dialog, "Ctrl+R")

        self.macro_menu = self.menuBar().addMenu("&Macros")
        self.macro_menu.aboutToShow.connect(self._fill_macro_menu)

        view_menu = self.menuBar().addMenu("&View")
        action(view_menu, "&Reset camera", self._reset_camera, "R")

    def _fill_macro_menu(self):
        self.macro_menu.clear()
        for name, path in find_macros().items():
            act = self.macro_menu.addAction(name)
            act.setToolTip(str(path))
            act.triggered.connect(
                lambda _=False, n=name: self.run_command(
                    call_text("session", "run_macro", n), True
                )
            )
        self.macro_menu.addSeparator()
        self.macro_menu.addAction("Run file...").triggered.connect(
            self._run_macro_dialog
        )
        self.macro_menu.addAction("Save session as macro...").triggered.connect(
            self._save_macro_dialog
        )

    # -- commands -----------------------------------------------------------------
    def run_command(self, code: str, background: bool = False) -> None:
        """Run one line of Python in the session namespace and log it.

        ``background`` runs it on a worker thread (operations, reads, macros);
        view changes run inline so the controls answer at once.
        """
        if self._busy:
            self.statusBar().showMessage("Busy: wait for the running command", 3000)
            return
        self.console.echo(code)
        if not background:
            try:
                self.session.execute(code)
            except Exception as exc:
                self._report(code, exc)
            return
        self._busy = True
        self.console.setEnabled(False)
        self.statusBar().showMessage(f"Running: {code}")
        self._pool.start(_Job(self.session, code, self._bridge))

    def _on_finished(self, code, exc):
        self._busy = False
        self.console.setEnabled(True)
        self.statusBar().showMessage("Ready" if exc is None else "Failed", 3000)
        if exc is not None:
            self._report(code, exc)

    def _report(self, code, exc):
        QMessageBox.critical(
            self, "Command failed", f"{code}\n\n{type(exc).__name__}: {exc}"
        )

    def _set_view(self, **changes):
        if getattr(self, "_refreshing", False) or self.session.document() is None:
            return
        self.run_command(call_text("session", "set_view", **changes))

    # -- events ---------------------------------------------------------------------
    def _on_event(self, event, name):
        self.scene.on_event(event, name)
        self._refresh_panel()
        self._render()

    def _render(self):
        # Rendering a QVTK widget that was never shown has no native window to
        # draw into (a crash on X11); its paint event draws it once it is shown.
        if self.vtk_widget.isVisible():
            self.vtk_widget.GetRenderWindow().Render()

    def _on_doc_selected(self, name):
        if (
            name
            and not getattr(self, "_refreshing", False)
            and name != self.session.active
        ):
            self.run_command(call_text("session", "activate", name))

    def _refresh_panel(self):
        self._refreshing = True
        try:
            self.doc_list.clear()
            self.doc_list.addItems(list(self.session.documents))
            doc = self.session.document()
            self.field_box.clear()
            self.field_box.addItem("(solid)")
            if doc is None:
                return
            self.doc_list.setCurrentRow(list(self.session.documents).index(doc.name))
            self.field_box.addItems(doc.field_names())
            self.field_box.setCurrentText(doc.view.color_by or "(solid)")
            self.kind_box.setCurrentText(doc.view.kind)
            self.cmap_box.setCurrentText(doc.view.cmap)
            self.edges_box.setChecked(doc.view.show_edges)
        finally:
            self._refreshing = False

    def _reset_camera(self):
        self.scene.reset_camera()
        self._render()

    # -- dialogs --------------------------------------------------------------------
    def _open_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Open mesh")
        for path in paths:
            self.run_command(call_text("session", "open", path), True)

    def _save_dialog(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save mesh")
        if path:
            self.run_command(call_text("session", "save", path), True)

    def _screenshot_dialog(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save screenshot", filter="PNG (*.png)"
        )
        if path:
            from vtkmodules.vtkIOImage import vtkPNGWriter
            from vtkmodules.vtkRenderingCore import vtkWindowToImageFilter

            grab = vtkWindowToImageFilter()
            grab.SetInput(self.vtk_widget.GetRenderWindow())
            grab.Update()
            writer = vtkPNGWriter()
            writer.SetFileName(path)
            writer.SetInputConnection(grab.GetOutputPort())
            writer.Write()

    def _operation_dialog(self):
        text, ok = QInputDialog.getText(
            self,
            "Run operation",
            "mio.<operation>(mesh, ...), e.g.  remesh, target_edge_length=0.05",
        )
        if not ok or not text.strip():
            return
        name, _, rest = text.partition(",")
        try:
            call = ast.parse(f"f({rest})", mode="eval").body
            args = [ast.literal_eval(a) for a in call.args]
            kwargs = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
        except (SyntaxError, ValueError) as exc:
            QMessageBox.warning(
                self, "Run operation", f"Arguments must be Python literals: {exc}"
            )
            return
        self.run_command(
            call_text("session", "apply", name.strip(), *args, **kwargs), True
        )

    def _run_macro_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Run macro", filter="Python (*.py)")
        if path:
            self.run_command(call_text("session", "run_macro", path), True)

    def _save_macro_dialog(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save session as macro", filter="Python (*.py)"
        )
        if path:
            self.session.save_macro(path)

    def closeEvent(self, event):
        self.console.shutdown()
        self.vtk_widget.Finalize()
        super().closeEvent(event)
