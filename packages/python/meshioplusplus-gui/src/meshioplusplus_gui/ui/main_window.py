"""The main window: a VTK viewport, a document panel and the IPython console.

The window never changes a document itself. Each action builds the Python
line it stands for and runs it through :meth:`MainWindow.run_command`, which
executes it in the session namespace (on a worker thread for operations, so
the window keeps drawing while the core works with the GIL released), echoes
it in the console and leaves it in the session log.
"""

from __future__ import annotations

from typing import Optional

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtGui import QAction, QActionGroup, QKeySequence
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QInputDialog,
    QLabel,
    QListWidget,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QToolBar,
    QVBoxLayout,
    QWidget,
)
from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera

from meshioplusplus._colormap import NAMES as COLORMAPS

from ..operations import command_spec
from ..render import Scene
from ..session import Session, call_text, find_macros
from .console import Console
from .op_dialog import CommandDialog, OperationDialog
from .panels import PlotDock, TimeBar

#: How a click picks in the viewport.
PICK_MODES = ("off", "faces", "edges")

#: Longest repr of an operation's non-mesh result echoed in the console.
_RESULT_ECHO = 2000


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
        self.style = vtkInteractorStyleTrackballCamera()
        # Observing the press overrides the style's own handler: _on_left_press
        # rotates (the default) unless a pick mode is on.
        self.style.AddObserver("LeftButtonPressEvent", self._on_left_press)
        self.vtk_widget.SetInteractorStyle(self.style)
        self.pick_mode = "off"

        self.console = Console(self.session, self)
        dock = QDockWidget("Console", self)
        dock.setWidget(self.console)
        self.addDockWidget(Qt.BottomDockWidgetArea, dock)

        # The plot shares the bottom area with the console, so the viewport
        # keeps its width.
        self.plot_dock = PlotDock(self)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.plot_dock)
        self.splitDockWidget(dock, self.plot_dock, Qt.Horizontal)
        self.plot_dock.hide()
        # The viewport keeps most of the height.
        self.resizeDocks([dock], [240], Qt.Vertical)

        self._build_toolbars()
        self._build_status()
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
        self.selection_label = QLabel()
        self.selection_label.setWordWrap(True)
        layout.addWidget(self.selection_label)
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
        action(file_menu, "Open &series...", self._open_series_dialog)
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
        action(ops_menu, "Operation...", self._operation_dialog, "Ctrl+R")
        action(ops_menu, "Export session as pipeline...", self._export_pipeline_dialog)

        cad_menu = self.menuBar().addMenu("&CAD")
        action(
            cad_menu,
            "Mesh surface...",
            lambda: self._command_dialog(
                "Mesh surface",
                "mesh_surface",
                "Triangulates the active CAD document. <i>face_size</i> and "
                "<i>edge_size</i> apply to the selected faces and edges "
                "(pick them with the Pick toolbar).",
            ),
        )
        action(
            cad_menu,
            "Mesh volume...",
            lambda: self._command_dialog(
                "Mesh volume",
                "mesh_volume",
                "Fills the active closed surface with tetrahedra.",
            ),
        )
        action(
            cad_menu,
            "Boundary layer...",
            lambda: self._command_dialog(
                "Boundary layer",
                "boundary_layer",
                "Grows prism layers from the selected faces of the active surface "
                "(all of it when none is selected).",
            ),
        )
        cad_menu.addSeparator()
        action(
            cad_menu,
            "Clear selection",
            lambda: self.run_command("session.clear_selection()"),
        )

        post_menu = self.menuBar().addMenu("&Post")
        action(post_menu, "Probe line...", self._probe_dialog, "Ctrl+L")
        action(
            post_menu,
            "Clear probes",
            lambda: self.run_command("session.clear_probes()"),
        )
        action(post_menu, "Fixed colour range...", self._range_dialog)
        action(post_menu, "Automatic colour range", lambda: self._set_view(range=None))

        self.macro_menu = self.menuBar().addMenu("&Macros")
        self.macro_menu.aboutToShow.connect(self._fill_macro_menu)

        view_menu = self.menuBar().addMenu("&View")
        action(view_menu, "&Reset camera", self._reset_camera, "R")

    def _build_toolbars(self):
        bar = QToolBar("Pick", self)
        bar.addWidget(QLabel(" Pick: "))
        group = QActionGroup(self)
        group.setExclusive(True)
        self.pick_actions = {}
        for mode in PICK_MODES:
            act = QAction(mode, self)
            act.setCheckable(True)
            act.setChecked(mode == "off")
            act.setToolTip(
                "click selects; shift-click adds, ctrl-click removes"
                if mode != "off"
                else "click rotates the view"
            )
            act.triggered.connect(lambda _=False, m=mode: self.set_pick_mode(m))
            group.addAction(act)
            bar.addAction(act)
            self.pick_actions[mode] = act
        self.addToolBar(bar)
        self.time_bar = TimeBar(self)
        self.time_bar.step_requested.connect(self._on_step_requested)
        self.addToolBar(self.time_bar)

    def _build_status(self):
        self.progress_bar = QProgressBar()
        self.progress_bar.setMaximumWidth(220)
        self.progress_bar.setRange(0, 1000)
        self.progress_bar.hide()
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.clicked.connect(self.session.cancel)
        self.cancel_button.hide()
        self.statusBar().addPermanentWidget(self.progress_bar)
        self.statusBar().addPermanentWidget(self.cancel_button)

    def set_pick_mode(self, mode: str) -> None:
        if mode not in PICK_MODES:
            raise ValueError(mode)
        self.pick_mode = mode
        self.pick_actions[mode].setChecked(True)

    def _on_left_press(self, obj, event):
        if self.pick_mode == "off":
            self.style.OnLeftButtonDown()
            return
        interactor = self.vtk_widget
        x, y = interactor.GetEventPosition()
        mode = "add" if interactor.GetShiftKey() else "replace"
        if interactor.GetControlKey():
            mode = "remove"
        self.pick_at(x, y, mode)

    def pick_at(self, x, y, mode: str = "replace"):
        """Pick at display ``(x, y)`` in the current pick mode; returns the hit."""
        hit = self.scene.pick(x, y)
        wanted = "face" if self.pick_mode == "faces" else "edge"
        if hit is None or hit[1] != wanted:
            if mode == "replace" and hit is None:
                self.statusBar().showMessage("Nothing to pick there", 2000)
            return None
        name, kind, index = hit
        key = "faces" if kind == "face" else "edges"
        self.run_command(
            call_text("session", "select", **{key: [index]}, mode=mode, document=name)
        )
        return hit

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
    def run_command(
        self, code: str, background: bool = False, record: bool = True
    ) -> None:
        """Run one line of Python in the session namespace and log it.

        ``background`` runs it on a worker thread (operations, reads, macros);
        view changes run inline so the controls answer at once.
        """
        if self._busy:
            self.statusBar().showMessage("Busy: wait for the running command", 3000)
            return
        if record:
            self.console.echo(code)
        if not background:
            try:
                self.session.execute(code, record=record)
            except Exception as exc:
                self._report(code, exc)
            return
        self._busy = True
        self.console.setEnabled(False)
        self.progress_bar.setRange(0, 0)
        self.progress_bar.show()
        self.cancel_button.show()
        self.statusBar().showMessage(f"Running: {code}")
        self._pool.start(_Job(self.session, code, self._bridge))

    def _on_finished(self, code, exc):
        self._busy = False
        self.console.setEnabled(True)
        self.progress_bar.hide()
        self.cancel_button.hide()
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
        if event == "progress":
            fraction, stage = self.session.progress
            if fraction < 0:
                self.progress_bar.setRange(0, 0)
            else:
                self.progress_bar.setRange(0, 1000)
                self.progress_bar.setValue(int(1000 * min(max(fraction, 0.0), 1.0)))
            self.progress_bar.setFormat(f"{stage} %p%" if stage else "%p%")
            return
        if event == "result":
            text = repr(self.session.last_result)
            if len(text) > _RESULT_ECHO:
                text = text[:_RESULT_ECHO] + " ..."
            self.console.echo(f"-> {text}")
            return
        self.scene.on_event(event, name)
        self._refresh_panel()
        if event in ("probe", "changed", "active", "added", "removed"):
            self._refresh_plot()
        self._render()

    def _refresh_plot(self):
        doc = self.session.document()
        if doc is not None and doc.probes:
            self.plot_dock.show()
            self.plot_dock.refresh(doc)
        elif doc is None or not doc.probes:
            self.plot_dock.refresh(doc)

    def _on_step_requested(self, step: int, final: bool):
        if self._busy:
            return
        self.run_command(call_text("session", "set_step", step), record=final)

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
            self.time_bar.refresh(doc)
            self.selection_label.setText("")
            if doc is None:
                return
            faces = sorted(doc.selection["faces"])
            edges = sorted(doc.selection["edges"])
            if faces or edges:
                self.selection_label.setText(
                    f"Selected faces: {faces or '-'}\nSelected edges: {edges or '-'}"
                )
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
        dialog = OperationDialog(self)
        if dialog.exec() and dialog.command:
            self.run_command(dialog.command, True)

    def _command_dialog(self, title: str, method: str, note: str = ""):
        dialog = CommandDialog(title, method, command_spec(method), note, self)
        if dialog.exec() and dialog.command:
            self.run_command(dialog.command, True)
        return dialog

    def _probe_dialog(self):
        doc = self.session.document()
        if doc is None:
            return
        import numpy as np

        pts = np.asarray(doc.mesh.points, dtype=float)
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])[:, :3]
        dialog = CommandDialog(
            "Probe line",
            "probe",
            command_spec("probe"),
            "Samples point data along a segment; the plot follows the time step.",
            self,
        )
        dialog.form.set_value("start", tuple(round(float(v), 6) for v in pts.min(0)))
        dialog.form.set_value("end", tuple(round(float(v), 6) for v in pts.max(0)))
        if dialog.exec() and dialog.command:
            self.run_command(dialog.command)

    def _range_dialog(self):
        doc = self.session.document()
        if doc is None or not doc.view.color_by:
            QMessageBox.information(self, "Colour range", "Colour by a field first.")
            return
        text, ok = QInputDialog.getText(
            self, "Fixed colour range", "lo, hi", text=str(doc.view.range or "")
        )
        if ok and text.strip():
            try:
                lo, hi = (float(v) for v in text.strip("() ").split(","))
            except ValueError:
                QMessageBox.warning(self, "Colour range", "Give two numbers: lo, hi")
                return
            self._set_view(range=(lo, hi))

    def _open_series_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Open series (select every step)")
        if not paths:
            return
        source = paths[0] if len(paths) == 1 else sorted(paths)
        self.run_command(call_text("session", "open_series", source), True)

    def _export_pipeline_dialog(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Export session as pipeline", filter="JSON (*.json)"
        )
        if not path:
            return
        try:
            self.session.export_pipeline(path)
        except ValueError as exc:
            QMessageBox.warning(self, "Export as pipeline", str(exc))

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
