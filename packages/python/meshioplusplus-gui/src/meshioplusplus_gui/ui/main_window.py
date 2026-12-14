"""The main window: a VTK viewport, a document panel and the IPython console.

The window never changes a document itself. Each action builds the Python
line it stands for and runs it through :meth:`MainWindow.run_command`, which
executes it in the session namespace (on a worker thread for operations, so
the window keeps drawing while the core works with the GIL released), echoes
it in the console and leaves it in the session log.
"""

from __future__ import annotations

from collections import Counter, deque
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
from vtkmodules.vtkInteractionWidgets import vtkOrientationMarkerWidget
from vtkmodules.vtkRenderingAnnotation import vtkAxesActor

from meshioplusplus._colormap import NAMES as COLORMAPS

from ..operations import command_spec
from ..render import Scene
from ..session import Session, call_text, find_macros
from .appearance import THEMES, style_window
from .console import Console
from .model_tree import ModelTreeDock
from .op_dialog import CommandDialog, OperationDialog
from .panels import PlotDock, TimeBar
from .ribbon import Ribbon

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
        self.theme = "dark"
        style_window(self, self.theme)
        self.commands = {}
        self.bookmark = None
        self._presentation_saved: Optional[dict] = None
        self._pending_paths = deque()
        self.session = session or Session()
        self._busy = False
        self._pool = QThreadPool.globalInstance()
        self._bridge = _Bridge()
        self._bridge.event.connect(self._on_event)
        self._bridge.finished.connect(self._on_finished)
        self.session.subscribe(lambda event, name: self._bridge.event.emit(event, name))

        self.vtk_widget = QVTKRenderWindowInteractor(self)
        self.vtk_widget.setAccessibleName("3D mesh viewport")
        self.scene = Scene(self.session)
        self.scene.renderer.GradientBackgroundOff()
        self.scene.renderer.SetBackground(0.112, 0.12, 0.137)
        window = self.vtk_widget.GetRenderWindow()
        window.AddRenderer(self.scene.renderer)
        self.style = vtkInteractorStyleTrackballCamera()
        # Observing the press overrides the style's own handler: _on_left_press
        # rotates (the default) unless a pick mode is on.
        self.style.AddObserver("LeftButtonPressEvent", self._on_left_press)
        self.vtk_widget.SetInteractorStyle(self.style)
        self.pick_mode = "off"
        self.axes = vtkOrientationMarkerWidget()
        self.axes.SetOrientationMarker(vtkAxesActor())
        self.axes.SetInteractor(window.GetInteractor())
        self.axes.SetViewport(0, 0, 0.16, 0.16)
        self.axes.EnabledOn()
        self.axes.InteractiveOff()

        from .assistant_dock import AssistantDock
        from .calculator_dock import CalculatorTableDock
        from .measurement_dock import MeasurementDock
        from .mesh_edit_dock import MeshEditDock
        from .pipeline_graph_dock import PipelineGraphDock
        from .presentation_dock import PresentationDock
        from .problem_dock import ProblemTreeDock
        from .quality_dock import QualityDiagnosticsDock
        from .run_monitor_dock import RunMonitorDock
        from .study_report_dock import StudyReportDock
        from .viewport_grid import ClipPlaneDock, ViewportGrid

        self.viewport_grid = ViewportGrid(
            self.session, self.scene, self.vtk_widget, self
        )
        self.setCentralWidget(self.viewport_grid)

        self.console = Console(self.session, self)
        self.console.set_default_style("linux")
        dock = self.console_dock = QDockWidget("Console", self)
        dock.setWidget(self.console)
        self.addDockWidget(Qt.BottomDockWidgetArea, dock)

        # The plot shares the bottom area with the console, so the viewport
        # keeps its width.
        self.plot_dock = PlotDock(self)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.plot_dock)
        self.splitDockWidget(dock, self.plot_dock, Qt.Horizontal)
        self.plot_dock.hide()
        self.console_dock.hide()
        # The viewport keeps most of the height.
        self.resizeDocks([dock], [155], Qt.Vertical)

        self.model_tree_dock = ModelTreeDock(self.session, self)
        self.model_tree_dock.document_selected.connect(self._on_doc_selected)
        self.model_tree_dock.field_selected.connect(
            lambda doc, field: self.run_command(
                call_text("session", "set_view", document=doc, color_by=field)
            )
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.model_tree_dock)
        self.model_tree_dock.hide()

        self.problem_dock = ProblemTreeDock(self.session, self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.problem_dock)
        self.problem_dock.hide()

        self.clip_dock = ClipPlaneDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.clip_dock)
        self.clip_dock.hide()

        self.quality_dock = QualityDiagnosticsDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.quality_dock)
        self.quality_dock.hide()

        self.measurement_dock = MeasurementDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.measurement_dock)
        self.measurement_dock.hide()

        self.presentation_dock = PresentationDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.presentation_dock)
        self.presentation_dock.hide()

        self.mesh_edit_dock = MeshEditDock(
            self.session, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.mesh_edit_dock)
        self.mesh_edit_dock.hide()

        self.calculator_dock = CalculatorTableDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.BottomDockWidgetArea, self.calculator_dock)
        self.calculator_dock.hide()

        self.run_monitor_dock = RunMonitorDock(self.session, parent=self)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.run_monitor_dock)
        self.run_monitor_dock.hide()

        self.pipeline_graph_dock = PipelineGraphDock(
            self.session, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.BottomDockWidgetArea, self.pipeline_graph_dock)
        self.pipeline_graph_dock.hide()

        self.assistant_dock = AssistantDock(
            self.session, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.assistant_dock)
        self.assistant_dock.hide()

        self.study_report_dock = StudyReportDock(self.session, parent=self)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.study_report_dock)
        self.study_report_dock.hide()

        self._build_toolbars()
        self._build_status()
        self._build_panel()
        self._build_menus()
        self._build_ribbon()
        self._refresh_panel()
        self.vtk_widget.Initialize()
        self.statusBar().showMessage(
            "Open or drop a mesh to begin" if not self.session.documents else "Ready"
        )

    # -- widgets --------------------------------------------------------------
    def _build_panel(self):
        panel = QWidget()
        layout = QVBoxLayout(panel)
        self.doc_list = QListWidget()
        self.doc_list.itemChanged.connect(self._visibility_changed)
        self.doc_list.setMinimumWidth(210)
        self.doc_list.currentTextChanged.connect(self._on_doc_selected)
        layout.addWidget(self.doc_list)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setObjectName("summary")
        layout.addWidget(self.summary)
        title = QLabel("DISPLAY")
        title.setObjectName("section")
        layout.addWidget(title)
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
        dock = self.documents_dock = QDockWidget("Documents", self)
        dock.setWidget(panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)

    def _build_menus(self):
        def action(menu, key, text, slot, shortcut=None):
            act = QAction(text, self)
            act.triggered.connect(slot)
            if shortcut:
                act.setShortcut(QKeySequence(shortcut))
            self.commands[key] = act
            menu.addAction(act)
            return act

        file_menu = self.menuBar().addMenu("&File")
        action(file_menu, "open", "&Open...", self._open_dialog, QKeySequence.Open)
        action(file_menu, "series", "Open &series...", self._open_series_dialog)
        action(file_menu, "open_project", "Open &project...", self._open_project_dialog)
        action(file_menu, "save", "Save &as...", self._save_dialog, QKeySequence.SaveAs)
        action(file_menu, "save_project", "Save pro&ject...", self._save_project_dialog)
        action(file_menu, "capture", "Save &screenshot...", self._screenshot_dialog)
        file_menu.addSeparator()
        action(
            file_menu,
            "close",
            "&Close document",
            lambda: self.run_command("session.close()"),
        )
        action(file_menu, "quit", "&Quit", self.close, QKeySequence.Quit)

        edit_menu = self.menuBar().addMenu("&Edit")
        action(
            edit_menu,
            "undo",
            "&Undo",
            lambda: self.run_command("session.undo()"),
            QKeySequence.Undo,
        )
        action(
            edit_menu,
            "redo",
            "&Redo",
            lambda: self.run_command("session.redo()"),
            QKeySequence.Redo,
        )

        ops_menu = self.menuBar().addMenu("&Operations")
        for op in (
            "clean",
            "extract_surface",
            "extract_skin",
            "flip_normals",
            "compute_quality",
        ):
            action(
                ops_menu,
                op,
                op,
                lambda _=False, op=op: self.run_command(
                    call_text("session", "apply", op), True
                ),
            )
        ops_menu.addSeparator()
        action(
            ops_menu,
            "operation",
            "Operation...",
            lambda: self._operation_dialog(),
            "Ctrl+R",
        )
        action(
            ops_menu,
            "pipeline",
            "Export session as pipeline...",
            self._export_pipeline_dialog,
        )

        cad_menu = self.menuBar().addMenu("&CAD")
        action(
            cad_menu,
            "mesh_surface",
            "Mesh surface...",
            lambda: self._command_dialog(
                "Mesh surface",
                "mesh_surface",
                "Triangulates the active CAD document. <i>face_size</i> and "
                "<i>edge_size</i> apply to the selected faces and edges "
                "(pick them on the Inspect tab).",
            ),
        )
        action(
            cad_menu,
            "volume",
            "Mesh volume...",
            lambda: self._command_dialog(
                "Mesh volume",
                "mesh_volume",
                "Fills the active closed surface with tetrahedra.",
            ),
        )
        action(
            cad_menu,
            "layers",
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
            "clear_selection",
            "Clear selection",
            lambda: self.run_command("session.clear_selection()"),
        )

        post_menu = self.menuBar().addMenu("&Post")
        action(post_menu, "probe", "Probe line...", self._probe_dialog, "Ctrl+L")
        action(
            post_menu,
            "clear_probes",
            "Clear probes",
            lambda: self.run_command("session.clear_probes()"),
        )
        action(post_menu, "range", "Fixed colour range...", self._range_dialog)
        action(
            post_menu,
            "auto",
            "Automatic colour range",
            lambda: self._set_view(range=None),
        )

        self.macro_menu = self.menuBar().addMenu("&Macros")
        self.macro_menu.aboutToShow.connect(self._fill_macro_menu)

        view_menu = self.view_menu = self.menuBar().addMenu("&View")
        action(view_menu, "reset", "&Reset camera", self._reset_camera, "R")

    def _build_toolbars(self):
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
            self.commands["pick_edges" if mode == "edges" else mode] = act
            self.pick_actions[mode] = act

        self.time_bar = TimeBar(self)
        self.time_bar.step_requested.connect(self._on_step_requested)
        self.addToolBar(Qt.BottomToolBarArea, self.time_bar)

    def _build_ribbon(self):
        actions = self.commands
        for key, original in (
            ("surface", "extract_surface"),
            ("skin", "extract_skin"),
            ("flip", "flip_normals"),
            ("quality", "compute_quality"),
        ):
            actions[key] = actions.pop(original)

        def add(key, title, slot, toggle=False):
            act = QAction(title, self)
            act.setCheckable(toggle)
            act.triggered.connect(slot)
            actions[key] = act

        for key, direction in (
            ("front", (0, 0, 1)),
            ("back", (0, 0, -1)),
            ("left", (-1, 0, 0)),
            ("right", (1, 0, 0)),
            ("top", (0, 1, 0)),
            ("bottom", (0, -1, 0)),
        ):
            add(
                key,
                key.title() + " view",
                lambda checked=False, d=direction: self._orient(d),
            )
        add("axes", "Orientation axes", self._toggle_axes, True)
        actions["axes"].setChecked(True)
        actions["axes"].setIconText("Axes")
        add("ortho", "Orthographic projection", self._projection, True)
        add("bookmark", "Store camera", self._store_camera)
        add("restore", "Restore camera", self._restore_camera)
        add("theme", "Cycle theme (dark/light/high-contrast)", self.cycle_theme)
        add("presentation", "Presentation mode", self.set_presentation_mode, True)
        add("edges", "Show mesh edges", lambda on: self._set_view(show_edges=on), True)
        for key, mode in (("wire", "wireframe"), ("points", "points")):
            add(
                key,
                mode.title(),
                lambda on, m=mode: self._set_view(
                    representation=m if on else "surface"
                ),
                True,
            )
        add(
            "translucent",
            "Translucent",
            lambda on: self._set_view(opacity=0.35 if on else 1.0),
            True,
        )
        add("solid", "Solid colour", lambda: self._set_view(color_by=None))
        add("isolate", "Isolate active document", lambda: self._show_layers(True))
        add("show_all", "Show all documents", lambda: self._show_layers(False))
        add("run", "Run macro file...", self._run_macro_dialog)
        add("macro", "Save session as macro...", self._save_macro_dialog)
        add(
            "split_view",
            "Cycle viewport layout (1/2/4 panes)",
            self.cycle_viewport_layout,
        )
        for key, dock in (
            ("console", self.console_dock),
            ("documents", self.documents_dock),
            ("tree", self.model_tree_dock),
            ("plots", self.plot_dock),
            ("clip", self.clip_dock),
            ("quality_dock", self.quality_dock),
            ("measure", self.measurement_dock),
            ("calculator", self.calculator_dock),
            ("style", self.presentation_dock),
            ("runs", self.run_monitor_dock),
            ("graph", self.pipeline_graph_dock),
            ("assistant", self.assistant_dock),
            ("studies", self.study_report_dock),
            ("local_edit", self.mesh_edit_dock),
        ):
            actions[key] = dock.toggleViewAction()
        for key, label in {
            "open": "Open",
            "series": "Series",
            "open_project": "Open proj",
            "save_project": "Save proj",
            "save": "Save as",
            "capture": "Snapshot",
            "close": "Close",
            "reset": "Reset",
            "ortho": "Ortho",
            "bookmark": "Store",
            "restore": "Recall",
            "theme": "Theme",
            "presentation": "Present",
            "edges": "Edges",
            "translucent": "X-ray",
            "clip": "Clip",
            "split_view": "Split",
            "solid": "Solid",
            "isolate": "Isolate",
            "show_all": "Show all",
            "off": "Rotate",
            "faces": "Faces",
            "pick_edges": "Edges",
            "clear_selection": "Clear",
            "clear_probes": "Clear",
            "range": "Set range",
            "auto": "Auto",
            "probe": "Probe",
            "plots": "Plots",
            "tree": "Tree",
            "quality_dock": "Inspector",
            "measure": "Measure",
            "calculator": "Calc",
            "style": "Style",
            "runs": "Runs",
            "graph": "Graph",
            "assistant": "Assistant",
            "studies": "Studies",
            "local_edit": "Local edit",
            "undo": "Undo",
            "redo": "Redo",
            "surface": "Surface",
            "skin": "Skin",
            "flip": "Flip normals",
            "operation": "All tools",
            "mesh_surface": "Surface",
            "volume": "Volume",
            "layers": "Layers",
            "run": "Run file",
            "macro": "Save macro",
            "pipeline": "Pipeline",
            "clean": "Clean",
            "quality": "Quality",
            "front": "Front",
            "back": "Back",
            "left": "Left",
            "right": "Right",
            "top": "Top",
            "bottom": "Bottom",
        }.items():
            actions[key].setIconText(label)
        self.view_menu.addSeparator()
        for key in (
            "ortho",
            "axes",
            "edges",
            "wire",
            "points",
            "translucent",
            "clip",
            "split_view",
            "theme",
            "presentation",
            "documents",
            "tree",
            "quality_dock",
            "measure",
            "calculator",
            "style",
            "runs",
            "graph",
            "assistant",
            "studies",
            "local_edit",
            "console",
            "plots",
        ):
            self.view_menu.addAction(actions[key])
        self.ribbon = Ribbon(actions, self)
        self.ribbon.operation_requested.connect(self._operation_dialog)
        self.setAcceptDrops(True)
        bar = QToolBar("Ribbon", self)
        bar.setMovable(False)
        bar.addWidget(self.ribbon)
        self.addToolBar(bar)

    def _sync_commands(self, doc):
        actions = self.commands
        always = {
            "open",
            "series",
            "open_project",
            "quit",
            "run",
            "macro",
            "pipeline",
            "console",
            "documents",
            "tree",
            "plots",
            "theme",
            "presentation",
        }
        for key, action in actions.items():
            if key not in always:
                enabled = doc is not None
                action.setEnabled(enabled)
                if not enabled:
                    action.setToolTip("Open a document to use this command")
        actions["restore"].setEnabled(doc is not None and self.bookmark is not None)
        if not actions["restore"].isEnabled():
            actions["restore"].setToolTip("Store a camera first to restore it")
        actions["undo"].setEnabled(bool(doc and doc.undo))
        if not actions["undo"].isEnabled():
            actions["undo"].setToolTip("No edits to undo")
        actions["redo"].setEnabled(bool(doc and doc.redo))
        if not actions["redo"].isEnabled():
            actions["redo"].setToolTip("No undone edits to redo")
        actions["edges"].setChecked(bool(doc and doc.view.show_edges))
        actions["wire"].setChecked(bool(doc and doc.view.representation == "wireframe"))
        actions["points"].setChecked(bool(doc and doc.view.representation == "points"))
        actions["translucent"].setChecked(bool(doc and doc.view.opacity < 1))
        actions["clear_probes"].setEnabled(bool(doc and doc.probes))
        actions["clear_selection"].setEnabled(bool(doc and any(doc.selection.values())))
        self.summary.setToolTip("")
        self.summary.setText("Drop mesh files here or use File → Open.")
        self.stats.setText("")
        self.setWindowTitle("meshio++")
        for control in (self.field_box, self.kind_box, self.cmap_box, self.edges_box):
            control.setEnabled(doc is not None)
        if doc:
            self.setWindowTitle(f"{doc.name} — meshio++")
            counts = Counter()
            for block in doc.mesh.cells:
                counts[block.type] += len(block)
            cells = sum(counts.values())
            rows = [f"{kind}   {count:,}" for kind, count in counts.most_common()]
            self.summary.setToolTip("\n".join(rows))
            if len(rows) > 4:
                rows = rows[:3] + [f"+ {len(rows) - 3} more cell types"]
            self.summary.setText("\n".join(rows) or "Point cloud")
            self.stats.setText(
                f"Points  {len(doc.mesh.points):,}    •    Cells  {cells:,}    •    Fields  {len(doc.field_names())}    "
            )

    def _visibility_changed(self, item):
        if not self._refreshing:
            self.run_command(
                call_text(
                    "session",
                    "set_view",
                    document=item.text(),
                    visible=item.checkState() == Qt.Checked,
                )
            )

    def _show_layers(self, isolate):
        self.run_command(call_text("session", "show_layers", isolate=isolate))

    def set_theme(self, theme: str) -> None:
        """Switch between ``'dark'``, ``'light'`` and ``'high_contrast'`` palettes."""
        style_window(self, theme)
        self.theme = theme
        bg = (
            (0.94, 0.95, 0.97)
            if theme == "light"
            else (0.0, 0.0, 0.0) if theme == "high_contrast" else (0.112, 0.12, 0.137)
        )
        self.scene.renderer.SetBackground(*bg)
        self._render()

    def cycle_theme(self) -> None:
        nxt = THEMES[(THEMES.index(self.theme) + 1) % len(THEMES)]
        self.set_theme(nxt)

    def set_presentation_mode(self, on: bool) -> None:
        """Hide docks and ribbon for uncluttered presentation viewing, or restore them."""
        if on:
            self._presentation_saved = {
                "documents": self.documents_dock.isVisible(),
                "tree": self.model_tree_dock.isVisible(),
                "console": self.console_dock.isVisible(),
                "plots": self.plot_dock.isVisible(),
            }
            for dock in (
                self.documents_dock,
                self.model_tree_dock,
                self.console_dock,
                self.plot_dock,
            ):
                dock.hide()
            self.ribbon._collapse(True)
        elif self._presentation_saved is not None:
            for key, dock in (
                ("documents", self.documents_dock),
                ("tree", self.model_tree_dock),
                ("console", self.console_dock),
                ("plots", self.plot_dock),
            ):
                dock.setVisible(self._presentation_saved.get(key, False))
            self.ribbon._collapse(False)
            self._presentation_saved = None

    def store_named_camera(self, name: str) -> None:
        """Persist the active camera under ``name`` in the session."""
        state = self.scene.camera_state()
        self.session.store_camera(name, state)

    def recall_named_camera(self, name: str) -> None:
        """Restore a camera previously saved under ``name``."""
        state = self.session.recall_camera(name)
        self.scene.apply_camera_state(state)
        self.commands["ortho"].setChecked(bool(state.get("parallel_projection", False)))
        self._render()

    def _save_project_dialog(self):
        path = QFileDialog.getExistingDirectory(self, "Save project folder")
        if path:
            self.run_command(call_text("session", "save_project", path), True)

    def _open_project_dialog(self):
        path = QFileDialog.getExistingDirectory(self, "Open project folder")
        if path:
            self.run_command(call_text("session", "open_project", path), True)

    def _orient(self, direction):
        renderer = self.scene.renderer
        camera = renderer.GetActiveCamera()
        camera.SetFocalPoint(0, 0, 0)
        camera.SetPosition(*direction)
        camera.SetViewUp(*((0, 0, -1) if direction[1] else (0, 1, 0)))
        renderer.ResetCamera()
        self._render()

    def _toggle_axes(self, on):
        self.axes.SetEnabled(on)
        if on:
            self.axes.InteractiveOff()
        self._render()

    def _projection(self, on):
        camera = self.scene.renderer.GetActiveCamera()
        camera.SetParallelProjection(on)
        self.scene.renderer.ResetCamera()
        self._render()

    def _store_camera(self):
        camera = self.scene.renderer.GetActiveCamera()
        self.bookmark = camera.NewInstance()
        self.bookmark.DeepCopy(camera)
        self.store_named_camera("bookmark")
        self.commands["restore"].setEnabled(True)
        self.statusBar().showMessage("Camera stored for this window", 2500)

    def _restore_camera(self):
        camera = self.scene.renderer.GetActiveCamera()
        camera.DeepCopy(self.bookmark)
        self.commands["ortho"].setChecked(bool(camera.GetParallelProjection()))
        self.scene.renderer.ResetCameraClippingRange()
        self._render()

    def _build_status(self):
        self.stats = QLabel()
        self.statusBar().addPermanentWidget(self.stats)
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
        self.macro_menu.addAction(self.commands["run"])
        self.macro_menu.addAction(self.commands["macro"])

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
        self.menuBar().setEnabled(False)
        self.console.setEnabled(False)
        self.ribbon.setEnabled(False)
        self.documents_dock.setEnabled(False)
        self.progress_bar.setRange(0, 0)
        self.progress_bar.show()
        self.cancel_button.show()
        self.statusBar().showMessage(f"Running: {code}")
        self._pool.start(_Job(self.session, code, self._bridge))

    def _on_finished(self, code, exc):
        self._busy = False
        self.menuBar().setEnabled(True)
        self.console.setEnabled(True)
        self.ribbon.setEnabled(True)
        self.documents_dock.setEnabled(True)
        self.progress_bar.hide()
        self.cancel_button.hide()
        self.statusBar().showMessage("Ready" if exc is None else "Failed", 3000)
        if exc is not None:
            self._report(code, exc)
        self._open_next()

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
            self.console_dock.show()
            self.console.echo(f"-> {text}")
            return
        self.scene.on_event(event, name)
        self._refresh_panel()
        if event in ("probe", "changed", "active", "added", "removed"):
            self._refresh_plot()
            self.viewport_grid.refresh()
            self.presentation_dock.refresh_fields()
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
            names = list(self.session.documents)
            if names != [
                self.doc_list.item(i).text() for i in range(self.doc_list.count())
            ]:
                self.doc_list.clear()
                self.doc_list.addItems(names)
            for i, layer in enumerate(self.session.documents.values()):
                item = self.doc_list.item(i)
                item.setCheckState(Qt.Checked if layer.view.visible else Qt.Unchecked)
                item.setToolTip(layer.source or layer.name)

            doc = self.session.document()
            self._sync_commands(doc)
            self.model_tree_dock.refresh()
            self.problem_dock.refresh()
            if doc and not self._busy:
                self.statusBar().clearMessage()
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
        self._open_paths(paths)

    def dragEnterEvent(self, event):
        if (
            not self._busy
            and event.mimeData().hasUrls()
            and all(url.isLocalFile() for url in event.mimeData().urls())
        ):
            event.acceptProposedAction()

    def dropEvent(self, event):
        if not self._busy:
            self._open_paths(
                [
                    url.toLocalFile()
                    for url in event.mimeData().urls()
                    if url.isLocalFile()
                ]
            )
            event.acceptProposedAction()

    def _open_paths(self, paths):
        if not self._busy:
            self._pending_paths.extend(paths)
            self._open_next()

    def _open_next(self):
        # Each read owns the worker until its completion signal is delivered.
        if self._pending_paths:
            self.run_command(
                call_text("session", "open", self._pending_paths.popleft()), True
            )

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

    def _operation_dialog(self, initial=None):
        dialog = OperationDialog(self, initial=initial)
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

    def _render_canvas(self):
        self._render()

    def cycle_viewport_layout(self):
        order = ("1_pane", "2_pane", "4_pane")
        cur = self.viewport_grid.layout_model.mode
        nxt = order[(order.index(cur) + 1) % len(order)]
        self.viewport_grid.set_mode(nxt)
        self.statusBar().showMessage(f"Viewport layout: {nxt.replace('_', ' ')}", 3000)

    def closeEvent(self, event):
        self.console.shutdown()
        self.axes.EnabledOff()
        self.vtk_widget.Finalize()
        super().closeEvent(event)
