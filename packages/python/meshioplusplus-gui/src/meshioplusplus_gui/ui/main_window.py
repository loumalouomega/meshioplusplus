"""The main window: a VTK viewport, a document panel and the IPython console.

The window never changes a document itself. Each action builds the Python
line it stands for and runs it through :meth:`MainWindow.run_command`, which
executes it in the session namespace (on a worker thread for operations, so
the window keeps drawing while the core works with the GIL released), echoes
it in the console and leaves it in the session log.
"""

from __future__ import annotations

import json
from collections import Counter, deque
from pathlib import Path
from typing import Optional

from PySide6.QtCore import (
    QByteArray,
    QLocale,
    QObject,
    QRunnable,
    QSignalBlocker,
    QSize,
    Qt,
    QThreadPool,
    QTimer,
    Signal,
)
from PySide6.QtGui import QAction, QActionGroup, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QListWidget,
    QMainWindow,
    QMenu,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)
from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera
from vtkmodules.vtkInteractionWidgets import vtkOrientationMarkerWidget
from vtkmodules.vtkRenderingAnnotation import vtkAxesActor

from .. import results_display as rd
from ..operations import MissingPipelineOutput, command_spec
from ..render import BACKGROUND, COLORMAPS, Scene, text_color_for
from ..selection_ops import lasso_crossing
from ..session import Session, call_text, find_macros
from ..views import VIEWS
from .announcements import Announcements, selection_summary
from .appearance import THEMES, gradient_icon, style_window
from .console import Console
from .dock_kit import cue_status
from .model_tree import ModelTreeDock
from .navigation import Navigation
from .op_dialog import CommandDialog, OperationDialog
from .panels import PlotDock, TimeBar
from .preferences import Preferences, read_options
from .results_table_dock import ResultsTableDock
from .ribbon import Ribbon
from .start_page import EmptyView
from .view_bar import ColourScale, ViewBar

#: How a click picks in the viewport: rotate, CAD faces, CAD edges, or a
#: read-out of the cell and point under the cursor.
PICK_MODES = ("off", "faces", "edges", "query", "window", "brush", "lasso", "handles")

#: Smallest distance in pixels between two points of a lasso outline.
LASSO_STEP = 4

#: Longest repr of an operation's non-mesh result echoed in the console.
_RESULT_ECHO = 2000

#: File dialog filters for projects: a portable archive or a project folder's
#: manifest (``save_project`` makes the folder when the name has no suffix).
_PROJECT_FILTERS = (
    "Project archive (*.zip)",
    "Project folder manifest (*.mioproj.json *.json)",
    "Any (*)",
)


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


def _parse_entity(text: str):
    """``"node 412"`` → ``("node", 412)``; ``"cell 17"``/``"e 17"`` →
    ``("cell", 17)``; ``None`` for anything else."""
    words = text.replace(",", " ").split()
    kinds = {"node": "node", "n": "node", "point": "node"}
    kinds.update(dict.fromkeys(("cell", "c", "element", "elem", "e"), "cell"))
    if len(words) != 2 or words[0].lower() not in kinds:
        return None
    try:
        return kinds[words[0].lower()], int(words[1])
    except ValueError:
        return None


def _short(value) -> str:
    """A field value for a status line: numbers to 4 significant figures."""
    if isinstance(value, (list, tuple)):
        if len(value) > 6:
            return f"<{len(value)} values>"
        return "(" + ", ".join(_short(v) for v in value) + ")"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


class MainWindow(QMainWindow):
    """The desktop window over a :class:`Session`.

    ``persist_workspace`` restores the window's size, dock layout, theme and
    recent files from the last run and stores them on close (the
    application does; tests and embedded windows leave the user's settings
    alone).
    """

    def __init__(
        self,
        session: Optional[Session] = None,
        *,
        persist_workspace: bool = False,
        safe_mode: bool = False,
        render_window=None,
    ):
        super().__init__()
        self.setWindowTitle("meshio++")
        self.resize(1400, 900)
        self.theme = "dark"
        self.messages = Announcements(self)
        style_window(self, self.theme)
        self.commands = {}
        self.bookmark = None
        self._presentation_saved: Optional[dict] = None
        self._was_folded = False
        #: Commands waiting for the running one: ``(code, background, record)``.
        self._queue = deque()
        self._then = self._done = None
        self.persist_workspace = persist_workspace
        self.recent_files: list[str] = []
        #: Whether the application opens on the start page (a preference).
        self.start_page_at_launch = True
        #: Ask before closing with unsaved changes; an off-screen window
        #: (tests, CI) has nobody to answer.
        self.confirm_close = QApplication.platformName() not in ("offscreen", "minimal")
        self.session = session or Session()
        if safe_mode:
            from ..automation import ExtensionRegistry

            self.extensions = ExtensionRegistry(safe_mode=True)
        self._busy = False
        self._last_query_cell = None
        self._last_hit = None
        self._pool = QThreadPool.globalInstance()
        self._bridge = _Bridge()
        self._bridge.event.connect(self._on_event)
        self._bridge.finished.connect(self._on_finished)
        self.session.subscribe(lambda event, name: self._bridge.event.emit(event, name))

        self.vtk_widget = QVTKRenderWindowInteractor(self, rw=render_window)
        self.vtk_widget.setAccessibleName("3D mesh viewport")
        self.scene = Scene(self.session)
        self.scene.overlay_changed = self.vtk_widget.update
        window = self.vtk_widget.GetRenderWindow()
        window.AddRenderer(self.scene.renderer)
        self.style = vtkInteractorStyleTrackballCamera()
        # Observing the press overrides the style's own handler: _on_left_press
        # rotates (the default) unless a pick mode is on.
        self.style.AddObserver("LeftButtonPressEvent", self._on_left_press)
        self.style.AddObserver("LeftButtonReleaseEvent", self._on_left_release)
        self.style.AddObserver("MouseMoveEvent", self._on_mouse_move)
        self.vtk_widget.SetInteractorStyle(self.style)
        self.pick_mode = "off"
        self._window_start = None
        self._brushing = False
        self._lasso = None
        self._source_handle = None
        self._last_preview = 0.0
        self._probe_start = None
        self.axes = vtkOrientationMarkerWidget()
        self._axes_actor = vtkAxesActor()
        self._color_axes_labels(BACKGROUND)
        self.axes.SetOrientationMarker(self._axes_actor)
        self.axes.SetInteractor(window.GetInteractor())
        self.axes.SetViewport(0, 0, 0.16, 0.16)
        # Off at first: the navigation cube shows the axes too.
        self.axes.EnabledOff()

        from .acceptance_dock import AcceptanceDock
        from .analysis_dock import AnalysisDock
        from .assembly_dock import AssemblyDock
        from .assistant_dock import AssistantDock
        from .beam_section_dock import BeamSectionDock
        from .bl_dock import BoundaryLayerDock
        from .block_editor_dock import BlockEditorDock
        from .blocking_dock import BlockingDock
        from .cad_dock import CadDock
        from .calculator_dock import CalculatorTableDock
        from .capability_dock import CapabilityDock
        from .clusters_dock import ClustersDock
        from .composition_dock import CompositionDock
        from .connector_dock import ConnectorDock
        from .curve_dock import CurveDock
        from .deck_dock import DeckDock
        from .derived_field_dock import DerivedFieldDock
        from .design_dock import DesignDock
        from .drawing_dock import DrawingDock
        from .envelope_dock import EnvelopeDock
        from .events_dock import EventsDock
        from .extension_dock import ExtensionDock
        from .fastener_dock import FastenerDock
        from .feature_dock import FeatureDock
        from .field_dock import FieldDock
        from .gallery_dock import GalleryDock
        from .holes_dock import HolesDock
        from .idealisation_dock import IdealisationDock
        from .job_graph_dock import JobGraphDock
        from .layer_check_dock import LayerCheckDock
        from .layup_dock import LayupDock
        from .load_dock import LoadDock
        from .mates_dock import MatesDock
        from .measurement_dock import MeasurementDock
        from .mesh_edit_dock import MeshEditDock
        from .modal_dock import ModalDock
        from .passage_dock import PassageDock
        from .patch_dock import PatchDock
        from .physics_docks import (
            ConnectionsDesignDock,
            FlowThermalDock,
            LoadScheduleDock,
            MaterialTableDock,
            ProblemSchemaDock,
            SectionDesignDock,
        )
        from .pipeline_graph_dock import PipelineGraphDock
        from .presentation_dock import PresentationDock
        from .presentation_plan_dock import PresentationPlanDock
        from .probe_dock import ProbeDock
        from .problem_dock import ProblemTreeDock
        from .project_recovery_dock import ProjectRecoveryDock
        from .quality_dock import QualityDiagnosticsDock
        from .recovery_dock import RecoveryDock
        from .report_dock import ReportDock
        from .restart_dock import RestartDock
        from .review_dock import ReviewDock
        from .run_monitor_dock import RunMonitorDock
        from .section_dock import SectionDock
        from .selection_dock import SelectionSetsDock
        from .sheet_dock import SheetDock
        from .simplify_dock import SimplifyDock
        from .size_field_dock import SizeFieldDock
        from .sizing_dock import SizingDock
        from .sketch_dock import SketchDock
        from .solver_docks import (
            DeckAuditDock,
            DerivedDataDock,
            DesignStudyDock,
            FlowViewDock,
            JobSimulationDock,
            LargeModelDock,
            StressDock,
        )
        from .solver_log_dock import SolverLogDock
        from .streamline_dock import StreamlineDock
        from .study_dock import StudyDock
        from .study_report_dock import StudyReportDock
        from .surgery_dock import SurgeryDock
        from .thermal_dock import ThermalDock
        from .topology_dock import TopologyDock
        from .tutorial_dock import TutorialDock
        from .viewport_grid import ClipPlaneDock, ViewportGrid
        from .workflow_builder_dock import WorkflowBuilderDock
        from .workflow_dock import WorkflowDock

        self.viewport_grid = ViewportGrid(
            self.session, self.scene, self.vtk_widget, self
        )
        canvas = QWidget()
        canvas_layout = QVBoxLayout(canvas)
        canvas_layout.setContentsMargins(0, 0, 0, 0)
        canvas_layout.setSpacing(0)
        canvas_layout.addWidget(self.viewport_grid, 1)
        self.setCentralWidget(canvas)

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
        self.plot_dock.visibilityChanged.connect(self._plot_visibility)
        self.plot_dock.path_changed.connect(self._display_probe)
        self.plot_dock.reverse_requested.connect(
            lambda i: self.run_command(
                call_text("session", "update_probe", i, reverse=True)
            )
        )
        self.plot_dock.intervals_requested.connect(
            lambda i, n: self.run_command(call_text("session", "update_probe", i, n=n))
        )
        self.plot_dock.remove_requested.connect(
            lambda i: self.run_command(call_text("session", "remove_probe", i))
        )
        self.plot_dock.export_requested.connect(self._export_plot)
        self.plot_dock.pin_requested.connect(
            lambda: self.run_command("session.pin_profiles()")
        )
        self.plot_dock.unpin_requested.connect(
            lambda i: self.run_command(call_text("session", "unpin_profiles", i))
        )
        self.results_table_dock = ResultsTableDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.results_table_dock)
        self.results_table_dock.hide()
        self.results_table_dock.command.connect(self.run_command)
        self.console_dock.hide()
        # The viewport keeps most of the height.
        self.resizeDocks([dock], [155], Qt.Vertical)

        self.model_tree_dock = ModelTreeDock(self.session, self, scene=self.scene)
        self.model_tree_dock.command.connect(self.run_command)
        self.model_tree_dock.frame_requested.connect(self._frame_active)
        self.model_tree_dock.camera_requested.connect(self._apply_camera)
        self.model_tree_dock.document_selected.connect(self._on_doc_selected)
        self.model_tree_dock.field_selected.connect(
            lambda doc, field: self.run_command(
                call_text("session", "set_view", document=doc, color_by=field)
            )
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.model_tree_dock)
        self.model_tree_dock.hide()

        self.problem_dock = ProblemTreeDock(
            self.session,
            self,
            run=self.run_command,
            scene=self.scene,
            on_render=self._render_canvas,
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.problem_dock)
        self.problem_dock.hide()
        self.problem_dock.validation.connect(self.messages.post)

        self.selection_dock = SelectionSetsDock(
            self.session,
            self.scene,
            run=self.run_command,
            seed=lambda: self._last_query_cell,
            on_render=self._render_canvas,
            parent=self,
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.selection_dock)
        self.selection_dock.hide()
        self.selection_dock.on_readout = self._show_filter

        self.clip_dock = ClipPlaneDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.clip_dock)
        self.clip_dock.hide()

        self.quality_dock = QualityDiagnosticsDock(
            self.session,
            self.scene,
            on_render=self._render_canvas,
            parent=self,
            run_command=lambda code, then=None: self.run_command(code, then=then),
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.quality_dock)
        self.quality_dock.hide()

        self.cad_dock = CadDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.cad_dock)
        self.cad_dock.hide()

        self.envelope_dock = EnvelopeDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.envelope_dock)
        self.envelope_dock.hide()

        self.events_dock = EventsDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.events_dock)
        self.events_dock.hide()

        self.analysis_dock = AnalysisDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.analysis_dock)
        self.analysis_dock.hide()

        self.workflow_dock = WorkflowDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.workflow_dock)
        self.workflow_dock.hide()

        self.workflow_builder_dock = WorkflowBuilderDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.workflow_builder_dock)
        self.workflow_builder_dock.hide()

        self.tutorial_dock = TutorialDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.tutorial_dock)
        self.tutorial_dock.hide()
        self.gallery_dock = GalleryDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.gallery_dock)
        self.gallery_dock.hide()

        self.deck_dock = DeckDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.deck_dock)
        self.deck_dock.hide()

        self.surgery_dock = SurgeryDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.surgery_dock)
        self.surgery_dock.hide()

        self.assembly_dock = AssemblyDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.assembly_dock)
        self.assembly_dock.hide()

        self.blocking_dock = BlockingDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.blocking_dock)
        self.blocking_dock.hide()

        self.acceptance_dock = AcceptanceDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.acceptance_dock)
        self.acceptance_dock.hide()

        self.size_field_dock = SizeFieldDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.size_field_dock)
        self.size_field_dock.hide()

        self.section_dock = SectionDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.section_dock)
        self.section_dock.hide()

        self.sketch_dock = SketchDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.sketch_dock)
        self.sketch_dock.hide()

        self.feature_dock = FeatureDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.feature_dock)
        self.feature_dock.hide()

        self.idealisation_dock = IdealisationDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.idealisation_dock)
        self.idealisation_dock.hide()

        self.drawing_dock = DrawingDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.drawing_dock)
        self.drawing_dock.hide()
        self.drawing_dock.visibilityChanged.connect(
            lambda v: v and self.drawing_dock.refresh()
        )
        self.design_dock = DesignDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.design_dock)
        self.design_dock.hide()
        self.design_dock.visibilityChanged.connect(
            lambda v: v and self.design_dock.refresh()
        )
        self.simplify_dock = SimplifyDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.simplify_dock)
        self.simplify_dock.hide()
        self.simplify_dock.visibilityChanged.connect(
            lambda v: v and self.simplify_dock.refresh()
        )
        self.mates_dock = MatesDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.mates_dock)
        self.mates_dock.hide()
        self.mates_dock.visibilityChanged.connect(
            lambda v: v and self.mates_dock.refresh()
        )
        self.passage_dock = PassageDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.passage_dock)
        self.passage_dock.hide()
        self.passage_dock.visibilityChanged.connect(
            lambda v: v and self.passage_dock.refresh()
        )
        self.sheet_dock = SheetDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.sheet_dock)
        self.sheet_dock.hide()
        self.sheet_dock.visibilityChanged.connect(
            lambda v: v and self.sheet_dock.refresh()
        )
        self.sizing_dock = SizingDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.sizing_dock)
        self.sizing_dock.hide()
        self.sizing_dock.visibilityChanged.connect(
            lambda v: v and self.sizing_dock.refresh()
        )
        self.block_editor_dock = BlockEditorDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.block_editor_dock)
        self.block_editor_dock.hide()
        self.block_editor_dock.visibilityChanged.connect(
            lambda v: v and self.block_editor_dock.refresh()
        )
        self.layer_check_dock = LayerCheckDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.layer_check_dock)
        self.layer_check_dock.hide()
        self.layer_check_dock.visibilityChanged.connect(
            lambda v: v and self.layer_check_dock.refresh()
        )
        self.patch_dock = PatchDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.patch_dock)
        self.patch_dock.hide()
        self.patch_dock.visibilityChanged.connect(
            lambda v: v and self.patch_dock.refresh()
        )
        self.clusters_dock = ClustersDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.clusters_dock)
        self.clusters_dock.hide()
        self.clusters_dock.visibilityChanged.connect(
            lambda v: v and self.clusters_dock.refresh()
        )
        self.problem_schema_dock = ProblemSchemaDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.problem_schema_dock)
        self.problem_schema_dock.hide()
        self.problem_schema_dock.visibilityChanged.connect(
            lambda v: v and self.problem_schema_dock.refresh()
        )
        self.material_table_dock = MaterialTableDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.material_table_dock)
        self.material_table_dock.hide()
        self.material_table_dock.visibilityChanged.connect(
            lambda v: v and self.material_table_dock.refresh()
        )
        self.layup_design_dock = SectionDesignDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.layup_design_dock)
        self.layup_design_dock.hide()
        self.layup_design_dock.visibilityChanged.connect(
            lambda v: v and self.layup_design_dock.refresh()
        )
        self.load_schedule_dock = LoadScheduleDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.load_schedule_dock)
        self.load_schedule_dock.hide()
        self.load_schedule_dock.visibilityChanged.connect(
            lambda v: v and self.load_schedule_dock.refresh()
        )
        self.fastener_design_dock = ConnectionsDesignDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.fastener_design_dock)
        self.fastener_design_dock.hide()
        self.fastener_design_dock.visibilityChanged.connect(
            lambda v: v and self.fastener_design_dock.refresh()
        )
        self.flow_thermal_dock = FlowThermalDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.flow_thermal_dock)
        self.flow_thermal_dock.hide()
        self.flow_thermal_dock.visibilityChanged.connect(
            lambda v: v and self.flow_thermal_dock.refresh()
        )
        self.deck_audit_dock = DeckAuditDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.deck_audit_dock)
        self.deck_audit_dock.hide()
        self.deck_audit_dock.visibilityChanged.connect(
            lambda v: v and self.deck_audit_dock.refresh()
        )
        self.job_simulation_dock = JobSimulationDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.job_simulation_dock)
        self.job_simulation_dock.hide()
        self.job_simulation_dock.visibilityChanged.connect(
            lambda v: v and self.job_simulation_dock.refresh()
        )
        self.design_study_dock = DesignStudyDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.design_study_dock)
        self.design_study_dock.hide()
        self.design_study_dock.visibilityChanged.connect(
            lambda v: v and self.design_study_dock.refresh()
        )
        self.derived_data_dock = DerivedDataDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.derived_data_dock)
        self.derived_data_dock.hide()
        self.derived_data_dock.visibilityChanged.connect(
            lambda v: v and self.derived_data_dock.refresh()
        )
        self.stress_inspect_dock = StressDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.stress_inspect_dock)
        self.stress_inspect_dock.hide()
        self.stress_inspect_dock.visibilityChanged.connect(
            lambda v: v and self.stress_inspect_dock.refresh()
        )
        self.flow_view_dock = FlowViewDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.flow_view_dock)
        self.flow_view_dock.hide()
        self.flow_view_dock.visibilityChanged.connect(
            lambda v: v and self.flow_view_dock.refresh()
        )
        self.large_model_view_dock = LargeModelDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.large_model_view_dock)
        self.large_model_view_dock.hide()
        self.large_model_view_dock.visibilityChanged.connect(
            lambda v: v and self.large_model_view_dock.refresh()
        )
        self.report_dock = ReportDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.report_dock)
        self.report_dock.hide()
        self.report_dock.visibilityChanged.connect(
            lambda v: v and self.report_dock.refresh()
        )
        self.holes_dock = HolesDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.holes_dock)
        self.holes_dock.hide()
        self.holes_dock.visibilityChanged.connect(
            lambda v: v and self.holes_dock.refresh()
        )
        self.review_dock = ReviewDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.review_dock)
        self.review_dock.hide()
        self.review_dock.visibilityChanged.connect(
            lambda v: v and self.review_dock.refresh()
        )

        self.curve_dock = CurveDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.curve_dock)
        self.curve_dock.hide()

        self.solver_log_dock = SolverLogDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.solver_log_dock)
        self.solver_log_dock.hide()

        self.study_dock = StudyDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.study_dock)
        self.study_dock.hide()

        self.derived_field_dock = DerivedFieldDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.derived_field_dock)
        self.derived_field_dock.hide()

        self.recovery_dock = RecoveryDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.recovery_dock)
        self.recovery_dock.hide()

        self.probe_dock = ProbeDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.probe_dock)
        self.probe_dock.hide()

        self.streamline_dock = StreamlineDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.streamline_dock)
        self.streamline_dock.hide()

        self.modal_dock = ModalDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.modal_dock)
        self.modal_dock.hide()

        self.capability_dock = CapabilityDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.capability_dock)
        self.capability_dock.hide()

        self.composition_dock = CompositionDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.composition_dock)
        self.composition_dock.hide()

        self.layup_dock = LayupDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.layup_dock)
        self.layup_dock.hide()
        self.beam_section_dock = BeamSectionDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.beam_section_dock)
        self.beam_section_dock.hide()
        self.connector_dock = ConnectorDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.connector_dock)
        self.connector_dock.hide()
        self.project_recovery_dock = ProjectRecoveryDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.project_recovery_dock)
        self.project_recovery_dock.hide()

        self.load_dock = LoadDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.load_dock)
        self.load_dock.hide()

        self.fastener_dock = FastenerDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.fastener_dock)
        self.fastener_dock.hide()

        self.thermal_dock = ThermalDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.thermal_dock)
        self.thermal_dock.hide()

        self.boundary_layer_dock = BoundaryLayerDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.boundary_layer_dock)
        self.boundary_layer_dock.hide()

        self.extension_dock = ExtensionDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.extension_dock)
        self.extension_dock.hide()

        self.presentation_plan_dock = PresentationPlanDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.presentation_plan_dock)
        self.presentation_plan_dock.hide()

        self.job_graph_dock = JobGraphDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.job_graph_dock)
        self.job_graph_dock.hide()
        self.restart_dock = RestartDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.restart_dock)
        self.restart_dock.hide()
        self.topology_dock = TopologyDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.topology_dock)
        self.topology_dock.hide()
        self.assembly_dock.visibilityChanged.connect(
            lambda v: v and self.assembly_dock.refresh()
        )
        self.workflow_builder_dock.visibilityChanged.connect(
            lambda v: v and self.workflow_builder_dock.refresh()
        )

        self.field_dock = FieldDock(self)
        self.addDockWidget(Qt.RightDockWidgetArea, self.field_dock)
        self.field_dock.hide()

        self.measurement_dock = MeasurementDock(
            self.session, self.scene, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.measurement_dock)
        self.measurement_dock.hide()
        self.measurement_dock.instruction.connect(self.messages.post)

        self.presentation_dock = PresentationDock(
            self.session, self.scene, on_render=self._refresh_legend, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.presentation_dock)
        self.presentation_dock.hide()

        self.mesh_edit_dock = MeshEditDock(
            self.session, on_render=self._render_canvas, parent=self
        )
        self.addDockWidget(Qt.RightDockWidgetArea, self.mesh_edit_dock)
        self.mesh_edit_dock.hide()

        self.calculator_dock = CalculatorTableDock(
            self.session,
            self.scene,
            on_render=self._render_canvas,
            parent=self,
            run=self.run_command,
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
            self.session,
            parent=self,
            run=self.run_command,
            picture=self._view_picture,
        )
        self.assistant_dock.preferences_requested.connect(
            lambda: self.edit_preferences("Assistant")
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
        self._build_quick_access()
        self.navigation = Navigation(self)
        for key in ("isolate", "show_all", "tree", "scenes"):
            self.layer_tools.addAction(self.commands[key])
        self.empty_view = EmptyView(self)
        canvas_layout.addWidget(self.empty_view, 1)
        self.colour_scale = ColourScale(self)
        self.scale_layout.addWidget(self.colour_scale)
        self.selection_dock.isolate_btn.clicked.connect(
            lambda: self.colour_scale.refresh(self.scene, self.session.document())
        )
        self.view_bar = ViewBar(self)
        self.field_search = QAction("Filter colour fields", self)
        self.field_search.setShortcut("Ctrl+Shift+F")
        self.field_search.triggered.connect(self.view_bar.field.showMenu)
        self.addAction(self.field_search)
        self.plot_dock.samples_button.setShortcut("Ctrl+Shift+Y")
        self.addAction(self.plot_dock.samples_button)
        canvas_layout.insertWidget(0, self.view_bar)
        self._refresh_mode()
        self._apply_background()
        self._refresh_panel()
        self._name_dock_objects()
        # Numbers are typed and shown with a '.' whatever the system locale.
        QLocale.setDefault(QLocale.c())
        for dock in self._dock_widgets().values():
            label = getattr(dock, "status", None)
            if isinstance(label, QLabel):
                cue_status(label)
        self._fit_tool_panels()
        self._default_state = self.saveState()
        self.session.screenshot_provider = self._capture
        self._autosave_timer = QTimer(self)
        self._autosave_timer.timeout.connect(self.autosave)
        self.apply_options({})
        if persist_workspace:
            self.restore_workspace()
        self.vtk_widget.Initialize()
        self.statusBar().showMessage(
            "Open or drop a mesh to begin" if not self.session.documents else "Ready"
        )

    # -- widgets --------------------------------------------------------------
    def _build_panel(self):
        from .parameter_help import group, parameter

        panel = QWidget()
        layout = QVBoxLayout(panel)
        self.doc_list = QListWidget()
        self.doc_list.setAccessibleName("Open documents")
        self.doc_list.setTextElideMode(Qt.ElideMiddle)
        self.doc_list.itemChanged.connect(self._visibility_changed)
        self.doc_list.setMinimumWidth(210)
        self.doc_list.setMinimumHeight(48)
        self.doc_list.currentTextChanged.connect(self._on_doc_selected)
        self.doc_list.setIconSize(QSize(16, 16))
        layout.addWidget(self.doc_list, 1)
        self.layer_tools = QToolBar("Layer actions")
        self.layer_tools.setObjectName("layerTools")
        self.layer_tools.setIconSize(QSize(17, 17))
        layout.addWidget(self.layer_tools)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setObjectName("summary")
        layout.addWidget(self.summary)
        form = self.display_form = group(layout, "Display", "swatch")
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
        self.cmap_box.setIconSize(QSize(48, 10))
        for name in COLORMAPS:
            self.cmap_box.addItem(gradient_icon(name), name)
        self.cmap_box.currentTextChanged.connect(lambda text: self._set_view(cmap=text))
        self.edges_box = QCheckBox()
        self.edges_box.toggled.connect(lambda on: self._set_view(show_edges=on))
        self.component_box = QComboBox()
        self.component_box.setToolTip(
            "Component of a vector or tensor field: x, y, z, magnitude, "
            "von Mises, principal values..."
        )
        self.component_box.currentIndexChanged.connect(self._component_chosen)
        self.deform_box = QComboBox()
        self.deform_box.setToolTip(
            "Draw the deformed shape: points moved by this point vector field "
            "(display only)"
        )
        self.deform_box.currentIndexChanged.connect(self._deform_chosen)
        self.scale_box = QDoubleSpinBox()
        self.scale_box.setDecimals(4)
        self.scale_box.setRange(-1e9, 1e9)
        self.scale_box.setKeyboardTracking(False)
        self.scale_box.setToolTip("Deformation scale factor (1 = true scale)")
        self.scale_box.valueChanged.connect(
            lambda value: self._set_view(warp_scale=value)
        )
        self.auto_scale = QToolButton()
        self.auto_scale.setText("Auto")
        self.auto_scale.setToolTip(
            "Scale so the largest displacement is a tenth of the model size"
        )
        self.auto_scale.clicked.connect(lambda: self._deform(scale="auto"))
        self.true_scale = QToolButton()
        self.true_scale.setText("×1")
        self.true_scale.setToolTip("True scale")
        self.true_scale.clicked.connect(lambda: self._set_view(warp_scale=1.0))
        scale_row = QHBoxLayout()
        scale_row.setSpacing(2)
        scale_row.addWidget(self.scale_box, 1)
        scale_row.addWidget(self.auto_scale)
        scale_row.addWidget(self.true_scale)
        self.ghost_box = QCheckBox("Undeformed")
        self.ghost_box.setToolTip("Outline the undeformed shape")
        self.ghost_box.toggled.connect(lambda on: self._set_view(show_undeformed=on))
        self.extrema_box = QCheckBox("Min / max")
        self.extrema_box.setToolTip(
            "Mark where the coloured value is smallest and largest"
        )
        self.extrema_box.toggled.connect(lambda on: self._set_view(show_extrema=on))
        parameter(
            form,
            "Colour by",
            self.field_box,
            "Choose a point or cell field, a part grouping or a solid colour.",
        )
        parameter(form, "Component", self.component_box)
        parameter(
            form,
            "Colour map",
            self.cmap_box,
            "Change how values map to colours without changing the underlying results.",
        )
        parameter(
            form, "Draw", self.kind_box, "Show the volume mesh or its outer surface."
        )
        self.edges_box.setText("Edges")
        marks = QHBoxLayout()
        marks.addWidget(self.edges_box)
        marks.addWidget(self.extrema_box)
        form.addRow(marks)
        parameter(form, "Deform by", self.deform_box)
        self.scale_row = scale_row
        form.addRow("Scale", scale_row)
        form.addRow(self.ghost_box)
        self.scale_layout = QVBoxLayout()
        layout.addLayout(self.scale_layout)
        self.extrema_label = QLabel()
        self.extrema_label.setWordWrap(True)
        self.extrema_label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(self.extrema_label)
        self.selection_label = QLabel()
        self.selection_label.setWordWrap(True)
        layout.addWidget(self.selection_label)
        dock = self.documents_dock = QDockWidget("Documents", self)
        scroll = QScrollArea(dock)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        scroll.setWidget(panel)
        dock.setWidget(scroll)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)
        self.resizeDocks([dock], [285], Qt.Horizontal)

    def _build_menus(self):
        def command(key, text, slot, shortcut=None):
            act = QAction(text, self)
            act.triggered.connect(slot)
            if shortcut:
                act.setShortcut(QKeySequence(shortcut))
                # Ribbon buttons can be hidden, so shortcuts belong to the window.
                self.addAction(act)
            self.commands[key] = act
            return act

        def action(menu, key, text, slot, shortcut=None):
            act = command(key, text, slot, shortcut)
            menu.addAction(act)
            return act

        file_menu = self.menuBar().addMenu("&File")
        action(file_menu, "open", "&Open...", self._open_dialog, QKeySequence.Open)
        action(file_menu, "field_units", "Field units and axes...", self._field_units)
        action(file_menu, "series", "Open &series...", self._open_series_dialog)
        action(file_menu, "open_project", "Open &project...", self._open_project_dialog)
        self.recent_menu = file_menu.addMenu("Open &recent")
        self.recent_menu.aboutToShow.connect(self._fill_recent_menu)
        action(file_menu, "start_page", "Start &page...", self.show_start_page)
        action(file_menu, "save", "Save &as...", self._save_dialog, QKeySequence.SaveAs)
        action(file_menu, "save_project", "Save pro&ject...", self._save_project_dialog)
        action(file_menu, "capture", "Save &screenshot...", self._screenshot_dialog)
        self.macro_menu = file_menu.addMenu("&Macros")
        self.macro_menu.aboutToShow.connect(self._fill_macro_menu)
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

        for op in (
            "clean",
            "extract_surface",
            "extract_skin",
            "flip_normals",
            "compute_quality",
        ):
            command(
                op,
                op,
                lambda _=False, op=op: self.run_command(
                    call_text("session", "apply", op), True
                ),
            )
        command(
            "operation",
            "Operation...",
            lambda: self._operation_dialog(),
            "Ctrl+R",
        )
        command(
            "pipeline",
            "Export CLI pipeline (.json)…",
            self._export_pipeline_dialog,
        )

        from ..solid import TOOLS

        command("cad_new", "New CAD part", self.cad_dock.new_part).setIconText("New")
        command(
            "cad_open", "Import editable CAD...", self.cad_dock.open_model
        ).setIconText("Import")
        command("cad_save", "Save CAD model...", self.cad_dock.save_model).setIconText(
            "Save CAD"
        )
        for tool in TOOLS:
            command(
                "cad_" + tool,
                tool,
                lambda checked=False, t=tool: self.cad_dock.choose(t),
            )
        command(
            "cad_holes", "Recover hole pattern...", self.cad_dock.recover_holes
        ).setIconText("Recover")
        command(
            "cad_surface",
            "Detach CAD surface",
            lambda: self.run_command("session.cad_surface()"),
        ).setIconText("Surface")
        command(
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
        command(
            "volume",
            "Mesh volume...",
            lambda: self._command_dialog(
                "Mesh volume",
                "mesh_volume",
                "Fills the active closed surface with tetrahedra.",
            ),
        )
        command(
            "layers",
            "Boundary layer...",
            lambda: self._command_dialog(
                "Boundary layer",
                "boundary_layer",
                "Grows prism layers from the selected faces of the active surface "
                "(all of it when none is selected).",
            ),
        )
        command(
            "clear_selection",
            "Clear selection",
            lambda: self.run_command("session.clear_selection()"),
        )

        command("probe", "Probe line...", self._probe_dialog, "Ctrl+L")
        command(
            "clear_probes",
            "Clear probes",
            lambda: self.run_command("session.clear_probes()"),
        )
        command("range", "Fixed colour range...", self._range_dialog)
        command(
            "auto",
            "Automatic colour range",
            lambda: self.run_command("session.fit_range('auto')"),
        )
        for key, mode, text in (
            ("range_data", "data", "Lock colour range to current values"),
            ("range_visible", "visible", "Fit colour range to visible documents"),
            ("range_steps", "all_steps", "Fit colour range to all time steps"),
        ):
            command(
                key,
                text,
                lambda checked=False, m=mode: self.run_command(
                    call_text("session", "fit_range", m)
                ),
            )

        dock = self.problem_dock
        command("new_problem", "&New problem...", dock.new_problem_dialog)
        command("add_material", "Add &material...", dock.add_material_dialog)
        command(
            "assign_section",
            "Assign &section...",
            dock.assign_section_dialog,
        )
        command(
            "add_condition",
            "Add &condition...",
            lambda: dock.add_condition_dialog(),
        )
        command("preflight", "&Preflight check", self._preflight)
        command(
            "export_case",
            "&Export solver case...",
            self._export_case_dialog,
        )
        command(
            "import_case",
            "&Import solver case...",
            self._import_case_dialog,
        )

        view_menu = self.view_menu = self.menuBar().addMenu("&View")
        action(
            view_menu,
            "frame",
            "Frame active document or CAD selection",
            self._frame_active,
            "F",
        )
        action(
            view_menu,
            "scenes",
            "Saved scenes and layers",
            self._show_scenes,
            "Ctrl+Shift+B",
        )
        action(
            self.view_menu,
            "messages",
            "Recent &messages…",
            self.messages.review,
            "Ctrl+Shift+H",
        )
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
                {
                    "off": "click rotates the view",
                    "query": "click reads the cell and point under the cursor",
                    "window": (
                        "drag left to right to select cells inside, right to left "
                        "for cells touched; shift adds"
                    ),
                    "brush": "click selects cells within a radius; shift adds",
                    "handles": (
                        "drag path vertices, size-field sources, streamline seed ends and "
                        "sketch points of the docks that are open"
                    ),
                    "lasso": (
                        "drag a free outline to select the cells whose centres "
                        "lie inside; shift adds"
                    ),
                }.get(mode, "click selects; shift-click adds, ctrl-click removes")
            )
            act.triggered.connect(lambda _=False, m=mode: self.set_pick_mode(m))
            group.addAction(act)
            self.commands["pick_edges" if mode == "edges" else mode] = act
            self.pick_actions[mode] = act

        self.time_bar = TimeBar(self)
        self.plot_dock.pause_requested.connect(self.time_bar.pause)
        self.plot_dock.remove_history_requested.connect(
            lambda i: self.run_command(call_text("session", "remove_history", i))
        )
        self.plot_dock.peak_requested.connect(self._history_peak)
        self.plot_dock.time_requested.connect(self.time_bar.seek_time)
        self.time_bar.step_requested.connect(self._on_step_requested)
        self.addToolBar(Qt.BottomToolBarArea, self.events_dock.bar)
        self.addToolBarBreak(Qt.BottomToolBarArea)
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

        for key in VIEWS:
            add(
                key,
                key.title() + " view",
                lambda checked=False, k=key: self._orient(k),
            )
        add(
            "pick_probe",
            "Pick two nodes to sample the active point field or all numeric point fields",
            self._toggle_probe,
            True,
        )
        self._escape_probe = QAction(self)
        self._escape_probe.setShortcut(QKeySequence("Esc"))
        self._escape_probe.setEnabled(False)
        self._escape_probe.triggered.connect(self._cancel_probe)
        self.addAction(self._escape_probe)
        self.measurement_dock.pick_button.toggled.connect(
            lambda active: self._cancel_probe() if active else None
        )
        add("axes", "Orientation axes", self._toggle_axes, True)
        actions["axes"].setIconText("Axes")
        add("nav_cube", "Navigation cube", self.viewport_grid.show_nav_cube, True)
        actions["nav_cube"].setChecked(True)
        actions["nav_cube"].setIconText("Nav cube")
        self.viewport_grid.nav_cube_hidden.connect(
            lambda: actions["nav_cube"].trigger()
        )
        self.viewport_grid.projection_changed.connect(
            lambda parallel: actions["ortho"].setChecked(parallel)
        )
        add("ortho", "Orthographic projection", self._projection, True)
        add("choose_field", "Choose a result field…", self._choose_field)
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
            lambda on: self._set_view(
                opacity=self.options["xray_opacity"] / 100 if on else 1.0
            ),
            True,
        )
        add("solid", "Solid colour", lambda: self._set_view(color_by=None))
        add(
            "deform",
            "Deformed shape (by the displacement field)",
            lambda on: self._deform() if on else self._set_view(warp_field=None),
            True,
        )
        add(
            "ghost",
            "Undeformed outline",
            lambda on: self._set_view(show_undeformed=on),
            True,
        )
        add(
            "extrema",
            "Min / max markers",
            lambda on: self._set_view(show_extrema=on),
            True,
        )
        add(
            "history",
            "Time history of the coloured field at the queried node or cell",
            self._history_here,
        )
        add(
            "entities",
            "Browse node and element data",
            self.calculator_dock.show_entities,
        )
        add(
            "import_history",
            "Overlay observations from CSV or TSV",
            self._import_history,
        )
        add("results_table", "Results table per part", self._show_results_table)
        add(
            "compare",
            "Compare a field of two results or two steps...",
            self._compare_dialog,
        )
        add("find", "Find by ID or coordinates…", self._find_dialog)
        actions["find"].setShortcut(QKeySequence("Ctrl+G"))
        self.addAction(actions["find"])
        add(
            "node_ids",
            "Label node IDs",
            lambda on: self._set_view(labels="nodes" if on else None),
            True,
        )
        add(
            "cell_ids",
            "Label element IDs",
            lambda on: self._set_view(labels="cells" if on else None),
            True,
        )
        add(
            "shrink",
            "Shrink elements (show each cell apart)",
            lambda on: self._set_view(shrink=0.8 if on else 1.0),
            True,
        )
        add(
            "free_edges",
            "Mesh check: free edges",
            lambda on: self._set_view(mesh_check="free_edges" if on else None),
            True,
        )
        add(
            "non_manifold",
            "Mesh check: non-manifold edges",
            lambda on: self._set_view(mesh_check="non_manifold" if on else None),
            True,
        )
        add("isolate", "Isolate active document", lambda: self._show_layers(True))
        add("show_all", "Show all documents", lambda: self._show_layers(False))
        add("run", "Run macro file...", self._run_macro_dialog)
        add("macro", "Save session as macro...", self._save_macro_dialog)
        add(
            "split_view",
            "Cycle viewport layout (1/2/4 panes)",
            self.cycle_viewport_layout,
        )
        panels = self.menuBar().addMenu("&Window")
        self.switch_menu = panels.addMenu("&Switch document")
        self.switch_menu.aboutToShow.connect(self._fill_switch_menu)
        panels.addAction(actions["split_view"])
        self.workspace_menu = panels.addMenu("&Workspaces")
        settings = self.settings_menu = self.menuBar().addMenu("&Settings")
        add("preferences", "&Preferences…", self.edit_preferences)
        actions["preferences"].setShortcut("Ctrl+,")
        settings.addAction(actions["preferences"])
        settings.addSeparator()
        self.quick_menu = settings.addMenu("&Quick access")
        self.quick_menu.aboutToShow.connect(self._fill_quick_menu)
        settings.addAction("&Keyboard shortcuts…", self.edit_shortcuts)
        self.workspace_menu.aboutToShow.connect(self._fill_workspace_menu)
        panels.addSeparator()
        from . import tool_panels

        grouped = {key for tools in tool_panels.TOOLS.values() for key in tools}
        docks = {}
        for key, dock in (
            ("cad_model", self.cad_dock),
            ("console", self.console_dock),
            ("documents", self.documents_dock),
            ("tree", self.model_tree_dock),
            ("plots", self.plot_dock),
            ("clip", self.clip_dock),
            ("quality_dock", self.quality_dock),
            ("measure", self.measurement_dock),
            ("calculator", self.calculator_dock),
            ("style", self.presentation_dock),
            ("envelope", self.envelope_dock),
            ("events", self.events_dock),
            ("analysis", self.analysis_dock),
            ("workflow_tools", self.workflow_dock),
            ("workflow_builder", self.workflow_builder_dock),
            ("tutorials", self.tutorial_dock),
            ("sample gallery", self.gallery_dock),
            ("deck", self.deck_dock),
            ("surgery", self.surgery_dock),
            ("assembly", self.assembly_dock),
            ("blocking", self.blocking_dock),
            ("topology", self.topology_dock),
            ("restart", self.restart_dock),
            ("job graph", self.job_graph_dock),
            ("presentation plan", self.presentation_plan_dock),
            ("extensions", self.extension_dock),
            ("boundary layer", self.boundary_layer_dock),
            ("thermal setup", self.thermal_dock),
            ("fasteners", self.fastener_dock),
            ("load functions", self.load_dock),
            ("laminate", self.layup_dock),
            ("beam section", self.beam_section_dock),
            ("connectors", self.connector_dock),
            ("project recovery", self.project_recovery_dock),
            ("linked plots", self.composition_dock),
            ("case readiness", self.capability_dock),
            ("modal", self.modal_dock),
            ("streamlines", self.streamline_dock),
            ("path probe", self.probe_dock),
            ("nodal recovery", self.recovery_dock),
            ("derived fields", self.derived_field_dock),
            ("study", self.study_dock),
            ("solver log", self.solver_log_dock),
            ("material curve", self.curve_dock),
            ("surface preparation", self.idealisation_dock),
            ("review", self.review_dock),
            ("holes", self.holes_dock),
            ("report", self.report_dock),
            ("large model view", self.large_model_view_dock),
            ("vortex views", self.flow_view_dock),
            ("integration points", self.stress_inspect_dock),
            ("derived data", self.derived_data_dock),
            ("design exploration runs", self.design_study_dock),
            ("stage orchestration", self.job_simulation_dock),
            ("deck audit", self.deck_audit_dock),
            ("thermal flow case", self.flow_thermal_dock),
            ("connections design", self.fastener_design_dock),
            ("load schedule", self.load_schedule_dock),
            ("layups", self.layup_design_dock),
            ("material tables", self.material_table_dock),
            ("problem form", self.problem_schema_dock),
            ("failure clusters", self.clusters_dock),
            ("patch repair", self.patch_dock),
            ("layer inspection", self.layer_check_dock),
            ("block editor", self.block_editor_dock),
            ("sizing rules", self.sizing_dock),
            ("drawing sheet", self.sheet_dock),
            ("fluid passage", self.passage_dock),
            ("mates and motion", self.mates_dock),
            ("cad simplification", self.simplify_dock),
            ("design constraints", self.design_dock),
            ("sketch drawing", self.drawing_dock),
            ("features", self.feature_dock),
            ("sketch", self.sketch_dock),
            ("section", self.section_dock),
            ("size field", self.size_field_dock),
            ("acceptance", self.acceptance_dock),
            ("explore", self.field_dock),
            ("runs", self.run_monitor_dock),
            ("graph", self.pipeline_graph_dock),
            ("assistant", self.assistant_dock),
            ("studies", self.study_report_dock),
            ("local_edit", self.mesh_edit_dock),
            ("problem", self.problem_dock),
            ("selections", self.selection_dock),
        ):
            actions[key] = dock.toggleViewAction()
            if key in grouped:
                docks[key] = dock
            else:
                panels.addAction(actions[key])
        actions["assistant"].setShortcut("Ctrl+Shift+L")
        actions["assistant"].triggered.connect(self._show_assistant)
        panels.addSeparator()
        tool_panels.install(self, panels, docks)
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
            "frame": "Frame",
            "scenes": "Scenes",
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
            "query": "Query",
            "clear_selection": "Clear",
            "clear_probes": "Clear",
            "range": "Set range",
            "auto": "Auto",
            "range_data": "Lock",
            "range_steps": "All steps",
            "deform": "Deform",
            "find": "Find",
            "import_history": "Import data",
            "history": "History",
            "results_table": "Table",
            "compare": "Compare",
            "node_ids": "Node IDs",
            "cell_ids": "Elem IDs",
            "shrink": "Shrink",
            "free_edges": "Free edges",
            "non_manifold": "Non-manif.",
            "ghost": "Undeformed",
            "extrema": "Min/Max",
            "pick_probe": "Pick line",
            "probe": "Probe",
            "plots": "Plots",
            "tree": "Tree",
            "quality_dock": "Inspector",
            "measure": "Measure",
            "calculator": "Calc",
            "entities": "Data",
            "style": "Style",
            "envelope": "Envelope",
            "events": "Events",
            "analysis": "Analysis",
            "workflow_tools": "Tools",
            "workflow_builder": "Workflow",
            "cad_model": "CAD model",
            "explore": "Explore",
            "runs": "Runs",
            "graph": "Graph",
            "assistant": "Assistant",
            "studies": "Studies",
            "local_edit": "Local edit",
            "problem": "Problem",
            "selections": "Sets",
            "start_page": "Start",
            "new_problem": "New",
            "add_material": "Material",
            "assign_section": "Section",
            "add_condition": "Condition",
            "preflight": "Preflight",
            "export_case": "Export",
            "import_case": "Import",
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
            "nav_cube",
            "edges",
            "wire",
            "points",
            "translucent",
            "presentation",
        ):
            self.view_menu.addAction(actions[key])
        self._command_tips = {key: action.toolTip() for key, action in actions.items()}
        self.ribbon = Ribbon(actions, self)
        from .ribbon import PAGES

        self.ribbon.tabs.currentChanged.connect(
            lambda i: self.cad_dock.show() if list(PAGES)[i] == "CAD" else None
        )
        self.ribbon.operation_requested.connect(self._operation_dialog)
        self.view_menu.addSeparator()
        self.white_canvas = self.view_menu.addAction("White viewport")
        self.white_canvas.setCheckable(True)
        self.white_canvas.toggled.connect(self._apply_background)
        self.view_menu.addAction(self.ribbon.compact)
        self.view_menu.addAction(self.ribbon.fold)
        self._help_site = None
        help_menu = self.menuBar().addMenu("&Help")
        help_menu.addAction("&Documentation", self._open_help)
        help_menu.addAction("Desktop &guide", self._open_guide)
        help_menu.addAction(
            "&Online documentation", lambda: self._open_help(online=True)
        )
        help_menu.addSeparator()
        help_menu.addAction(self.ribbon.search)
        help_menu.addAction("Keyboard &shortcuts…", self._show_shortcuts)
        help_menu.addSeparator()
        help_menu.addAction("&Diagnostic bundle…", self.show_diagnostics)
        help_menu.addAction("&About meshio++", self._about)
        self.setAcceptDrops(True)
        bar = QToolBar("Ribbon", self)
        bar.setMovable(False)
        bar.addWidget(self.ribbon)
        self.addToolBar(bar)

    def _sync_commands(self, doc):
        import numpy as np

        actions = self.commands
        always = {
            "open",
            "series",
            "open_project",
            "start_page",
            "problem",
            "selections",
            "new_problem",
            "import_case",
            "quit",
            "run",
            "macro",
            "pipeline",
            "console",
            "documents",
            "tree",
            "scenes",
            "plots",
            "theme",
            "preferences",
            "messages",
            "presentation",
        }
        self.ribbon.prerequisites = {}
        for key, action in actions.items():
            if key not in always:
                enabled = doc is not None
                action.setEnabled(enabled)
                if enabled and action.toolTip() != self._command_tips[key]:
                    action.setToolTip(self._command_tips[key])
                elif not enabled and not key.startswith("cad_"):
                    action.setToolTip("Open a document to use this command")
                    self.ribbon.prerequisites[key] = "open"
        from ..solid import PROFILES, TOOLS, model

        editable = bool(doc and model(doc.mesh))
        for tool in TOOLS:
            actions["cad_" + tool].setEnabled(editable or tool in PROFILES)
        for key in ("cad_model", "cad_open", "cad_new"):
            actions[key].setEnabled(True)
        for key in ("cad_save", "cad_surface"):
            actions[key].setEnabled(editable)
        actions["restore"].setEnabled(doc is not None and self.bookmark is not None)
        if not actions["restore"].isEnabled():
            actions["restore"].setToolTip("Store a camera first to restore it")
            self.ribbon.prerequisites["restore"] = "bookmark"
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
        if doc is not None:
            action = actions["pick_probe"]
            if not doc.view.visible or doc.view.warp_field:
                action.setEnabled(False)
                action.setToolTip("Show the undeformed mesh to pick a line")
            elif not any(
                np.asarray(v).dtype.kind in "iuf" for v in doc.mesh.point_data.values()
            ):
                action.setEnabled(False)
                action.setToolTip("Line sampling needs numeric point data")
        actions["clear_probes"].setEnabled(
            bool(doc and (doc.probes or doc.histories or doc.pinned_profiles))
        )
        actions["clear_selection"].setEnabled(bool(doc and any(doc.selection.values())))
        self.summary.setToolTip("")
        self.summary.setText("Drop mesh files here or use File → Open.")
        self.stats.setText("")
        self.setWindowTitle("meshio++")
        for control in (self.field_box, self.kind_box, self.cmap_box, self.edges_box):
            control.setEnabled(doc is not None)
        warp_fields = rd.displacement_fields(doc.mesh) if doc else []
        warped = bool(doc and doc.view.warp_field)
        coloured = bool(doc and doc.view.color_by)
        fielded = coloured and not rd.is_part(doc.view.color_by)
        actions["deform"].setEnabled(bool(warp_fields))
        actions["deform"].setChecked(warped)
        actions["ghost"].setEnabled(warped)
        actions["ghost"].setChecked(bool(warped and doc.view.show_undeformed))
        actions["extrema"].setEnabled(coloured)
        actions["extrema"].setChecked(bool(coloured and doc.view.show_extrema))
        for key in ("range_data", "range_visible", "auto"):
            actions[key].setEnabled(fielded)
        actions["range_steps"].setEnabled(bool(fielded and doc.series is not None))
        actions["history"].setEnabled(bool(fielded and doc.series is not None))
        if doc is not None:
            for key in ("history", "range_steps"):
                if doc.series is None:
                    actions[key].setToolTip("Open a time series")
                    self.ribbon.prerequisites[key] = "series"
                elif not fielded:
                    actions[key].setToolTip("Colour by a node or cell field")
                    self.ribbon.prerequisites[key] = "choose_field"
            for key in ("range_data", "range_visible", "auto", "extrema"):
                if not fielded:
                    actions[key].setToolTip("Colour by a node or cell field")
                    self.ribbon.prerequisites[key] = "choose_field"
            if not warp_fields:
                actions["deform"].setToolTip("Open a mesh with a displacement vector")
            if not warped:
                actions["ghost"].setToolTip("Enable deformation first")
                self.ribbon.prerequisites["ghost"] = "deform"
        actions["results_table"].setEnabled(bool(doc))
        actions["compare"].setEnabled(bool(doc))
        self.display_form.setRowVisible(self.deform_box, bool(warp_fields))
        self.display_form.setRowVisible(self.scale_row, warped)
        self.display_form.setRowVisible(self.ghost_box, warped)
        if not doc:
            self.display_form.setRowVisible(self.component_box, False)
        self.deform_box.setEnabled(bool(warp_fields))
        for control in (
            self.scale_box,
            self.auto_scale,
            self.true_scale,
            self.ghost_box,
        ):
            control.setEnabled(warped)
        self.extrema_box.setEnabled(coloured and not rd.is_part(doc.view.color_by))
        actions["extrema"].setEnabled(coloured and not rd.is_part(doc.view.color_by))
        for key in (
            "find",
            "node_ids",
            "cell_ids",
            "shrink",
            "free_edges",
            "non_manifold",
        ):
            actions[key].setEnabled(doc is not None)
        actions["node_ids"].setChecked(bool(doc and doc.view.labels == "nodes"))
        actions["cell_ids"].setChecked(bool(doc and doc.view.labels == "cells"))
        actions["shrink"].setChecked(bool(doc and doc.view.shrink < 1.0))
        actions["free_edges"].setChecked(
            bool(doc and doc.view.mesh_check == "free_edges")
        )
        actions["non_manifold"].setChecked(
            bool(doc and doc.view.mesh_check == "non_manifold")
        )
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

    def edit_preferences(self, page=None):
        dialog = Preferences(self, page or None)
        if dialog.exec() == QDialog.Accepted:
            dialog.apply(self)
        dialog.deleteLater()

    def apply_options(self, prefs):
        self.options = read_options(prefs)
        self.setAnimated(not self.options["reduce_motion"])
        self.viewport_grid.reduce_motion = self.options["reduce_motion"]
        self.assistant_dock.meshy.set_reduce_motion(self.options["reduce_motion"])
        self._apply_text_size(self.options["text_percent"])
        self.time_bar.fps.setValue(self.options["playback_fps"])
        del self.recent_files[self.options["recent_limit"] :]
        minutes = self.options["autosave_minutes"]
        if minutes:
            self._autosave_timer.start(minutes * 60_000)
        else:
            self._autosave_timer.stop()

    def _apply_text_size(self, percent: int) -> None:
        """Scale the application font (large text), from the size it started at."""
        app = QApplication.instance()
        base = app.property("meshioBasePointSize")
        if not base:
            base = app.font().pointSizeF()
            app.setProperty("meshioBasePointSize", base)
        if percent != app.property("meshioTextPercent"):
            font = app.font()
            font.setPointSizeF(base * percent / 100.0)
            app.setFont(font)
            app.setProperty("meshioTextPercent", percent)

    def set_theme(self, theme: str) -> None:
        """Switch between ``'dark'``, ``'light'`` and ``'high_contrast'`` palettes."""
        style_window(self, theme)
        self.theme = theme
        from .tool_panels import update_icons

        self.ribbon.set_theme(theme)
        self._refresh_mode()
        update_icons(self, theme)
        self.model_tree_dock.set_theme(theme)
        self.time_bar.set_theme(theme)
        self.plot_dock.set_theme(theme)
        self.plot_dock.refresh(self.session.document())
        self.view_bar.set_theme(theme)
        self.empty_view.set_theme(theme)
        self.assistant_dock.set_theme(theme)
        with QSignalBlocker(self.doc_list):
            for i in range(self.doc_list.count()):
                self.doc_list.item(i).setIcon(self.view_bar.document.icon())
        self._apply_background()

    def _apply_background(self):
        theme = self.theme
        bg = {"high_contrast": (0.0, 0.0, 0.0), "dark": (0.14, 0.165, 0.21)}.get(
            theme, BACKGROUND
        )
        if self.white_canvas.isChecked():
            bg = BACKGROUND
        self.scene.set_background(bg)
        self.viewport_grid.set_background(bg)
        self._color_axes_labels(bg)
        self._render()

    def _color_axes_labels(self, background) -> None:
        ink = text_color_for(background)
        for caption in (
            self._axes_actor.GetXAxisCaptionActor2D(),
            self._axes_actor.GetYAxisCaptionActor2D(),
            self._axes_actor.GetZAxisCaptionActor2D(),
        ):
            text = caption.GetCaptionTextProperty()
            text.SetColor(*ink)
            text.ShadowOff()

    def cycle_theme(self) -> None:
        nxt = THEMES[(THEMES.index(self.theme) + 1) % len(THEMES)]
        self.set_theme(nxt)

    def set_presentation_mode(self, on: bool) -> None:
        """Hide docks and ribbon for uncluttered presentation viewing, or restore them."""
        docks = self.findChildren(QDockWidget)
        if on:
            if self._presentation_saved is None:
                self._was_folded = self.ribbon.scroll.isHidden()
                self._presentation_saved = {dock: dock.isVisible() for dock in docks}
            for dock in docks:
                dock.hide()
            self.ribbon._collapse(True)
        elif self._presentation_saved is not None:
            for dock, visible in self._presentation_saved.items():
                dock.setVisible(visible)
            self.ribbon._collapse(self._was_folded)
            self._presentation_saved = None
        self.view_bar.setVisible(not on and bool(self.session.documents))
        self.field_search.setEnabled(not on and bool(self.session.documents))
        self.commands["presentation"].setChecked(bool(on))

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
        path, chosen = QFileDialog.getSaveFileName(
            self,
            "Save project",
            self.session.project_path or "",
            ";;".join(_PROJECT_FILTERS),
        )
        if not path:
            return
        if chosen == _PROJECT_FILTERS[0] and not path.endswith(".zip"):
            path += ".zip"
        self.run_command(call_text("session", "save_project", path), True)

    def _open_project_dialog(self):
        path, chosen = QFileDialog.getOpenFileName(
            self,
            "Open project (an archive, or the manifest inside a project folder)",
            "",
            ";;".join(_PROJECT_FILTERS),
        )
        if path:
            self.open_project(path)

    def open_project(self, path: str) -> None:
        """Open a project folder, manifest or ``.zip``, asking first about a
        newer autosave and about files that moved or changed."""
        try:
            inspection = self.session.inspect_project(path)
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self, "Open project", f"{path}\n\n{exc}")
            return
        kwargs = {}
        if inspection.has_autosave and self._ask(
            "Recover autosave",
            f"{inspection.title!r} has an autosave newer than its last save. "
            "Open the autosave instead?",
        ):
            kwargs["use_autosave"] = True
        if inspection.missing:
            from .start_page import MissingFileResolverDialog

            dialog = MissingFileResolverDialog(inspection.missing, self)
            if not dialog.exec():
                return
            if dialog.relinks:
                kwargs["relinks"] = dict(dialog.relinks)
        if self._confirm_discard():
            self.run_command(call_text("session", "open_project", path, **kwargs), True)

    def _ask(self, title: str, text: str) -> bool:
        return (
            QMessageBox.question(self, title, text, QMessageBox.Yes | QMessageBox.No)
            == QMessageBox.Yes
        )

    def _fill_recent_menu(self):
        from ..project import recent_projects

        self.recent_menu.clear()
        projects = recent_projects()
        if projects:
            self.recent_menu.addSection("Projects")
        for item in projects:
            act = self.recent_menu.addAction(item.get("title") or item["path"])
            act.setToolTip(item["path"])
            act.triggered.connect(lambda _=False, p=item["path"]: self.open_project(p))
        if self.recent_files:
            self.recent_menu.addSection("Meshes")
        for path in self.recent_files:
            act = self.recent_menu.addAction(Path(path).name)
            act.setToolTip(path)
            act.triggered.connect(lambda _=False, p=path: self._open_paths([p]))
        if not projects and not self.recent_files:
            self.recent_menu.addAction("Nothing opened yet").setEnabled(False)

    def startup_recovery(self):
        """At launch, when the start page is off, offer the newest recent
        project whose autosave is newer than its last save. Returns the
        project path that was opened, or ``None``."""
        from ..project import recent_projects
        from ..project_revisions import pending_recoveries

        found = pending_recoveries([i.get("path", "") for i in recent_projects()])
        if not found:
            return None
        path, when = found[0]
        if not self._ask(
            "Recover unsaved work",
            f"{path}\n\nhas an autosave from {when} that is newer than its last "
            "save. Open the autosave? (Window > Project recovery compares the two "
            "first.)",
        ):
            return None
        if not self._confirm_discard():
            return None
        self.run_command(
            call_text("session", "open_project", path, use_autosave=True), True
        )
        return path

    def show_start_page(self) -> None:
        """Recent projects and the ways in: open a mesh, a series or a project."""
        from .start_page import StartPageDialog

        dialog = StartPageDialog(self)
        dialog.show_at_startup.setChecked(self.start_page_at_launch)
        dialog.show_at_startup.toggled.connect(
            lambda on: setattr(self, "start_page_at_launch", on)
        )
        dialog.tutorial_requested.connect(self._start_tutorial)
        dialog.open_mesh_requested.connect(self._open_dialog)
        dialog.open_series_requested.connect(self._open_series_dialog)
        dialog.open_project_requested.connect(self._open_project_dialog)
        if dialog.exec() and dialog.selected_project:
            self.open_project(dialog.selected_project)

    def _start_tutorial(self, key):
        dock = self.tutorial_dock
        dock.choice.setCurrentIndex(dock.choice.findData(key))
        dock.show()
        dock.raise_()
        dock.start()

    def _orient(self, name):
        self.scene.look_from(*VIEWS[name])
        self._render()

    def _toggle_axes(self, on):
        self.axes.SetEnabled(on)
        if on:
            self.axes.InteractiveOff()
        self._render()

    def _choose_field(self):
        self.documents_dock.show()
        self.documents_dock.raise_()
        self.field_box.setFocus()
        self.field_box.showPopup()

    def _projection(self, on):
        camera = self.scene.renderer.GetActiveCamera()
        camera.SetParallelProjection(on)
        self.scene.fit_camera()
        self._render()

    def _frame_active(self):
        doc = self.session.document()
        if doc is None:
            return
        if not doc.view.visible:
            self.run_command(
                call_text("session", "set_view", document=doc.name, visible=True),
                then=self._frame_active,
            )
        elif self.scene.fit_selection(doc.name):
            self._render()

    def _show_scenes(self):
        self.model_tree_dock.show()
        self.model_tree_dock.raise_()
        self.model_tree_dock.scenes.setFocus()

    def _apply_camera(self, state):
        from ..scenes import camera_state

        try:
            state = camera_state(state)
        except (KeyError, ValueError, TypeError) as exc:
            self._report("Restore camera", exc)
            return
        if state:
            self.scene.apply_camera_state(state)
            self.commands["ortho"].setChecked(state["parallel_projection"])
            self._render()

    def _store_camera(self):
        camera = self.scene.renderer.GetActiveCamera()
        self.bookmark = camera.NewInstance()
        self.bookmark.DeepCopy(camera)
        self.store_named_camera("bookmark")
        self.commands["restore"].setEnabled(True)
        self.commands["restore"].setToolTip(self._command_tips["restore"])
        self.statusBar().showMessage("Camera stored for this window", 2500)

    def _restore_camera(self):
        camera = self.scene.renderer.GetActiveCamera()
        camera.DeepCopy(self.bookmark)
        self.commands["ortho"].setChecked(bool(camera.GetParallelProjection()))
        self.scene.renderer.ResetCameraClippingRange()
        self._render()

    def _build_status(self):
        self.readout = QLabel()
        self.readout.setTextFormat(Qt.PlainText)
        self.readout.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.readout.setAccessibleName("Cell and point under the cursor")
        self.mode_badge = QToolButton()
        self.mode_badge.setObjectName("pickMode")
        self.mode_badge.setPopupMode(QToolButton.InstantPopup)
        self.mode_badge.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.mode_badge.setFocusPolicy(Qt.StrongFocus)
        menu = QMenu(self.mode_badge)
        menu.addActions(list(self.pick_actions.values()))
        self.mode_badge.setMenu(menu)
        self.statusBar().addWidget(self.mode_badge)
        self.statusBar().addWidget(self.readout, 1)
        self.stats = QLabel()
        self.stats.setObjectName("meshStats")
        self.restore_isolation = QPushButton("Restore view")
        self.restore_isolation.setToolTip("End temporary selection isolation")
        self.restore_isolation.hide()
        self.restore_isolation.clicked.connect(self.selection_dock.isolate_btn.click)
        self.selection_dock.isolate_btn.toggled.connect(
            self.restore_isolation.setVisible
        )
        self.statusBar().addPermanentWidget(self.restore_isolation)
        self.statusBar().addPermanentWidget(self.stats)
        self.progress_bar = QProgressBar()
        self.progress_bar.setAccessibleName("Operation progress")
        self.progress_bar.setMaximumWidth(220)
        self.progress_bar.setRange(0, 1000)
        self.progress_bar.hide()
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.clicked.connect(self.session.cancel)
        self.cancel_button.hide()
        self.statusBar().addPermanentWidget(self.progress_bar)
        self.statusBar().addPermanentWidget(self.cancel_button)

    def _display_probe(self):
        doc = self.session.document()
        plot = self.plot_dock
        spec = plot.selected_profile()
        if self.commands["pick_probe"].isChecked():
            self.scene.show_probe(self._probe_start[1] if self._probe_start else None)
        elif (
            spec
            and plot.isVisible()
            and plot.show_path.isChecked()
            and doc
            and doc.view.visible
            and not doc.view.warp_field
        ):
            self.scene.show_probe(spec.start, spec.end, plot.sample, plot.sample_label)
        else:
            self.scene.show_probe()
        self._render()

    def _probe_prompt(self, message):
        self.statusBar().showMessage(message)
        self.vtk_widget.setAccessibleDescription(message)
        self.messages.post(message)

    def _toggle_probe(self, active):
        if active:
            self.time_bar.pause()
            self.commands["pick_probe"].setChecked(True)
            self.measurement_dock.cancel_pick()
            self._probe_prompt("Pick start node A or press Ctrl+G · Esc to cancel")
        else:
            self.statusBar().clearMessage()
            self._refresh_mode()
            self.scene.set_hover_cell(None, None)
        self._escape_probe.setEnabled(active)
        self._probe_start = None
        self._display_probe()

    def _cancel_probe(self):
        if self.commands["pick_probe"].isChecked():
            self.commands["pick_probe"].setChecked(False)
            self._toggle_probe(False)

    def _capture_probe(self, hit):
        doc = self.session.document()
        if not doc or not hit or hit.document != doc.name or hit.point < 0:
            self._probe_prompt("Pick a node on the active mesh · Esc to cancel")
            return
        node = hit.point_id if hit.point_id is not None else hit.point + 1
        self._probe_node(doc, hit.point, node)

    def _probe_node(self, doc, index, node):
        position = rd.entity_location(doc.mesh, "node", index)
        if self._probe_start is None:
            self._probe_start = (node, position)
            field = doc.view.color_by or ""
            values = {}
            if field.startswith("point:"):
                values[field] = doc.mesh.point_data[field.split(":", 1)[1]][index]
            start = self._entity_message(doc.name, f"A = node {node}", values)
            self._probe_prompt(
                f"{start} · Pick end node B or press Ctrl+G · Esc to cancel"
            )
            self._display_probe()
            return
        start, location = self._probe_start
        if tuple(location) == tuple(position):
            self._probe_prompt("Pick a different position for B · Esc to cancel")
            return
        colour = doc.view.color_by or ""
        field = colour.split(":", 1)[1] if colour.startswith("point:") else None
        self._cancel_probe()
        self.plot_dock.show_path.setChecked(True)
        self.run_command(call_text("session", "probe_nodes", start, node, field=field))

    def set_pick_mode(self, mode: str) -> None:
        self._cancel_probe()
        if mode not in PICK_MODES:
            raise ValueError(mode)
        self.measurement_dock.cancel_pick()
        self._brushing = False
        self._source_handle = None
        if getattr(self, "_lasso", None) is not None:
            self._lasso = None
            self._restore_highlight()
        if getattr(self, "_window_start", None) is not None:
            self._window_start = None  # a half-dragged box is abandoned
            self._restore_highlight()
        changed = self.pick_mode != mode
        self.pick_mode = mode
        self.pick_actions[mode].setChecked(True)
        self._refresh_mode()
        if changed:
            self.messages.post(
                self.mode_badge.accessibleName() + ". " + self.mode_badge.toolTip()
            )

    def _refresh_mode(self):
        action = self.pick_actions[self.pick_mode]
        label = "Rotate" if self.pick_mode == "off" else self.pick_mode.title()
        self.mode_badge.setText(label)
        self.mode_badge.setIcon(action.icon())
        self.mode_badge.setToolTip(action.toolTip())
        if self.pick_mode != "off" and hasattr(self, "selection_dock"):
            self._show_filter(self.selection_dock.readout())
        self.mode_badge.setAccessibleName(f"Picking mode: {label}")
        self.vtk_widget.setAccessibleDescription(action.toolTip())

    def _show_filter(self, text: str) -> None:
        """The effective selection filter, at the pointer and in the status bar."""
        self.vtk_widget.setToolTip(f"Picking {text}")
        if self.pick_mode != "off":
            self.statusBar().showMessage(f"Picking {text}", 5000)

    def _on_left_press(self, obj, event):
        if self.commands["pick_probe"].isChecked():
            self._capture_probe(self.scene.query(*self.vtk_widget.GetEventPosition()))
            return
        if self.measurement_dock.pick_kind:
            self.measurement_dock.capture(
                self.query_at(*self.vtk_widget.GetEventPosition())
            )
            return
        if self.pick_mode == "off":
            self.style.OnLeftButtonDown()
            return
        interactor = self.vtk_widget
        x, y = interactor.GetEventPosition()
        if self.pick_mode == "window":
            self._window_start = (x, y)
            return
        if self.pick_mode == "handles":
            self._source_handle = self._grab_handle(x, y)
            if self._source_handle is None:
                self.statusBar().showMessage(
                    "No draggable point under the cursor", 3000
                )
            return
        if self.pick_mode == "lasso":
            self._lasso = [(x, y)]
            return
        if self.pick_mode == "brush":
            self._brushing = True
            self.pick_region(
                "brush",
                (x, y, self.options["brush_radius"]),
                add=bool(interactor.GetShiftKey()),
            )
            return
        if self.pick_mode == "query":
            self.query_at(x, y)
            return
        mode = "add" if interactor.GetShiftKey() else "replace"
        if interactor.GetControlKey():
            mode = "remove"
        self.pick_at(x, y, mode)

    def _grab_handle(self, x, y):
        """The ``(dock, handle)`` of the draggable point nearest display
        ``(x, y)`` among the open docks, or ``None``."""
        for dock in (
            self.probe_dock,
            self.size_field_dock,
            self.streamline_dock,
            self.sketch_dock,
        ):
            if not dock.isHidden():  # only docks the user has open
                handle = dock.grab_source(x, y)
                if handle is not None:
                    return dock, handle
        return None

    PREVIEW_INTERVAL = 0.1  # seconds between live previews while a box is dragged

    def _on_mouse_move(self, obj, event):
        """While a window pick is being dragged, preview the cells the box
        would pick (at most every ``PREVIEW_INTERVAL`` seconds); otherwise the
        camera style handles the move as before."""
        start = getattr(self, "_window_start", None)
        if self.pick_mode == "handles":
            if getattr(self, "_source_handle", None) is not None:
                x, y = self.vtk_widget.GetEventPosition()
                dock, handle = self._source_handle
                dock.drag_source(handle, x, y)
                self._render()
            return
        if self.pick_mode == "lasso" and getattr(self, "_lasso", None) is not None:
            x, y = self.vtk_widget.GetEventPosition()
            lx, ly = self._lasso[-1]
            if (x - lx) ** 2 + (y - ly) ** 2 >= LASSO_STEP**2:
                self._lasso.append((x, y))
                import time

                now = time.monotonic()
                if len(self._lasso) >= 3 and now - self._last_preview >= (
                    self.PREVIEW_INTERVAL
                ):
                    self._last_preview = now
                    n = self.selection_dock.pick_in_view(
                        "lasso",
                        list(self._lasso),
                        add=bool(self.vtk_widget.GetShiftKey()),
                        preview=True,
                    )
                    self.statusBar().showMessage(f"Would pick {n} cell(s)")
            return
        if self.pick_mode == "brush" and getattr(self, "_brushing", False):
            import time

            now = time.monotonic()
            if now - self._last_preview >= self.PREVIEW_INTERVAL:
                self._last_preview = now
                x, y = self.vtk_widget.GetEventPosition()
                self.pick_region(
                    "brush", (x, y, self.options["brush_radius"]), add=True
                )
            return
        if self.pick_mode != "window" or start is None:
            self.style.OnMouseMove()
            return
        import time

        now = time.monotonic()
        if now - self._last_preview < self.PREVIEW_INTERVAL:
            return
        self._last_preview = now
        x, y = self.vtk_widget.GetEventPosition()
        self.preview_window(start, (x, y))

    def preview_window(self, start, end):
        """Highlight and count the cells a window pick from ``start`` to
        ``end`` would select, leaving the working selection alone."""
        if abs(end[0] - start[0]) < 3 and abs(end[1] - start[1]) < 3:
            return 0
        n = self.selection_dock.pick_in_view(
            "rect",
            (start[0], start[1], end[0], end[1]),
            crossing=end[0] < start[0],
            add=bool(self.vtk_widget.GetShiftKey()),
            preview=True,
        )
        self.statusBar().showMessage(f"Would pick {n} cell(s)")
        return n

    def _restore_highlight(self):
        """Show the working selection again after a preview."""
        self.scene.highlight_cells(
            self.session.working_selection(), color=(1.0, 0.6, 0.0)
        )
        self._render()

    def _on_left_release(self, obj, event):
        if self.pick_mode == "handles":
            self._source_handle = None
            return
        if getattr(self, "_brushing", False):
            self._brushing = False  # the strokes are already in the selection
            return
        outline = getattr(self, "_lasso", None)
        if self.pick_mode == "lasso" and outline is not None:
            self._lasso = None
            if len(outline) < 3:  # a click, not an outline
                self._restore_highlight()
                return
            self.pick_region(
                "lasso",
                outline,
                crossing=True if lasso_crossing(outline) else None,
                add=bool(self.vtk_widget.GetShiftKey()),
            )
            return
        start = getattr(self, "_window_start", None)
        if self.pick_mode != "window" or start is None:
            self.style.OnLeftButtonUp()
            return
        self._window_start = None
        x, y = self.vtk_widget.GetEventPosition()
        if abs(x - start[0]) < 3 and abs(y - start[1]) < 3:
            self._restore_highlight()
            return
        self.pick_region(
            "rect",
            (start[0], start[1], x, y),
            crossing=x < start[0],
            add=bool(self.vtk_widget.GetShiftKey()),
        )

    def pick_region(self, shape, geometry, *, crossing=None, add=False):
        """Select cells by screen region through the Selection Sets dock."""
        n = self.selection_dock.pick_in_view(
            shape, geometry, crossing=crossing, add=add
        )
        self.statusBar().showMessage(f"{n} cell(s) in the working selection", 3000)
        self._render()
        return n

    def pick_at(self, x, y, mode: str = "replace"):
        """Pick at display ``(x, y)`` in the current pick mode; returns the hit."""
        wanted = "face" if self.pick_mode == "faces" else "edge"
        hit = self.scene.pick(x, y, kind=wanted)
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

    def query_at(self, x, y):
        """Read the cell and point at display ``(x, y)`` into the status bar
        and outline the cell; returns the :class:`~.readout.EntityReadout`."""
        hit = self.scene.query(x, y)
        self.selection_dock.show_candidates(self.scene.candidates_at(x, y))
        self._last_query_cell = None if hit is None else hit.cell
        self._last_hit = hit
        self.envelope_dock.pick(hit)
        self.calculator_dock.reveal(hit)
        if hit is None:
            self.readout.setText("Nothing under the cursor")
            self.readout.setToolTip("")
        else:
            self.readout.setText(hit.summary())
            values = {**hit.point_values, **hit.cell_values}
            self.readout.setToolTip(
                "\n".join(f"{k} = {v}" for k, v in values.items()) or hit.summary()
            )
        message = self.readout.text()
        if hit is not None:
            values = {f"point:{k}": v for k, v in hit.point_values.items()}
            values.update({f"cell:{k}": v for k, v in hit.cell_values.items()})
            cell = hit.cell_id if hit.cell_id is not None else hit.cell + 1
            node = hit.point_id if hit.point_id is not None else hit.point + 1
            head = f"{hit.document}: cell {cell}, node {node}"
            message = self._entity_message(hit.document, head, values)
        self.readout.setAccessibleDescription(message)
        self.messages.post(message)
        self._render()
        return hit

    def _fill_switch_menu(self):
        self.switch_menu.clear()
        if not self.session.documents:
            self.switch_menu.addAction("No open documents").setEnabled(False)
        for name in self.session.documents:
            action = self.switch_menu.addAction(name.replace("&", "&&"))
            action.setCheckable(True)
            action.setChecked(name == self.session.active)
            action.triggered.connect(
                lambda checked=False, n=name: self._on_doc_selected(n)
            )

    def _show_shortcuts(self):
        from html import escape

        rows = []
        for action in (
            *self.commands.values(),
            self.ribbon.search,
            self.ribbon.fold,
            *self.ribbon.tab_keys,
            self.field_search,
            self.plot_dock.samples_button,
        ):
            key = action.shortcut().toString(QKeySequence.NativeText)
            if key:
                label = action.text().replace("&", "")
                rows.append(
                    f"<tr><td>{escape(label)}</td><td><b>{escape(key)}</b></td></tr>"
                )
        QMessageBox.information(
            self,
            "Keyboard shortcuts",
            "<table cellspacing='6'>" + "".join(rows) + "</table>",
        )

    def _open_guide(self):
        self._open_help(page="gui.html")

    def _open_help(self, *, page="", online=False):
        from zipfile import BadZipFile

        from PySide6.QtCore import QUrl
        from PySide6.QtGui import QDesktopServices

        from ..help_site import ONLINE, HelpSite

        base = ONLINE
        if not online:
            try:
                if self._help_site is None:
                    self._help_site = HelpSite()
                base = self._help_site.url
            except (OSError, BadZipFile):
                self.statusBar().showMessage(
                    "Local help unavailable. Opening online documentation.", 5000
                )
        url = QUrl(base + page)
        if not QDesktopServices.openUrl(url):
            QMessageBox.information(self, "Documentation", url.toString())

    def _about(self):
        import meshioplusplus as mio

        QMessageBox.about(
            self,
            "About meshio++",
            f"meshio++ {mio.__version__}\nDesktop mesh and CAD pre- and post-processing",
        )

    def _fill_macro_menu(self):
        self.macro_menu.clear()
        for name, path in find_macros().items():
            kind = "JSON" if path.suffix.lower() == ".json" else "Python"
            act = self.macro_menu.addAction(f"{name}  ·  {kind}")
            act.setToolTip(str(path))
            act.triggered.connect(lambda _=False, p=path: self._run_macro_file(str(p)))
        self.macro_menu.addSeparator()
        self.macro_menu.addAction(self.commands["run"])
        self.macro_menu.addAction(self.commands["macro"])
        self.macro_menu.addAction(self.commands["pipeline"])

    # -- commands -----------------------------------------------------------------
    def run_command(
        self,
        code: str,
        background: bool = False,
        record: bool = True,
        then=None,
        done=None,
    ) -> None:
        """Run one line of Python in the session namespace and log it.

        ``background`` runs it on a worker thread (operations, reads, macros);
        view changes run inline so the controls answer at once. A command
        given while another runs waits in a queue. ``then`` is called with no
        arguments once the command has succeeded. ``done`` is always called in
        the end, with ``None`` or the exception, which is then not shown.
        """
        if self._busy:
            self._queue.append((code, background, record, then, done))
            self.statusBar().showMessage(
                f"Queued behind the running command ({len(self._queue)} waiting)",
                3000,
            )
            return
        # Commit the current frame before logging a command that depends on it.
        if record and self.time_bar.timer.isActive():
            self.time_bar.pause()
        if record:
            self.console.echo(code)
        if not background:
            try:
                self.session.execute(code, record=record)
            except Exception as exc:
                self.time_bar.stop()
                self.time_bar.refresh(self.session.document())
                if done is None:
                    self._report(code, exc)
                else:
                    done(exc)
            else:
                if then is not None:
                    then()
                if done is not None:
                    done(None)
            return
        self._then, self._done = then, done
        self._busy = True
        self.menuBar().setEnabled(False)
        self.console.setEnabled(False)
        self.ribbon.setEnabled(False)
        self.documents_dock.setEnabled(False)
        self.time_bar.setEnabled(False)
        self.plot_dock.setEnabled(False)
        self.calculator_dock.setEnabled(False)
        self.model_tree_dock.setEnabled(False)
        self._cancel_probe()
        self.measurement_dock.setEnabled(False)
        self.measurement_dock.cancel_pick()
        self.cad_dock.setEnabled(False)
        self.envelope_dock.setEnabled(False)
        self.events_dock.setEnabled(False)
        self.field_dock.setEnabled(False)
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
        self.time_bar.setEnabled(True)
        self.plot_dock.setEnabled(True)
        self.calculator_dock.setEnabled(True)
        self.model_tree_dock.setEnabled(True)
        self.measurement_dock.setEnabled(True)
        self.cad_dock.setEnabled(True)
        self.envelope_dock.setEnabled(True)
        self.events_dock.setEnabled(True)
        self.field_dock.setEnabled(True)
        self.progress_bar.hide()
        self.cancel_button.hide()
        self.statusBar().showMessage("Ready" if exc is None else "Failed", 3000)
        then, self._then = self._then, None
        done, self._done = self._done, None
        if exc is None and then is not None:
            then()
        if exc is not None:
            # What waited may depend on what failed: drop it, and say so.
            dropped = list(self._queue)
            self._queue.clear()
            for *_, waiting in dropped:
                if waiting is not None:
                    waiting(RuntimeError(f"Not run: the command before failed ({exc})"))
            if done is not None:
                done(exc)
            else:
                if dropped:
                    exc = type(exc)(
                        f"{exc}\n\n{len(dropped)} queued command(s) were not run."
                    )
                self._report(code, exc)
        elif done is not None:
            done(None)
        self._run_next()

    def _report(self, code, exc):
        QMessageBox.critical(
            self, "Command failed", f"{code}\n\n{type(exc).__name__}: {exc}"
        )

    def _refresh_results_controls(self, doc) -> None:
        """Fill the Component and Deform boxes, the scale and the marks for
        ``doc`` (inside a refresh: no command is sent)."""
        view = doc.view
        options = (
            rd.component_options(rd.field_components(doc.mesh, view.color_by))
            if view.color_by and not rd.is_part(view.color_by)
            else []
        )
        self.component_box.clear()
        for option in options:
            # "magnitude" is the default (None) of a vector field.
            self.component_box.addItem(
                rd.component_label(option), None if option == "magnitude" else option
            )
        if options:
            current = view.component
            index = self.component_box.findData(current)
            self.component_box.setCurrentIndex(max(index, 0))
        self.display_form.setRowVisible(self.component_box, bool(options))
        self.component_box.setEnabled(bool(options))
        self.deform_box.clear()
        self.deform_box.addItem("(undeformed)", None)
        for name in rd.displacement_fields(doc.mesh):
            self.deform_box.addItem(name, name)
        self.deform_box.setCurrentIndex(
            max(self.deform_box.findData(view.warp_field), 0)
        )
        self.scale_box.setValue(view.warp_scale)
        self.ghost_box.setChecked(view.show_undeformed)
        self.extrema_box.setChecked(view.show_extrema)
        text = ""
        if view.show_extrema and view.color_by:
            try:
                ext = self.session.extrema(doc.name)
            except (KeyError, ValueError):
                ext = None
            if ext:
                text = "\n".join(
                    rd.extremum_label(kind, ext[kind]) for kind in ("max", "min")
                )
        notes = []
        if view.range is not None:
            lo, hi = view.range
            notes.append(f"range fixed: {rd.format_value(lo)} … {rd.format_value(hi)}")
        entry = self.scene._entries.get(doc.name)
        if entry is not None:
            if view.mesh_check:
                what = view.mesh_check.replace("_", " ").replace(
                    "non manifold", "non-manifold"
                )
                notes.append(f"{entry.check_count:,} {what}")
            if view.labels and entry.labels_note:
                notes.append(entry.labels_note)
        self.extrema_label.setText("\n".join(([text] if text else []) + notes))

    def _find_dialog(self) -> None:
        doc = self.session.document()
        if doc is None:
            return
        text, ok = QInputDialog.getText(
            self,
            "Find by ID or coordinates",
            "Enter node 412 or cell 17 (original IDs when available).\n"
            "Use xyz 1.5 0 2 to find the nearest node on the displayed shape.",
            text="node 1",
        )
        if not ok or not text.strip():
            return
        parsed = _parse_entity(text)
        if text.strip().lower().startswith("xyz "):
            import numpy as np

            from ..accessibility import nearest_to_point

            try:
                target = [float(v) for v in text.replace(",", " ").split()[1:]]
            except ValueError:
                target = []
            if len(target) != 3 or not np.isfinite(target).all():
                QMessageBox.warning(
                    self, "Find node", "Enter three finite coordinates after xyz."
                )
                return
            points = np.asarray(doc.mesh.points)
            if doc.view.warp_field:
                points = rd.warped_points(
                    doc.mesh, doc.view.warp_field, doc.view.warp_scale
                )
            valid = np.flatnonzero(np.isfinite(points).all(axis=1))
            if not len(valid):
                QMessageBox.warning(
                    self, "Find node", "No nodes with finite coordinates."
                )
                return
            index = valid[nearest_to_point(points[valid], target[: points.shape[1]])]
            parsed = ("node", int(rd.entity_ids(doc.mesh, "node")[index]))
        if parsed is None:
            QMessageBox.warning(self, "Find by ID", "Type e.g. node 412 or cell 17.")
            return

        def use_node():
            found = self.session.last_result
            if self.session.document() is not doc or parsed[0] != "node":
                return
            if self.commands["pick_probe"].isChecked():
                self._probe_node(doc, found["index"], found["id"])
            elif self.measurement_dock.pick_kind:
                self.measurement_dock.capture_node(doc, found["index"], found["id"])

        self.run_command(call_text("session", "find", *parsed), then=use_node)

    def _history_here(self) -> None:
        """Plot the coloured field over every step at the node or cell last
        queried (or asked for), as a logged :meth:`Session.time_history`."""
        doc = self.session.document()
        if doc is None or doc.series is None:
            return
        field = doc.view.color_by
        if not field or rd.is_part(field):
            QMessageBox.information(
                self, "Time history", "Colour by a node or cell field first."
            )
            return
        entity = "node" if field.startswith("point:") else "cell"
        hit = self._last_hit
        entity_id = None
        if hit is not None and hit.document == doc.name:
            entity_id = hit.point_id if entity == "node" else hit.cell_id
        if entity_id is None:
            text, ok = QInputDialog.getText(
                self,
                "Time history",
                f"Plot {rd.display_array_name(field, doc.view.component)} at:",
                text=f"{entity} 1",
            )
            parsed = _parse_entity(text) if ok else None
            if parsed is None or parsed[0] != entity:
                return
            entity_id = parsed[1]
        self.run_command(
            call_text(
                "session",
                "time_history",
                entity,
                int(entity_id),
                field,
                component=doc.view.component,
            ),
            background=True,
        )

    def _compare_dialog(self) -> None:
        if self.session.document() is None:
            return
        from .compare_dialog import CompareDialog

        dialog = CompareDialog(self.session, self)
        if dialog.exec() != QDialog.Accepted:
            return
        self.compare(dialog.commands(), side_by_side=dialog.side_by_side)

    def compare(self, commands: list[str], side_by_side: bool = True) -> list[str]:
        """Run :meth:`Session.compare` lines; with ``side_by_side`` show A,
        B and the new documents in split panes with linked ranges. Returns
        the names of the documents added."""
        before = set(self.session.documents)
        for line in commands:
            self.run_command(line)
        added = [n for n in self.session.documents if n not in before]
        summary = self.session.last_result
        if added and isinstance(summary, dict) and "max_abs_diff" in summary:
            self.statusBar().showMessage(
                f"max |A − B| = {rd.format_value(summary['max_abs_diff'])} at "
                f"{summary['entity']} {summary['max_id']}; RMS "
                f"{rd.format_value(summary['rms_diff'])} ({summary['alignment']})",
                15000,
            )
        if not added or not side_by_side:
            return added
        shown = list(
            dict.fromkeys([summary["document_a"], summary["document_b"], *added])
        )
        mode = "2_pane" if len(shown) <= 2 else "4_pane"
        while mode == "4_pane" and len(shown) < 4:
            shown.append(added[0])
        self.viewport_grid.set_link_range(True)
        self.viewport_grid.set_mode(mode)
        for pane, name in zip(self.viewport_grid.panes.values(), shown):
            pane.show_document(name)
        self.viewport_grid.update_linked_ranges()
        self._render()
        return added

    def _import_history(self):
        from .observation_dialogs import ImportHistory

        self.time_bar.pause()
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import observations",
            filter="Tables (*.csv *.tsv *.txt *.dat);;All files (*)",
        )
        if not path:
            return
        dialog = ImportHistory(path, self)
        if dialog.exec():
            self.run_command(
                call_text("session", "import_history", path, **dialog.options),
                background=True,
            )
        dialog.deleteLater()

    def _export_plot(self) -> None:
        doc = self.session.document()
        if doc is None or not (doc.probes or doc.histories or doc.pinned_profiles):
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export plot data", f"{doc.name}_plot.csv", "CSV (*.csv)"
        )
        if path:
            self.run_command(call_text("session", "export_plot_csv", path))

    def _entity_message(self, name, head, values):
        doc = self.session.documents[name]
        field = doc.view.color_by
        if field in values:
            unit = self.scene.scalar_bar_config()["unit"].strip()
            value = values[field]
            if hasattr(value, "tolist"):
                value = value.tolist()
            return f"{head}, {field.split(':', 1)[-1]} {_short(value)} {unit}".rstrip()
        return head

    def _show_found(self, result) -> None:
        """Mark, zoom to and describe what :meth:`Session.find` returned."""
        if not isinstance(result, dict) or "location" not in result:
            return
        self.scene.mark_found(result)
        if result["entity"] == "cell":
            self.scene.highlight_cells([result["index"]], document=result["document"])
        self.scene.focus_point(result["location"])
        x, y, z = result["location"]
        values = "  •  ".join(
            f"{k.split(':', 1)[1]}={_short(v)}" for k, v in result["values"].items()
        )
        head = f"{result['document']}: {result['entity']} {result['id']}"
        message = self._entity_message(result["document"], head, result["values"])
        if result["cell_type"]:
            head += f" ({result['cell_type']}, nodes {result['nodes']})"
        self.readout.setText(f"{head} at ({x:.4g}, {y:.4g}, {z:.4g})  •  {values}")
        self.readout.setAccessibleDescription(message)
        if not (
            result["entity"] == "node"
            and self.commands["pick_probe"].isChecked()
            and self._probe_start is None
        ):
            self.messages.post(message)
        self.readout.show()

    def _component_chosen(self, index: int) -> None:
        if index < 0 or self.component_box.count() == 0:
            return
        doc = self.session.document()
        value = self.component_box.itemData(index)
        if doc is not None and value != doc.view.component:
            self._set_view(component=value)

    def _deform_chosen(self, index: int) -> None:
        if index < 0 or getattr(self, "_refreshing", False):
            return
        field = self.deform_box.itemData(index)
        if field is None:
            self._set_view(warp_field=None)
        else:
            self._deform(field=field)

    def _deform(self, field=None, scale="auto"):
        doc = self.session.document()
        if getattr(self, "_refreshing", False) or doc is None:
            return
        field = field or doc.view.warp_field
        kwargs = {"scale": scale}
        if field is not None:
            self.run_command(call_text("session", "deform", field, **kwargs))
        else:
            self.run_command(call_text("session", "deform", **kwargs))

    def _set_view(self, **changes):
        if getattr(self, "_refreshing", False) or self.session.document() is None:
            return
        self.run_command(call_text("session", "set_view", **changes))

    # -- events ---------------------------------------------------------------------
    def _on_event(self, event, name):
        if event == "presets":
            self.model_tree_dock.refresh_scenes(name)
            self.statusBar().showMessage(
                "Scenes updated. Save the project to keep your changes.", 4000
            )
            return
        if event == "scene":
            self.time_bar.stop()
            scene = self.session.view_presets.get(name)
            if scene:
                self.clip_dock.restore_clip(scene.get("clip"))
                self._apply_camera(scene["camera"])
            return
        if event == "progress":
            fraction, stage = self.session.progress
            self.progress_bar.setAccessibleName(stage or "Operation progress")
            self.messages.progress(stage or "Operation", fraction)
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
            if isinstance(self.session.last_result, dict):
                self.report_dock.show_report(
                    self.session.last_operation, self.session.last_result
                )
                self.report_dock.show()
                self.report_dock.raise_()
            return
        if event == "warnings":
            found = self.session.last_warnings
            self.report_dock.show_warnings(found)
            for text in found:
                self.console.echo(f"warning: {text}")
            self.messages.post(f"{len(found)} library warning(s): {found[0]}")
            return
        if event == "selection":
            self.calculator_dock.refresh_sets()
            doc = self.session.documents.get(name)
            if doc is not None:
                summary = selection_summary(doc, self.session.working_selection(name))
                self.selection_dock.status.setAccessibleDescription(summary)
                self.messages.post(summary)
        if event in ("removed", "added", "active"):
            self.messages.cancel_frame()
        if event == "find":
            self._show_found(self.session.last_result)
        if event == "layers":
            self.review_dock.refresh_layers()
            self._render_layers()
            return
        if event in ("changed", "added", "removed"):
            if self.session.layer_stack.layers:
                self._render_layers()
        if event == "added" and name in self.session.documents:
            source = self.session.documents[name].source
            if source and self.session.documents[name].series is None:
                self._remember_file(source)
        if event in ("changed", "added", "removed", "active", "view", "probe"):
            self._cancel_probe()
        self.scene.on_event(event, name)
        self._refresh_panel()
        self.field_dock.refresh()
        self.cad_dock.refresh()
        if event == "added" and self.cad_dock.part():
            self.cad_dock.show()
            self.cad_dock.raise_()
        self.envelope_dock.refresh()
        if event in ("changed", "added", "removed", "active"):
            self.measurement_dock.cancel_pick()
        if event in ("changed", "added", "removed", "active", "dimensions", "view"):
            self.measurement_dock.refresh(render=False)
        if event in ("probe", "changed", "active", "added", "removed"):
            self.events_dock.sync()
            self.calculator_dock.sync()
            self._refresh_plot(event)
            self.viewport_grid.refresh()
            self.presentation_dock.refresh_fields()
        elif event == "view":
            self.viewport_grid.refresh()  # the other panes, shared ranges
        if event in ("probe", "changed", "active", "added", "removed", "view"):
            self._display_probe()
        else:
            self._render()

    def _plot_visibility(self, visible):
        if visible:
            self.plot_dock.refresh(self.session.document())
        if "pick_probe" in self.commands:
            self._display_probe()

    def _refresh_plot(self, event):
        doc = self.session.document()
        if (
            self.plot_dock.isHidden()
            and event != "changed"
            and doc is not None
            and (doc.probes or doc.histories or doc.pinned_profiles)
        ):
            self.plot_dock.show()
        if event != "changed" or not self.plot_dock.isHidden():
            self.plot_dock.refresh(doc)
        if self.results_table_dock.isVisible():
            self.results_table_dock.refresh(self.session)

    def _show_results_table(self) -> None:
        self.results_table_dock.show()
        self.results_table_dock.raise_()
        self.results_table_dock.refresh(self.session)

    def _history_peak(self, index, step):
        doc = self.session.document()
        if doc is None or doc.series is None or self._busy:
            return
        curve = doc.histories[index]
        if curve.get("observed"):
            self.time_bar.seek_time(curve["times"][step])
            return
        self.time_bar.seek(step)
        if doc.step != step or doc.modified:
            return
        source = curve["source_ids"][step] if "source_ids" in curve else curve.get("id")
        if source is not None:
            self.run_command(call_text("session", "find", curve["entity"], source))

    def _on_step_requested(self, step: int, final: bool):
        if self._busy:
            return
        doc = self.session.document()
        if doc is None or doc.series is None:
            return
        if doc.modified:
            self.time_bar.stop()
            self.time_bar.refresh(doc)
            self.statusBar().showMessage(
                "Save your mesh edits before changing steps.", 5000
            )
            return
        self.run_command(call_text("session", "set_step", step), record=final)
        if doc.step == step:
            self.messages.frame(
                f"{doc.name}: Step {step + 1} of {len(doc.series)}, time {doc.series.times[step]:.10g}",
                final,
            )
            for name, other in self.viewport_grid.linked_steps(doc.name):
                if self.session.documents[name].modified:
                    self.time_bar.stop()
                    self.statusBar().showMessage(
                        f"Linked document {name} has unsaved edits. Playback stopped.",
                        5000,
                    )
                    return
                self.run_command(
                    call_text("session", "set_step", other, document=name),
                    record=final,
                )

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
            mesh_icon = self.view_bar.document.icon()
            for i, layer in enumerate(self.session.documents.values()):
                item = self.doc_list.item(i)
                item.setIcon(mesh_icon)
                item.setCheckState(Qt.Checked if layer.view.visible else Qt.Unchecked)
                item.setToolTip(layer.source or layer.name)

            doc = self.session.document()
            self.empty_view.setVisible(doc is None)
            self.viewport_grid.setVisible(doc is not None)
            self.view_bar.setVisible(
                doc is not None and self._presentation_saved is None
            )
            self.view_bar.refresh(doc)
            self.field_search.setEnabled(not self.view_bar.isHidden())
            self.colour_scale.refresh(self.scene, doc)
            self._sync_commands(doc)
            self.model_tree_dock.refresh()
            self.problem_dock.refresh()
            self.selection_dock.refresh()
            if doc and not self._busy:
                self.statusBar().clearMessage()
            self.field_box.clear()
            self.field_box.addItem("(solid)")
            self.component_box.clear()
            self.deform_box.clear()
            self.extrema_label.setText("")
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
            self.field_box.addItems(self.session.color_options(doc.name))
            self.field_box.setCurrentText(doc.view.color_by or "(solid)")
            self.kind_box.setCurrentText(doc.view.kind)
            self.cmap_box.setCurrentText(doc.view.cmap)
            self.edges_box.setChecked(doc.view.show_edges)
            self._refresh_results_controls(doc)
        finally:
            self._refreshing = False

    def _reset_camera(self):
        self.scene.reset_camera()
        self._render()

    # -- dialogs --------------------------------------------------------------------
    def _field_units(self):
        from .field_units_dialog import FieldUnitsDialog

        doc = self.session.document()
        if doc is None:
            self.statusBar().showMessage("Open a result first")
            return
        dialog = FieldUnitsDialog(doc, self)
        if dialog.exec():
            self.run_command(
                call_text(
                    "session", "set_field_units", dialog.definitions, document=doc.name
                ),
                False,
            )

    def _open_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Open mesh")
        self._open_paths(paths)

    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls() and all(
            url.isLocalFile() for url in event.mimeData().urls()
        ):
            event.acceptProposedAction()

    def dropEvent(self, event):
        self._open_paths(
            [url.toLocalFile() for url in event.mimeData().urls() if url.isLocalFile()]
        )
        event.acceptProposedAction()

    def _open_paths(self, paths):
        # Each read owns the worker until it finishes; the rest wait in the queue.
        for path in paths:
            self.run_command(call_text("session", "open", path), True)

    def _run_next(self):
        # Inline commands finish at once; a background one stops the loop
        # until its completion signal runs the rest.
        while self._queue and not self._busy:
            self.run_command(*self._queue.popleft())

    def _save_dialog(self):
        if self.cad_dock.part():
            self.cad_dock.save_model()
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save mesh")
        if path:
            self.run_command(call_text("session", "save", path), True)

    def _show_assistant(self, shown: bool) -> None:
        if shown:
            self.assistant_dock.raise_()
            self.assistant_dock.input.setFocus()

    def _view_picture(self) -> bytes:
        """A PNG of the 3D view, for the assistant."""
        import tempfile

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "view.png"
            self._capture(str(path))
            return path.read_bytes()

    def _screenshot_dialog(self):
        dialog = QDialog(self)
        dialog.setWindowTitle("Save screenshot")
        form = QFormLayout(dialog)
        scale = QSpinBox()
        scale.setRange(1, 8)
        scale.setSuffix("x")
        scale.setToolTip("Multiplies the window's resolution")
        transparent = QCheckBox("Transparent background")
        form.addRow("Resolution", scale)
        form.addRow("", transparent)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        form.addRow(buttons)
        if not dialog.exec():
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Save screenshot", filter="PNG (*.png)"
        )
        if path:
            if not path.lower().endswith(".png"):
                path += ".png"
            options = {}
            if scale.value() != 1:
                options["scale"] = scale.value()
            if transparent.isChecked():
                options["transparent"] = True
            # Inline: the capture draws with the window's OpenGL context.
            self.run_command(call_text("session", "screenshot", path, **options))

    def _capture(self, path, *, scale=1, transparent=False):
        from ..render import capture_png

        if not self.vtk_widget.isVisible():
            raise RuntimeError("the viewport is not shown, so it cannot be captured")
        capture_png(
            self.vtk_widget.GetRenderWindow(),
            self.scene.renderer,
            path,
            scale=scale,
            transparent=transparent,
        )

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

    def toggle_legend_position(self):
        orientation = (
            "horizontal" if self.scene.scalar_bar.GetOrientation() else "vertical"
        )
        self.presentation_dock.orient_combo.setCurrentText(orientation)
        self.scene.configure_scalar_bar(orientation=orientation)
        self._refresh_legend()

    def _refresh_legend(self):
        self.colour_scale.refresh(self.scene, self.session.document())
        self._render_canvas()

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
        self._save_macro_dialog(json_only=True)

    def _run_macro_dialog(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Run macro",
            filter="Macros (*.py *.json);;Python (*.py);;CLI pipeline (*.json)",
        )
        if path:
            self._run_macro_file(path)

    def _run_macro_file(self, path):
        if Path(path).suffix.lower() == ".json":
            try:
                payload = json.loads(Path(path).read_text(encoding="utf-8"))
                if not isinstance(payload, dict) or not isinstance(
                    payload.get("Output"), dict
                ):
                    raise ValueError("Choose a CLI pipeline with an Output section.")
            except (OSError, ValueError) as exc:
                QMessageBox.warning(self, "Run pipeline", str(exc))
                return
            review = QMessageBox(
                QMessageBox.Question,
                "Run CLI pipeline",
                "Run these instructions on disk? Existing output files may be replaced.",
                QMessageBox.Yes | QMessageBox.Cancel,
                self,
            )
            review.setDefaultButton(QMessageBox.Cancel)
            review.setTextFormat(Qt.PlainText)
            review.setInformativeText(
                f"Output: {payload['Output'].get('Path', '')}\nWorking directory: {Path.cwd()}"
            )
            review.setDetailedText(json.dumps(payload, indent=2, ensure_ascii=False))
            if review.exec() != QMessageBox.Yes:
                return
        self.run_command(call_text("session", "run_macro", path), True)

    def _save_macro_dialog(self, *, json_only=False):
        from .macro_files import choose_macro_path, choose_pipeline_output

        path = choose_macro_path(self, json_only=json_only)
        if not path:
            return
        try:
            try:
                self.session.save_macro(path)
            except MissingPipelineOutput:
                output = choose_pipeline_output(self)
                if not output:
                    return
                self.session.export_pipeline(path, output_path=output)
        except (ValueError, OSError, TypeError) as exc:
            QMessageBox.warning(self, "Export macro", str(exc))
            return
        self.statusBar().showMessage(f"Saved {path}", 4000)

    def _preflight(self):
        self.problem_dock.show()
        self.problem_dock.raise_()
        self.problem_dock.run_preflight()

    def _export_case_dialog(self):
        from .solver_case_dialog import SolverCaseDialog, export_report_text

        dialog = SolverCaseDialog(self.session, self)
        if dialog.exec() and dialog.command:
            self.run_command(
                dialog.command,
                True,
                then=lambda: QMessageBox.information(
                    self,
                    "Solver case written",
                    export_report_text(self.session.last_result),
                ),
            )

    def _import_case_dialog(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import solver case",
            "",
            "Solver cases (ProjectParameters.json *.inp);;Kratos (ProjectParameters.json);;"
            "CalculiX / Abaqus (*.inp);;Any (*)",
        )
        if path:
            self.run_command(
                call_text("session", "import_case", path),
                True,
                then=lambda: (self.problem_dock.show(), self.problem_dock.raise_()),
            )

    def _render_canvas(self):
        self._render()

    def _render_layers(self):
        """Redraw the derived result layers over the documents."""
        try:
            items = self.session.layer_meshes()
        except Exception as exc:
            self.statusBar().showMessage(f"Cannot draw a layer: {exc}", 6000)
            items = []
        self.scene.show_result_layers(items)
        self._render()

    def cycle_viewport_layout(self):
        order = ("1_pane", "2_pane", "4_pane")
        cur = self.viewport_grid.layout_model.mode
        nxt = order[(order.index(cur) + 1) % len(order)]
        self.viewport_grid.set_mode(nxt)
        self.statusBar().showMessage(f"Viewport layout: {nxt.replace('_', ' ')}", 3000)

    # -- workspace, recent files and closing -------------------------------------
    def _fit_tool_panels(self):
        """Keep long forms reachable on small screens and at large font sizes."""
        for dock in self._dock_widgets().values():
            body = dock.widget()
            if (
                self.dockWidgetArea(dock) != Qt.RightDockWidgetArea
                or isinstance(body, QScrollArea)
                or body is None
            ):
                continue
            hint = body.minimumSizeHint()
            if (
                hint.height() <= 470
                and hint.width() <= 500
                and not body.findChild(QWidget, "toolSection")
            ):
                continue
            area = QScrollArea(dock)
            area.setWidgetResizable(True)
            area.setFrameShape(QScrollArea.NoFrame)
            area.setWidget(body)
            dock.setWidget(area)

    def _name_dock_objects(self):
        # saveState/restoreState find docks and toolbars by object name.
        for attr, value in vars(self).items():
            if isinstance(value, (QDockWidget, QToolBar)) and not value.objectName():
                value.setObjectName(attr)
        for bar in self.findChildren(QToolBar):
            if not bar.objectName():
                bar.setObjectName(bar.windowTitle().lower().replace(" ", "_"))

    def edit_shortcuts(self, show: bool = True):
        """Open the shortcut editor; applied changes persist with the
        workspace preferences, keyed by command identifier."""
        from .i18n import load_workspace_prefs
        from .shortcut_editor import ShortcutEditor

        prefs = load_workspace_prefs()
        editor = ShortcutEditor(
            self, prefs.get("shortcuts", {}), prefs.get("shortcut_contexts", {})
        )
        editor.finished.connect(
            lambda *_: self._store_shortcuts(editor.saved, editor.contexts)
        )
        if show:
            editor.exec()
        return editor

    def _store_shortcuts(self, saved: dict, contexts: Optional[dict] = None) -> None:
        from .i18n import load_workspace_prefs, save_workspace_prefs

        prefs = load_workspace_prefs()
        prefs["shortcuts"] = dict(saved)
        prefs["shortcut_contexts"] = dict(contexts or {})
        try:
            save_workspace_prefs(prefs)
        except OSError as exc:
            self.statusBar().showMessage(f"Shortcuts not saved: {exc}", 3000)

    def show_diagnostics(self, show: bool = True):
        """Open the diagnostic bundle preview (Help menu)."""
        from .diagnostic_dialog import DiagnosticDialog

        dialog = DiagnosticDialog(self)
        if show:
            dialog.exec()
        return dialog

    def _dock_widgets(self) -> dict:
        return {a: v for a, v in vars(self).items() if isinstance(v, QDockWidget)}

    def apply_workspace_preset(self, preset: str) -> list:
        """Show only the docks a preset lists; returns the visible dock names.
        The Window menu (with *Reset layout*) is always reachable."""
        from ..workspace import preset_visibility

        docks = self._dock_widgets()
        vis = preset_visibility(preset, docks)
        for name, dock in docks.items():
            dock.setVisible(vis[name])
        return sorted(n for n, v in vis.items() if v)

    QUICK_ACCESS_DEFAULTS = ("open", "save", "capture")

    def _build_quick_access(self) -> None:
        from ..workspace import Workspace

        self.quick_workspace = Workspace()
        self.quick_workspace.reset_quick_access(self.QUICK_ACCESS_DEFAULTS)
        self.quick_bar = QToolBar("Quick access", self)
        self.quick_bar.setObjectName("quick_access")
        # A second docked toolbar competes with the ribbon for horizontal space.
        header = QWidget(self.menuBar())
        header.setObjectName("shortcuts")
        row = QHBoxLayout(header)
        row.setContentsMargins(0, 2, 8, 2)
        row.setSpacing(3)
        self.quick_bar.setIconSize(QSize(17, 17))
        self.quick_bar.setMaximumWidth(260)
        row.addWidget(self.quick_bar)
        for key in ("undo", "redo"):
            button = QToolButton()
            button.setDefaultAction(self.commands[key])
            row.addWidget(button)
        self.menuBar().setCornerWidget(header)
        self.brand = QLabel("meshio++", self.menuBar())
        self.brand.setObjectName("brand")
        self.menuBar().setCornerWidget(self.brand, Qt.TopLeftCorner)
        self._rebuild_quick_access()

    def _rebuild_quick_access(self) -> None:
        """Fill the strip from the pinned command identifiers; one that no
        longer exists is skipped but stays stored."""
        self.quick_bar.clear()
        for key in self.quick_workspace.quick_access:
            act = self.commands.get(key)
            if act is not None:
                self.quick_bar.addAction(act)
        self.quick_bar.setVisible(bool(self.quick_bar.actions()))

    def pin_command(self, key: str, position=None) -> None:
        if key not in self.commands:
            raise KeyError(key)
        self.quick_workspace.pin(key, position)
        self._rebuild_quick_access()

    def unpin_command(self, key: str) -> None:
        self.quick_workspace.unpin(key)
        self._rebuild_quick_access()

    def move_pinned(self, key: str, offset: int) -> None:
        pins = self.quick_workspace.quick_access
        if key in pins:
            self.quick_workspace.pin(
                key, max(0, min(len(pins) - 1, pins.index(key) + offset))
            )
            self._rebuild_quick_access()

    def reset_quick_access(self) -> None:
        self.quick_workspace.reset_quick_access(self.QUICK_ACCESS_DEFAULTS)
        self._rebuild_quick_access()

    def _fill_quick_menu(self) -> None:
        menu = self.quick_menu
        menu.clear()
        menu.addAction("Customise quick access…", self._customise_quick)
        menu.addSeparator()
        for key in self.quick_workspace.quick_access:
            action = self.commands.get(key)
            act = menu.addAction(
                action.text().replace("&", "") if action else "Unavailable · " + key
            )
            act.setCheckable(True)
            act.setChecked(True)
            act.triggered.connect(lambda _, k=key: self.unpin_command(k))
        menu.addSeparator()
        menu.addAction("Reset the strip", self.reset_quick_access)

    def _customise_quick(self):
        from .workspace_profiles import QuickEditor

        dialog = QuickEditor(self)
        if dialog.exec():
            self.quick_workspace.quick_access = dialog.keys()
            self._rebuild_quick_access()
        dialog.deleteLater()

    def reset_layout(self) -> None:
        """Restore the layout the window started with, leaving the model alone."""
        self.ribbon.compact.setChecked(False)
        self.ribbon.set_hidden_groups([])
        self.ribbon.tabs.setCurrentIndex(0)
        self.ribbon._collapse(False)
        self.viewport_grid.set_mode("1_pane")
        self.restoreState(self._default_state)
        self._recover_panels()
        self.statusBar().showMessage("Layout reset", 3000)

    def save_named_workspace(self, name: str) -> None:
        from .i18n import load_workspace_prefs, save_workspace_prefs

        name = name.strip()
        if not name:
            raise ValueError("Name the workspace")
        prefs = load_workspace_prefs()
        prefs.setdefault("workspaces", {})[name] = bytes(
            self.saveState().toBase64()
        ).decode("ascii")
        from .workspace_profiles import snapshot

        prefs.setdefault("workspace_views", {})[name] = snapshot(self)
        save_workspace_prefs(prefs)

    def load_named_workspace(self, name: str) -> bool:
        from .i18n import load_workspace_prefs

        data = load_workspace_prefs().get("workspaces", {}).get(name)
        if not data:
            self.statusBar().showMessage(f"Workspace {name!r} not found", 3000)
            return False
        from .workspace_profiles import restore

        view = load_workspace_prefs().get("workspace_views", {}).get(name)
        if view:
            restore(self, view)
        ok = self.restoreState(QByteArray.fromBase64(data.encode("ascii")))
        self._recover_panels()
        return ok

    def _recover_panels(self):
        result = self.events_dock.result
        self.events_dock.bar.setVisible(bool(result and result["occurrences"]))
        for dock in self._dock_widgets().values():
            if dock.isFloating() and not any(
                screen.availableGeometry().intersects(dock.frameGeometry())
                for screen in QApplication.screens()
            ):
                dock.setFloating(False)

    def _fill_workspace_menu(self) -> None:
        from PySide6.QtWidgets import QInputDialog

        from ..workspace import PRESET_DOCKS
        from .i18n import load_workspace_prefs

        menu = self.workspace_menu
        menu.clear()
        for preset in PRESET_DOCKS:
            menu.addAction(
                preset.capitalize(),
                lambda checked=False, p=preset: self.apply_workspace_preset(p),
            )
        menu.addSeparator()
        for name in sorted(load_workspace_prefs().get("workspaces", {})):
            menu.addAction(
                name, lambda checked=False, n=name: self.load_named_workspace(n)
            )
        menu.addAction(
            "Save current layout…",
            lambda: self._ask_save_workspace(QInputDialog),
        )
        from .workspace_profiles import exchange

        menu.addAction("Customise ribbon…", self.ribbon.customise)
        menu.addAction("Import layout…", lambda: exchange(self, True))
        menu.addAction("Export layout…", lambda: exchange(self, False))
        menu.addAction("Reset layout", self.reset_layout)

    def _ask_save_workspace(self, dialog) -> None:
        name, ok = dialog.getText(self, "Save workspace", "Name")
        if ok and name.strip():
            try:
                self.save_named_workspace(name)
            except (ValueError, OSError) as exc:
                self.statusBar().showMessage(str(exc), 3000)

    def workspace_state(self) -> dict:
        """The window's layout, theme and recent files, as stored on close."""
        from .workspace_profiles import snapshot

        return {
            **self.options,
            "playback_fps": self.time_bar.fps.value(),
            "workspace_view": snapshot(self),
            "theme": self.theme,
            "white_canvas": self.white_canvas.isChecked(),
            "nav_cube": self.commands["nav_cube"].isChecked(),
            "assistant": self.assistant_dock.settings(),
            "geometry": bytes(self.saveGeometry().toBase64()).decode("ascii"),
            "window_state": bytes(self.saveState().toBase64()).decode("ascii"),
            "recent_files": list(self.recent_files),
            "show_start_page": self.start_page_at_launch,
            "quick_access": list(self.quick_workspace.quick_access),
            "tutorial": self.tutorial_dock.saved_progress(),
        }

    def restore_workspace(self, prefs: Optional[dict] = None) -> None:
        """Apply stored workspace preferences (the user's, by default)."""
        from .i18n import load_workspace_prefs

        prefs = load_workspace_prefs() if prefs is None else prefs
        self.apply_options(prefs)
        self.white_canvas.setChecked(bool(prefs.get("white_canvas", False)))
        cube = bool(prefs.get("nav_cube", True))
        self.commands["nav_cube"].setChecked(cube)
        self.viewport_grid.show_nav_cube(cube)
        self.assistant_dock.apply_settings(prefs.get("assistant"))
        if prefs.get("theme") in THEMES:
            self.set_theme(prefs["theme"])
        for key, restore in (
            ("geometry", self.restoreGeometry),
            ("window_state", self.restoreState),
        ):
            if prefs.get(key):
                restore(QByteArray.fromBase64(prefs[key].encode("ascii")))
        if isinstance(prefs.get("workspace_view"), dict):
            from .workspace_profiles import restore, review

            view = prefs["workspace_view"]
            try:
                review(self, dict(version=1, view=view, docks=[]))
            except (ValueError, OverflowError):
                pass
            else:
                restore(self, view)
        self._recover_panels()
        self.recent_files = [str(p) for p in prefs.get("recent_files", [])][
            : self.options["recent_limit"]
        ]
        self.start_page_at_launch = bool(prefs.get("show_start_page", True))
        if isinstance(prefs.get("tutorial"), dict):
            self.tutorial_dock.resume(prefs["tutorial"])
        if isinstance(prefs.get("quick_access"), list):
            self.quick_workspace.quick_access = [str(k) for k in prefs["quick_access"]]
            self._rebuild_quick_access()

    def save_workspace(self) -> None:
        from .i18n import load_workspace_prefs, save_workspace_prefs

        prefs = load_workspace_prefs()
        prefs.update(self.workspace_state())
        try:
            save_workspace_prefs(prefs)
        except OSError as exc:  # a read-only config folder must not block closing
            self.statusBar().showMessage(f"Workspace not saved: {exc}", 3000)

    def _remember_file(self, path: str) -> None:
        path = str(Path(path).resolve())
        self.recent_files = [path] + [p for p in self.recent_files if p != path]
        del self.recent_files[self.options["recent_limit"] :]

    def autosave(self) -> bool:
        """Write a recovery copy beside an open project folder's manifest when
        documents have unsaved changes; returns whether it wrote one."""
        path = self.session.project_path
        if (
            self._busy
            or not path
            or not Path(path).is_dir()  # archives are rewritten whole: no autosave
            or not (
                self.session.modified_documents()
                or self.session.scenes_modified
                or self.session.profiles_modified
            )
        ):
            return False
        try:
            self.session.autosave_project(path)
        except Exception as exc:  # reported, never interrupts the user
            self.statusBar().showMessage(f"Autosave failed: {exc}", 5000)
            return False
        self.statusBar().showMessage("Autosaved", 2000)
        return True

    def _confirm_discard(self) -> bool:
        """Ask what to do with unsaved documents; ``False`` keeps the window."""
        modified = self.session.modified_documents()
        if not self.confirm_close or not (
            modified or self.session.scenes_modified or self.session.profiles_modified
        ):
            return True
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Warning)
        box.setWindowTitle("Unsaved changes")
        changes = []
        if modified:
            changes.append("Modified documents: " + ", ".join(modified))
        if self.session.profiles_modified:
            changes.append(
                "Pinned profiles, observations or event limits have changed."
            )
        if self.session.scenes_modified:
            changes.append("Saved scenes have changed.")
        box.setTextFormat(Qt.PlainText)
        box.setText("\n".join(changes))
        box.setInformativeText("Save changes in a project before continuing?")
        box.setStandardButtons(
            QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel
        )
        box.setDefaultButton(QMessageBox.Save)
        answer = box.exec()
        if answer == QMessageBox.Cancel:
            return False
        if answer == QMessageBox.Discard:
            return True
        path, chosen = QFileDialog.getSaveFileName(
            self,
            "Save project",
            self.session.project_path or "",
            ";;".join(_PROJECT_FILTERS),
        )
        if not path:
            return False
        if chosen == _PROJECT_FILTERS[0] and not path.endswith(".zip"):
            path += ".zip"
        code = call_text("session", "save_project", path)
        try:
            self.session.execute(code)
        except Exception as exc:
            self._report(code, exc)
            return False
        return True

    def closeEvent(self, event):
        if self._busy or not self._confirm_discard():
            if self._busy:
                self.statusBar().showMessage(
                    "A command is running: cancel it or wait before closing", 4000
                )
            event.ignore()
            return
        self._autosave_timer.stop()
        if self._help_site is not None:
            self._help_site.close()
            self._help_site = None
        if self.persist_workspace:
            self.save_workspace()
        self.session.screenshot_provider = None
        self.assistant_dock.shutdown()
        self.viewport_grid.shutdown()
        self.console.shutdown()
        self.axes.EnabledOff()
        self.vtk_widget.Finalize()
        super().closeEvent(event)
