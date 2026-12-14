"""Qt problem-tree dock and stage/condition editor forms (18.4.1.2)."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QLabel,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..operations import ParamSpec
from ..problem import AnalysisStage, BoundaryCondition
from .op_dialog import ParamForm


class StageEditDialog(QDialog):
    """Edit an :class:`AnalysisStage` using :class:`ParamForm`."""

    def __init__(self, stage: AnalysisStage, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f"Edit stage: {stage.name}")
        self.stage = stage
        params = [
            ParamSpec(
                "time_unit", "choice", stage.time_unit, choices=("s", "ms", "min", "h")
            ),
            ParamSpec("time_step", "float", stage.time_step),
            ParamSpec("end_time", "float", stage.end_time),
            ParamSpec("convergence_tolerance", "float", stage.convergence_tolerance),
            ParamSpec("output_frequency", "int", stage.output_frequency),
        ]
        self.form = ParamForm(params)
        layout = QVBoxLayout(self)
        layout.addWidget(self.form)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self._apply)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _apply(self) -> None:
        vals = self.form.values()
        self.stage.time_unit = str(vals["time_unit"])
        self.stage.time_step = float(vals["time_step"])
        self.stage.end_time = float(vals["end_time"])
        self.stage.convergence_tolerance = float(vals["convergence_tolerance"])
        self.stage.output_frequency = int(vals["output_frequency"])
        self.accept()


class ConditionEditDialog(QDialog):
    """Add or edit a :class:`BoundaryCondition` using :class:`ParamForm`."""

    def __init__(self, bc: BoundaryCondition, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f"Boundary condition: {bc.name}")
        self.bc = bc
        params = [
            ParamSpec("name", "str", bc.name, required=True),
            ParamSpec(
                "kind",
                "choice",
                bc.kind,
                choices=("displacement", "force", "pressure", "temperature", "flux"),
            ),
            ParamSpec("region", "str", bc.region, required=True),
            ParamSpec("value", "literal", bc.value, required=True),
            ParamSpec(
                "distribution",
                "choice",
                bc.distribution,
                choices=("traction", "total_force"),
            ),
        ]
        self.form = ParamForm(params)
        layout = QVBoxLayout(self)
        layout.addWidget(self.form)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self._apply)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _apply(self) -> None:
        vals = self.form.values()
        self.bc.name = str(vals["name"])
        self.bc.kind = str(vals["kind"])
        self.bc.region = str(vals["region"])
        self.bc.value = vals["value"]
        self.bc.distribution = str(vals["distribution"])
        self.accept()


class ProblemTreeDock(QDockWidget):
    """Tree of problem type, stages, materials, sections, conditions and preflight issues."""

    problem_changed = Signal()

    def __init__(self, session, parent=None):
        super().__init__("Problem", parent)
        self.setObjectName("problem_dock")
        self.setAccessibleName("Problem definition panel")
        self.session = session
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(6, 6, 6, 6)
        self.status_label = QLabel("No problem attached.")
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Item", "Details"])
        self.tree.setAccessibleName("Problem definition tree")
        layout.addWidget(self.tree, 1)
        self.validate_btn = QPushButton("Run preflight validation")
        self.validate_btn.clicked.connect(self.run_preflight)
        layout.addWidget(self.validate_btn)
        self.setWidget(body)
        self.last_issues: list = []

    def refresh(self) -> None:
        self.tree.clear()
        prob = self.session.problem
        if prob is None:
            self.status_label.setText("No problem attached.")
            return
        stale_note = " [STALE]" if prob.stale else ""
        self.status_label.setText(
            f"{prob.name} ({prob.problem_type}) — units: {prob.length_unit}, {prob.force_unit}, {prob.time_unit}{stale_note}"
        )

        stages_root = QTreeWidgetItem(["Stages", str(len(prob.stages))])
        for st in prob.stages:
            handoff = (
                f" <- {st.handoff_from} ({', '.join(st.handoff_fields)})"
                if st.handoff_from
                else ""
            )
            item = QTreeWidgetItem(
                [st.name, f"{st.problem_type} ({st.time_unit}){handoff}"]
            )
            item.setData(0, Qt.UserRole, ("stage", st))
            stages_root.addChild(item)
        self.tree.addTopLevelItem(stages_root)

        mats_root = QTreeWidgetItem(["Materials", str(len(prob.materials))])
        for name, mat in sorted(prob.materials.items()):
            mats_root.addChild(
                QTreeWidgetItem([name, f"v{mat.version} ({mat.provenance})"])
            )
        self.tree.addTopLevelItem(mats_root)

        secs_root = QTreeWidgetItem(["Sections", str(len(prob.sections))])
        for sec in prob.sections:
            secs_root.addChild(
                QTreeWidgetItem(
                    [
                        f"[{sec.property_id}] {sec.region}",
                        f"{sec.material} ({sec.section_type})",
                    ]
                )
            )
        self.tree.addTopLevelItem(secs_root)

        bcs_root = QTreeWidgetItem(["Conditions", str(len(prob.conditions))])
        for bc in prob.conditions:
            item = QTreeWidgetItem([bc.name, f"{bc.kind} on {bc.region} = {bc.value}"])
            item.setData(0, Qt.UserRole, ("bc", bc))
            bcs_root.addChild(item)
        self.tree.addTopLevelItem(bcs_root)

        if self.last_issues:
            iss_root = QTreeWidgetItem(["Preflight", str(len(self.last_issues))])
            for iss in self.last_issues:
                iss_root.addChild(
                    QTreeWidgetItem([f"[{iss.severity}] {iss.code}", iss.message])
                )
            self.tree.addTopLevelItem(iss_root)
        self.tree.expandAll()

    def run_preflight(self) -> list:
        if self.session.problem is None or self.session.document() is None:
            self.last_issues = []
        else:
            self.last_issues = self.session.preflight()
        self.refresh()
        return self.last_issues
