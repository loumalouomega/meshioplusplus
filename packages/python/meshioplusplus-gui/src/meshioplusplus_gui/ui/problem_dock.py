"""Qt problem-tree dock and stage/condition editor forms (18.4.1.2)."""

from __future__ import annotations

from typing import Optional

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..operations import ParamSpec
from ..problem import AnalysisStage, BoundaryCondition
from ..session import call_text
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
    """Tree of problem type, stages, materials, sections, conditions and
    preflight issues, with the commands that edit them.

    Each edit is a ``session.*`` line (``new_problem``, ``add_material``,
    ``assign_section``, ``add_condition``, ``remove_problem_item``) run through
    ``run`` (the window's :meth:`~.MainWindow.run_command`), so a problem set
    up by hand replays from the session log like any other command.
    """

    problem_changed = Signal()
    validation = Signal(str)

    def __init__(self, session, parent=None, *, run=None, scene=None, on_render=None):
        super().__init__("Problem", parent)
        self.setObjectName("problem_dock")
        self.setAccessibleName("Problem definition panel")
        self.session = session
        self.scene = scene
        self._run_command = run
        self._on_render = on_render
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(6, 6, 6, 6)
        self.status_label = QLabel("No problem attached.")
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)

        edit_row = QHBoxLayout()
        self.buttons = {}
        for key, text, slot, tip in (
            ("new", "New...", self.new_problem_dialog, "Start a problem definition"),
            (
                "material",
                "Material...",
                self.add_material_dialog,
                "Add a case material",
            ),
            (
                "section",
                "Section...",
                self.assign_section_dialog,
                "Assign a material to a region",
            ),
            (
                "condition",
                "Condition...",
                self.add_condition_dialog,
                "Add a load or constraint",
            ),
            ("remove", "Remove", self.remove_selected, "Remove the selected item"),
        ):
            button = QPushButton(text)
            button.setToolTip(tip)
            button.clicked.connect(slot)
            edit_row.addWidget(button)
            self.buttons[key] = button
        layout.addLayout(edit_row)

        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Item", "Details"])
        self.tree.setAccessibleName("Problem definition tree")
        self.tree.itemDoubleClicked.connect(self._edit_item)
        self.tree.currentItemChanged.connect(lambda *_: self._sync_buttons())
        layout.addWidget(self.tree, 1)

        check_row = QHBoxLayout()
        self.glyphs_box = QCheckBox("Show load glyphs")
        self.glyphs_box.setToolTip(
            "Draw conditions as arrows and markers on the active document"
        )
        self.glyphs_box.setEnabled(scene is not None)
        self.glyphs_box.toggled.connect(self.sync_glyphs)
        check_row.addWidget(self.glyphs_box)
        check_row.addStretch()
        self.validate_btn = QPushButton("Run preflight validation")
        self.validate_btn.clicked.connect(self.run_preflight)
        check_row.addWidget(self.validate_btn)
        layout.addLayout(check_row)
        self.setWidget(body)
        self.last_issues: list = []
        self._sync_buttons()

    # -- commands ---------------------------------------------------------------
    def _run(self, code: str) -> None:
        if self._run_command is not None:
            self._run_command(code)
        else:
            self.session.execute(code)

    def _dialog(self, title: str, method: str, params: list, note: str = ""):
        from ..operations import OpSpec
        from .op_dialog import CommandDialog

        dialog = CommandDialog(title, method, OpSpec(method, params), note, self)
        dialog.resize(480, 120 + 34 * len(params))
        return dialog

    def _exec(self, dialog) -> Optional[str]:
        if dialog.exec() and dialog.command:
            self._run(dialog.command)
            return dialog.command
        return None

    def new_problem_dialog(self) -> Optional[str]:
        from ..problem import BUILTIN_PROBLEM_TYPES, SUPPORTED_UNITS

        current = self.session.problem
        dialog = self._dialog(
            "New problem",
            "new_problem",
            [
                ParamSpec(
                    "problem_type",
                    "choice",
                    "linear_elasticity",
                    True,
                    choices=tuple(BUILTIN_PROBLEM_TYPES),
                    help="; ".join(
                        f"{k}: {v.title}" for k, v in BUILTIN_PROBLEM_TYPES.items()
                    ),
                ),
                ParamSpec("name", "str", "Study"),
                ParamSpec(
                    "length_unit",
                    "choice",
                    "m",
                    choices=tuple(SUPPORTED_UNITS["length"]),
                ),
                ParamSpec(
                    "force_unit", "choice", "N", choices=tuple(SUPPORTED_UNITS["force"])
                ),
                ParamSpec(
                    "time_unit", "choice", "s", choices=tuple(SUPPORTED_UNITS["time"])
                ),
            ],
            "Replaces the current problem definition." if current is not None else "",
        )
        return self._exec(dialog)

    def add_material_dialog(self) -> Optional[str]:
        from ..problem import default_material_library

        library = default_material_library()
        dialog = self._dialog(
            "Add material",
            "add_material",
            [
                ParamSpec(
                    "name",
                    "suggest",
                    next(iter(library)),
                    True,
                    choices=tuple(library),
                    help="a library material, or a new name with its properties",
                ),
                ParamSpec(
                    "properties",
                    "literal",
                    None,
                    help="for a new material: {'YOUNG_MODULUS': 2e11, 'POISSON_RATIO': 0.3, ...}",
                ),
            ],
            "Library materials are copied into the case; give <i>properties</i> "
            "for a material of your own.",
        )
        return self._exec(dialog)

    def _regions(self) -> tuple:
        doc = self.session.document()
        names = self.session.region_names() if doc is not None else []
        return tuple(names) + tuple(
            n for n in self.session.selection_sets if n not in names
        )

    def assign_section_dialog(self) -> Optional[str]:
        problem = self.session.problem
        regions = self._regions()
        dialog = self._dialog(
            "Assign section",
            "assign_section",
            [
                ParamSpec(
                    "region",
                    "suggest",
                    regions[0] if regions else "",
                    True,
                    choices=regions,
                ),
                ParamSpec(
                    "material",
                    "choice",
                    next(iter(problem.materials), "") if problem else "",
                    True,
                    choices=tuple(problem.materials) if problem else (),
                ),
                ParamSpec(
                    "section_type",
                    "choice",
                    "solid",
                    choices=("solid", "shell", "beam"),
                ),
                ParamSpec("thickness", "float", None, help="shell thickness"),
            ],
        )
        return self._exec(dialog)

    def add_condition_dialog(
        self, bc: Optional[BoundaryCondition] = None
    ) -> Optional[str]:
        from ..problem import BUILTIN_PROBLEM_TYPES

        problem = self.session.problem
        kinds = (
            BUILTIN_PROBLEM_TYPES[problem.problem_type].supported_conditions
            if problem
            else ()
        )
        regions = self._regions()
        count = len(problem.conditions) + 1 if problem else 1
        dialog = self._dialog(
            "Boundary condition" if bc is None else f"Edit {bc.name}",
            "add_condition",
            [
                ParamSpec("name", "str", bc.name if bc else f"bc_{count}", True),
                ParamSpec(
                    "kind",
                    "choice",
                    bc.kind if bc else (kinds[0] if kinds else ""),
                    True,
                    choices=kinds,
                ),
                ParamSpec(
                    "region",
                    "suggest",
                    bc.region if bc else (regions[0] if regions else ""),
                    True,
                    choices=regions,
                ),
                ParamSpec(
                    "value",
                    "literal",
                    bc.value if bc else None,
                    True,
                    help="a number, or (x, y, z) with None for a free component",
                ),
                ParamSpec(
                    "distribution",
                    "choice",
                    bc.distribution if bc else "traction",
                    choices=("traction", "total_force"),
                ),
            ],
        )
        return self._exec(dialog)

    def selected_item(self):
        """``(kind, key)`` of the selected material, section or condition."""
        item = self.tree.currentItem()
        data = item.data(0, Qt.UserRole) if item is not None else None
        if not data:
            return None
        kind, value = data
        if kind == "bc":
            return "condition", value.name
        if kind in ("material", "section"):
            return kind, value
        return None

    def remove_selected(self) -> Optional[str]:
        target = self.selected_item()
        if target is None:
            return None
        code = call_text("session", "remove_problem_item", *target)
        self._run(code)
        return code

    def _edit_item(self, item, _column=0) -> None:
        data = item.data(0, Qt.UserRole)
        if not data:
            return
        kind, value = data
        if kind == "stage":
            StageEditDialog(value, self).exec()
            self.refresh()
        elif kind == "bc":
            self.add_condition_dialog(value)

    def sync_glyphs(self, *_args) -> int:
        """Draw (or clear) the condition glyphs on the active document."""
        if self.scene is None:
            return 0
        problem = self.session.problem
        count = 0
        if (
            self.glyphs_box.isChecked()
            and problem is not None
            and self.session.document() is not None
        ):
            count = self.scene.sync_bc_glyphs(problem)
        else:
            self.scene.set_bc_glyphs_visible(False)
        if self._on_render is not None:
            self._on_render()
        return count

    def _sync_buttons(self) -> None:
        has_problem = self.session.problem is not None
        for key in ("material", "section", "condition"):
            self.buttons[key].setEnabled(has_problem)
        self.buttons["remove"].setEnabled(self.selected_item() is not None)
        self.validate_btn.setEnabled(has_problem)

    def refresh(self) -> None:
        self.tree.clear()
        prob = self.session.problem
        self._sync_buttons()
        if prob is None:
            self.status_label.setText(
                "No problem attached. Start one with New..., or import a solver case."
            )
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
            item = QTreeWidgetItem([name, f"v{mat.version} ({mat.provenance})"])
            item.setData(0, Qt.UserRole, ("material", name))
            item.setToolTip(
                1, "\n".join(f"{k} = {v:g}" for k, v in sorted(mat.properties.items()))
            )
            mats_root.addChild(item)
        self.tree.addTopLevelItem(mats_root)

        secs_root = QTreeWidgetItem(["Sections", str(len(prob.sections))])
        for sec in prob.sections:
            item = QTreeWidgetItem(
                [
                    f"[{sec.property_id}] {sec.region}",
                    f"{sec.material} ({sec.section_type})",
                ]
            )
            item.setData(0, Qt.UserRole, ("section", sec.property_id))
            secs_root.addChild(item)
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
        self.tree.resizeColumnToContents(0)
        self._sync_buttons()
        if self.glyphs_box.isChecked():
            self.sync_glyphs()

    def run_preflight(self) -> list:
        if self.session.problem is None or self.session.document() is None:
            self.last_issues = []
        else:
            self.last_issues = self.session.preflight()
            message = "Preflight passed"
            if self.last_issues:
                first = self.last_issues[0]
                message = f"Preflight, {len(self.last_issues)} issue(s). {first.severity}, {first.message}"
            self.tree.setAccessibleDescription(message)
            self.validation.emit(message)
        self.refresh()
        return self.last_issues
