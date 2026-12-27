"""Parametric solid creation, feature history and exact CAD exchange."""

from __future__ import annotations

from importlib.util import find_spec
from pathlib import Path

from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .. import solid
from ..session import call_text
from .appearance import icon

HINTS = {
    "Combine": "Use a snapshot of another open CAD document. Later edits to the other part do not change this feature.",
    "Box": "X and Y locate the centre of the bottom face. Height runs along +Z.",
    "Hole": "Through all along the chosen axis. The coordinate along the axis is ignored.",
    "Counterbore": "Through hole with a larger recess from the first surface along −Z.",
    "Sketch": "XY profile in mm. Enter x,y pairs separated by semicolons. The last edge closes automatically.",
    "Revolve": "Enter radius,height pairs separated by semicolons. Revolves around the local Z axis.",
    "Extrude": "Pick a planar face. Positive distance adds material, negative cuts into the body.",
    "Fillet": "Pick edges with Shift or enter comma-separated edge indices. Use all for every edge.",
    "Rotate": "X, Y and Z locate the rotation axis. Angles are in degrees.",
    "Linear": "Count includes the original. X, Y and Z are the step between copies.",
    "Circular": "Full circle around the chosen axis through X, Y and Z. Count includes the original.",
    "Scale": "Uniform scale around the global origin.",
    "Move": "Translation along the global axes in mm.",
}
HINTS["Chamfer"] = HINTS["Fillet"]
HINTS["HoleGrid"] = (
    "Re-drills the recovered grid about its centre. A single row ignores Pitch_Y."
)
HINTS["HoleCircle"] = "Re-drills the recovered bolt circle about its centre."


class CadDock(QDockWidget):
    def __init__(self, window):
        super().__init__("CAD model", window)
        self.setObjectName("cadModelDock")
        self.window = window
        self.current = None
        self.index = None
        self.fields = {}
        area = QScrollArea()
        area.setWidgetResizable(True)
        body = QWidget()
        area.setWidget(body)
        self.setWidget(area)
        layout = QVBoxLayout(body)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.convert = QPushButton("Edit a copy of the STEP source")
        self.convert.clicked.connect(self.edit_source)
        layout.addWidget(self.convert)
        self.holes = QPushButton("Recover hole pattern…")
        self.holes.setToolTip(
            "Recognise the holes of the active document and open an editable solid"
        )
        self.holes.clicked.connect(self.recover_holes)
        layout.addWidget(self.holes)
        self.tree = QListWidget()
        self.tree.setAccessibleName("Feature history")
        self.tree.setMaximumHeight(220)
        self.tree.itemDoubleClicked.connect(lambda _: self.edit())
        layout.addWidget(self.tree)
        row = QHBoxLayout()
        layout.addLayout(row)
        for label, action in (
            ("Edit", "edit"),
            ("On/off", "toggle"),
            ("↑", "up"),
            ("↓", "down"),
            ("Delete", "delete"),
        ):
            button = QPushButton(label)
            button.setToolTip(
                {
                    "up": "Move feature earlier",
                    "down": "Move feature later",
                    "toggle": "Suppress or restore feature",
                }.get(action, label)
            )
            button.clicked.connect(lambda checked=False, a=action: self.history(a))
            row.addWidget(button)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.history_buttons = {}
        for label, action, tip in (
            ("Roll back", "cad_rollback", "Build only up to the selected feature"),
            ("Roll forward", "forward", "Build the whole history again"),
            ("Highlight", "cad_highlight", "Select the faces this feature made"),
            ("Dependents", "cad_dependents", "List what reads this feature"),
            ("Delete all", "cascade", "Delete the feature and its dependents"),
        ):
            button = QPushButton(label)
            button.setToolTip(tip)
            button.clicked.connect(lambda _=False, a=action: self.marker(a))
            row.addWidget(button)
            self.history_buttons[label] = button
        self.info = QLabel()
        self.info.setWordWrap(True)
        layout.addWidget(self.info)
        self.tool = QComboBox()
        self.tool.setAccessibleName("CAD operation")
        for name in solid.TOOLS:
            self.tool.addItem(icon("cad_" + name), name)
        layout.addWidget(self.tool)
        self.mode = QComboBox()
        self.mode.setAccessibleName("Boolean operation")
        layout.addWidget(self.mode)
        self.hint = QLabel()
        self.hint.setWordWrap(True)
        layout.addWidget(self.hint)
        self.form = QFormLayout()
        layout.addLayout(self.form)
        self.apply = QPushButton()
        self.apply.clicked.connect(self.commit)
        self.cancel = QPushButton("Cancel edit")
        self.cancel.clicked.connect(lambda: self.configure())
        layout.addWidget(self.apply)
        layout.addWidget(self.cancel)
        layout.addStretch()
        self.tool.activated.connect(lambda _: self.choose(self.tool.currentText()))
        self.refresh()

    def part(self):
        doc = self.window.session.document()
        return solid.model(doc.mesh) if doc else None

    def choose(self, tool):
        self.show()
        self.raise_()
        creating = self.index is None and self.mode.currentText() == "New"
        self.tool.setCurrentText(tool)
        self.configure()
        if creating and tool in solid.PROFILES:
            self.mode.setCurrentText("New")
        self.refresh()
        faces = ("Extrude", "Shell", "Draft")
        if tool in (*faces, "Fillet", "Chamfer", "VariableFillet") and self.part():
            self.window.set_pick_mode("faces" if tool in faces else "edges")

    def refresh(self):
        doc = self.window.session.document()
        key = (
            (doc.name, id(doc.mesh), tuple(self.window.session.documents))
            if doc
            else ()
        )
        self.holes.setEnabled(bool(doc))
        if self.current != key:
            self.current = key
            self.tree.clear()
            self.convert.setVisible(
                bool(
                    doc
                    and not self.part()
                    and doc.source
                    and Path(doc.source).suffix.lower() in (".step", ".stp")
                )
            )
            part = self.part()
            self.summary.setText(
                part.summary
                if part
                else "Start with a primitive or import a STEP or BREP solid."
            )
            if part:
                for i, f in enumerate(part.features):
                    label = f"{i + 1}   {f['tool']}   {f['mode']}"
                    if f.get("suppressed"):
                        label += "  (off)"
                    if part.marker is not None and i >= part.marker:
                        label += "  (rolled back)"
                    item = QListWidgetItem(icon("cad_" + f["tool"]), label, self.tree)
                    item.setToolTip(str(f["parameters"]))
                self.tree.setCurrentRow(self.tree.count() - 1)
            self.configure()
        if doc and self.index is None:
            for field, kind in (("edges", "edges"), ("face", "faces")):
                ids = sorted(doc.selection[kind])
                if field in self.fields and ids:
                    if field == "edges":
                        self.fields[field].setText(",".join(map(str, ids)))
                    else:
                        self.fields[field].setValue(ids[-1])

    def configure(self, index=None):
        self.index = index
        part = self.part()
        feature = part.features[index] if index is not None else None
        # A recovered pattern is offered only while it is edited.
        while self.tool.count() > len(solid.TOOLS):
            self.tool.removeItem(self.tool.count() - 1)
        if feature:
            if feature["tool"] in solid.PATTERNS:
                self.tool.addItem(icon("cad_" + feature["tool"]), feature["tool"])
            self.tool.setCurrentText(feature["tool"])
        tool = self.tool.currentText()
        primitive = tool in solid.PROFILES or tool == "Combine"
        self.mode.clear()
        if primitive:
            self.mode.addItems(
                solid.MODES[1:]
                if tool == "Combine"
                else solid.MODES if part else ["New"]
            )
            if feature:
                self.mode.setCurrentText(feature["mode"])
                self.mode.setEnabled(feature["mode"] != "New")
                if feature["mode"] != "New" and tool != "Combine":
                    self.mode.removeItem(0)
            else:
                self.mode.setEnabled(True)
                self.mode.setCurrentText("Union" if part else "New")
        self.mode.setVisible(primitive)
        self.cancel.setVisible(bool(feature))
        self.apply.setText(
            f"Update feature {index + 1}" if feature else f"Apply {tool.lower()}"
        )
        available = find_spec("cadquery") is not None
        self.apply.setEnabled(available and bool(part or tool in solid.PROFILES))
        hint = HINTS.get(tool, "Lengths in mm and angles in degrees.")
        if tool in solid.CAPABILITY:
            hint = solid.CAPABILITY[tool]
        if not available:
            hint = "Install the CAD extra and restart: pip install 'meshioplusplus-gui[cad]'"
        elif not primitive and not part:
            hint = "First create a solid or use CAD → Import to edit a STEP file."
        self.hint.setText(hint)
        while self.form.rowCount():
            self.form.removeRow(0)
        self.fields = {}
        values = feature["parameters"] if feature else {}
        for key, default in {**solid.TOOLS, **solid.PATTERNS}[tool].items():
            value = values.get(key, default)
            if key == "source":
                widget = QComboBox()
                if value:
                    widget.addItem(value)
                for doc in self.window.session.documents.values():
                    if (
                        doc.name != value
                        and solid.model(doc.mesh)
                        and solid.model(doc.mesh) is not part
                    ):
                        widget.addItem(doc.name)
                if not widget.count():
                    self.hint.setText("Open or create another solid before combining.")
                    self.apply.setEnabled(False)
            elif isinstance(default, tuple):
                widget = QComboBox()
                widget.addItems(default)
                widget.setCurrentText(values.get(key, default[0]))
            elif isinstance(default, str):
                widget = QLineEdit(value)
            else:
                widget = QSpinBox() if isinstance(default, int) else QDoubleSpinBox()
                if isinstance(widget, QDoubleSpinBox):
                    widget.setDecimals(5)
                widget.setRange(-100000000, 100000000)
                widget.setValue(value)
            self.fields[key] = widget
            self.form.addRow(key.title(), widget)
            if key == "profile":
                draw = QPushButton("Draw profile…")
                draw.clicked.connect(self.draw)
                self.form.addRow(draw)

    def draw(self):
        from .profile_dialog import ProfileDialog

        field = self.fields["profile"]
        dialog = ProfileDialog(field.text(), self.tool.currentText() == "Revolve", self)
        if dialog.exec():
            field.setText(dialog.text())

    def commit(self):
        tool = self.tool.currentText()
        values = {}
        for key, widget in self.fields.items():
            if isinstance(widget, QComboBox):
                values[key] = widget.currentText()
            elif isinstance(widget, QLineEdit):
                values[key] = widget.text()
            else:
                values[key] = widget.value()
        mode = self.mode.currentText() if self.mode.count() else "Edit"
        code = call_text(
            "session",
            "cad_feature",
            tool,
            mode=mode,
            index=self.index,
            document=self.window.session.active,
            **values,
        )
        if mode == "New" and self.window.session.active and self.index is None:
            code += "\nsession.show_layers(isolate=True)"
        self.window.run_command(code, True, then=self.window._reset_camera)

    def edit(self):
        if self.tree.currentRow() >= 0:
            self.configure(self.tree.currentRow())

    def history(self, action):
        row = self.tree.currentRow()
        if action == "edit":
            self.edit()
        elif row >= 0:
            self.window.run_command(
                call_text(
                    "session",
                    "cad_history",
                    row,
                    action,
                    document=self.window.session.active,
                ),
                True,
            )

    def marker(self, action):
        """History marker, contribution highlight and dependency-safe delete."""
        row = self.tree.currentRow()
        doc = self.window.session.active
        if action == "forward":
            self.window.run_command(
                call_text("session", "cad_rollback", None, document=doc), True
            )
        elif row < 0:
            self.info.setText("Select a feature first")
        elif action == "cad_dependents":
            found = self.window.session.cad_dependents(row, document=doc)
            self.info.setText(
                "Read by: "
                + (
                    ", ".join(f"{d['index'] + 1} {d['tool']}" for d in found)
                    or "nothing"
                )
            )
        elif action == "cad_rollback":
            self.window.run_command(
                call_text("session", "cad_rollback", row + 1, document=doc), True
            )
        elif action == "cascade":
            self.window.run_command(
                call_text("session", "cad_delete", row, True, document=doc), True
            )
        else:
            self.window.run_command(
                call_text("session", "cad_highlight", row, document=doc), True
            )

    def new_part(self):
        self.choose("Box")
        self.mode.setCurrentText("New")

    def edit_source(self):
        doc = self.window.session.document()
        self.window.run_command(
            call_text("session", "open_cad", doc.source, name=doc.name + "-part")
            + "\n"
            + "session.show_layers(isolate=True)",
            True,
            then=self.window._reset_camera,
        )

    def recover_holes(self):
        """List the patterns of the active document and open the chosen one."""
        from .. import hole_patterns

        doc = self.window.session.document()
        if doc is None:
            return
        try:
            _, report = hole_patterns.recognise(doc.mesh)
        except (ValueError, NotImplementedError) as exc:
            QMessageBox.information(self, "Recover hole pattern", str(exc))
            return
        choices = {}
        for i, p in enumerate(report["patterns"]):
            for kind in ("grid", "circle"):
                if p[kind]:
                    text = f"{i + 1}: {kind}, {len(p['members'])} holes, diameter {p['diameter']:.5g}"
                    choices[text] = (i, kind)
        if not choices:
            QMessageBox.information(
                self,
                "Recover hole pattern",
                f"{len(report['holes'])} hole(s) found, but no grid or bolt circle.",
            )
            return
        text, ok = QInputDialog.getItem(
            self, "Recover hole pattern", "Pattern", list(choices), 0, False
        )
        if ok:
            index, kind = choices[text]
            self.window.run_command(
                call_text(
                    "session",
                    "recover_hole_pattern",
                    index,
                    model=kind,
                    document=doc.name,
                )
                + "\nsession.show_layers(isolate=True)",
                True,
                then=self.window._reset_camera,
            )

    def open_model(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import editable CAD",
            "",
            "CAD models (*.step *.stp *.brep *.mppcad *.STEP *.STP *.BREP)",
        )
        if path:
            self.show()
            self.window.run_command(
                call_text("session", "open_cad", path),
                True,
                then=self.window._reset_camera,
            )

    def save_model(self):
        path, selected = QFileDialog.getSaveFileName(
            self,
            "Save CAD model",
            self.window.session.active,
            "Editable model (*.mppcad);;STEP (*.step *.stp);;BREP (*.brep)",
        )
        if path:
            if not Path(path).suffix:
                path += selected.split("*")[1].split()[0].rstrip(")")
            self.window.run_command(call_text("session", "save", path), True)
