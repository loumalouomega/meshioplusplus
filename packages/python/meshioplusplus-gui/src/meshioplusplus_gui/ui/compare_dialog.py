"""Choose two documents (or two steps of one series) and a field to compare."""

from __future__ import annotations

from typing import Optional

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QSpinBox,
    QWidget,
)

from .. import results_display as rd
from ..session import call_text

_CURRENT = -1


class CompareDialog(QDialog):
    """A against reference B: :meth:`commands` gives the logged
    :meth:`Session.compare` lines; :attr:`side_by_side` asks the window to
    show A, B and the differences in split panes."""

    def __init__(self, session, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Compare results")
        self.session = session
        names = list(session.documents)
        active = session.active or (names[0] if names else None)
        form = QFormLayout(self)
        self.a_box, self.a_step = self._document_row(form, "A (result):", active)
        reference = next((n for n in names if n != active), active)
        self.b_box, self.b_step = self._document_row(form, "B (reference):", reference)
        self.field_box = QComboBox()
        self.field_box.setAccessibleName("Field to compare")
        self.field_box.currentIndexChanged.connect(self._fill_components)
        form.addRow("Field:", self.field_box)
        self.component_box = QComboBox()
        self.component_box.setAccessibleName("Component to compare")
        form.addRow("Component:", self.component_box)
        self.relative_cb = QCheckBox("Also add the relative difference |A − B| / |B|")
        self.relative_cb.setChecked(True)
        form.addRow("", self.relative_cb)
        self.side_cb = QCheckBox("Show A, B and the differences side by side")
        self.side_cb.setChecked(True)
        form.addRow("", self.side_cb)
        self.note = QLabel(
            "Matching meshes are compared entity by entity; otherwise A is "
            "interpolated onto B (node fields)."
        )
        self.note.setWordWrap(True)
        form.addRow(self.note)
        self.buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        self.buttons.button(QDialogButtonBox.Ok).setText("Compare")
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        form.addRow(self.buttons)
        for box in (self.a_box, self.b_box):
            box.currentIndexChanged.connect(self._documents_changed)
        self._documents_changed()

    # -- rows -------------------------------------------------------------------
    def _document_row(self, form, label: str, current: Optional[str]):
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        box = QComboBox()
        box.addItems(list(self.session.documents))
        if current is not None:
            box.setCurrentText(current)
        step = QSpinBox()
        step.setMinimum(_CURRENT)
        step.setSpecialValueText("current step")
        step.setValue(_CURRENT)
        step.setPrefix("step ")
        layout.addWidget(box, 1)
        layout.addWidget(step)
        form.addRow(label, row)
        return box, step

    def _documents_changed(self) -> None:
        for box, step in ((self.a_box, self.a_step), (self.b_box, self.b_step)):
            doc = self.session.documents.get(box.currentText())
            series = doc is not None and doc.series is not None
            step.setEnabled(series)
            step.setMaximum(len(doc.series) - 1 if series else _CURRENT)
            if not series:
                step.setValue(_CURRENT)
        current = self.field_box.currentData()
        self.field_box.blockSignals(True)
        self.field_box.clear()
        a = self.session.documents.get(self.a_box.currentText())
        b = self.session.documents.get(self.b_box.currentText())
        if a is not None and b is not None:
            common = [n for n in a.field_names() if n in set(b.field_names())]
            for name in common:
                self.field_box.addItem(name, name)
            if current in common:
                self.field_box.setCurrentIndex(self.field_box.findData(current))
            elif a.view.color_by in common:
                self.field_box.setCurrentIndex(self.field_box.findData(a.view.color_by))
        self.field_box.blockSignals(False)
        self._fill_components()
        self.buttons.button(QDialogButtonBox.Ok).setEnabled(self.field_box.count() > 0)

    def _fill_components(self) -> None:
        self.component_box.clear()
        doc = self.session.documents.get(self.a_box.currentText())
        field = self.field_box.currentData()
        options = []
        if doc is not None and field:
            n_comp = rd.field_components(doc.mesh, field)
            options = rd.component_options(n_comp)
            self.component_box.addItem("(whole field)" if options else "", None)
        for name in options:
            self.component_box.addItem(rd.component_label(name), name)
        self.component_box.setEnabled(bool(options))
        if options and doc.view.color_by == field and doc.view.component in options:
            self.component_box.setCurrentIndex(
                self.component_box.findData(doc.view.component)
            )

    # -- result -----------------------------------------------------------------
    @property
    def side_by_side(self) -> bool:
        return self.side_cb.isChecked()

    def commands(self) -> list[str]:
        """The :meth:`Session.compare` lines for the choices made."""
        field = self.field_box.currentData()
        if not field:
            return []
        kwargs = {}
        component = self.component_box.currentData()
        if component is not None:
            kwargs["component"] = component
        for key, spin in (("step_a", self.a_step), ("step_b", self.b_step)):
            if spin.isEnabled() and spin.value() != _CURRENT:
                kwargs[key] = spin.value()
        args = (self.a_box.currentText(), self.b_box.currentText(), field)
        lines = [call_text("session", "compare", *args, **kwargs)]
        if self.relative_cb.isChecked():
            lines.append(
                call_text("session", "compare", *args, mode="relative", **kwargs)
            )
        return lines
