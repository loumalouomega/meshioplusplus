"""Forms generated from :mod:`..operations` specs.

:class:`ParamForm` turns a list of :class:`~..operations.ParamSpec` into
widgets and back into values; :class:`OperationDialog` is the searchable list
of every operation with its form; :class:`CommandDialog` is one form for a
fixed command (the CAD menu). Neither runs anything: they return the
``session.*`` line to run, so the window logs it like any other command.
"""

from __future__ import annotations

from typing import Optional

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from ..operations import OpSpec, ParamSpec, catalogue
from ..session import call_text


def _text(value) -> str:
    return "" if value is None else repr(value) if not isinstance(value, str) else value


class ParamForm(QWidget):
    """Widgets for a list of parameters, with their defaults filled in."""

    def __init__(self, params: list, parent=None):
        super().__init__(parent)
        self.params = list(params)
        self.widgets: dict = {}
        layout = QFormLayout(self)
        layout.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        for p in self.params:
            widget = self._widget(p)
            widget.setToolTip(p.help)
            label = QLabel(p.name + (" *" if p.required else ""))
            label.setToolTip(p.help)
            layout.addRow(label, widget)
            self.widgets[p.name] = widget

    @staticmethod
    def _widget(p: ParamSpec):
        if p.kind == "bool":
            box = QCheckBox()
            box.setChecked(bool(p.default))
            return box
        if p.kind in ("choice", "suggest"):
            # "suggest": the choices are hints; any text can be typed.
            box = QComboBox()
            box.setEditable(p.kind == "suggest")
            box.addItems(list(p.choices))
            if p.default in p.choices or (p.kind == "suggest" and p.default):
                box.setCurrentText(str(p.default))
            return box
        edit = QLineEdit(_text(p.default))
        if p.required:
            edit.setPlaceholderText("required")
        elif p.default is None:
            edit.setPlaceholderText("None")
        return edit

    def set_value(self, name: str, value) -> None:
        widget = self.widgets[name]
        if isinstance(widget, QCheckBox):
            widget.setChecked(bool(value))
        elif isinstance(widget, QComboBox):
            widget.setCurrentText(str(value))
        else:
            widget.setText(_text(value))

    def values(self) -> dict:
        """Every parameter's value; raises ``ValueError`` naming a bad field."""
        out = {}
        for p in self.params:
            widget = self.widgets[p.name]
            if isinstance(widget, QCheckBox):
                out[p.name] = widget.isChecked()
            elif isinstance(widget, QComboBox):
                out[p.name] = widget.currentText()
            else:
                try:
                    out[p.name] = p.parse(widget.text())
                except (ValueError, SyntaxError) as exc:
                    raise ValueError(f"{p.name}: {exc}") from None
        return out


def _scroll(widget: QWidget) -> QScrollArea:
    area = QScrollArea()
    area.setWidgetResizable(True)
    area.setWidget(widget)
    return area


class OperationDialog(QDialog):
    """Pick any operation of the catalogue, fill its form, get the command."""

    def __init__(self, parent=None, initial: Optional[str] = None):
        super().__init__(parent)
        self.setWindowTitle("Run operation")
        self.resize(820, 560)
        self.specs = catalogue()
        self.command: Optional[str] = None
        self.form: Optional[ParamForm] = None

        self.search = QLineEdit()
        self.search.setPlaceholderText("Search operations...")
        self.search.textChanged.connect(self._filter)
        self.list = QListWidget()
        self.list.addItems(list(self.specs))
        self.list.currentTextChanged.connect(self._show)
        left = QVBoxLayout()
        left.addWidget(self.search)
        left.addWidget(self.list)

        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.as_new = QLineEdit()
        self.as_new.setPlaceholderText("replace the document (undoable)")
        self.form_area = QVBoxLayout()
        right = QVBoxLayout()
        right.addWidget(self.summary)
        right.addLayout(self.form_area, 1)
        new_row = QFormLayout()
        new_row.addRow("Result as new document", self.as_new)
        right.addLayout(new_row)
        self.report = QCheckBox("Show the operation's report")
        self.report.setChecked(True)
        right.addWidget(self.report)

        body = QHBoxLayout()
        body.addLayout(left, 1)
        body.addLayout(right, 2)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        outer = QVBoxLayout(self)
        outer.addLayout(body)
        outer.addWidget(buttons)
        if initial in self.specs:
            self.list.setCurrentRow(list(self.specs).index(initial))
        elif self.specs:
            self.list.setCurrentRow(0)

    def _filter(self, text: str) -> None:
        text = text.lower()
        for i in range(self.list.count()):
            item = self.list.item(i)
            spec = self.specs[item.text()]
            item.setHidden(text not in item.text() and text not in spec.summary.lower())

    def _show(self, name: str) -> None:
        while self.form_area.count():
            old = self.form_area.takeAt(0).widget()
            if old is not None:
                old.deleteLater()
        if not name:
            self.form = None
            return
        spec = self.specs[name]
        self.summary.setText(f"<b>{name}</b> -- {spec.summary}")
        self.report.setEnabled(spec.has_report)
        self.form = ParamForm(spec.params)
        self.form_area.addWidget(_scroll(self.form))

    def current_spec(self) -> Optional[OpSpec]:
        item = self.list.currentItem()
        return None if item is None else self.specs[item.text()]

    def build_command(self) -> str:
        spec = self.current_spec()
        if spec is None or self.form is None:
            raise ValueError("choose an operation")
        values = spec.non_default(self.form.values())
        args = [values.pop(p.name) for p in spec.params if p.required]
        if self.as_new.text().strip():
            values["as_new"] = self.as_new.text().strip()
        if spec.has_report and self.report.isChecked():
            values["return_report"] = True
        return call_text("session", "apply", spec.name, *args, **values)

    def accept(self) -> None:
        try:
            self.command = self.build_command()
        except ValueError as exc:
            QMessageBox.warning(self, "Run operation", str(exc))
            return
        super().accept()


class CommandDialog(QDialog):
    """One form for a ``session.<method>`` command (the CAD menu)."""

    def __init__(
        self, title: str, method: str, spec: OpSpec, note: str = "", parent=None
    ):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(560, 520)
        self.method, self.spec = method, spec
        self.command: Optional[str] = None
        self.form = ParamForm(spec.params)
        layout = QVBoxLayout(self)
        if note:
            label = QLabel(note)
            label.setWordWrap(True)
            label.setTextFormat(Qt.RichText)
            layout.addWidget(label)
        layout.addWidget(_scroll(self.form), 1)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def build_command(self) -> str:
        values = self.spec.non_default(self.form.values())
        args = [values.pop(p.name) for p in self.spec.params if p.required]
        return call_text("session", self.method, *args, **values)

    def accept(self) -> None:
        try:
            self.command = self.build_command()
        except ValueError as exc:
            QMessageBox.warning(self, self.windowTitle(), str(exc))
            return
        super().accept()
