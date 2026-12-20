"""Resolve field units after import without changing source assets."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QTabWidget,
    QWidget,
)

from ..field_units import describe


class FieldUnitsDialog(QDialog):
    def __init__(self, doc, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.setWindowTitle(f"Field units and axes — {doc.name}")
        form = QFormLayout(self)
        form.addRow(
            QLabel(
                "Blank inherits file metadata. Use MPa, mm, K, degC, degF or delta_degC for increments."
            )
        )
        tabs = QTabWidget()
        form.addRow(tabs)
        self.rows = {}
        for assoc, arrays in (
            ("point", doc.mesh.point_data),
            ("cell", doc.mesh.cell_data),
        ):
            page = QWidget()
            fields = QFormLayout(page)
            for name in sorted(arrays):
                key = f"{assoc}:{name}"
                inherited = describe(doc.mesh, key)
                current = doc.field_units.get(key, {})
                unit = QLineEdit(current.get("unit") or "")
                unit.setPlaceholderText(inherited["unit"] or inherited["quantity"])
                unit.setAccessibleName(key + " unit")
                axes = QLineEdit()
                axes.setPlaceholderText("Local X, Y, Z axes in world coordinates")
                axes.setAccessibleName(key + " axes")
                if "basis" in current:
                    axes.setText(
                        ", ".join(
                            " ".join(map(str, v))
                            for v in np.asarray(current["basis"]).T
                        )
                    )
                fields.addRow(name, unit)
                fields.addRow("Axes", axes)
                self.rows[key] = (unit, axes)
            from PySide6.QtWidgets import QScrollArea

            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setWidget(page)
            tabs.addTab(scroll, assoc.title())
        self.error = QLabel()
        form.addRow(self.error)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)
        self.resize(620, 450)

    def accept(self):
        definitions = {}
        for key, (unit, axes) in self.rows.items():
            options = {}
            try:
                if unit.text().strip():
                    options["unit"] = unit.text().strip()
                if axes.text().strip():
                    options["basis"] = np.asarray(
                        [x.split() for x in axes.text().split(",")], float
                    ).T.tolist()
                if options:
                    describe(self.doc.mesh, key, **options)
                    definitions[key] = options
            except ValueError as exc:
                self.error.setText(f"{key} — {exc}")
                return
        self.definitions = definitions
        super().accept()
