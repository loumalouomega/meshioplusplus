"""Per-part statistics of a result field: one row per region, block, cell
type or material, with where the minimum and maximum are."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import results_display as rd
from ..session import call_text

_HEADERS = ("Part", "Count", "Min", "at", "Max", "at", "Mean", "Sum")
_GROUP_TEXT = {
    "region": "Regions",
    "block": "Blocks",
    "cell_type": "Cell types",
    "material": "Materials",
}


class ResultsTableDock(QDockWidget):
    """Reads :meth:`Session.results_table` for the active document; the CSV
    export and a double-click (find the maximum) go through ``command`` so
    the window logs them."""

    #: One line of session code for the window to run and log.
    command = Signal(str)

    def __init__(self, parent=None):
        super().__init__("Results table", parent)
        self.setObjectName("results_table_dock")
        self._session = None
        self._updating = False
        self.rows: list[dict] = []
        body = QWidget()
        layout = QVBoxLayout(body)
        top = QHBoxLayout()
        self.field_box = QComboBox()
        self.field_box.setAccessibleName("Field to tabulate")
        self.component_box = QComboBox()
        self.component_box.setAccessibleName("Component to tabulate")
        self.group_box = QComboBox()
        self.group_box.setAccessibleName("Group rows by")
        for mode in rd.PART_MODES:
            self.group_box.addItem(_GROUP_TEXT.get(mode, mode), mode)
        for box in (self.field_box, self.component_box, self.group_box):
            box.currentIndexChanged.connect(self._changed)
            top.addWidget(box)
        layout.addLayout(top)
        self.table = QTableWidget(0, len(_HEADERS))
        self.table.setHorizontalHeaderLabels(_HEADERS)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.cellDoubleClicked.connect(self._find_max)
        self.table.setToolTip("Double-click a row to find its maximum")
        layout.addWidget(self.table, 1)
        self.note = QLabel()
        self.note.setWordWrap(True)
        layout.addWidget(self.note)
        buttons = QHBoxLayout()
        self.copy_button = QPushButton("Copy")
        self.copy_button.clicked.connect(self.copy)
        self.csv_button = QPushButton("CSV...")
        self.csv_button.clicked.connect(self._export)
        buttons.addStretch(1)
        buttons.addWidget(self.copy_button)
        buttons.addWidget(self.csv_button)
        layout.addLayout(buttons)
        self.setWidget(body)

    # -- state ---------------------------------------------------------------
    def _choice(self):
        field = self.field_box.currentData()
        component = self.component_box.currentData()
        group = self.group_box.currentData() or "region"
        return field, component, group

    def refresh(self, session) -> None:
        """Re-read the fields of the active document, keeping the choice."""
        self._session = session
        doc = session.document()
        field, component, _ = self._choice()
        self._updating = True
        try:
            self.field_box.clear()
            options = [] if doc is None else session.color_options(doc.name)
            fields = [o for o in options if not rd.is_part(o)]
            for name in fields:
                self.field_box.addItem(name, name)
            if field not in fields and doc is not None:
                field = doc.view.color_by if doc.view.color_by in fields else None
                component = doc.view.component
            if field is None and fields:
                field = fields[0]
            if field is not None:
                self.field_box.setCurrentIndex(self.field_box.findData(field))
            self._fill_components(doc, field, component)
        finally:
            self._updating = False
        self._recompute()

    def _fill_components(self, doc, field, component) -> None:
        self.component_box.clear()
        options = []
        if doc is not None and field:
            n_comp = rd.field_components(doc.mesh, field)
            options = rd.component_options(n_comp)
        for name in options:
            self.component_box.addItem(rd.component_label(name), name)
        self.component_box.setEnabled(bool(options))
        if options:
            if component not in options:
                component = rd.default_component(n_comp) or "magnitude"
            self.component_box.setCurrentIndex(self.component_box.findData(component))

    def _changed(self) -> None:
        if self._updating or self._session is None:
            return
        if self.sender() is self.field_box:
            self._updating = True
            try:
                self._fill_components(
                    self._session.document(), self.field_box.currentData(), None
                )
            finally:
                self._updating = False
        self._recompute()

    def _recompute(self) -> None:
        self.rows = []
        self.table.setRowCount(0)
        field, component, group = self._choice()
        enabled = bool(field)
        self.copy_button.setEnabled(enabled)
        self.csv_button.setEnabled(enabled)
        if self._session is None or not field:
            self.note.setText("No node or cell field to tabulate.")
            return
        try:
            self.rows = self._session.results_table(field, component, group)
        except Exception as exc:  # e.g. a step without the field
            self.note.setText(str(exc))
            return
        entity = self.rows[0]["entity"] if self.rows else "cell"
        shared = (
            " A node shared by two parts counts in both." if entity == "node" else ""
        )
        self.note.setText(
            f"{rd.display_array_name(field, component)} per "
            f"{_GROUP_TEXT.get(group, group).lower()[:-1]}; IDs are {entity} IDs."
            + shared
        )
        self.table.setRowCount(len(self.rows))
        for r, row in enumerate(self.rows):
            cells = (
                row["group"],
                str(row["count"]),
                rd.format_value(row["min"]),
                str(row["min_id"]),
                rd.format_value(row["max"]),
                str(row["max_id"]),
                rd.format_value(row["mean"]),
                rd.format_value(row["sum"]),
            )
            for c, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if c:
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(r, c, item)

    # -- actions ---------------------------------------------------------------
    def text(self) -> str:
        """The table as tab-separated text (what *Copy* puts on the clipboard)."""
        lines = ["\t".join(("entity", *rd.TABLE_COLUMNS))]
        for row in self.rows:
            lines.append(
                "\t".join(
                    str(v) for v in (row["entity"], *(row[c] for c in rd.TABLE_COLUMNS))
                )
            )
        return "\n".join(lines)

    def copy(self) -> None:
        QApplication.clipboard().setText(self.text())

    def _export(self) -> None:
        field, component, group = self._choice()
        if not field:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export results table", "results_table.csv", "CSV (*.csv)"
        )
        if path:
            self.command.emit(
                call_text(
                    "session",
                    "results_table",
                    field,
                    component,
                    group,
                    path=path,
                )
            )

    def _find_max(self, row: int, _column: int = 0) -> None:
        if 0 <= row < len(self.rows):
            hit = self.rows[row]
            self.command.emit(
                call_text("session", "find", hit["entity"], hit["max_id"])
            )
