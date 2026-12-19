"""Virtual node and element table. All operations share the source row mapping."""

from __future__ import annotations

import csv
from io import StringIO
from pathlib import Path

import numpy as np
from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QApplication, QTableView


class EntityModel(QAbstractTableModel):
    def __init__(self, parent):
        super().__init__(parent)
        self.rows = None
        self.keys = []
        self.order = np.array([], dtype=int)
        self.sort_key = "index"
        self.descending = False

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.order)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.keys)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if role == Qt.DisplayRole:
            if orientation == Qt.Vertical:
                return section + 1
            return self.keys[section]

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        row = int(self.order[index.row()])
        if role == Qt.UserRole:
            return row
        if role not in (Qt.DisplayRole, Qt.ToolTipRole, Qt.TextAlignmentRole):
            return None
        key = self.keys[index.column()]
        if role == Qt.TextAlignmentRole:
            if key not in ("type", "connectivity"):
                return Qt.AlignRight | Qt.AlignVCenter
            return None
        value = self.rows.value(row, key)
        if role == Qt.DisplayRole and isinstance(value, float):
            return f"{value:.7g}"
        return str(value)

    def load(self, rows):
        self.beginResetModel()
        self.rows = rows
        self.keys = list(rows.columns) if rows is not None else []
        self.order = np.arange(len(rows) if rows is not None else 0)
        if self.sort_key not in self.keys:
            self.sort_key = "index"
        self.endResetModel()

    def sort(self, column, order=Qt.AscendingOrder):
        if 0 <= column < len(self.keys):
            self.sort_key = self.keys[column]
            self.descending = order == Qt.DescendingOrder
            self._apply(self.order)

    def _apply(self, indices):
        key = self.sort_key
        values = self.rows.columns[key]
        if key == "index":
            indices = (
                indices
                if len(indices) < 2 or np.all(indices[1:] >= indices[:-1])
                else np.sort(indices)
            )
            if self.descending:
                indices = indices[::-1]
        elif values is None:
            indices = np.array(
                sorted(
                    indices,
                    key=lambda i: self.rows.value(i, key),
                    reverse=self.descending,
                ),
                dtype=int,
            )
        else:
            missing = (
                np.isnan(values[indices])
                if values.dtype.kind == "f"
                else np.zeros(len(indices), dtype=bool)
            )
            valid = indices[~missing]
            perm = np.argsort(values[valid], kind="stable")
            indices = np.concatenate(
                (valid[perm[::-1] if self.descending else perm], indices[missing])
            )
        self.beginResetModel()
        self.order = indices
        self.endResetModel()

    def filter_rows(self, needle, key, lower, upper, subset=None):
        mask = np.ones(len(self.rows), dtype=bool)
        if subset is not None:
            mask[:] = False
            subset = np.asarray(subset, dtype=int)
            mask[subset[(subset >= 0) & (subset < len(mask))]] = True
        if key and (lower or upper):
            values = self.rows.columns[key]
            lo = float(lower) if lower else -np.inf
            hi = float(upper) if upper else np.inf
            if not lo <= hi:
                raise ValueError("Minimum must be at most the maximum.")
            mask &= (values >= lo) & (values <= hi)
        indices = np.flatnonzero(mask)
        if needle:
            text = needle.casefold()
            indices = np.array(
                [
                    i
                    for i in indices
                    if any(
                        text in str(self.rows.value(i, k)).casefold() for k in self.keys
                    )
                ],
                dtype=int,
            )
        self._apply(indices)

    def records(self, indices):
        yield self.keys
        for i in indices:
            yield [self.rows.value(i, k) for k in self.keys]

    def export(self, path, indices):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix.lower() == ".xlsx":
            self._excel(path, indices)
        else:
            with path.open("w", encoding="utf-8", newline="") as stream:
                csv.writer(stream).writerows(self.records(indices))
        return path

    def _excel(self, path, indices):
        from openpyxl import Workbook
        from openpyxl.cell import WriteOnlyCell

        if len(indices) > 1048575 or len(self.keys) > 16384:
            raise ValueError(
                "This table exceeds the Excel sheet limit. Use CSV or filter the rows."
            )
        workbook = Workbook(write_only=True)
        sheet = workbook.create_sheet("Entities")
        sheet.freeze_panes = "B2"
        for record in self.records(indices):
            cells = []
            for value in record:
                if isinstance(value, list) or (
                    isinstance(value, int) and abs(value) >= 10**15
                ):
                    value = str(value)
                if isinstance(value, str):
                    cell = WriteOnlyCell(sheet, value=value)
                    cell.data_type = "s"
                    value = cell
                cells.append(value)
            sheet.append(cells)
        workbook.save(path)


class EntityView(QTableView):
    def __init__(self, parent):
        super().__init__(parent)
        self.setModel(EntityModel(self))
        self.setAccessibleName("Mesh entities")
        self.setSelectionBehavior(QTableView.SelectRows)
        self.setSelectionMode(QTableView.ExtendedSelection)
        self.setAlternatingRowColors(True)
        self.verticalHeader().hide()
        self.verticalHeader().setDefaultSectionSize(24)
        self.horizontalHeader().setDefaultSectionSize(115)
        self.horizontalHeader().setSortIndicator(0, Qt.AscendingOrder)
        self.setSortingEnabled(True)
        self.setToolTip(
            "Click to mark an entity. Press Enter or double-click to frame it. Ctrl+C copies selected rows."
        )

    def rowCount(self):
        return self.model().rowCount()

    def selected_indices(self):
        rows = sorted(index.row() for index in self.selectionModel().selectedRows())
        return self.model().order[rows]

    def copy_rows(self):
        indices = self.selected_indices()
        if len(indices):
            stream = StringIO()
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(
                self.model().records(indices)
            )
            QApplication.clipboard().setText(stream.getvalue())

    def keyPressEvent(self, event):
        if (
            event.key() in (Qt.Key_Return, Qt.Key_Enter)
            and self.currentIndex().isValid()
        ):
            self.doubleClicked.emit(self.currentIndex())
        elif event.matches(QKeySequence.Copy):
            self.copy_rows()
        else:
            super().keyPressEvent(event)
