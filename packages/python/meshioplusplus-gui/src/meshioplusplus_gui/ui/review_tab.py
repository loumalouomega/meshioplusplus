"""Portable review pins in Studies and Reports."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QComboBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import review


class ReviewTab(QWidget):
    def __init__(self, session, window):
        super().__init__()
        self.session = session
        self.window = window
        self.rows = []
        self.images = []
        layout = QVBoxLayout(self)
        form = QFormLayout()
        layout.addLayout(form)

        def field(name, example):
            line = QLineEdit()
            line.setAccessibleName(name)
            line.setPlaceholderText(example)
            form.addRow(name, line)
            return line

        self.item = field("Displayed ID", "Node or cell of the active colour field")
        self.lower = field("Minimum", "Optional")
        self.upper = field("Maximum", "Optional")
        self.unit = field("Unit", "K")
        self.note = field("Discussion", "Reason or review note")
        self.disposition = QComboBox()
        self.disposition.setAccessibleName("Reviewer disposition")
        self.disposition.addItems(review.DISPOSITIONS)
        form.addRow("Disposition", self.disposition)
        self.list = QListWidget()
        self.list.setAccessibleName("Review pins")
        self.list.currentRowChanged.connect(self.select)
        self.image = QLabel()
        self.image.setAccessibleName("Original frame")
        panels = QHBoxLayout()
        panels.addWidget(self.list)
        panels.addWidget(self.image)
        layout.addLayout(panels)
        for group in (
            (
                ("Pin active result", self.pin_result),
                ("Update decision", self.decide),
                ("Jump to frame", self.jump),
            ),
            (
                ("Compare active case", self.compare),
                ("Save review…", self.save),
                ("Open review…", self.load),
            ),
        ):
            line = QHBoxLayout()
            for title, action in group:
                button = QPushButton(title)
                button.clicked.connect(lambda checked=False, fn=action: self.run(fn))
                line.addWidget(button)
            layout.addLayout(line)
        self.status = QLabel("Colour by a result field and enter at least one bound.")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def run(self, fn):
        try:
            return fn()
        except (
            ValueError,
            TypeError,
            RuntimeError,
            KeyError,
            IndexError,
            OSError,
        ) as exc:
            self.status.setText(str(exc))

    def camera(self):
        scene = getattr(self.window, "scene", None)
        return scene.camera_state() if scene is not None else {}

    def add(self, row):
        image = review.evidence(self.session, row)
        self.rows.append(row)
        self.images.append(image)
        self.refresh(len(self.rows) - 1)
        return row

    def pin_result(self):
        doc = self.session.document()
        if not doc or not (doc.view.color_by or "").startswith(("point:", "cell:")):
            raise ValueError("Colour the active model by a point or cell field first")

        def limit(line):
            return float(line.text()) if line.text().strip() else None

        field = doc.view.color_by
        return self.add(
            review.pin(
                doc,
                field,
                "node" if field.startswith("point:") else "cell",
                int(self.item.text()),
                limit(self.lower),
                limit(self.upper),
                self.unit.text(),
                self.note.text(),
                self.camera(),
                doc.view.component,
            )
        )

    def pin_event(self, result, occurrence, limit):
        return self.add(
            review.event_pin(
                self.session.document(),
                result,
                occurrence,
                limit,
                self.camera(),
                f"Limit occurrence · {occurrence.entry:g} to {occurrence.exit:g}",
            )
        )

    def refresh(self, index):
        self.list.clear()
        for row in self.rows:
            self.list.addItem(
                f"{row['document']} · {row['field']} · frame {row['frame']} · {row['disposition']}"
            )
        self.list.setCurrentRow(index)

    def select(self, index):
        if index < 0:
            return
        row = self.rows[index]
        self.note.setText(row["note"])
        self.disposition.setCurrentText(row["disposition"])
        for line, key in (
            (self.item, "id"),
            (self.lower, "lower"),
            (self.upper, "upper"),
            (self.unit, "unit"),
        ):
            line.setText("" if row[key] is None else str(row[key]))
        picture = QPixmap()
        picture.loadFromData(self.images[index], "PNG")
        self.image.setPixmap(
            picture.scaled(260, 175, Qt.KeepAspectRatio, Qt.SmoothTransformation)
        )
        message = f"{row['entity']} {row['id']} · original {row['original']['value']} {row['unit']}"
        if row.get("event"):
            event = row["event"]
            message += f" · {event['occurrence']['entry']:g} to {event['occurrence']['exit']:g}"
            if event["unresolved"] or any(g["intervals"] for g in event["gaps"]):
                message += " · unresolved intervals"
        if row.get("comparison"):
            result = row["comparison"]
            detail = result.get("value", result.get("reason", ""))
            message += f" · {result['status']} {detail}"
        self.status.setText(message)

    def current(self):
        if self.list.currentRow() < 0:
            raise ValueError("Select a review pin")
        return self.rows[self.list.currentRow()]

    def decide(self):
        row = self.current()
        if (
            self.disposition.currentText() == "Approved"
            and row.get("comparison", {}).get("status", "Unchanged") != "Unchanged"
        ):
            raise ValueError("Pin the new evidence before approving it")
        row.update(note=self.note.text(), disposition=self.disposition.currentText())
        self.refresh(self.list.currentRow())

    def compare(self):
        row = self.current()
        status = review.evaluate(row, self.session.document())
        self.refresh(self.list.currentRow())
        return status

    def jump(self):
        row = self.current()
        doc = self.session.documents.get(row["document"])
        if doc is None:
            raise ValueError(
                "Open the original study to jump. Its recorded frame is shown here."
            )
        time, _ = review._frame(doc, row["frame"])
        if row["original"]["time"] != time:
            raise ValueError("The original physical time is unavailable")
        if doc.series is not None and doc.step != row["frame"]:
            if doc.modified:
                raise ValueError("Save the mesh edits before changing frames")
            self.session.set_step(row["frame"], doc.name)
        self.session.activate(doc.name)
        if row["field"].startswith(("point:", "cell:")):
            self.session.set_view(color_by=row["field"], component=row["component"])
        if row["id"] is not None:
            self.session.find(row["entity"], row["id"])
        if hasattr(self.window, "_apply_camera"):
            self.window._apply_camera(row["camera"])
        self.select(self.list.currentRow())

    def save(self, path=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self, "Save review", "review.zip", "ZIP (*.zip)"
            )
        if path:
            result = review.save(path, self.rows, self.images)
            self.status.setText(f"Saved {result}")
            return result

    def load(self, path=None):
        if path is None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open review", "", "ZIP (*.zip)"
            )
        if path:
            rows, images = review.load(path)
            index = len(self.rows)
            self.rows.extend(rows)
            self.images.extend(images)
            self.refresh(index)
