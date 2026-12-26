"""Build a drawing sheet from the open model and export it."""

from __future__ import annotations

from PySide6.QtWidgets import QFileDialog, QFormLayout

from ..drawing_sheet import ANNOTATIONS, PAGES, VIEWS
from ..sketch_planes import parse_coord
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class SheetDock(ToolDock):
    def __init__(self, window):
        super().__init__("Drawing sheet", "sheetDock", window)
        layout = section(self.layout_, "Sheet")
        form = QFormLayout()
        layout.addLayout(form)
        self.page = self.combo("Page", tuple(PAGES))
        self.convention = self.combo("Projection", ("third angle", "first angle"))
        self.title = self.line("Title", "Part")
        self.revision = self.line("Revision", "A")
        self.notes = self.line("Notes")
        for label, w in (
            ("Page", self.page),
            ("Projection", self.convention),
            ("Title", self.title),
            ("Revision", self.revision),
            ("Notes", self.notes),
        ):
            form.addRow(label, w)
        self.start_button = self.button(layout, "New sheet", self.new)

        layout = section(self.layout_, "Views")
        form = QFormLayout()
        layout.addLayout(form)
        self.document_ = self.combo("Model document")
        self.kind = self.combo("View", (*VIEWS, "section", "detail"))
        self.name = self.line("View name", "front")
        self.scale = self.line("Scale", "1 2")
        self.extra = self.line(
            "Section or detail",
            hint="section: ox oy oz nx ny nz · detail: parent cx cy radius",
        )
        for label, w in (
            ("Model", self.document_),
            ("Kind", self.kind),
            ("Name", self.name),
            ("Scale", self.scale),
            ("Parameters", self.extra),
        ):
            form.addRow(label, w)
        self.button(layout, "Add view", self.add_view)
        self.views = self.table(layout, "Views", ("View", "Kind", "Scale", "Holes"))

        layout = section(self.layout_, "Annotations and export")
        form = QFormLayout()
        layout.addLayout(form)
        self.annotation = self.combo("Annotation", ANNOTATIONS)
        self.data = self.line(
            "Annotation data",
            hint="dimension: x,y x,y · hole callout: hole id · fit note: x,y text",
        )
        form.addRow("Kind", self.annotation)
        form.addRow("Data", self.data)
        self.button(layout, "Annotate the selected view", self.annotate)
        self.button(layout, "Refresh from the model", self.refresh_model)
        self.button(layout, "Add the assembly parts list", self.parts)
        self.button(layout, "Check the sheet", self.check)
        self.button(layout, "Export…", self.export)
        self.finish()

    def new(self):
        if self.run(
            "sheet_new",
            self.page.currentText(),
            title=self.title.text(),
            revision=self.revision.text(),
            notes=self.notes.text(),
            convention=self.convention.currentText(),
        ):
            self.refresh()
            self.status.setText("Started a sheet")

    def add_view(self):
        kind, name = self.kind.currentText(), self.name.text().strip()
        parsed = self.attempt(
            "read the view",
            lambda: (
                [float(v) for v in self.scale.text().split()],
                self.extra.text().split(),
            ),
        )
        if parsed is None:
            return
        scale, words = parsed
        scale = tuple(scale)
        if kind == "section":
            values = self.attempt("read the plane", lambda: [float(w) for w in words])
            ok = values is not None and self.run(
                "sheet_section",
                name,
                values[:3],
                values[3:6],
                scale,
                document=self.document_.currentText(),
            )
        elif kind == "detail":
            args = self.attempt(
                "read the detail",
                lambda: (words[0], (float(words[1]), float(words[2])), float(words[3])),
            )
            ok = args is not None and self.run("sheet_detail", name, *args, scale)
        else:
            ok = self.run(
                "sheet_view",
                name,
                kind,
                scale,
                document=self.document_.currentText(),
            )
        if ok:
            self.refresh()

    def selected_view(self):
        row = self.views.currentRow()
        if row < 0:
            self.status.setText("Select a view first")
            return None
        return self.views.item(row, 0).text()

    def annotate(self):
        view = self.selected_view()
        if view is None:
            return
        kind, text = self.annotation.currentText(), self.data.text()

        def parse():
            words = text.split()
            if kind in ("dimension", "centreline"):
                return dict(a=parse_coord(words[0]), b=parse_coord(words[1]))
            if kind == "ordinate":
                return dict(
                    origin=parse_coord(words[0]),
                    points=[parse_coord(w) for w in words[1:]],
                )
            if kind == "hole callout":
                return dict(ref_id=text.strip())
            key = "text" if kind == "fit note" else "letter"
            return {"at": parse_coord(words[0]), key: " ".join(words[1:])}

        data = self.attempt("read the annotation", parse)
        if data is not None and self.run("sheet_annotate", view, kind, **data):
            self.status.setText(f"Added a {kind}")

    def refresh_model(self):
        lost = self.attempt("refresh", self.session.sheet_refresh)
        if lost is not None:
            self.session.record("session.sheet_refresh()")
            self.status.setText(f"{len(lost)} detached callout(s)")
            self.refresh()

    def parts(self):
        if self.run("sheet_parts_list"):
            self.status.setText("Added the parts list")

    def check(self):
        found = self.attempt("check", self.session.sheet_check)
        if found is not None:
            self.status.setText("; ".join(found) or "The sheet can be exported")
        return found

    def export(self, path=None, view=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self,
                "Export drawing",
                "drawing.pdf",
                "PDF (*.pdf);;SVG (*.svg);;DXF of the selected view (*.dxf)",
            )
        if not path:
            return
        if str(path).lower().endswith(".dxf"):
            view = view or self.selected_view()
        if self.run("sheet_export", str(path), view):
            self.status.setText(f"Wrote {path}")

    def refresh(self):
        self.sync_documents(self.document_)
        sheet = self.session.__dict__.get("_drawing_sheet")
        if sheet is None:
            fill_table(self.views, [])
            return
        fill_table(
            self.views,
            [
                (
                    name,
                    v["kind"],
                    f"{v['scale'][0]:g}:{v['scale'][1]:g}",
                    ", ".join(h["id"] for h in self.session.sheet_holes(name)),
                )
                for name, v in sheet.views.items()
            ],
        )
