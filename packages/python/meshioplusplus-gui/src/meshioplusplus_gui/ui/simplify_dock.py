"""Prepare a CAD solid for meshing: candidates, keep rules, removal and
midsurfaces."""

from __future__ import annotations

from PySide6.QtWidgets import QAbstractItemView, QFormLayout

from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class SimplifyDock(ToolDock):
    def __init__(self, window):
        super().__init__("CAD simplification", "simplifyDock", window)
        self.candidates = []
        layout = section(self.layout_, "Candidates")
        form = QFormLayout()
        layout.addLayout(form)
        self.target = self.number("Target mesh size", 2.0, 1e-9, 1e9)
        form.addRow("Target size", self.target)
        self.keep_edit = self.line(
            "Keep rules",
            hint="port=3,4 load=7  (kinds: load, sealing, bolt seat, port)",
        )
        form.addRow("Keep faces", self.keep_edit)
        self.find_button = self.button(layout, "Find candidates", self.find)
        self.table_ = self.table(
            layout,
            "Simplification candidates",
            ("Kind", "Group", "Faces", "Edges", "Protected"),
        )
        self.table_.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.button(layout, "Highlight selected", self.highlight)

        layout = section(self.layout_, "Removal")
        form = QFormLayout()
        layout.addLayout(form)
        self.volume = self.number("Volume tolerance", 0.05, 0.0, 10.0)
        self.area = self.number("Area tolerance", 0.25, 0.0, 10.0)
        self.exception = self.line("Exception", hint="why a larger change is fine")
        form.addRow("Volume change", self.volume)
        form.addRow("Area change", self.area)
        form.addRow("Exception", self.exception)
        self.button(layout, "Preview removing selected", self.preview)
        self.button(layout, "Remove selected", self.remove)
        self.button(layout, "Merge coplanar faces and edges", self.merge)

        layout = section(self.layout_, "Midsurface")
        form = QFormLayout()
        layout.addLayout(form)
        self.wall = self.number("Largest wall", 3.0, 1e-9, 1e9)
        form.addRow("Largest wall", self.wall)
        self.button(layout, "Extract midsurface", self.midsurface)
        self.finish()

    def keep(self) -> dict:
        """``{kind: [faces]}`` from ``kind=1,2`` words; ``_`` stands for a space."""
        out = {}
        for word in self.keep_edit.text().split():
            kind, _, ids = word.partition("=")
            out[kind.replace("_", " ")] = [int(i) for i in ids.split(",") if i]
        return out

    def find(self):
        found = self.attempt(
            "find candidates",
            lambda: self.session.cad_inventory(self.target.value(), self.keep()),
        )
        if found is None:
            return None
        self.candidates = found
        fill_table(
            self.table_,
            [
                (
                    c["kind"],
                    c["group"],
                    " ".join(map(str, c["faces"])),
                    " ".join(map(str, c["edges"])),
                    c["protected"] or "",
                )
                for c in found
            ],
        )
        self.status.setText(f"{len(found)} candidate(s)")
        return found

    def selected(self):
        rows = sorted({i.row() for i in self.table_.selectedIndexes()})
        return [self.candidates[r] for r in rows]

    def _faces(self):
        faces = sorted({f for c in self.selected() for f in c["faces"]})
        if not faces:
            self.status.setText("Select candidates with faces first")
        return faces

    def highlight(self):
        faces = self._faces()
        edges = sorted({e for c in self.selected() for e in c["edges"]})
        if faces or edges:
            self.run("select", faces, edges)

    def preview(self):
        faces = self._faces()
        if not faces:
            return None
        report = self.attempt(
            "preview", lambda: self.session.cad_simplify_preview(faces)
        )
        if report is not None:
            self.status.setText(
                f"Volume {report['volume']:+.3%}, area {report['area']:+.3%}, "
                f"centroid moves {report['centroid']:.4g}, clearance "
                f"{report['clearance'][0]} to {report['clearance'][1]}"
            )
        return report

    def remove(self):
        faces = self._faces()
        if faces and self.run(
            "cad_simplify",
            faces,
            keep=self.keep(),
            max_volume_change=self.volume.value(),
            max_area_change=self.area.value(),
            exception=self.exception.text(),
        ):
            self.find()

    def merge(self):
        if self.run("cad_feature", "MergeEdges"):
            self.status.setText("Merged")

    def midsurface(self):
        if self.run("cad_midsurface", self.wall.value()):
            self.status.setText(
                "Added a midsurface document with thickness, offset and ambiguous data"
            )

    def refresh(self):
        pass


__all__ = ["SimplifyDock"]
