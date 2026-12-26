"""Session commands of the drawing sheet (roadmap 20.18)."""

from __future__ import annotations

from .drawing_sheet import Sheet, circles


class SheetCommands:
    def _sheet(self) -> Sheet:
        sheet = self.__dict__.get("_drawing_sheet")
        if sheet is None:
            raise RuntimeError("start a drawing sheet first")
        return sheet

    def sheet_new(self, page: str = "A4", **title_block) -> None:
        """``title``, ``revision``, ``units``, ``convention``, ``notes``,
        ``author``."""
        self.__dict__["_drawing_sheet"] = Sheet(page, **title_block)
        self.__dict__["_sheet_source"] = None

    def sheet_view(
        self,
        name: str,
        kind=None,
        scale=(1, 1),
        at=None,
        direction=None,
        document=None,
    ) -> None:
        doc = self._require(document)
        self._sheet().add_view(name, doc.mesh, kind, scale, at, direction)
        self.__dict__["_sheet_source"] = doc.name

    def sheet_section(
        self,
        name: str,
        origin,
        normal,
        scale=(1, 1),
        at=None,
        parent=None,
        document=None,
    ) -> None:
        doc = self._require(document)
        mesh = doc.mesh
        import meshioplusplus as mio

        if any(b.dim == 3 for b in mesh.cells):
            mesh = mio.extract_surface(mesh)
        self._sheet().add_section(name, mesh, origin, normal, scale, at, parent)

    def sheet_detail(
        self, name: str, parent: str, centre, radius: float, scale=(2, 1), at=None
    ) -> None:
        self._sheet().add_detail(name, parent, centre, radius, scale, at)

    def sheet_break(self, view: str, low: float, high: float, gap=None) -> None:
        self._sheet().add_break(view, low, high, gap)

    def sheet_holes(self, view: str) -> list:
        """The circular outlines of a view, which hole callouts refer to."""
        return circles(self._sheet().views[view]["segments"])

    def sheet_annotate(self, view: str, kind: str, **data) -> int:
        return self._sheet().annotate(view, kind, **data)

    def sheet_refresh(self, document=None) -> list:
        """Reproject the views from the model; returns the detached callouts."""
        doc = self._require(document or self.__dict__.get("_sheet_source"))
        return self._sheet().refresh(doc.mesh)

    def sheet_parts_list(self) -> list:
        return self._sheet().parts_list(self.assembly())

    def sheet_check(self) -> list:
        return self._sheet().check()

    def sheet_export(self, path, view=None):
        return self._sheet().export(path, view)
