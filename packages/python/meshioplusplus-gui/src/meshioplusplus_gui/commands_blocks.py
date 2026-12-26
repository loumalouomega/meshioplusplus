"""Session commands of the block editor (roadmap 20.20)."""

from __future__ import annotations

from pathlib import Path

from . import block_editor as be


class BlockCommands:
    def blocks(self) -> be.Blocking:
        state = self.__dict__.get("_blocking")
        if state is None:
            state = self.__dict__["_blocking"] = be.Blocking()
        return state

    def block_template(self, kind: str, *args, **kwargs) -> list:
        """``ogrid(centre, inner, outer, sectors, around=, across=, height=,
        layers=)`` or ``cgrid(radius, outer, wake, around=, across=, along=)``."""
        make = {"ogrid": be.ogrid, "cgrid": be.cgrid}[kind]
        self.__dict__["_blocking"] = make(*args, **kwargs)
        return sorted(self.blocks().blocks)

    def block_add(self, name: str, corners) -> None:
        self.blocks().add_block(name, corners)

    def block_count(self, a: int, b: int, count: int, locked: bool = False) -> list:
        return self.blocks().set_count(a, b, count, locked=locked)

    def block_bias(self, a: int, b: int, bias: float = 1.0, symmetric: bool = False,
                   table=None) -> None:
        self.blocks().set_bias(a, b, bias, symmetric=symmetric, table=table)

    def block_split(self, a: int, b: int, fraction: float = 0.5) -> list:
        return self.blocks().split_sheet(a, b, fraction)

    def block_merge(self, one: str, two: str) -> str:
        return self.blocks().merge_blocks(one, two)

    def block_collapse(self, a: int, b: int) -> list:
        return self.blocks().collapse_sheet(a, b)

    def block_inspect(self) -> dict:
        report = self.blocks().inspect()
        report["singular_vertices"] = self.blocks().singular_vertices()
        return report

    def block_mesh(self, name: str = "blocks"):
        mesh = self.blocks().mesh()
        doc = self.documents.get(name)
        if doc is not None:
            self._replace(doc, mesh, label="block mesh")
            return doc
        return self.add(mesh, name)

    def block_diagram(self, path) -> Path:
        path = Path(path)
        path.write_text(self.blocks().diagram_svg(), encoding="utf-8")
        return path

    def block_sweep(self, source, target, stations: int = 5) -> dict:
        """Preview sections between source and target loops."""
        return be.sweep_loops(source, target, stations)
