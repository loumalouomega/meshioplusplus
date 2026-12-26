"""Session commands of the assembly (roadmap 20.16)."""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from .assembly import Assembly


def _triangles(mesh):
    skin = mesh
    if any(b.dim == 3 for b in mesh.cells):
        skin = mio.extract_surface(mesh)
    tris = []
    for block in skin.cells:
        data = np.asarray(block.data)
        if block.type == "triangle":
            tris.append(data)
        elif block.type == "quad":
            tris += [data[:, [0, 1, 2]], data[:, [0, 2, 3]]]
    if not tris:
        raise ValueError("the part has no surface")
    points = np.asarray(skin.points, float)
    if points.shape[1] < 3:
        points = np.pad(points, ((0, 0), (0, 3 - points.shape[1])))
    return points, np.vstack(tris)


class AssemblyCommands:
    def assembly(self) -> Assembly:
        state = self.__dict__.get("_assembly")
        if state is None:
            state = self.__dict__["_assembly"] = Assembly()
        return state

    def _asm_done(self, result=None):
        self._emit("result", self.active)
        return result

    def asm_define(self, name: str, document=None) -> None:
        """A part definition from a document's surface."""
        doc = self._require(document)
        points, tris = _triangles(doc.mesh)
        part = getattr(doc.mesh, "_solid_model", None)
        self.assembly().add_definition(
            name, points, tris, part.shape if part else None
        )
        self._asm_done()

    def asm_add(
        self,
        name: str,
        definition: str,
        translation=(0, 0, 0),
        axis=(0, 0, 1),
        angle: float = 0.0,
        grounded: bool = False,
    ) -> None:
        from .assembly import pose_from

        self.assembly().add(
            name, definition, pose_from(translation, axis, angle), grounded=grounded
        )
        self._asm_done()

    def asm_move(
        self,
        name: str,
        translation=(0, 0, 0),
        axis=(0, 0, 1),
        angle: float = 0.0,
        pivot=None,
        every_copy: bool = False,
    ) -> None:
        """Move one occurrence, or with ``every_copy`` change its definition."""
        asm = self.assembly()
        if every_copy:
            asm.edit_definition(
                asm.occurrences[name]["definition"], translation, axis, angle
            )
        else:
            asm.move(name, translation, axis, angle, pivot)
        self._asm_done()

    def asm_snap(self, name: str, point, target) -> list:
        """Translate an occurrence so ``point`` (world) lands on ``target``."""
        delta = np.subtract(target, point)
        self.asm_move(name, translation=delta.tolist())
        return delta.tolist()

    def asm_flags(self, name: str, **flags) -> None:
        self.assembly().set_flags(name, **flags)
        self._asm_done()

    def asm_browser(self) -> dict:
        return self.assembly().browser()

    def asm_mate(self, kind: str, first, second, value: float = 0.0) -> dict:
        """Add a mate and solve; the mate is dropped if it cannot be met."""
        asm = self.assembly()
        asm.mate(kind, first, second, value)
        report = asm.solve()
        if not report["converged"]:
            asm.mates.pop()
            raise ValueError("these mates contradict each other")
        return self._asm_done(report)

    def asm_solve(self) -> dict:
        return self._asm_done(self.assembly().solve())

    def asm_interference(self, tolerance: float = 1e-3, gap: float = 0.0) -> list:
        return self.assembly().interference(tolerance, gap)

    def asm_sweep(
        self,
        name: str,
        axis_point,
        axis_direction,
        start: float,
        end: float,
        against=None,
        steps: int = 24,
        tolerance: float = 0.1,
    ) -> dict:
        return self.assembly().sweep(
            name,
            axis_point,
            axis_direction,
            start,
            end,
            against,
            steps=steps,
            tolerance=tolerance,
        )

    def asm_show(self, name: str = "assembly"):
        """Add (or replace) a document of the visible occurrences."""
        mesh = self.assembly().merged()
        doc = self.documents.get(name)
        if doc is not None:
            self._replace(doc, mesh, label="assembly")
            return doc
        return self.add(mesh, name)
