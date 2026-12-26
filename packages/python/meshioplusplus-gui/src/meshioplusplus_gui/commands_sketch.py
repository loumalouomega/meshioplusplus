"""Session commands of the sketch drawing (roadmap 20.12).

The drawing is a list of entities on one plane; every edit keeps the previous
list so ``sketch_undo`` restores it.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from . import sketch_geometry as sg
from .sketch_planes import Plane, plane_to_matrix


class SketchCommands:
    """Draw on a datum plane, a picked face or three points."""

    def _drawing(self) -> dict:
        state = self.__dict__.get("_sketch_drawing")
        if state is None:
            state = self.__dict__["_sketch_drawing"] = {
                "plane": Plane([0, 0, 0], [1, 0, 0], [0, 0, 1]),
                "entities": [],
                "undo": [],
            }
        return state

    def _draw(self, entities) -> None:
        state = self._drawing()
        state["undo"].append(state["entities"])
        del state["undo"][:-50]
        state["entities"] = entities
        self._emit("result", self.active)

    def sketch_start(
        self,
        kind: str = "datum",
        *,
        datum: str = "xy",
        points=None,
        cell: Optional[int] = None,
        document: Optional[str] = None,
    ) -> dict:
        """Start an empty drawing on a datum plane (``xy``, ``yz``, ``zx``), on
        the planar face of a surface cell, or through three points."""
        if kind == "datum":
            u, n = {
                "xy": ([1, 0, 0], [0, 0, 1]),
                "yz": ([0, 1, 0], [1, 0, 0]),
                "zx": ([0, 0, 1], [0, 1, 0]),
            }[datum]
            plane = Plane([0, 0, 0], u, n)
        elif kind == "points":
            if points is None or len(points) != 3:
                raise ValueError("give three points")
            plane = Plane.from_points(*points)
        elif kind == "face":
            mesh = self._require(document).mesh
            pts = np.asarray(mesh.points, float)
            if pts.shape[1] < 3:
                pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])))
            offset = 0
            for block in mesh.cells:
                if cell is not None and offset <= cell < offset + len(block):
                    nodes = np.asarray(block.data[cell - offset])
                    break
                offset += len(block)
            else:
                raise ValueError("pick a face of the model first")
            corners = pts[nodes[:3]] if len(nodes) >= 3 else None
            if corners is None:
                raise ValueError("the picked cell is not a face")
            plane = Plane.from_points(*corners)
            off = np.abs(plane.distance(pts[nodes]))
            if off.max() > 1e-6 * max(1.0, float(np.ptp(pts))):
                raise ValueError("the picked face is not planar")
        else:
            raise ValueError("kind must be datum, face or points")
        state = self._drawing()
        state.update(plane=plane, entities=[], undo=[])
        self._emit("result", self.active)
        return self.sketch_plane_info()

    def sketch_plane_info(self) -> dict:
        """The local axes, normal and the transform back to model space."""
        plane = self._drawing()["plane"]
        return dict(
            origin=plane.origin.tolist(),
            u=plane.u.tolist(),
            v=plane.v.tolist(),
            normal=plane.n.tolist(),
            matrix=plane_to_matrix(plane).tolist(),
        )

    def sketch_draw(self, command: str) -> int:
        """Add one entity (see :func:`~.sketch_geometry.parse_entity`); returns
        its index."""
        entities = self._drawing()["entities"]
        previous = entities[-1] if entities else None
        entity = sg.parse_entity(command, previous)
        self._draw(entities + [entity])
        return len(entities)

    def sketch_snap(self, x: float, y: float, grid=None, tol=0.1, override=None):
        """The snapped point and the relation it records."""
        return sg.snap(
            self._drawing()["entities"],
            (x, y),
            grid=grid,
            tol=tol,
            override=override,
        )

    def sketch_edit(
        self, operation: str, index: int, *args
    ) -> int:
        """``trim``, ``extend``, ``split`` (a point), ``offset`` (a distance),
        ``mirror`` (two axis points) or ``delete`` one entity."""
        entities = self._drawing()["entities"]
        if not 0 <= index < len(entities):
            raise IndexError("no such entity")
        if operation == "delete":
            new = entities[:index] + entities[index + 1 :]
        elif operation in ("trim", "extend", "split", "offset", "mirror"):
            new = getattr(sg, operation)(entities, index, *args)
        else:
            raise ValueError(f"unknown sketch edit {operation!r}")
        self._draw(new)
        return len(new)

    def sketch_undo(self) -> None:
        state = self._drawing()
        if not state["undo"]:
            raise RuntimeError("nothing to undo in the sketch")
        state["entities"] = state["undo"].pop()
        self._emit("result", self.active)

    def sketch_defects(self, tiny: float = 1e-4) -> list:
        return sg.defects(self._drawing()["entities"], tiny)

    def sketch_domains(self) -> list:
        return sg.domains(self._drawing()["entities"])

    def _selected_domains(self, indices):
        found = self.sketch_domains()
        if indices is None:
            return found
        return [found[i] for i in indices]

    def sketch_extrude(
        self, distance: float, domains=None, name: str = "extrusion", layers: int = 1
    ):
        """A volume document from the chosen domains swept along the normal."""
        mesh = sg.extrude_domains(
            self._drawing()["plane"], self._selected_domains(domains), distance, layers
        )
        return self.add(mesh, self._unique(name))

    def sketch_revolve(
        self,
        axis_start,
        axis_end,
        angle: float = 360.0,
        domains=None,
        name: str = "revolution",
        layers: int = 32,
    ):
        mesh = sg.revolve_domains(
            self._drawing()["plane"],
            self._selected_domains(domains),
            axis_start,
            axis_end,
            angle,
            layers,
        )
        return self.add(mesh, self._unique(name))
