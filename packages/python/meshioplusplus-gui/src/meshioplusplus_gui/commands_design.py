"""Session commands of the constrained design sketch (roadmap 20.13)."""

from __future__ import annotations

from .design_sketch import DesignSketch


class DesignCommands:
    """One named-parameter sketch per session."""

    def _design(self) -> DesignSketch:
        sketch = self.__dict__.get("_design_sketch")
        if sketch is None:
            raise RuntimeError("define a design sketch first")
        return sketch

    def design_define(self, points, constraints: str, parameters: str = "") -> dict:
        """Points ``[[x, y], ...]``, constraint lines and ``name = expression``
        parameter lines; solves at once."""
        sketch = DesignSketch(points, constraints, parameters)
        self.__dict__["_design_sketch"] = sketch
        return self._solved(sketch.solve())

    def _solved(self, report):
        self._emit("result", self.active)
        return report

    def design_points(self) -> list:
        return self._design().points.tolist()

    def design_dimensions(self) -> list:
        return self._design().dimensions()

    def design_set_dimension(self, line: int, expression: str) -> dict:
        return self._solved(self._design().set_dimension(line, expression))

    def design_set_parameter(self, name: str, expression: str) -> dict:
        return self._solved(self._design().set_parameter(name, expression))

    def design_suppress(self, line: int, on: bool = True) -> dict:
        sketch = self._design()
        sketch.set_suppressed(line, on)
        return self._solved(sketch.solve())

    def design_preview(self, suppress: int) -> list:
        """Where the points would go with one relation suppressed."""
        return self._design().preview(suppress).tolist()

    def design_drag(self, point: int, x: float, y: float) -> list:
        sketch = self._design()
        sketch.drag(point, x, y)
        self._emit("result", self.active)
        return sketch.points.tolist()

    def design_add_configuration(self, name: str, overrides: dict) -> None:
        self._design().add_configuration(name, overrides)

    def design_register_consumer(self, kind: str, name: str, parameters) -> None:
        """Say that a feature, set or mesh recipe uses these parameters."""
        self._design().register_consumer(kind, name, parameters)

    def design_preview_configuration(self, name: str) -> dict:
        return self._design().preview_configuration(name)

    def design_switch_configuration(self, name: str) -> dict:
        return self._solved(self._design().switch_configuration(name))
