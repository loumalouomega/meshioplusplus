"""Session commands of the sizing rules (roadmap 20.19)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import size_design as sd


class SizeCommands:
    def _sizes(self) -> dict:
        state = self.__dict__.get("_size_design")
        if state is None:
            state = self.__dict__["_size_design"] = dict(
                rules=[],
                background=1.0,
                mode="min",
                minimum=0.0,
                growth=None,
                previous=None,
            )
        return state

    def sizes_setup(
        self, background: float, *, mode="min", minimum: float = 0.0, growth=None
    ) -> None:
        """Background size, combination mode, lower bound and growth limit."""
        if not background > 0:
            raise ValueError("the background size must be positive")
        if mode not in sd.MODES:
            raise ValueError(f"combination modes are {sd.MODES}")
        self._sizes().update(
            background=float(background),
            mode=mode,
            minimum=float(minimum),
            growth=growth,
        )

    def sizes_add(self, rule: dict) -> int:
        rules = self._sizes()["rules"]
        rules.append(sd.check_rule(rule))
        return len(rules) - 1

    def sizes_move(self, index: int, offset) -> None:
        """Move a source; its influence follows."""
        rule = self._sizes()["rules"][index]
        delta = np.zeros(3)
        delta[: len(offset)] = offset
        for key in ("point", "a", "b", "lo", "hi"):
            if key in rule:
                p = np.zeros(3)
                p[: len(rule[key])] = rule[key]
                rule[key] = (p + delta).tolist()
        if "points" in rule:
            rule["points"] = (np.asarray(rule["points"]) + delta).tolist()

    def sizes_remove(self, index: int) -> None:
        del self._sizes()["rules"][index]

    def sizes_curvature(self, angle: float = 15.0, lower: float = 0.0, document=None):
        mesh = self._require(document).mesh
        return self.sizes_add(sd.curvature_rule(mesh, angle, lower=lower))

    def sizes_gap(
        self, elements: int, max_gap: float, lower: float = 0.0, document=None
    ):
        mesh = self._require(document).mesh
        return self.sizes_add(sd.gap_rule(mesh, elements, max_gap=max_gap, lower=lower))

    def sizes_paint(self, size: float, cells=None, document=None):
        """A target on cells, by default the selected ones."""
        doc = self._require(document)
        if cells is None:
            cells = self.working_selection(doc.name)
        return self.sizes_add(sd.paint_rule(doc.mesh, cells, size))

    def _size_values(self, points):
        s = self._sizes()
        return sd.combine(
            s["rules"], points, s["background"], mode=s["mode"], minimum=s["minimum"]
        )

    def sizes_field(self, document=None):
        """``(sizes, winner)`` at the nodes, with the growth limit applied."""
        mesh = self._require(document).mesh
        sizes, winner = self._size_values(mesh.points)
        growth = self._sizes()["growth"]
        if growth is not None:
            sizes = sd.limit_growth(
                sd._pad(mesh.points), sd.mesh_edges(mesh), sizes, growth
            )
        return sizes, winner

    def sizes_apply(self, document=None) -> dict:
        """Store the field and the controlling rule as point data (contours),
        and report the estimate and the change from the last recipe."""
        doc = self._require(document)
        sizes, winner = self.sizes_field(doc.name)
        mesh = doc.mesh.copy() if hasattr(doc.mesh, "copy") else doc.mesh
        mesh.point_data = dict(
            mesh.point_data, size_field=sizes, size_rule=winner.astype(np.int64)
        )
        self._replace(doc, mesh, label="size field")
        estimate = sd.estimate(mesh, sizes)
        previous = self._sizes()["previous"]
        estimate["change"] = (
            None if not previous else estimate["cells"] / previous - 1.0
        )
        self._sizes()["previous"] = estimate["cells"]
        return estimate

    def sizes_explain(self, point) -> dict:
        """What every rule asks for at ``point`` and which one wins."""
        s = self._sizes()
        x = sd._pad(point)
        values = [
            dict(rule=r["name"], size=float(sd.rule_values(r, x, s["background"])[0]))
            for r in s["rules"]
        ]
        size, winner = self._size_values(x)
        k = int(winner[0])
        return dict(
            size=float(size[0]),
            controlled_by=None if k < 0 else s["rules"][k]["name"],
            index=k,
            rules=values,
        )

    def sizes_samples(self, start, end, count: int = 20) -> list:
        """Sizes along a section line, before any meshing."""
        line = sd._pad(start) + np.linspace(0, 1, count)[:, None] * (
            sd._pad(end) - sd._pad(start)
        )
        sizes, _ = self._size_values(line)
        return [float(v) for v in sizes]

    def sizes_export(self, path) -> Path:
        s = dict(self._sizes(), previous=None)
        path = Path(path)
        path.write_text(json.dumps(s, indent=1), encoding="utf-8")
        return path

    def sizes_import(self, path) -> int:
        state = json.loads(Path(path).read_text(encoding="utf-8"))
        state["rules"] = [sd.check_rule(r) for r in state["rules"]]
        self.__dict__["_size_design"] = state
        return len(state["rules"])

    def sizes_provider(self, provider: str, document=None) -> dict:
        """Options for a provider and what it cannot express."""
        sizes, _ = self.sizes_field(document)
        s = self._sizes()
        return sd.translate(provider, s["rules"], sizes, s["mode"])
