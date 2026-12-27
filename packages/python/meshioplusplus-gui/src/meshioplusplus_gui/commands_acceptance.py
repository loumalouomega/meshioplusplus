"""Session commands of the acceptance and adaptation cycles (roadmap 20.23)."""

from __future__ import annotations

from . import acceptance_cycles as ac


def _criteria(criteria):
    return [c if isinstance(c, ac.Criterion) else ac.Criterion(*c) for c in criteria]


class AcceptanceCommands:
    def pass_table(self, profiles, document=None) -> list:
        """``{profile: [(metric, op, limit), ...]}`` by family and region."""
        return ac.pass_table(
            self._require(document).mesh,
            {k: _criteria(v) for k, v in profiles.items()},
        )

    def failure_clusters(self, criteria, document=None) -> list:
        return ac.clusters(self._require(document).mesh, _criteria(criteria))

    def brush_failures(self, metric: str, low: float, high: float, document=None):
        """Select cells of a histogram interval and name it as a set."""
        doc = self._require(document)
        out = ac.brush(doc.mesh, metric, low, high)
        self.__dict__["_brushed"] = out
        return out

    def adapt_cluster(
        self,
        criteria,
        cluster: int = 0,
        operation: str = "refine",
        protected=(),
        cell_budget: int = 100000,
        max_iterations: int = 3,
        document=None,
    ) -> dict:
        """Adapt one failure cluster; the best admissible revision replaces the
        mesh in one edit."""
        doc = self._require(document)
        crit = _criteria(criteria)
        found = ac.clusters(doc.mesh, crit)
        if not 0 <= cluster < len(found):
            raise ValueError(f"there are {len(found)} failing cluster(s)")
        out = ac.adapt(
            doc.mesh,
            crit,
            found[cluster]["cells"],
            operation=operation,
            protected=protected,
            cell_budget=cell_budget,
            max_iterations=max_iterations,
        )
        mesh = out.pop("mesh")
        if mesh is not doc.mesh:
            self._replace(doc, mesh, label=f"{operation} failure cluster")
        out["clusters_left"] = len(ac.clusters(mesh, crit))
        return out
