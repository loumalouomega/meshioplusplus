"""Session commands of the review workflows (roadmap 20.2 and 20.3).

Nothing here imports Qt or VTK; :class:`~.session.Session` mixes these in, so
every one is a logged, replayable command.
"""

from __future__ import annotations

from typing import Optional

from . import design_handoff
from .interfaces import (
    InterfacePair,
    classify_boundary_coverage,
    diagnose_contact_coverage,
)


class ReviewCommands:
    """CAD revision review and boundary / contact coverage."""

    # -- CAD revision review (20.2) ----------------------------------------
    def review_revision(
        self,
        old: str,
        new: str,
        tolerance: float = 1e-4,
        *,
        regions=None,
        sizes=None,
        old_hash: Optional[str] = None,
        new_hash: Optional[str] = None,
    ) -> dict:
        """Compare two open revisions: deviating face pairs and the mapping of
        every assigned region (``regions``, else the ones the problem uses)."""
        old_doc, new_doc = self._require(old), self._require(new)
        deviation = design_handoff.sample_bidirectional_deviation(
            old_doc.mesh, new_doc.mesh, tol=tolerance
        )
        if regions is None:
            regions = []
            if self.problem is not None:
                for item in [*self.problem.conditions, *self.problem.sections]:
                    if item.region not in regions:
                        regions.append(item.region)
        table = design_handoff.build_correspondence(
            old_doc.mesh,
            new_doc.mesh,
            list(regions),
            old_hash=old_hash or self._branch_digest(old_doc.mesh),
            new_hash=new_hash or self._branch_digest(new_doc.mesh),
        )
        table.attach_impacts(
            **design_handoff.impacts_from_problem(self.problem, self.dimensions, sizes)
        )
        self._review = dict(
            old=old_doc.name,
            new=new_doc.name,
            deviation=deviation,
            table=table,
            transferred=None,
        )
        result = {
            "rows": design_handoff.deviation_rows(deviation),
            "max_deviation": deviation["symmetric_max_deviation"],
            "uncovered_area": deviation["total_uncovered_area"],
            "entries": [e.to_dict() for e in table.entries.values()],
            "blocked": table.export_blocked,
        }
        self.last_result = result
        self._emit("result", new_doc.name)
        return result

    def _review_state(self) -> dict:
        state = getattr(self, "_review", None)
        if state is None:
            raise RuntimeError("compare two revisions first")
        return state

    def show_deviation(self, row: int = 0) -> dict:
        """Jump to one deviation row: activate the revision it was sampled on
        and select its cells."""
        state = self._review_state()
        rows = design_handoff.deviation_rows(state["deviation"])
        item = rows[row]
        name = state["old"] if item["direction"].startswith("old") else state["new"]
        self.activate(name)
        self.select_cells(sorted(set(item["cells"])), name)
        return item

    def approve_face(self, source: str, targets=None) -> bool:
        """Approve (or choose) one face mapping; returns whether export is
        still blocked."""
        table = self._review_state()["table"]
        if targets is not None:
            table.resolve(source, list(targets))
        else:
            table.approve(source)
        self._emit("result", self.active)
        return table.export_blocked

    def undo_face_decision(self) -> Optional[str]:
        """Restore the mapping before the last decision."""
        name = self._review_state()["table"].undo()
        self._emit("result", self.active)
        return name

    def transfer_reviewed_assignments(self) -> int:
        """Move the problem's assignments onto the new revision's regions;
        refused while a split, tie or missing face is undecided."""
        state = self._review_state()
        if self.problem is None:
            raise RuntimeError("there is no problem definition to transfer")
        previous = design_handoff.transfer_assignments(
            self.problem, state["table"], self._require(state["new"]).mesh
        )
        state["transferred"] = previous
        self.problem.stale = True
        self.problem.stale_reason = "assignments transferred to a new CAD revision"
        self._emit("result", state["new"])
        return len(self.problem.conditions) + len(self.problem.sections)

    def undo_assignment_transfer(self) -> None:
        """Restore the assignments as they were before the transfer."""
        state = self._review_state()
        previous = state.get("transferred")
        if previous is None:
            raise RuntimeError("no transfer to undo")
        self.problem.conditions[:] = previous["conditions"]
        self.problem.sections[:] = previous["sections"]
        state["transferred"] = None
        self._emit("result", state["old"])

    def save_review(self, path: str) -> None:
        """Save the decisions with both source hashes."""
        self._review_state()["table"].save_decisions(path)

    # -- boundary and contact coverage (20.3) -------------------------------
    def boundary_coverage(
        self,
        stage: Optional[str] = None,
        free_regions=(),
        document: Optional[str] = None,
    ):
        """Classify the exterior facets of a document for one load case."""
        doc = self._require(document)
        conditions = self.problem.conditions if self.problem is not None else []
        report = classify_boundary_coverage(
            doc.mesh, conditions, stage=stage, free_regions=tuple(free_regions)
        )
        self._coverage = (doc.name, report)
        self.last_result = report
        self._emit("result", doc.name)
        return report

    def select_patch(self, patch_id: int) -> list[int]:
        """Select the cells behind one coverage patch."""
        name, report = self._coverage_state()
        patch = next(p for p in report.patches if p.patch_id == patch_id)
        return self.select_cells(patch.cell_indices, name)

    def _coverage_state(self):
        state = getattr(self, "_coverage", None)
        if state is None:
            raise RuntimeError("classify the boundary first")
        return state

    def contact_coverage(
        self,
        master: str,
        secondary: str,
        tolerance: float = 1e-4,
        document: Optional[str] = None,
    ):
        """Gaps, penetration, unmatched area and normals of a contact pair."""
        doc = self._require(document)
        row = diagnose_contact_coverage(
            doc.mesh,
            InterfacePair(
                f"{master}/{secondary}",
                "contact",
                master,
                secondary,
                tolerance=tolerance,
            ),
        )
        self.last_result = row
        self._emit("result", doc.name)
        return row

    def select_unmatched(
        self, master: str, secondary: str, name: str, tolerance: float = 1e-4
    ) -> int:
        """Save the unmatched cells of a contact pair as a selection set to
        repair, then select them."""
        row = self.contact_coverage(master, secondary, tolerance)
        cells = row.unmatched_master_cells + row.unmatched_secondary_cells
        if not cells:
            raise ValueError("every facet of the pair is matched")
        self.define_selection(name, target="element", ids=cells)
        self.select_cells(cells)
        return len(cells)
