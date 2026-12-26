"""Session commands of patch repair (roadmap 20.22)."""

from __future__ import annotations

from .patch_repair import Patch, seed_patch


class PatchCommands:
    def _patch(self) -> Patch:
        patch = self.__dict__.get("_repair_patch")
        if patch is None:
            raise RuntimeError("start a repair patch first")
        return patch

    def patch_start(
        self,
        cells=None,
        *,
        below: float = 20.0,
        rings: int = 1,
        locked=(),
        lock_perimeter: bool = True,
        document=None,
    ) -> dict:
        """A patch from seed cells, or from angles under ``below`` degrees."""
        doc = self._require(document)
        cells = seed_patch(doc.mesh, cells, below=below, rings=rings)
        self.__dict__["_repair_patch"] = Patch(
            doc.mesh, cells, locked=locked, lock_perimeter=lock_perimeter
        )
        self.__dict__["_repair_document"] = doc.name
        self.__dict__["_patch_before"] = self._patch().quality()
        return dict(
            cells=cells,
            locked=sorted(self._patch().locked),
            **self._patch().summary(),
        )

    def patch_step(self, operation: str, *args, **kwargs) -> dict:
        """``drag``, ``smooth``, ``swap``, ``split`` or ``collapse`` on the copy."""
        if operation not in ("drag", "smooth", "swap", "split", "collapse"):
            raise ValueError(f"unknown patch operation {operation!r}")
        return getattr(self._patch(), operation)(*args, **kwargs)

    def patch_alternatives(self) -> list:
        """Ranked trials; ``patch_accept`` takes one by its place."""
        found = self._patch().alternatives()
        self.__dict__["_patch_trials"] = found
        return [{k: v for k, v in c.items() if k != "patch"} for c in found]

    def patch_accept(self, index: int) -> dict:
        trials = self.__dict__.get("_patch_trials") or []
        if not 0 <= index < len(trials) or "patch" not in trials[index]:
            raise ValueError("choose an admissible alternative")
        self.__dict__["_repair_patch"] = trials[index]["patch"].copy()
        return self._patch().summary()

    def patch_transfers(self) -> dict:
        return self._patch().transfers()

    def patch_commit(self, decisions=()) -> dict:
        """Apply the whole sequence as one undoable edit."""
        patch = self._patch()
        mesh = patch.result(decisions)
        doc = self._require(self.__dict__["_repair_document"])
        report = dict(
            before=self.__dict__.get("_patch_before"),
            after=patch.quality(),
            changed=patch.transfers(),
            log=list(patch.log),
        )
        self._replace(doc, mesh, label="patch repair")
        self.__dict__["_patch_log"] = list(patch.log)
        self.__dict__["_repair_patch"] = None
        return report

    def patch_replay(self, node_map=None) -> dict:
        """Run the last committed sequence on the current patch."""
        log = self.__dict__.get("_patch_log")
        if not log:
            raise RuntimeError("commit a repair first")
        return self._patch().replay(log, node_map)
