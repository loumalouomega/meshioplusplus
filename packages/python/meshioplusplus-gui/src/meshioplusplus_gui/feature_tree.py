"""Feature dependencies, suppression and rollback (no Qt)."""

from __future__ import annotations


class FeatureTree:
    def __init__(self):
        self.order = []
        self.reads = {}
        self.suppressed = set()
        self.rollback = None  # feature name; later features are inactive

    def add(self, name, reads=()):
        if name in self.reads:
            raise ValueError(f"{name!r} exists")
        missing = [r for r in reads if r not in self.reads]
        if missing:
            raise KeyError(f"unknown features: {missing}")
        self.order.append(name)
        self.reads[name] = list(reads)

    def dependents(self, name):
        out = set()
        for f in self.order:
            if name in self.reads[f] or out & set(self.reads[f]):
                out.add(f)
        return [f for f in self.order if f in out]

    def active(self):
        """Features that rebuild: before the rollback marker, not suppressed
        and not depending on a suppressed feature."""
        stop = self.order.index(self.rollback) + 1 if self.rollback else len(self.order)
        out = []
        for f in self.order[:stop]:
            if f in self.suppressed or any(r not in out for r in self.reads[f]):
                continue
            out.append(f)
        return out

    def suppress(self, name):
        self.suppressed.add(name)
        return self.dependents(name)

    def unsuppress(self, name):
        self.suppressed.discard(name)

    def delete(self, name):
        """Delete only a leaf; otherwise report what depends on it."""
        deps = self.dependents(name)
        if deps:
            raise ValueError(f"{name!r} is used by {deps}")
        self.order.remove(name)
        del self.reads[name]
        self.suppressed.discard(name)

    def rebuild(self, builders):
        """Run ``builders[name](results) -> value`` over active features. A
        failure stops that feature and everything reading it; the report names
        the first failing feature."""
        results, failed = {}, {}
        for f in self.active():
            if any(r in failed for r in self.reads[f]):
                failed[f] = (
                    f"depends on failed {[r for r in self.reads[f] if r in failed][0]!r}"
                )
                continue
            try:
                results[f] = builders[f](results)
            except Exception as exc:
                failed[f] = str(exc)
        return results, failed
