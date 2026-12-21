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

    def parent_child_graph(self):
        """Return ``{name: {'parents': [...], 'children': [...]}}`` (20.14.1)."""
        graph = {
            f: {"parents": list(self.reads[f]), "children": []} for f in self.order
        }
        for f in self.order:
            for p in self.reads[f]:
                if p in graph:
                    graph[p]["children"].append(f)
        return graph

    def can_reorder(self, name, new_index):
        """Preview whether moving ``name`` to ``new_index`` preserves dependencies (20.14.5)."""
        if name not in self.reads:
            return False, f"unknown feature {name!r}"
        order = [f for f in self.order if f != name]
        new_index = max(0, min(len(order), int(new_index)))
        order.insert(new_index, name)
        pos = {f: i for i, f in enumerate(order)}
        for f in order:
            for p in self.reads[f]:
                if pos[p] > pos[f]:
                    return False, f"{f!r} depends on {p!r}"
        return True, "ok"

    def check_delete(self, name):
        """List every dependent feature before deleting ``name`` (20.14.5)."""
        return self.dependents(name)

    def replace_reference(self, name, old_ref, new_ref):
        """Replace a lost parent reference while guarding against cycles (20.14.5)."""
        if name not in self.reads:
            raise KeyError(name)
        if new_ref not in self.reads:
            raise KeyError(new_ref)
        if new_ref == name or new_ref in self.dependents(name):
            raise ValueError(f"replacing {old_ref!r} with {new_ref!r} creates a cycle")
        self.reads[name] = [new_ref if r == old_ref else r for r in self.reads[name]]


def pattern_positions(
    count,
    spacing,
    *,
    skipped=(),
    origin=(0.0, 0.0, 0.0),
    direction=(1.0, 0.0, 0.0),
):
    """Editable linear feature-pattern instances with optional skipped indices (20.14.4)."""
    import numpy as np

    o = np.asarray(origin, dtype=float)
    d = np.asarray(direction, dtype=float)
    nrm = float(np.linalg.norm(d))
    if nrm <= 0.0:
        raise ValueError("direction must be nonzero")
    d = d / nrm
    skip = set(int(i) for i in skipped)
    return [
        tuple(float(v) for v in (o + i * float(spacing) * d))
        for i in range(int(count))
        if i not in skip
    ]
