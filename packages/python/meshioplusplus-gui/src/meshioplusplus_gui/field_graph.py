"""Derived-field dependency graph with minimal invalidation (no Qt)."""

from __future__ import annotations


class FieldGraph:
    """Derived fields name the fields their expression reads. Changing one
    marks exactly its transitive dependents stale."""

    def __init__(self):
        self.deps = {}
        self.stale = set()

    def define(self, name, reads):
        reads = list(reads)
        if name in self._closure(reads):
            raise ValueError(f"{name!r} would depend on itself")
        self.deps[name] = reads
        self.stale.add(name)

    def _closure(self, names):
        seen, stack = set(), list(names)
        while stack:
            n = stack.pop()
            if n not in seen:
                seen.add(n)
                stack.extend(self.deps.get(n, ()))
        return seen

    def dependents(self, name):
        out, changed = set(), True
        while changed:
            changed = False
            for k, reads in self.deps.items():
                if k not in out and (name in reads or out & set(reads)):
                    out.add(k)
                    changed = True
        return out

    def changed(self, name):
        hit = self.dependents(name)
        self.stale |= hit
        return sorted(hit)

    def order(self):
        """Evaluation order of the stale fields (dependencies first)."""
        done, out = set(), []

        def visit(n):
            if n in done or n not in self.stale:
                return
            done.add(n)
            for r in self.deps.get(n, ()):
                visit(r)
            out.append(n)

        for n in sorted(self.stale):
            visit(n)
        return out

    def computed(self, name):
        self.stale.discard(name)

    def explain(self, name):
        """Why a field is stale: the stale inputs it reads, transitively."""
        return sorted((self._closure(self.deps.get(name, ())) & self.stale) - {name})


def time_derivative_nonuniform(times, values):
    """Derivative on irregular times via a 3-point quadratic Lagrange stencil (20.33.4).

    Exact for quadratic histories at every interior and boundary sample when at
    least three strictly increasing times are given.
    """
    import numpy as np

    t = np.asarray(times, dtype=float)
    y = np.asarray(values, dtype=float)
    if len(t) < 3 or len(t) != len(y):
        raise ValueError("need at least 3 matching time/value samples")
    if np.any(np.diff(t) <= 0.0):
        raise ValueError("times must be strictly increasing")
    dy = np.empty_like(y)
    for i in range(len(t)):
        if i == 0:
            i0, i1, i2 = 0, 1, 2
        elif i == len(t) - 1:
            i0, i1, i2 = len(t) - 3, len(t) - 2, len(t) - 1
        else:
            i0, i1, i2 = i - 1, i, i + 1
        t0, t1, t2 = t[i0], t[i1], t[i2]
        ti = t[i]
        l0 = ((ti - t1) + (ti - t2)) / ((t0 - t1) * (t0 - t2))
        l1 = ((ti - t0) + (ti - t2)) / ((t1 - t0) * (t1 - t2))
        l2 = ((ti - t0) + (ti - t1)) / ((t2 - t0) * (t2 - t1))
        dy[i] = l0 * y[i0] + l1 * y[i1] + l2 * y[i2]
    return dy


def freeze_field(values, recipe: str, revision: str):
    """Freeze a derived field into an independent copy carrying its recipe and revision (20.33.5)."""
    import numpy as np

    return {
        "values": np.array(values, copy=True),
        "frozen": True,
        "recipe": str(recipe),
        "source_revision": str(revision),
    }
