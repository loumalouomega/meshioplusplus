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
