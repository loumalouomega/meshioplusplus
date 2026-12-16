"""Memory budgeting, bounded frame cache and stale-read handling (no Qt)."""

from __future__ import annotations

from collections import OrderedDict


def estimate_bytes(
    n_points, n_cells, nodes_per_cell=4, fields=(), frames=1, gpu_copies=1
):
    """Pre-open estimate in bytes. ``fields`` is a list of
    ``(entity, components)`` with ``entity`` "point" or "cell"."""
    geometry = n_points * 3 * 8
    connectivity = n_cells * nodes_per_cell * 8
    data = sum((n_points if e == "point" else n_cells) * c * 8 for e, c in fields)
    cpu = geometry + connectivity + data * frames
    return dict(
        geometry=geometry,
        connectivity=connectivity,
        fields=data * frames,
        gpu=(geometry + connectivity + data) * gpu_copies,
        total=cpu + (geometry + connectivity + data) * gpu_copies,
    )


class FrameCache:
    """LRU cache with a byte budget; every eviction records its reason."""

    def __init__(self, budget):
        self.budget, self.used = budget, 0
        self._items = OrderedDict()
        self.evictions = []

    def get(self, key):
        if key in self._items:
            self._items.move_to_end(key)
            return self._items[key][0]
        return None

    def put(self, key, value, size):
        if size > self.budget:
            raise ValueError("item larger than the cache budget")
        if key in self._items:
            self.used -= self._items.pop(key)[1]
        while self.used + size > self.budget:
            old, (_, s) = self._items.popitem(last=False)
            self.used -= s
            self.evictions.append((old, "budget"))
        self._items[key] = (value, size)
        self.used += size

    def drop_except(self, keep):
        """Invalidate everything not in ``keep`` (dataset changed)."""
        for k in [k for k in self._items if k not in keep]:
            self.used -= self._items.pop(k)[1]
            self.evictions.append((k, "stale"))

    def __contains__(self, key):
        return key in self._items

    def keys(self):
        return list(self._items)


class FrameScheduler:
    """Only the most recent request becomes active; late results for older
    requests are discarded, and rapid seeks coalesce."""

    def __init__(self):
        self.generation = 0
        self.active = None

    def request(self, frame):
        self.generation += 1
        return self.generation, frame

    def complete(self, token, result):
        generation, frame = token
        if generation != self.generation:
            return False
        self.active = (frame, result)
        return True


def pick_full_resolution(proxy_ids, picked):
    """Source IDs behind a decimated proxy cell, so exact answers use the
    original data. ``proxy_ids`` maps proxy index -> original ID."""
    return int(proxy_ids[picked])
