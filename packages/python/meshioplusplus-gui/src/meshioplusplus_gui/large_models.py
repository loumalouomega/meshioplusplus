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


def resolution_badge(n_cells, shown_cells, n_points=0, nodes_per_cell=4):
    """Text saying how much of a model a view draws and what that costs.

    ``shown_cells`` is the number of cells in the displayed (possibly
    decimated) mesh; the badge states the stride, the share shown and the
    approximate geometry bytes of both, so the cost of the active resolution
    is visible."""
    if n_cells < 0 or shown_cells < 0 or shown_cells > max(n_cells, 0):
        raise ValueError("shown cells must lie between 0 and the model's cells")
    if n_cells == 0:
        return "Empty model"
    full = estimate_bytes(n_points, n_cells, nodes_per_cell)["total"] // 2
    shown = estimate_bytes(n_points, shown_cells, nodes_per_cell)["total"] // 2
    if shown_cells == n_cells:
        return f"Full resolution: {n_cells} cells ({full / 2**20:.1f} MiB)"
    stride = -(-n_cells // max(shown_cells, 1))
    return (
        f"Decimated: {shown_cells} of {n_cells} cells (1 in {stride}, "
        f"{100 * shown_cells / n_cells:.1f}%), {shown / 2**20:.1f} of "
        f"{full / 2**20:.1f} MiB; picks resolve to the original cells"
    )


def refinement_levels(n_cells, start=500, factor=4):
    """Cell budgets of a progressive load: ``start``, then ``factor`` times
    more each step, ending at the full ``n_cells``."""
    if start < 1 or factor < 2:
        raise ValueError("start must be at least 1 and factor at least 2")
    levels = []
    level = start
    while level < n_cells:
        levels.append(level)
        level *= factor
    levels.append(max(n_cells, 1))
    return levels


def next_level(n_cells, current, start=500, factor=4):
    """The first level above ``current`` cells, or ``None`` at full detail."""
    for level in refinement_levels(n_cells, start, factor):
        if level > current:
            return level
    return None


def time_operation(fn, repeats=3):
    """Wall-clock seconds of ``fn()`` over ``repeats`` runs: best, mean and
    worst, so a benchmark row is not one noisy sample."""
    import time

    if repeats < 1:
        raise ValueError("repeats must be at least 1")
    spans = []
    for _ in range(repeats):
        start = time.perf_counter()
        fn()
        spans.append(time.perf_counter() - start)
    return dict(
        best=min(spans), mean=sum(spans) / len(spans), worst=max(spans), runs=repeats
    )


def machine_description():
    """A short declaration of the machine a benchmark ran on."""
    import os
    import platform

    return dict(
        system=platform.system(),
        release=platform.release(),
        machine=platform.machine(),
        python=platform.python_version(),
        cpus=os.cpu_count() or 0,
    )


def save_baseline(rows, path, label=""):
    """Record benchmark ``rows`` (``(name, timing)`` pairs) and the machine
    they ran on as JSON, so later runs can be compared with them."""
    import json

    data = dict(
        label=label,
        machine=machine_description(),
        rows={name: float(t["best"]) for name, t in rows},
    )
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, sort_keys=True)
    return data


def compare_baseline(rows, path, tolerance=0.25):
    """Compare ``rows`` with a recorded baseline.

    Each result has ``name``, ``baseline`` and ``best`` (seconds, ``None`` when
    missing on one side), ``ratio`` and a ``status``: ``"ok"``, ``"slower"``
    (more than ``tolerance`` above the baseline), ``"faster"`` or ``"new"``.
    Also returns whether the machine matches the one recorded."""
    import json

    with open(path, encoding="utf-8") as f:
        base = json.load(f)
    out = []
    for name, t in rows:
        then = base["rows"].get(name)
        now = float(t["best"])
        if then is None:
            out.append(
                dict(name=name, baseline=None, best=now, ratio=None, status="new")
            )
            continue
        ratio = now / then if then > 0 else float("inf")
        status = (
            "slower"
            if ratio > 1 + tolerance
            else "faster" if ratio < 1 - tolerance else "ok"
        )
        out.append(dict(name=name, baseline=then, best=now, ratio=ratio, status=status))
    return dict(
        results=out,
        same_machine=base.get("machine") == machine_description(),
        label=base.get("label", ""),
    )


def peak_memory_mib():
    """Peak resident memory of this process in MiB, or ``None`` where the
    platform does not report it."""
    try:
        import resource
        import sys

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except (ImportError, OSError):
        return None
    # Linux reports kibibytes, macOS bytes.
    return peak / (1024 * 1024 if sys.platform == "darwin" else 1024)


class BackgroundLoader:
    """Read several files on one worker thread while the interface stays
    usable: finished files are handed over one at a time, in request order,
    so the first can be shown while the others are still being read.

    ``reader(path)`` returns the mesh (default :func:`meshioplusplus.read`).
    :meth:`poll` returns what finished since the last call as
    ``(path, mesh, error)`` tuples; :meth:`cancel` stops the files not yet
    started and drops the result of a read still in flight, so nothing from a
    cancelled batch ever arrives. A new :meth:`start` cancels the old batch."""

    def __init__(self, reader=None):
        import threading

        self._reader = reader
        self._lock = threading.Lock()
        self._done = []
        self._generation = 0
        self.total = 0
        self.finished = 0
        self._thread = None

    def start(self, paths):
        import threading

        paths = list(paths)
        with self._lock:
            self._generation += 1
            generation = self._generation
            self._done = []
            self.total, self.finished = len(paths), 0
        self._thread = threading.Thread(
            target=self._run, args=(generation, paths), daemon=True
        )
        self._thread.start()
        return generation

    def _run(self, generation, paths):
        reader = self._reader
        if reader is None:
            import meshioplusplus as mio

            reader = mio.read
        for path in paths:
            with self._lock:
                if generation != self._generation:
                    return
            try:
                mesh, error = reader(path), None
            except Exception as exc:
                mesh, error = None, str(exc)
            with self._lock:
                if generation != self._generation:
                    return
                self._done.append((path, mesh, error))
                self.finished += 1

    def poll(self):
        with self._lock:
            out, self._done = self._done, []
        return out

    def cancel(self):
        with self._lock:
            self._generation += 1
            self._done = []
            self.total = self.finished = 0

    def wait(self, timeout=None):
        if self._thread is not None:
            self._thread.join(timeout)

    @property
    def busy(self):
        with self._lock:
            return self.finished < self.total


class ProxyIdMap:
    """Retain full-resolution source IDs across decimated proxy geometry (20.42.2)."""

    def __init__(self, source_ids):
        self.source_ids = [int(i) for i in source_ids]

    def resolve(self, proxy_id: int) -> int:
        return self.source_ids[int(proxy_id)]


def coalesce_seek(pending_frames):
    """Coalesce rapid timeline seeks, returning only the last requested frame (20.42.3)."""
    if not pending_frames:
        return None
    return pending_frames[-1]


def visible_blocks(mesh, planes) -> list:
    """Indices of cell blocks whose bounding box is not wholly outside any of
    the frustum ``planes`` (24 numbers, six ``a b c d`` with the inside
    positive, as VTK reports them)."""
    import numpy as np

    pts = np.asarray(mesh.points, float)
    pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])))
    planes = np.asarray(planes, float).reshape(6, 4)
    out = []
    for i, block in enumerate(mesh.cells):
        nodes = np.unique(np.asarray(block.data))
        lo, hi = pts[nodes].min(axis=0), pts[nodes].max(axis=0)
        corners = np.array(
            [[(lo, hi)[(k >> d) & 1][d] for d in range(3)] for k in range(8)]
        )
        outside = (corners @ planes[:, :3].T + planes[:, 3] < 0).all(axis=0)
        if not outside.any():
            out.append(i)
    return out


def refine_visible(mesh, planes, budget: int = 500):
    """A display mesh with the visible blocks at full detail while ``budget``
    lasts and every other block strided, plus the full-resolution cell index
    of each displayed cell."""
    import numpy as np

    import meshioplusplus as mio

    seen = set(visible_blocks(mesh, planes))
    sizes = [len(b) for b in mesh.cells]
    offsets = np.cumsum([0] + sizes)
    spare = max(budget - sum(sizes[i] for i in seen), 0)
    hidden = sum(n for i, n in enumerate(sizes) if i not in seen)
    stride_hidden = max(1, -(-hidden // max(spare, 1)))
    visible_total = sum(sizes[i] for i in seen)
    stride_seen = max(1, -(-visible_total // max(budget, 1)))
    blocks, source = [], []
    for i, block in enumerate(mesh.cells):
        kept = np.arange(0, sizes[i], stride_seen if i in seen else stride_hidden)
        if len(kept):
            blocks.append((block.type, np.asarray(block.data)[kept]))
            source.extend((offsets[i] + kept).tolist())
    return mio.Mesh(np.asarray(mesh.points), blocks), source
