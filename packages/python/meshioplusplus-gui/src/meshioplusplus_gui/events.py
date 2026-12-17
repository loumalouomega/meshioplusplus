"""Limit episodes on time histories: hysteresis, gaps, rules and navigation.

Everything here is plain NumPy, so it is testable without Qt or VTK. A
:class:`Limit` turns a sampled history into :class:`Episode` objects. Several
channels combine into :class:`Occurrence` objects, and
:func:`occurrence_table` / :func:`write_occurrences` produce the review table.
"""

from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass, field
from typing import Optional, Sequence

import numpy as np

KINDS = ("upper", "lower", "band")
INTERPOLATIONS = ("linear", "hold")
RULES = ("any", "all", "sequence")


@dataclass(frozen=True)
class Limit:
    """An acceptance limit and how its crossings are read.

    ``hysteresis`` is the distance back inside the limit a value must travel
    before an episode ends. ``min_duration`` drops shorter episodes (unless a
    data edge cut them). ``interpolation`` is ``linear`` (crossing times are
    interpolated) or ``hold`` (the value is held until the next sample, so
    crossings happen at sample times). ``max_gap`` splits episodes across
    sample spacings larger than it; non-finite samples always split."""

    kind: str = "upper"
    upper: Optional[float] = None
    lower: Optional[float] = None
    hysteresis: float = 0.0
    min_duration: float = 0.0
    interpolation: str = "linear"
    max_gap: Optional[float] = None

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}")
        if self.interpolation not in INTERPOLATIONS:
            raise ValueError(f"interpolation must be one of {INTERPOLATIONS}")
        if self.kind in ("upper", "band") and self.upper is None:
            raise ValueError(f"a {self.kind} limit needs an upper value")
        if self.kind in ("lower", "band") and self.lower is None:
            raise ValueError(f"a {self.kind} limit needs a lower value")
        if self.kind == "band" and not self.lower < self.upper:
            raise ValueError("a band needs lower < upper")
        if self.hysteresis < 0 or self.min_duration < 0:
            raise ValueError("hysteresis and min_duration cannot be negative")
        if self.max_gap is not None and self.max_gap <= 0:
            raise ValueError("max_gap must be positive")
        if self.kind == "band" and self.hysteresis * 2 >= self.upper - self.lower:
            raise ValueError("hysteresis must be smaller than half the band")

    def excess(self, values):
        """Signed distance outside the limit: positive means violating."""
        v = np.asarray(values, dtype=float)
        if self.kind == "upper":
            return v - self.upper
        if self.kind == "lower":
            return self.lower - v
        return np.maximum(v - self.upper, self.lower - v)

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> "Limit":
        return cls(**data)


@dataclass
class Episode:
    """One contiguous stretch beyond a limit.

    ``entry_kind`` is ``crossing``, ``initial`` (already active at the first
    recorded sample) or ``gap`` (resumed after missing data). ``exit_kind`` is
    ``crossing``, ``gap`` or ``end`` (still active at the last sample); the
    latter two are unresolved and have no ``recovery_time``."""

    source: str
    entry: float
    exit: float
    entry_kind: str
    exit_kind: str
    peak_time: float
    peak_value: float
    severity: float
    entry_index: int
    peak_index: int
    exit_index: int

    @property
    def duration(self) -> float:
        return self.exit - self.entry

    @property
    def recovery_time(self) -> Optional[float]:
        """Time from the peak back to the exit, only for a resolved exit."""
        return self.exit - self.peak_time if self.exit_kind == "crossing" else None

    @property
    def unresolved(self) -> bool:
        return self.entry_kind != "crossing" or self.exit_kind != "crossing"


def _cross(t0, e0, t1, e1, level, linear):
    """Time at which the excess passes ``level`` between two samples."""
    if not linear or e1 == e0:
        return t1
    return t0 + (t1 - t0) * (level - e0) / (e1 - e0)


def detect_episodes(times, values, limit: Limit, source: str = "") -> tuple:
    """Return ``(episodes, gaps)`` for one history.

    ``gaps`` lists ``(start, end)`` intervals with no usable data: the span
    between the last valid sample and the next valid one around a non-finite
    sample or a spacing above ``limit.max_gap``. An episode active when a gap
    starts ends there (``exit_kind="gap"``); one still violating after it
    starts a new episode (``entry_kind="gap"``)."""
    t = np.asarray(times, dtype=float)
    v = np.asarray(values, dtype=float)
    if t.shape != v.shape or t.ndim != 1:
        raise ValueError("times and values must be matching 1-D arrays")
    finite = np.isfinite(t) & np.isfinite(v)
    index = np.flatnonzero(finite)
    if len(index) > 1 and np.any(np.diff(t[index]) <= 0):
        raise ValueError("Times must be strictly increasing")
    linear = limit.interpolation == "linear"
    excess = np.full(len(v), np.nan)
    excess[finite] = limit.excess(v[finite])
    h = limit.hysteresis
    episodes, gaps = [], []
    current = None  # dict of the open episode

    def close(kind, time, at):
        nonlocal current
        ep = current
        current = None
        episodes.append(
            Episode(
                source,
                ep["entry"],
                time,
                ep["entry_kind"],
                kind,
                float(t[ep["peak"]]),
                float(v[ep["peak"]]),
                float(excess[ep["peak"]]),
                ep["start"],
                ep["peak"],
                at,
            )
        )

    previous = None
    for i in index:
        if previous is not None:
            gap = limit.max_gap is not None and t[i] - t[previous] > limit.max_gap
            missing = i - previous > 1
            if gap or missing:
                gaps.append((float(t[previous]), float(t[i])))
                if current is not None:
                    close("gap", float(t[previous]), previous)
                previous = None
        e = excess[i]
        if current is None:
            if e > 0:
                if previous is None:
                    kind = "initial" if i == index[0] else "gap"
                    entry = float(t[i])
                else:
                    kind = "crossing"
                    entry = _cross(t[previous], excess[previous], t[i], e, 0.0, linear)
                current = dict(entry=entry, entry_kind=kind, start=i, peak=i)
        else:
            if e > excess[current["peak"]]:
                current["peak"] = i
            if e < -h:
                exit_time = _cross(t[previous], excess[previous], t[i], e, -h, linear)
                close("crossing", exit_time, i)
        previous = i
    if current is not None:
        close("end", float(t[previous]), previous)
    kept = [ep for ep in episodes if ep.duration >= limit.min_duration or ep.unresolved]
    return kept, gaps


def detect_entities(times, matrix, ids, limit: Limit, prefix: str = "") -> tuple:
    """Run :func:`detect_episodes` for every column of a frames x entities
    matrix. Sources are ``f"{prefix}{id}"``. Returns ``(episodes, gaps)`` with
    the gaps of every column in ``{source: [...]}`` form."""
    m = np.asarray(matrix, dtype=float)
    if m.ndim != 2 or m.shape[1] != len(ids):
        raise ValueError("matrix must be frames x len(ids)")
    out, gaps = [], {}
    for k, ident in enumerate(ids):
        name = f"{prefix}{ident}"
        eps, g = detect_episodes(times, m[:, k], limit, name)
        out.extend(eps)
        if g:
            gaps[name] = g
    out.sort(key=lambda e: (e.entry, e.source))
    return out, gaps


@dataclass
class Occurrence:
    """A combined event: when it started, ended and who contributed."""

    entry: float
    exit: float
    contributors: list = field(default_factory=list)  # Episodes, earliest first

    @property
    def duration(self) -> float:
        return self.exit - self.entry

    @property
    def earliest(self) -> Episode:
        return self.contributors[0]

    @property
    def governing(self) -> Episode:
        """The contributor with the largest excess (ties: earliest)."""
        return max(self.contributors, key=lambda e: (e.severity, -e.entry))

    @property
    def unresolved(self) -> bool:
        return any(e.unresolved for e in self.contributors)


def _merge(episodes: Sequence[Episode]) -> list:
    out = []
    for ep in sorted(episodes, key=lambda e: (e.entry, e.exit)):
        if out and ep.entry <= out[-1].exit:
            out[-1].exit = max(out[-1].exit, ep.exit)
            out[-1].contributors.append(ep)
        else:
            out.append(Occurrence(ep.entry, ep.exit, [ep]))
    return out


def combine(
    channels: dict,
    rule: str = "any",
    window: Optional[tuple] = None,
    within: Optional[float] = None,
) -> list:
    """Combine ``{channel: [Episode]}`` into occurrences.

    ``any`` merges overlapping episodes. ``all`` keeps the stretches where
    every channel is active at once. ``sequence`` follows the channel order:
    each later channel must start within ``within`` of the previous one's
    entry (and not before it). ``window`` is ``(start, end)`` and clips
    everything. Contributors are sorted by entry, so the first one is the
    earliest contributing sample."""
    if rule not in RULES:
        raise ValueError(f"rule must be one of {RULES}")
    names = list(channels)
    if not names:
        return []
    if window is not None and not window[0] < window[1]:
        raise ValueError("window must be (start, end) with start < end")

    def clip(items):
        if window is None:
            return list(items)
        return [e for e in items if e.exit >= window[0] and e.entry <= window[1]]

    lanes = {n: clip(channels[n]) for n in names}
    if rule == "any":
        occ = _merge([e for n in names for e in lanes[n]])
    elif rule == "all":
        occ = _intersect([_merge(lanes[n]) for n in names])
    else:
        if within is None or within < 0:
            raise ValueError("a sequence rule needs within >= 0")
        occ = _sequence(
            [sorted(lanes[n], key=lambda e: e.entry) for n in names], within
        )
    if window is not None:
        for o in occ:
            o.entry, o.exit = max(o.entry, window[0]), min(o.exit, window[1])
        occ = [o for o in occ if o.exit >= o.entry]
    for o in occ:
        o.contributors.sort(key=lambda e: (e.entry, e.source))
    return occ


def _intersect(lanes):
    result = lanes[0]
    for lane in lanes[1:]:
        merged = []
        for a in result:
            for b in lane:
                lo, hi = max(a.entry, b.entry), min(a.exit, b.exit)
                if lo < hi or (lo == hi and a.entry == a.exit == b.entry == b.exit):
                    merged.append(Occurrence(lo, hi, a.contributors + b.contributors))
        result = merged
    return result


def _sequence(lanes, within):
    result = []
    for first in lanes[0]:
        chain, anchor = [first], first
        for lane in lanes[1:]:
            nxt = next(
                (e for e in lane if anchor.entry <= e.entry <= anchor.entry + within),
                None,
            )
            if nxt is None:
                break
            chain.append(nxt)
            anchor = nxt
        else:
            result.append(
                Occurrence(
                    min(e.entry for e in chain), max(e.exit for e in chain), chain
                )
            )
    return result


def next_occurrence(occurrences, time, loop=False) -> Optional[Occurrence]:
    """The first occurrence entering strictly after ``time``; wraps to the
    first one when ``loop`` and none follows."""
    ordered = sorted(occurrences, key=lambda o: o.entry)
    for o in ordered:
        if o.entry > time:
            return o
    return ordered[0] if loop and ordered else None


def previous_occurrence(occurrences, time, loop=False) -> Optional[Occurrence]:
    """The last occurrence entering strictly before ``time``."""
    ordered = sorted(occurrences, key=lambda o: o.entry)
    for o in reversed(ordered):
        if o.entry < time:
            return o
    return ordered[-1] if loop and ordered else None


def playback_window(occurrence, lead_in=0.0, follow_up=0.0, bounds=None) -> tuple:
    """The span to play for an occurrence: lead-in before, follow-up after,
    clamped to ``bounds`` (the series time range) when given."""
    if lead_in < 0 or follow_up < 0:
        raise ValueError("lead_in and follow_up cannot be negative")
    start, end = occurrence.entry - lead_in, occurrence.exit + follow_up
    if bounds is not None:
        start, end = max(start, bounds[0]), min(end, bounds[1])
    return start, end


COLUMNS = (
    "occurrence",
    "entry",
    "exit",
    "duration",
    "limit",
    "peak",
    "peak_time",
    "governing_source",
    "earliest_source",
    "sources",
    "entry_kind",
    "exit_kind",
    "evidence_frames",
    "unresolved",
)


def _limit_text(limit: Optional[Limit]) -> str:
    if limit is None:
        return ""
    parts = []
    if limit.upper is not None:
        parts.append(f"<= {limit.upper:g}")
    if limit.lower is not None:
        parts.append(f">= {limit.lower:g}")
    return " and ".join(parts)


def occurrence_table(occurrences, limit: Optional[Limit] = None, gaps=None) -> list:
    """Rows (dicts keyed by :data:`COLUMNS`) for the occurrences, followed by
    one ``unresolved interval`` row per entry of ``gaps`` (a list of
    ``(start, end)`` or the ``{source: [...]}`` of :func:`detect_entities`)."""
    rows = []
    for k, o in enumerate(occurrences, 1):
        gov, first = o.governing, o.earliest
        frames = sorted(
            {
                i
                for e in o.contributors
                for i in (e.entry_index, e.peak_index, e.exit_index)
            }
        )
        kinds = {e.entry_kind for e in o.contributors}
        exits = {e.exit_kind for e in o.contributors}
        rows.append(
            {
                "occurrence": k,
                "entry": o.entry,
                "exit": o.exit,
                "duration": o.duration,
                "limit": _limit_text(limit),
                "peak": gov.peak_value,
                "peak_time": gov.peak_time,
                "governing_source": gov.source,
                "earliest_source": first.source,
                "sources": ";".join(dict.fromkeys(e.source for e in o.contributors)),
                "entry_kind": first.entry_kind if len(kinds) == 1 else "mixed",
                "exit_kind": next(iter(exits)) if len(exits) == 1 else "mixed",
                "evidence_frames": ";".join(map(str, frames)),
                "unresolved": o.unresolved,
            }
        )
    spans = []
    if isinstance(gaps, dict):
        for name, items in gaps.items():
            spans.extend((name, a, b) for a, b in items)
    else:
        spans = [("", a, b) for a, b in gaps or ()]
    for name, a, b in spans:
        row = dict.fromkeys(COLUMNS, "")
        row.update(
            occurrence="unresolved interval",
            entry=a,
            exit=b,
            duration=b - a,
            sources=name,
            unresolved=True,
        )
        rows.append(row)
    return rows


def write_occurrences(path, occurrences, limit=None, gaps=None) -> int:
    """Write :func:`occurrence_table` as CSV; returns the row count."""
    rows = occurrence_table(occurrences, limit, gaps)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: (
                        repr(float(x))
                        if isinstance(x, float) and math.isfinite(x)
                        else x
                    )
                    for k, x in row.items()
                }
            )
    return len(rows)
