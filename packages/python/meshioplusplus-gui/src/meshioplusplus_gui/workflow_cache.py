"""Deterministic step cache with invalidation reasons (no Qt)."""

from __future__ import annotations

import hashlib
import json


def step_key(inputs: dict, params: dict, provider: str = "") -> dict:
    """Components of a cache key; kept apart so a mismatch can be explained."""

    def h(o):
        return hashlib.sha256(json.dumps(o, sort_keys=True).encode()).hexdigest()

    return dict(inputs=h(inputs), params=h(params), provider=provider)


class WorkflowCache:
    """Maps step name -> (key, result). A step reruns only when its inputs,
    parameters or provider change, or an upstream step reran."""

    def __init__(self):
        self._store = {}

    def invalid_reason(self, name, key, upstream_reran=False):
        old = self._store.get(name)
        if old is None:
            return "not cached"
        if upstream_reran:
            return "upstream step reran"
        for part in ("inputs", "params", "provider"):
            if old[0][part] != key[part]:
                return f"{part} changed"
        return None

    def run(self, steps, inputs):
        """``steps``: list of ``(name, params, provider, fn)`` in dependency
        order; each ``fn(previous_result, params)``. Returns ``(result,
        report)`` where report maps name -> "cached" or the rerun reason."""
        report, value, reran = {}, inputs, False
        for name, params, provider, fn in steps:
            key = step_key({"in": _digest(value)}, params, provider)
            reason = self.invalid_reason(name, key, reran)
            if reason is None:
                value = self._store[name][1]
                report[name] = "cached"
            else:
                value = fn(value, params)
                self._store[name] = (key, value)
                report[name] = reason
                reran = True
        return value, report


def _digest(value):
    return hashlib.sha256(repr(value).encode()).hexdigest()
