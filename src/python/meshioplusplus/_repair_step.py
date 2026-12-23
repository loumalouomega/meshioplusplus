"""What the repair operations share: the call into the core and its report.

They are C++-core only, with no numpy twin: their decisions are exact predicates
and an order of cells that a second implementation would have to repeat to the
last bit.
"""

from __future__ import annotations

import json

from ._hull import _core_op

#: What the core gets for an option that was left at ``None``.
_WHEN_NONE = {
    "fill_value": float("nan"),
    "keep_boundaries": [],
    "region_for_new_cells": "",
    "steps": [],
    "types": [],
}


def run_step(name, mesh, **options):
    """The core's answer: ``mesh``, ``json`` (the report text every binding
    returns), ``summary`` (for a terminal) and ``defects_remain``."""
    for key, value in options.items():
        if value is None and key in _WHEN_NONE:
            options[key] = _WHEN_NONE[key]
        elif isinstance(_WHEN_NONE.get(key), list):
            # One name is a list of one, not of its letters.
            options[key] = [value] if isinstance(value, str) else list(value)
    return _core_op(name)(mesh, **options)


def public_step(name, mesh, return_report, **options):
    """``mesh``, or ``(mesh, report)``."""
    res = run_step(name, mesh, **options)
    if return_report:
        return res["mesh"], json.loads(res["json"])
    return res["mesh"]
