"""Operation reports as rows and as JSON. No Qt."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .project import atomic_write_text

#: A list longer than this is summarised rather than spelled out.
_SHOWN = 12


def jsonable(value):
    """``value`` with NumPy and sparse objects turned into plain JSON values."""
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.generic):
        return jsonable(value.item())
    if isinstance(value, np.ndarray):
        return jsonable(value.tolist())
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        return value if np.isfinite(value) else str(value)
    shape = getattr(value, "shape", None)
    if shape is not None:  # a sparse matrix
        return {"shape": list(shape), "stored": int(getattr(value, "nnz", 0))}
    return str(value)


def _cell(value) -> str:
    if isinstance(value, float):
        return f"{value:.6g}"
    if isinstance(value, list):
        if len(value) > _SHOWN:
            head = ", ".join(_cell(v) for v in value[:_SHOWN])
            return f"{len(value)} items: {head}, ..."
        return ", ".join(_cell(v) for v in value)
    return str(value)


def report_rows(report, prefix: str = "") -> list:
    """``(key, value)`` text rows of a report; nested keys are joined by dots."""
    value = jsonable(report) if not prefix else report
    if isinstance(value, dict):
        rows = []
        for key, item in value.items():
            rows += report_rows(item, f"{prefix}.{key}" if prefix else key)
        return rows or ([(prefix, "none")] if prefix else [])
    if isinstance(value, list) and any(isinstance(v, (dict, list)) for v in value):
        rows = []
        for i, item in enumerate(value[:_SHOWN]):
            rows += report_rows(item, f"{prefix}[{i}]")
        if len(value) > _SHOWN:
            rows.append((prefix, f"{len(value) - _SHOWN} more items (see the JSON)"))
        return rows
    return [(prefix or "value", _cell(value))]


def write_report(path, report) -> None:
    """Save ``report`` as indented JSON."""
    atomic_write_text(Path(path), json.dumps(jsonable(report), indent=2) + "\n")
