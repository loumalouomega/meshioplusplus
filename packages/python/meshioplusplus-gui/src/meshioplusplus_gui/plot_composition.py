"""Linked plot panels, shared cursors and layout grids (no Qt)."""

from __future__ import annotations

import numpy as np


class Panel:
    def __init__(self, name, xlabel, ylabel, unit=""):
        self.name, self.xlabel, self.ylabel, self.unit = name, xlabel, ylabel, unit
        self.curves = {}

    def add(self, label, x, y):
        self.curves[label] = (np.asarray(x, float), np.asarray(y, float))

    def value_at(self, x):
        return {k: float(np.interp(x, cx, cy)) for k, (cx, cy) in self.curves.items()}


class Composition:
    """Panels that share one cursor and optionally one x range."""

    def __init__(self, panels):
        self.panels = list(panels)
        self.cursor = None
        self.linked = True

    def set_cursor(self, x):
        self.cursor = float(x)
        return {p.name: p.value_at(x) for p in self.panels}

    def shared_range(self):
        xs = [c[0] for p in self.panels for c in p.curves.values()]
        return (min(x.min() for x in xs), max(x.max() for x in xs))

    def mismatched_units(self):
        """Panels plotted on one y axis whose units differ."""
        units = {p.unit for p in self.panels if p.unit}
        return sorted(units) if len(units) > 1 else []


def grid_layout(count, columns=2):
    """(row, column, row_span, col_span) for ``count`` panels, the last one
    spanning when the grid is ragged."""
    rows = -(-count // columns)
    cells = [(i // columns, i % columns, 1, 1) for i in range(count)]
    rem = count % columns
    if rem:
        r, c, _, _ = cells[-1]
        cells[-1] = (r, c, 1, columns - c)
    return rows, cells
