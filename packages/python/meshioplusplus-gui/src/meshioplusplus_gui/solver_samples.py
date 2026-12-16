"""Raw integration-point results written by a solver (no Qt).

Reads the element-and-integration-point tables of a CalculiX ``.dat`` file
(``*EL PRINT``), the layout::

     stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time  0.1E+01

            1   1  1.0E+02 ...

into ``(cells, samples, components)`` arrays the Nodal recovery inspector
reads.  The layout was written from the solver's documentation and has not
been compared with output of a real run, so a table that does not parse
raises instead of guessing.
"""

from __future__ import annotations

import re

import numpy as np

_HEADER = re.compile(
    r"^\s*(?P<name>[A-Za-z][\w ]*?)\s*\(\s*elem\s*,\s*integ\.?\s*pnt\.?\s*,"
    r"(?P<cols>[^)]*)\)\s*for set\s+(?P<set>\S+)\s+and time\s+(?P<time>\S+)",
    re.IGNORECASE,
)


def parse_calculix_dat(text: str) -> list:
    """Every integration-point table in ``text`` as ``dict(name, set, time,
    columns, elements, samples, values)``: ``elements`` the element numbers
    in file order, ``samples`` the integration point numbers and ``values``
    the ``(rows, components)`` array. Raises ``ValueError`` for a table whose
    rows have the wrong number of numbers or that has no rows."""
    tables, current = [], None
    for number, line in enumerate(text.splitlines(), start=1):
        m = _HEADER.match(line)
        if m:
            cols = [c.strip() for c in m["cols"].split(",") if c.strip()]
            current = dict(
                name=m["name"].strip().lower(),
                set=m["set"],
                time=float(m["time"].replace("D", "E")),
                columns=cols,
                elements=[],
                samples=[],
                rows=[],
            )
            tables.append(current)
            continue
        if " for set " in line.lower():
            current = None  # another kind of table: its rows are not ours
            continue
        words = line.split()
        if current is None or not words:
            continue
        try:
            numbers = [float(w.replace("D", "E")) for w in words]
        except ValueError:
            current = None  # prose after the table
            continue
        if len(numbers) != 2 + len(current["columns"]):
            raise ValueError(
                f"line {number}: {len(numbers)} numbers, expected "
                f"{2 + len(current['columns'])} for {current['name']}"
            )
        current["elements"].append(int(numbers[0]))
        current["samples"].append(int(numbers[1]))
        current["rows"].append(numbers[2:])
    for t in tables:
        if not t["rows"]:
            raise ValueError(f"the {t['name']} table at time {t['time']:g} has no rows")
        t["values"] = np.asarray(t.pop("rows"), float)
    return tables


def parse_sample_table(text: str, name: str = "stresses") -> list:
    """Integration-point results from a plain table any solver's post-processing
    can write: one row per element and integration point, separated by commas,
    semicolons, tabs or spaces, ``element, point, c1, c2, ...``. An optional
    header row names the columns (``element``, ``point`` or ``ip`` or
    ``sample``, an optional ``time``, then the components); without one the
    first two columns are the element and the point and time is 0. Rows with
    different times become different tables. Returns the same dicts as
    :func:`parse_calculix_dat` with ``name`` as their quantity. Raises
    ``ValueError`` for a ragged row, a non-numeric value or no rows."""
    rows, header = [], None
    for number, line in enumerate(text.splitlines(), start=1):
        words = [w for w in re.split(r"[,;\t ]+", line.strip()) if w]
        if not words or words[0].startswith("#"):
            continue
        try:
            nums = [float(w.replace("D", "E")) for w in words]
        except ValueError:
            if rows:
                raise ValueError(f"line {number}: not a number") from None
            header = [w.strip().lower() for w in words]
            continue
        rows.append((number, nums))
    if not rows:
        raise ValueError("the table has no rows")
    width = len(rows[0][1])
    for number, nums in rows:
        if len(nums) != width:
            raise ValueError(f"line {number}: {len(nums)} values, expected {width}")
    if header is not None and len(header) != width:
        raise ValueError(f"the header has {len(header)} names for {width} columns")
    names = header or ["element", "point"] + [f"c{i}" for i in range(1, width - 1)]
    point = next((i for i, n in enumerate(names) if n in ("point", "ip", "sample")), 1)
    element = next((i for i, n in enumerate(names) if n == "element"), 0)
    when = names.index("time") if "time" in names else None
    skip = {point, element} | ({when} if when is not None else set())
    comps = [i for i in range(width) if i not in skip]
    if not comps or point == element:
        raise ValueError("the table needs an element, a point and a value column")
    by_time = {}
    for _, nums in rows:
        t = nums[when] if when is not None else 0.0
        by_time.setdefault(t, []).append(nums)
    tables = []
    for t in sorted(by_time):
        data = by_time[t]
        tables.append(
            dict(
                name=name.lower(),
                set="ALL",
                time=float(t),
                columns=[names[i] for i in comps],
                elements=[int(r[element]) for r in data],
                samples=[int(r[point]) for r in data],
                values=np.asarray([[r[i] for i in comps] for r in data], float),
            )
        )
    return tables


def to_cell_field(table: dict, n_cells: int, element_ids=None):
    """Arrange ``table`` as ``(n_cells, samples, components)``.

    ``element_ids`` gives the solver's element number of each global cell, in
    order; by default element ``k`` is cell ``k - 1``. Cells the table does
    not mention are NaN. Raises ``ValueError`` for an element that maps to no
    cell or elements with different numbers of integration points."""
    ids = (
        np.arange(1, n_cells + 1)
        if element_ids is None
        else np.asarray(element_ids, int)
    )
    if len(ids) != n_cells:
        raise ValueError("give one element number per cell")
    cell_of = {int(e): c for c, e in enumerate(ids)}
    elements = np.asarray(table["elements"], int)
    per = {}
    for e, s in zip(elements, table["samples"]):
        per[int(e)] = max(per.get(int(e), 0), int(s))
    counts = set(per.values())
    if len(counts) != 1:
        raise ValueError("the elements have different numbers of integration points")
    n_samples = counts.pop()
    out = np.full((n_cells, n_samples, table["values"].shape[1]), np.nan)
    for e, s, row in zip(elements, table["samples"], table["values"]):
        if int(e) not in cell_of:
            raise ValueError(f"element {int(e)} does not match any cell")
        out[cell_of[int(e)], int(s) - 1] = row
    return out
