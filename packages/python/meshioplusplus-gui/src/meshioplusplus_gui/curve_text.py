"""Parse and summarise a pasted stress-strain table (no Qt)."""

from __future__ import annotations

import numpy as np

from . import material_curves as mc


def parse(text):
    """``strain stress`` rows separated by space, comma, semicolon or tab."""
    return numeric_columns(text, 2, "strain and stress")


def numeric_columns(text, count, description):
    """Parse numeric rows with comments into one array per column."""
    columns = [[] for _ in range(count)]
    for n, line in enumerate(text.splitlines(), 1):
        parts = line.split("#", 1)[0].replace(",", " ").replace(";", " ").split()
        if not parts:
            continue
        if len(parts) != count:
            raise ValueError(f"line {n}: expected {description}")
        try:
            for column, value in zip(columns, parts):
                column.append(float(value))
        except ValueError:
            raise ValueError(f"line {n}: not a number")
    return tuple(np.asarray(column) for column in columns)


def analyse(text, offset=0.002):
    """Problems, or modulus, yield stress, hardening slope and the bilinear
    curve for plotting."""
    e, s = parse(text)
    problems = mc.validate(e, s)
    if problems:
        return dict(problems=problems)
    out = dict(problems=[], strain=e, stress=s, modulus=mc.youngs_modulus(e, s))
    try:
        E, sy, H = mc.bilinear(e, s, offset)
    except ValueError as exc:
        out["problems"].append(str(exc))
        return out
    strain_y = sy / E
    top = e[-1]
    out.update(
        yield_stress=sy,
        hardening=H,
        bilinear=(
            np.array([0.0, strain_y, top]),
            np.array([0.0, sy, sy + H * (top - strain_y)]),
        ),
    )
    return out


def parse_temperature_tables(text):
    """``PROPERTY temperature:value ...`` lines -> ``{property: [(T, value)]}``.

    Temperatures must increase strictly within a property."""
    tables = {}
    for n, raw in enumerate(text.splitlines(), 1):
        words = raw.split("#", 1)[0].replace(",", " ").split()
        if not words:
            continue
        name, pairs = words[0], words[1:]
        if name in tables:
            raise ValueError(f"line {n}: {name} appears twice")
        if len(pairs) < 2:
            raise ValueError(
                f"line {n}: {name} needs at least two temperature:value pairs"
            )
        table = []
        for w in pairs:
            if ":" not in w:
                raise ValueError(f"line {n}: {w!r} is not temperature:value")
            t, v = w.split(":", 1)
            try:
                table.append((float(t), float(v)))
            except ValueError:
                raise ValueError(f"line {n}: {w!r} is not numeric")
        if any(b[0] <= a[0] for a, b in zip(table, table[1:])):
            raise ValueError(f"line {n}: temperatures must increase strictly")
        tables[name] = table
    return tables
