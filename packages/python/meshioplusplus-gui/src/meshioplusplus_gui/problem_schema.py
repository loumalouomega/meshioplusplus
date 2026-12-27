"""Versioned declarative problem types, solver support, export preview and
migration (roadmap 20.24).  No Qt."""

from __future__ import annotations

import copy
import difflib

from .solver_capability import capability_matrix, evaluate_schema

HEAT = {
    "name": "steady heat",
    "version": 2,
    "fields": [
        {
            "name": "conductivity",
            "type": "float",
            "required": True,
            "min": 0,
            "entity": "material",
            "help": "W/(m K)",
        },
        {
            "name": "wall",
            "type": "choice",
            "choices": ["temperature", "convection"],
            "default": "temperature",
            "entity": "surface region",
        },
        {
            "name": "wall_temperature",
            "type": "float",
            "required": True,
            "min": 0,
            "visible_when": {"wall": "temperature"},
            "entity": "surface region",
        },
        {
            "name": "film_coefficient",
            "type": "float",
            "required": True,
            "min": 0,
            "visible_when": {"wall": "convection"},
            "entity": "surface region",
            "help": "W/(m2 K)",
            "feature": "convection",
        },
        {
            "name": "ambient_temperature",
            "type": "float",
            "required": True,
            "min": 0,
            "visible_when": {"wall": "convection"},
            "entity": "surface region",
            "feature": "convection",
        },
    ],
    "keys": {
        "conductivity": "*CONDUCTIVITY",
        "wall_temperature": "*BOUNDARY, TEMPERATURE",
        "film_coefficient": "*FILM",
        "ambient_temperature": "*AMPLITUDE, AMBIENT",
    },
    # field renames from version 1 to 2
    "migrations": {
        1: {"rename": {"h": "film_coefficient"}, "add": {"wall": "temperature"}}
    },
}

#: what each solver release can express: supported, approximate, unavailable.
#: Keys are a plain feature or ``category:name``.
SOLVERS = {
    "calculix 2.21": {
        "convection": "supported",
        "radiation": "approximate",
        "element:tetra10": "supported",
        "element:hexahedron8": "supported",
        "element:wedge15": "supported",
        "law:linear conduction": "supported",
        "law:temperature dependent": "supported",
        "stage:steady": "supported",
        "stage:transient": "supported",
        "output:temperature": "supported",
        "output:heat flux": "supported",
    },
    "calculix 2.10": {
        "radiation": "unavailable",
        "element:tetra10": "supported",
        "element:hexahedron8": "supported",
        "element:wedge15": "approximate",
        "law:linear conduction": "supported",
        "stage:steady": "supported",
        "output:temperature": "supported",
    },
    "kratos 10": {
        "convection": "supported",
        "element:tetra10": "approximate",
        "element:hexahedron8": "supported",
        "law:linear conduction": "supported",
        "stage:steady": "supported",
        "stage:transient": "approximate",
        "output:temperature": "supported",
    },
}

#: the rows every matrix shows beside the features a case needs
CATEGORIES = sorted({k for caps in SOLVERS.values() for k in caps if ":" in k})


def matrix(features=(), catalogue=None) -> list:
    """``(solver, category, name, state)`` rows for element families, laws,
    stages, outputs and the given features."""
    catalogue = catalogue or SOLVERS
    wanted = list(features) + [k for k in CATEGORIES]
    table = capability_matrix(catalogue, wanted)
    rows = []
    for solver, states in table.items():
        for key, state in states.items():
            category, _, name = key.rpartition(":")
            rows.append((solver, category or "feature", name, state))
    return rows


def check_schema(schema) -> list:
    """What is wrong with a schema definition itself."""
    out = []
    if not isinstance(schema.get("version"), int):
        out.append("the schema needs an integer version")
    names = [f.get("name") for f in schema.get("fields", [])]
    if len(set(names)) != len(names) or None in names:
        out.append("field names must be present and unique")
    for field in schema.get("fields", []):
        for key in field.get("visible_when") or {}:
            if key not in names:
                out.append(f"{field.get('name')}: visibility refers to unknown {key!r}")
        if field.get("type") == "choice" and not field.get("choices"):
            out.append(f"{field.get('name')}: a choice needs choices")
    return out


def form(schema, values) -> dict:
    """The generated form: visible fields with their entity links, why the
    others are hidden, errors and whether export is allowed."""
    bad = check_schema(schema)
    if bad:
        raise ValueError("; ".join(bad))
    out = evaluate_schema(schema["fields"], values)
    out["links"] = {
        f["name"]: f.get("entity", "")
        for f in schema["fields"]
        if f["name"] in out["visible"]
    }
    return out


def support(schema, values, solver: str, catalogue=None) -> dict:
    """The unsupported settings of one solver release, by field name."""
    catalogue = catalogue or SOLVERS
    if solver not in catalogue:
        raise KeyError(f"unknown solver {solver!r}")
    shown = form(schema, values)["visible"]
    features = sorted(
        {
            f["feature"]
            for f in schema["fields"]
            if f["name"] in shown and "feature" in f
        }
    )
    matrix = capability_matrix(catalogue, features)
    states = matrix[solver]
    bad = [
        dict(field=f["name"], feature=f["feature"], state=states[f["feature"]])
        for f in schema["fields"]
        if f["name"] in shown
        and f.get("feature")
        and states[f["feature"]] != "supported"
    ]
    return dict(matrix=matrix, unsupported=bad)


def deck(schema, values) -> str:
    """The exporter keys of the visible values."""
    state = form(schema, values)
    if not state["export_allowed"]:
        raise ValueError("cannot export: " + "; ".join(state["errors"]))
    lines = []
    for name, value in state["visible"].items():
        key = schema.get("keys", {}).get(name)
        if key and value is not None:
            lines += [key, f"{value}"]
    unknown = sorted(set(values) - {f["name"] for f in schema["fields"]})
    if unknown:
        lines.append("** review, unknown settings: " + ", ".join(unknown))
    return "\n".join(lines) + "\n"


def deck_diff(schema, values, previous: str = "") -> str:
    """A dry run: what an export would change in ``previous``."""
    return "".join(
        difflib.unified_diff(
            previous.splitlines(True),
            deck(schema, values).splitlines(True),
            "current",
            "proposed",
        )
    )


def migration_preview(schema, case) -> dict:
    """How a saved case (``{version, values}``) would look in this schema; the
    original is left alone until ``migrate`` is called."""
    old = copy.deepcopy(case)
    values, notes = dict(old["values"]), []
    version = old.get("version", 1)
    while version < schema["version"]:
        step = schema.get("migrations", {}).get(version)
        if step is None:
            raise ValueError(f"no migration from version {version}")
        for a, b in step.get("rename", {}).items():
            if a in values:
                values[b] = values.pop(a)
                notes.append(f"renamed {a} to {b}")
        for name, default in step.get("add", {}).items():
            if name not in values:
                values[name] = default
                notes.append(f"added {name} = {default!r}")
        version += 1
    return dict(version=version, values=values, notes=notes)


def compatibility(schema, samples) -> list:
    """Run sample cases; each must migrate and pass its form."""
    out = []
    for name, case in samples.items():
        try:
            new = migration_preview(schema, case)
            errors = form(schema, new["values"])["errors"]
        except ValueError as exc:
            errors = [str(exc)]
        out.append(dict(sample=name, ok=not errors, errors=errors))
    return out
