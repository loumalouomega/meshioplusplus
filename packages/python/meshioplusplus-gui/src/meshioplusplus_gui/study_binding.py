"""Bind study parameters to model entries (roadmap 20.32.1).  No Qt."""

from __future__ import annotations

KINDS = ("sketch", "material", "mesh", "solver")


def apply_case(session, row: dict, bindings: dict) -> dict:
    """Write one case's values where ``bindings`` say: ``{parameter:
    "kind:target"}`` with kinds sketch (a design parameter), material
    (``name.key``), mesh and solver (a control).  Returns what was set."""
    done = {}
    for name, value in row.items():
        where = bindings.get(name)
        if where is None:
            raise KeyError(f"parameter {name!r} is not bound")
        kind, _, target = where.partition(":")
        if kind not in KINDS or not target:
            raise ValueError(f"{where!r} is not kind:target with kind {KINDS}")
        if kind == "sketch":
            session.design_set_parameter(target, repr(float(value)))
        elif kind == "material":
            material, _, key = target.partition(".")
            session.__dict__.setdefault("_study_materials", {}).setdefault(
                material, {}
            )[key] = value
        else:
            session.__dict__.setdefault(f"_study_{kind}", {})[target] = value
        done[where] = value
    return done


def parameter_range_check(parameters, rules=()) -> list:
    """Problems with ranges, and rows that break a rule given as
    ``(a, "<=", b)`` between parameter names."""
    out = []
    for name, bounds in parameters.items():
        if isinstance(bounds, tuple) and not bounds[0] < bounds[1]:
            out.append(f"{name}: the low bound must be below the high bound")
        if isinstance(bounds, list) and not bounds:
            out.append(f"{name}: no choices")
    return out


def rule_filter(rules):
    """A feasibility test from ``(a, op, b)`` rules; names or numbers."""
    import operator

    ops = {
        "<=": operator.le,
        ">=": operator.ge,
        "<": operator.lt,
        ">": operator.gt,
        "!=": operator.ne,
    }

    def feasible(row):
        def value(x):
            return row[x] if isinstance(x, str) else x

        return all(ops[op](value(a), value(b)) for a, op, b in rules)

    return feasible
