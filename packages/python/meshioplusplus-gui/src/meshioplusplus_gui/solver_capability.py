"""Problem types and what a solver must support (no Qt)."""

from __future__ import annotations

PROBLEMS = {
    "static_structural": dict(
        requires={"material:elastic", "bc:fixed", "load"},
        fields={"displacement", "stress"},
    ),
    "modal": dict(
        requires={"material:elastic", "material:density", "bc:fixed"},
        fields={"frequency", "mode_shape"},
    ),
    "heat_transfer": dict(
        requires={"material:conductivity", "bc:temperature_or_flux"},
        fields={"temperature"},
    ),
    "transient_thermal": dict(
        requires={
            "material:conductivity",
            "material:specific_heat",
            "material:density",
            "initial:temperature",
        },
        fields={"temperature"},
    ),
    "flow": dict(
        requires={"material:viscosity", "bc:inlet", "bc:outlet"},
        fields={"velocity", "pressure"},
    ),
}


def missing(problem, provided):
    """Items still needed before the case can run, sorted."""
    if problem not in PROBLEMS:
        raise KeyError(f"unknown problem type {problem!r}")
    return sorted(PROBLEMS[problem]["requires"] - set(provided))


def unsupported(problem, solver_features):
    """Required items the chosen solver does not declare it handles."""
    return sorted(PROBLEMS[problem]["requires"] - set(solver_features))


def solvers_for(problem, catalogue):
    """Solvers from ``{name: set(problem types)}`` that can run it."""
    return sorted(n for n, kinds in catalogue.items() if problem in kinds)


def outputs(problem):
    return sorted(PROBLEMS[problem]["fields"])


def evaluate_schema(schema, values):
    """Validate declarative problem-type inputs with conditional visibility (20.24.1, 20.24.2).

    Each item in ``schema`` is a dict with ``name``, optional ``required``,
    ``default``, ``min``, ``max``, ``choices``, and ``visible_when``
    (``{other_key: expected_value}``).
    """
    visible = {}
    hidden_reasons = {}
    errors = []
    for field in schema:
        name = field["name"]
        cond = field.get("visible_when") or {}
        unmet = [
            f"{k}={v!r} (got {values.get(k)!r})"
            for k, v in cond.items()
            if values.get(k) != v
        ]
        if unmet:
            hidden_reasons[name] = "hidden because " + ", ".join(unmet)
            continue
        val = values.get(name, field.get("default"))
        visible[name] = val
        if field.get("required") and val is None:
            errors.append(f"missing required field {name!r}")
            continue
        if val is not None:
            if "choices" in field and val not in field["choices"]:
                errors.append(f"{name!r} must be one of {list(field['choices'])}")
            if "min" in field and float(val) < float(field["min"]):
                errors.append(f"{name!r} below minimum {field['min']}")
            if "max" in field and float(val) > float(field["max"]):
                errors.append(f"{name!r} above maximum {field['max']}")
    return {
        "visible": visible,
        "hidden_reasons": hidden_reasons,
        "errors": errors,
        "export_allowed": not errors,
    }


def capability_matrix(solvers: dict[str, dict[str, str]], requested: list[str]):
    """Build solver x capability matrix with supported/approximate/unavailable states (20.24.3)."""
    return {
        solver: {feat: caps.get(feat, "unavailable") for feat in requested}
        for solver, caps in sorted(solvers.items())
    }
