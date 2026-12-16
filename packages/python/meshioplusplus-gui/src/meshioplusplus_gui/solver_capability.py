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
