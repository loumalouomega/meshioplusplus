"""Calculator definitions behind the Workflow tools dock (no Qt).

Each calculator is ``(key, title, params, function)`` where ``params`` are
``(name, label, kind, default)`` with kind ``float``, ``int`` or ``text`` and
``function(**values) -> str``. Keeping them here means the same calculations
run from tests, macros and the dock.
"""

from __future__ import annotations

import numpy as np

from . import (
    bl_design,
    blocking,
    connections,
    deck_inspect,
    laminate,
    material_curves,
    solver_capability,
    thermal_setup,
)


def _numbers(text):
    return [
        float(x)
        for x in text.replace(";", ",").replace("\n", ",").split(",")
        if x.strip()
    ]


def thermal(velocity, length, nu, alpha, k_fluid, k_solid):
    re = thermal_setup.reynolds(velocity, length, nu)
    pr = thermal_setup.prandtl(nu, alpha)
    h = thermal_setup.film_coefficient(
        thermal_setup.nusselt_flat_plate(re, pr), k_fluid, length
    )
    bi = thermal_setup.biot(h, length, k_solid)
    return "\n".join(
        [
            f"Re {re:.4g} ({thermal_setup.regime(re)}), Pr {pr:.4g}",
            f"h {h:.4g}, Bi {bi:.4g}",
        ]
        + thermal_setup.recommend(bi, re)
    )


def boundary_layer(y_plus, velocity, length, nu, ratio, thickness):
    y = bl_design.first_height(y_plus, velocity, length, nu)
    n = bl_design.count_for_thickness(y, ratio, thickness)
    _, tot = bl_design.layers(y, ratio, n)
    return f"First height {y:.4g}, {n} layers, stack {tot[-1]:.4g}, last layer {y * ratio ** (n - 1):.4g}"


def fasteners(count, radius, fx, fy, moment):
    pts = connections.circular_pattern([0, 0], radius, int(count))
    share = connections.shear_share(pts, [fx, fy], moment)
    k, mag = connections.critical_fastener(share)
    return f"Fastener {k + 1} governs with {mag:.4g}; mean {np.linalg.norm(share, axis=1).mean():.4g}"


def laminate_abd(angles, thickness, E1, E2, G12, nu12, symmetric):
    plies = [(a, thickness) for a in _numbers(angles)]
    lay = laminate.Layup(plies, dict(E1=E1, E2=E2, G12=G12, nu12=nu12), bool(symmetric))
    abd = lay.abd()
    return (
        f"{len(lay.plies)} plies, thickness {lay.thickness:.4g}, "
        f"{'symmetric' if lay.is_symmetric() else 'unsymmetric (coupled)'}\n"
        f"A11 {abd[0, 0]:.4g}, A22 {abd[1, 1]:.4g}, A66 {abd[2, 2]:.4g}, D11 {abd[3, 3]:.4g}"
    )


def curve(pairs):
    v = _numbers(pairs)
    if len(v) % 2:
        raise ValueError("enter strain, stress pairs")
    e, s = v[0::2], v[1::2]
    problems = material_curves.validate(e, s)
    if problems:
        return "Invalid curve: " + "; ".join(problems)
    E, sy, H = material_curves.bilinear(e, s)
    return f"E {E:.4g}, offset yield {sy:.4g}, hardening {H:.4g}"


def capability(problem, provided):
    items = [x.strip() for x in provided.replace("\n", ",").split(",") if x.strip()]
    gap = solver_capability.missing(problem.strip(), items)
    return "Ready to run" if not gap else "Still needed: " + ", ".join(gap)


def deck(text):
    blocks = deck_inspect.parse(text)
    bad = deck_inspect.undefined_references(
        blocks, {"SOLID SECTION": "MATERIAL", "SHELL SECTION": "MATERIAL"}
    )
    lines = [f"{k}: {n}" for k, n in sorted(deck_inspect.counts(blocks).items())]
    lines += [f"line {n}: {kw} uses undefined {name}" for n, kw, name in bad]
    lines.append(
        "Round trip: "
        + ("exact" if deck_inspect.round_trips(text) else "changes the deck")
    )
    return "\n".join(lines)


def sweep(length, first, ratio):
    layers = blocking.sweep_layers(length, first, ratio)
    return f"{len(layers)} layers, first {layers[0]:.4g}, last {layers[-1]:.4g}"


CALCULATORS = [
    (
        "thermal",
        "Thermal case",
        [
            ("velocity", "Velocity", "float", 1.0),
            ("length", "Length", "float", 0.1),
            ("nu", "Kinematic viscosity", "float", 1.5e-5),
            ("alpha", "Thermal diffusivity", "float", 2.1e-5),
            ("k_fluid", "Fluid conductivity", "float", 0.026),
            ("k_solid", "Solid conductivity", "float", 200.0),
        ],
        thermal,
    ),
    (
        "boundary_layer",
        "Boundary layer",
        [
            ("y_plus", "Target y+", "float", 1.0),
            ("velocity", "Velocity", "float", 10.0),
            ("length", "Length", "float", 1.0),
            ("nu", "Kinematic viscosity", "float", 1.5e-5),
            ("ratio", "Growth ratio", "float", 1.2),
            ("thickness", "Total thickness", "float", 0.01),
        ],
        boundary_layer,
    ),
    (
        "fasteners",
        "Fastener group",
        [
            ("count", "Fasteners", "int", 4),
            ("radius", "Pattern radius", "float", 0.05),
            ("fx", "Force x", "float", 1000.0),
            ("fy", "Force y", "float", 0.0),
            ("moment", "Moment", "float", 50.0),
        ],
        fasteners,
    ),
    (
        "laminate",
        "Laminate",
        [
            ("angles", "Ply angles", "text", "0, 45, -45, 90"),
            ("thickness", "Ply thickness", "float", 1e-3),
            ("E1", "E1", "float", 140e9),
            ("E2", "E2", "float", 10e9),
            ("G12", "G12", "float", 5e9),
            ("nu12", "nu12", "float", 0.3),
            ("symmetric", "Mirror (0/1)", "int", 1),
        ],
        laminate_abd,
    ),
    (
        "curve",
        "Material curve",
        [
            (
                "pairs",
                "strain, stress pairs",
                "text",
                "0, 0, 0.001, 200e6, 0.002, 300e6, 0.01, 340e6",
            )
        ],
        curve,
    ),
    (
        "capability",
        "Solver capability",
        [
            ("problem", "Problem type", "text", "modal"),
            ("provided", "Provided items", "text", "material:elastic, bc:fixed"),
        ],
        capability,
    ),
    (
        "deck",
        "Deck check",
        [
            (
                "text",
                "Deck",
                "text",
                "*MATERIAL, NAME=steel\n*SOLID SECTION, MATERIAL=steel, ELSET=all",
            )
        ],
        deck,
    ),
    (
        "sweep",
        "Sweep layers",
        [
            ("length", "Length", "float", 10.0),
            ("first", "First layer", "float", 0.5),
            ("ratio", "Growth ratio", "float", 1.2),
        ],
        sweep,
    ),
]


def run(key, **values):
    for k, _, params, fn in CALCULATORS:
        if k == key:
            conv = {"float": float, "int": int, "text": str}
            args = {n: conv[kind](values.get(n, d)) for n, _, kind, d in params}
            return fn(**args)
    raise KeyError(key)
