"""Calculator definitions behind the Workflow tools dock (no Qt).

Each calculator is ``(key, title, params, function)`` where ``params`` are
``(name, label, kind, default)`` with kind ``float``, ``int`` or ``text`` and
``function(**values) -> str``. Keeping them here means the same calculations
run from tests, macros and the dock.
"""

from __future__ import annotations

import json

import numpy as np

from . import (
    bl_design,
    blocking,
    connections,
    constraint_solver,
    deck_inspect,
    design_exploration,
    diagnostics_bundle,
    extension_check,
    feature_tree,
    field_graph,
    idealisation,
    interference,
    laminate,
    load_functions,
    material_curves,
    modal,
    section_drawing,
    signal_analysis,
    solver_capability,
    solver_log,
    streamlines,
    stress_recovery,
    thermal_setup,
    workspace,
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


def log_review(text):
    d = solver_log.parse(text)
    s = solver_log.summary(d)
    lines = [f"{s['error']} errors, {s['warning']} warnings, {s['note']} notes"]
    for x in d:
        objs = "; ".join(f"{k} {', '.join(v)}" for k, v in x["objects"].items())
        lines.append(
            f"line {x['line']} [{x['level']}] {objs or 'no model object named'}"
        )
    return "\n".join(lines)


def design_plan(kind, parameters, samples, seed):
    bounds = {}
    for part in parameters.replace("\n", ";").split(";"):
        if part.strip():
            name, lo, hi = [x.strip() for x in part.split(",")]
            bounds[name] = (float(lo), float(hi))
    if not bounds:
        raise ValueError("enter name, low, high per line")
    if kind.strip() == "factorial":
        names, x = design_exploration.full_factorial(
            {k: np.linspace(lo, hi, int(samples)) for k, (lo, hi) in bounds.items()}
        )
    else:
        names, x = design_exploration.latin_hypercube(bounds, int(samples), int(seed))
    return f"{len(x)} cases over {', '.join(names)}\nfirst: " + ", ".join(
        f"{v:.4g}" for v in x[0]
    )


def load_case(dead, wind, factor_dead, factor_wind, ramp_end, time):
    loads = {"dead": [dead], "wind": [wind]}
    fns = {"wind": load_functions.TimeFunction("ramp", start=0.0, end=ramp_end)}
    c = load_functions.Combination("case", {"dead": factor_dead, "wind": factor_wind})
    return f"Combination at t={time:g}: {float(c.evaluate(loads, fns, time)[0]):.6g}"


def parameters(definitions):
    defs = {}
    for line in definitions.splitlines():
        if line.strip():
            k, _, v = line.partition("=")
            defs[k.strip()] = v.strip()
    values = constraint_solver.resolve(defs)
    return "\n".join(f"{k} = {v:.6g}" for k, v in sorted(values.items()))


def spectrum(pairs):
    v = _numbers(pairs)
    t, y = v[0::2], v[1::2]
    if len(t) < 4 or len(t) != len(y):
        raise ValueError("enter at least four time, value pairs")
    return f"Dominant frequency {signal_analysis.dominant_frequency(t, y):.4g}"


def extensions(spec):
    data = json.loads(spec)
    found = extension_check.conflicts(data)
    if not found:
        return "No shortcut conflicts among enabled extensions"
    return "\n".join(f"{k}: " + ", ".join(f"{n} ({a})" for n, a in v) for k, v in found)


def shortcuts(spec):
    data = {(c, k): a for c, k, a in json.loads(spec)}
    found = workspace.shortcut_conflicts(data)
    if not found:
        return "No conflicts"
    return "\n".join(f"{k}: {a[0]}={a[1]} vs {b[0]}={b[1]}" for k, a, b in found)


def redact(text):
    return diagnostics_bundle.redact(text)


def stream(omega, radius, step, steps):
    pts, why = streamlines.rk4(
        lambda x: np.array([-omega * x[1], omega * x[0]]),
        [radius, 0.0],
        step,
        int(steps),
    )
    return f"Length {streamlines.length(pts):.4g}, {len(pts)} points, stopped: {why}"


def sketch_rectangle(width, height, expression_width, expression_height):
    params = constraint_solver.resolve(
        {"w": expression_width or width, "h": expression_height or height}
    )
    from .constraint_solver import Sketch

    sk = Sketch(
        [
            [0, 0],
            [params["w"] * 0.8, 0.1],
            [params["w"] * 0.8, params["h"] * 0.9],
            [0.1, params["h"] * 0.9],
        ]
    )
    sk.fix(0, (0, 0))
    sk.horizontal(0, 1)
    sk.vertical(1, 2)
    sk.horizontal(2, 3)
    sk.vertical(3, 0)
    sk.distance(0, 1, params["w"])
    sk.distance(1, 2, params["h"])
    info = sk.solve()
    return (
        f"w={params['w']:.6g}, h={params['h']:.6g}; "
        f"{'solved' if info['converged'] else 'did not converge'}, "
        f"{info['dof']} free degrees of freedom, corner "
        + ", ".join(f"{v:.4g}" for v in sk.points[2])
    )


def parts_interference(spec, tolerance):
    parts = {k: np.asarray(v, float) for k, v in json.loads(spec).items()}
    pairs = interference.pairs(parts, tolerance)
    if not pairs:
        return "No interference"
    return "\n".join(f"{a} and {b} overlap by {d:.4g}" for a, b, d in pairs)


def block_check(spec):
    data = json.loads(spec)
    blocks = [blocking.Block(n, d) for n, d in data["blocks"].items()]
    links = [tuple(x) for x in data["links"]]
    bad = blocking.link_check(blocks, links)
    if not bad:
        return f"Consistent: {blocking.total_cells(blocks)} cells"
    blocking.propagate(blocks, links)
    return (
        f"{len(bad)} mismatched link(s); propagating gives "
        f"{blocking.total_cells(blocks)} cells ("
        + ", ".join(f"{b.name} {b.divisions}" for b in blocks)
        + ")"
    )


def features(spec, suppress, rollback):
    tree = feature_tree.FeatureTree()
    for name, reads in json.loads(spec).items():
        tree.add(name, reads)
    lines = []
    for name in [x.strip() for x in suppress.split(",") if x.strip()]:
        lines.append(
            f"suppressing {name} also affects {tree.suppress(name) or 'nothing'}"
        )
    tree.rollback = rollback.strip() or None
    lines.append("rebuilds: " + ", ".join(tree.active()))
    return "\n".join(lines)


def thin_wall(thickness, span, hole_diameters, minimum, vertices, tolerance):
    thin = idealisation.is_thin(thickness, span)
    small = idealisation.small_features(_numbers(hole_diameters), minimum)
    pts = [p for p in json.loads(vertices)]
    seams = idealisation.gaps(pts, tolerance) if pts else []
    return (
        f"{'candidate for shell idealisation' if thin else 'keep as a solid'} "
        f"(thickness/span {thickness / span:.3g}); {len(small)} feature(s) below {minimum:g}; "
        f"{len(seams)} unsewn seam(s)"
    )


def hatch(polygon, spacing, angle):
    pts = json.loads(polygon)
    segs = section_drawing.hatch(pts, spacing, angle)
    total = sum(float(np.linalg.norm(s[1] - s[0])) for s in segs)
    return f"{len(segs)} hatch line(s), total length {total:.4g}"


def field_dependencies(spec, changed):
    g = field_graph.FieldGraph()
    for name, reads in json.loads(spec).items():
        g.define(name, reads)
    for n in list(g.deps):
        g.computed(n)
    hit = g.changed(changed.strip())
    return (
        "Recompute in order: " + ", ".join(g.order())
        if hit
        else "Nothing depends on it"
    )


def stress_state(sx, sy, sz, txy, tyz, tzx):
    t = [[sx, sy, sz, txy, tyz, tzx]]
    p = stress_recovery.principal(t)[0]
    return f"von Mises {stress_recovery.von_mises(t)[0]:.6g}; principal " + ", ".join(
        f"{v:.6g}" for v in p
    )


def mode_match(first, second, threshold):
    a, b = np.array(json.loads(first), float), np.array(json.loads(second), float)
    pairs = modal.match_modes(a, b, threshold)
    if not pairs:
        return "No modes reach the threshold"
    return "\n".join(f"mode {i + 1} ↔ mode {j + 1} (MAC {m:.3f})" for i, j, m in pairs)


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
    (
        "log",
        "Solver log",
        [
            (
                "text",
                "Log",
                "text",
                "WARNING: negative jacobian in element 12 near node 7\nERROR material 'steel' has no density",
            )
        ],
        log_review,
    ),
    (
        "design",
        "Design plan",
        [
            ("kind", "Plan (factorial or lhs)", "text", "lhs"),
            (
                "parameters",
                "name, low, high per line",
                "text",
                "width, 10, 20\nhole, 2, 6",
            ),
            ("samples", "Samples or levels", "int", 8),
            ("seed", "Seed", "int", 0),
        ],
        design_plan,
    ),
    (
        "loads",
        "Load case",
        [
            ("dead", "Dead load", "float", 10.0),
            ("wind", "Wind load", "float", 4.0),
            ("factor_dead", "Dead factor", "float", 1.35),
            ("factor_wind", "Wind factor", "float", 1.5),
            ("ramp_end", "Wind ramp end", "float", 10.0),
            ("time", "Time", "float", 5.0),
        ],
        load_case,
    ),
    (
        "parameters",
        "Parameters",
        [
            (
                "definitions",
                "name = expression",
                "text",
                "width = 40\nheight = width / 2\narea = width * height",
            )
        ],
        parameters,
    ),
    (
        "spectrum",
        "Spectrum",
        [
            (
                "pairs",
                "time, value pairs",
                "text",
                "0, 0, 0.25, 1, 0.5, 0, 0.75, -1, 1.0, 0, 1.25, 1, 1.5, 0, 1.75, -1",
            )
        ],
        spectrum,
    ),
    (
        "extensions",
        "Extensions",
        [
            (
                "spec",
                "JSON",
                "text",
                '{"a": {"shortcuts": {"Ctrl+Q": "x"}}, "b": {"shortcuts": {"Ctrl+Q": "y"}}}',
            )
        ],
        extensions,
    ),
    (
        "shortcuts",
        "Shortcuts",
        [
            (
                "spec",
                "JSON [context, key, action]",
                "text",
                '[["global", "Ctrl+K", "search"], ["text", "Ctrl+K", "kill"]]',
            )
        ],
        shortcuts,
    ),
    (
        "redact",
        "Redact log",
        [("text", "Text", "text", "opened /home/alice/model.msh")],
        redact,
    ),
    (
        "stream",
        "Rotation flow",
        [
            ("omega", "Angular rate", "float", 1.0),
            ("radius", "Seed radius", "float", 1.0),
            ("step", "Step", "float", 0.01),
            ("steps", "Steps", "int", 628),
        ],
        stream,
    ),
    (
        "sketch",
        "Sketch rectangle",
        [
            ("width", "Width", "float", 40.0),
            ("height", "Height", "float", 20.0),
            ("expression_width", "Width expression (optional)", "text", ""),
            ("expression_height", "Height expression (optional)", "text", "w / 2"),
        ],
        sketch_rectangle,
    ),
    (
        "interference",
        "Part interference",
        [
            (
                "spec",
                "JSON name: points",
                "text",
                '{"a": [[0,0,0],[1,1,1]], "b": [[0.5,0,0],[1.5,1,1]]}',
            ),
            ("tolerance", "Tolerance", "float", 0.0),
        ],
        parts_interference,
    ),
    (
        "blocking",
        "Block divisions",
        [
            (
                "spec",
                "JSON blocks and links",
                "text",
                '{"blocks": {"a": [4,3,2], "b": [6,3,2]}, "links": [["a",0,"b",0]]}',
            )
        ],
        block_check,
    ),
    (
        "features",
        "Feature tree",
        [
            (
                "spec",
                "JSON feature: reads",
                "text",
                '{"base": [], "hole": ["base"], "fillet": ["hole"], "rib": ["base"]}',
            ),
            ("suppress", "Suppress", "text", "hole"),
            ("rollback", "Roll back to", "text", ""),
        ],
        features,
    ),
    (
        "idealisation",
        "Idealisation",
        [
            ("thickness", "Thickness", "float", 2.0),
            ("span", "Smallest span", "float", 100.0),
            ("hole_diameters", "Hole diameters", "text", "0.5, 6"),
            ("minimum", "Smallest useful size", "float", 1.0),
            ("vertices", "Vertices JSON", "text", "[[0,0,0],[0.001,0,0],[5,0,0]]"),
            ("tolerance", "Sewing tolerance", "float", 0.01),
        ],
        thin_wall,
    ),
    (
        "hatch",
        "Section hatching",
        [
            ("polygon", "Polygon JSON", "text", "[[0,0],[4,0],[4,4],[0,4]]"),
            ("spacing", "Spacing", "float", 1.0),
            ("angle", "Angle", "float", 45.0),
        ],
        hatch,
    ),
    (
        "fields",
        "Derived fields",
        [
            (
                "spec",
                "JSON field: reads",
                "text",
                '{"sum": ["T", "P"], "ratio": ["sum", "P"]}',
            ),
            ("changed", "Changed field", "text", "T"),
        ],
        field_dependencies,
    ),
    (
        "stress",
        "Stress state",
        [
            ("sx", "σx", "float", 100.0),
            ("sy", "σy", "float", 0.0),
            ("sz", "σz", "float", 0.0),
            ("txy", "τxy", "float", 40.0),
            ("tyz", "τyz", "float", 0.0),
            ("tzx", "τzx", "float", 0.0),
        ],
        stress_state,
    ),
    (
        "modes",
        "Mode matching",
        [
            ("first", "Shapes JSON (columns)", "text", "[[1,1],[1,-1]]"),
            ("second", "Other shapes JSON", "text", "[[2,-3],[2,3]]"),
            ("threshold", "MAC threshold", "float", 0.8),
        ],
        mode_match,
    ),
]


def run(key, **values):
    for k, _, params, fn in CALCULATORS:
        if k == key:
            conv = {"float": float, "int": int, "text": str}
            args = {n: conv[kind](values.get(n, d)) for n, _, kind, d in params}
            return fn(**args)
    raise KeyError(key)
