"""Compare ``op(T(mesh))`` with ``T(op(mesh))``, whatever ``op`` returns."""

import dataclasses

import numpy as np

import meshioplusplus as mio

from .metamorphic_spec import KINDS, MOTIONS, RELATIONS, UNITS, Similarity, make


def _kind(path, kinds):
    """What the value at ``path`` measures: the entry for the longest
    run of its parts, the last ones first."""
    for end in range(len(path), 0, -1):
        for start in range(end):
            key = "/".join(path[start:end])
            if key in kinds:
                return kinds[key]
    return kinds.get("", 0)


def flatten(value, path=()):
    """``value`` as ``(path, leaf)`` pairs: meshes, dicts, sequences, results."""
    if isinstance(value, mio.Mesh):
        yield path + ("points",), np.asarray(value.points)
        for i, block in enumerate(value.cells):
            yield path + ("cells", str(i), "type"), block.type
            yield path + ("cells", str(i), "data"), _cells(block.data)
        for name, data in sorted(value.point_data.items()):
            yield path + (name,), np.asarray(data)
        for name, data in sorted(value.field_data.items()):
            yield path + ("field", name), np.asarray(data)
        for name, blocks in sorted(value.cell_data.items()):
            for i, data in enumerate(blocks):
                yield path + (name,), np.asarray(data)
        for region in sorted(value.regions, key=lambda r: (r.kind, r.name)):
            yield path + ("regions", region.name, region.kind), _cells(region.entries)
    elif isinstance(value, mio.Region):
        yield path + ("entries",), _cells(value.entries)
    elif isinstance(value, dict):
        for key in value:
            yield from flatten(value[key], path + (str(key),))
    elif dataclasses.is_dataclass(value) and not isinstance(value, type):
        for field in dataclasses.fields(value):
            yield from flatten(getattr(value, field.name), path + (field.name,))
    elif hasattr(value, "_asdict"):
        yield from flatten(value._asdict(), path)
    elif isinstance(value, (list, tuple)):
        if (table := _table(value)) is not None:
            yield path, table
        else:
            for i, item in enumerate(value):
                yield from flatten(item, path + (str(i),) if not path else path)
    elif hasattr(value, "tocoo"):
        yield from flatten({"matrix": value.toarray()}, path)
    else:
        yield path, value


def _table(value):
    """``value`` as an array when it is numbers all the way down."""
    try:
        array = np.asarray(value)
    except ValueError:
        return None
    return array if array.size and array.dtype.kind in "iuf" else None


def _cells(data):
    try:
        return np.asarray(data)
    except ValueError:
        return str([[list(map(int, f)) for f in c] for c in data])


def compare(expected, got, T, kinds, skip=(), tol=1e-8, loose=()):
    """Where ``got`` is not ``expected`` moved by ``T``, a line each."""
    out = []
    a, b = list(flatten(expected)), list(flatten(got))
    if [p for p, _ in a] != [p for p, _ in b]:
        pa, pb = {p for p, _ in a}, {p for p, _ in b}
        return [f"other parts: {sorted(pa ^ pb)[:6]} {len(a)} {len(b)}"]
    kinds = {**KINDS, "points": "p", **kinds}
    for (path, x), (_, y) in zip(a, b):
        name = "/".join(path)
        if any(part in skip or part == "timings" for part in path) or name in skip:
            continue
        if isinstance(x, (str, bool, type(None), np.bool_)) or callable(x):
            if x != y and not callable(x):
                out.append(f"{name}: {x!r} became {y!r}")
            continue
        x, y = np.asarray(x), np.asarray(y)
        if x.dtype.kind in "OUS":
            if x.shape != y.shape or not np.all(x == y):
                out.append(f"{name}: {str(x)[:80]!r} became {str(y)[:80]!r}")
            continue
        if x.shape != y.shape:
            out.append(f"{name}: shape {x.shape} became {y.shape}")
            continue
        if x.dtype.kind in "iub":
            if not np.array_equal(x, y):
                out.append(f"{name}: {int(np.sum(x != y))} of {x.size} integers differ")
            continue
        if x.size == 0:
            continue
        kind = _kind(path, kinds)
        want = T.data(x, kind)
        size = max(
            float(np.nanmax(np.abs(np.where(np.isfinite(want), want, 0)))),
            T.length(1.0, kind) if isinstance(kind, (int, float)) else 0.0,
            T.length(1.0, kind[1]) if isinstance(kind, tuple) else 0.0,
            float(np.abs(T.t).max()) if kind == "p" else 0.0,
        )
        same = np.isclose(want, y, rtol=0, atol=tol * size, equal_nan=True)
        if not np.all(same):
            i = tuple(np.argwhere(~same)[0])
            ratio = y[i] / x[i] if x[i] else float("nan")
            out.append(
                f"{name}{list(map(int, i))}: {x[i]:.6g} should be {want[i]:.6g}, "
                f"is {y[i]:.6g} (x{ratio:.6g} = s^{_power(ratio, T.s):.3g}), "
                f"{int(np.sum(~same))} of {x.size}, kind {kind}"
            )
    return out


def _power(ratio, s):
    if s == 1.0 or not ratio > 0:
        return float("nan")
    return float(np.log(ratio) / np.log(s))


def check(name):
    """The lines ``compare`` returns for every motion of an operation's relation."""
    rel = RELATIONS[name]
    mesh = make(rel.on)
    base = rel.run(mesh.copy() if mesh is not None else None, Similarity())
    out = []
    for motion in rel.motions:
        T = MOTIONS[motion]
        got = rel.run(T.mesh(mesh) if mesh is not None else None, T)
        out += [
            f"[{motion}] {line}"
            for line in compare(base, got, T, UNITS.get(name, {}), rel.skip, rel.tol)
        ]
    return out


def suggest(op):
    """Kinds that would make the failing floats agree, to review (a helper for writing
    a relation, not a test)."""
    rel = RELATIONS[op]
    mesh = make(rel.on)
    base = rel.run(mesh.copy() if mesh is not None else None, Similarity())
    runs = {}
    for name in rel.motions:
        T = MOTIONS[name]
        runs[name] = rel.run(T.mesh(mesh) if mesh is not None else None, T)
    kinds = {**KINDS, "points": "p", **UNITS.get(op, {})}
    options = [
        0,
        1,
        2,
        3,
        -1,
        -2,
        -3,
        4,
        5,
        "p",
        6,
        -4,
        0.5,
        1.5,
        -0.5,
        -1.5,
        "map",
        "frame",
        ("m", -2),
        ("i", 5),
    ]
    options += [("v", k) for k in range(-3, 5)] + [("t", k) for k in range(-3, 6)]
    found = {}
    flat = {n: list(flatten(r)) for n, r in runs.items()}
    for i, (path, x) in enumerate(flatten(base)):
        if not (
            isinstance(x, (float, np.ndarray, np.floating))
            and np.asarray(x).dtype.kind == "f"
        ):
            continue
        x = np.asarray(x)

        def good(kind):
            for n, f in flat.items():
                y = np.asarray(f[i][1])
                try:
                    want = MOTIONS[n].data(x, kind)
                except (ValueError, IndexError, TypeError):
                    return False
                if want.shape != y.shape:
                    return False
                if not np.allclose(
                    want,
                    y,
                    rtol=1e-8,
                    atol=1e-8 * np.nanmax(np.abs(want), initial=0),
                    equal_nan=True,
                ):
                    return False
            return True

        if not good(_kind(path, kinds)):
            hit = [k for k in options if good(k)]
            key = (
                path[-1]
                if len(path) == 1 or not path[-1].isdigit()
                else "/".join(path[-2:])
            )
            found.setdefault(key, []).append(hit[0] if hit else "?")
    return {k: v[0] if len(set(map(str, v))) == 1 else v for k, v in found.items()}
