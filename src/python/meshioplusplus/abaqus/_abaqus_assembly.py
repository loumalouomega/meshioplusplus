"""Abaqus parts, assembly and instances (roadmap 8.5).

A file with ``*PART``s is a set of templates placed by the ``*INSTANCE``s of
its ``*ASSEMBLY``: each instance copies its part's nodes (moved by the
instance's translation, then its rotation) and elements. Node, element and set
names are local to a part; an assembly-level set reaches an instance's through
``INSTANCE=`` or ``<instance>.<id or set>``. Regions are ``/`` paths
(``doc/regions.md``): ``<assembly>/<instance>`` holds the instance's cells,
``<assembly>/<instance>/<set>`` a part set, ``<assembly>/<set>`` an assembly
set. ``field_data["abaqus:transform:<assembly>/<instance>"]`` is the 4x4
placement and ``field_data["abaqus:part:<assembly>/<instance>"]`` the part's
name. Without any instance, every part is placed under its own name.

The Python twin of ``abq_read_assembly`` in ``src/cpp/src/formats/abaqus.cpp``.
"""

from __future__ import annotations

import math
import pathlib

import numpy as np

from .._common import num_nodes_per_cell
from .._exceptions import ReadError
from .._mesh import CellBlock, Mesh


def _split(line):
    return [t.strip() for t in line.split(",")]


def _params(line):
    """``KEY``/``KEY=VALUE`` parameters of a keyword line, keys upper-cased
    (the keyword itself is kept with its ``*``, as the C++ ``abq_param_map``)."""
    out = {}
    for word in _split(line):
        key, eq, value = word.partition("=")
        out[key.strip().upper()] = value.strip() if eq else ""
    return out


def _keyword(line):
    if len(line) < 2 or line[0] != "*" or line[1] == "*":
        return ""
    return _split(line)[0].upper()[1:]


def _is_number(tok):
    return bool(tok) and (tok[0].isdigit() or tok[0] in "+-")


def _expand_lines(path, out, depth):
    """Every line of ``path`` with its ``*INCLUDE``s spliced in."""
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        text = f.read()
    _expand_text(text, pathlib.Path(path), out, depth)


def _expand_text(text, path, out, depth):
    for line in text.split("\n"):
        if line.endswith("\r"):
            line = line[:-1]
        if len(line) > 1 and line[0] == "*" and line[1] != "*":
            if _split(line)[0].upper() == "*INCLUDE":
                if depth > 8:
                    raise ReadError("Abaqus: *INCLUDE nested too deeply")
                eq = line.rfind("=")
                if eq < 0:
                    raise ReadError("Abaqus: *INCLUDE without INPUT=")
                inc = pathlib.Path(line[eq + 1 :].strip())
                if not inc.exists():
                    inc = path.parent / inc
                _expand_lines(inc, out, depth + 1)
                continue
        out.append(line)


class _Scope:
    """The nodes, elements, sets and surfaces of one part, instance or assembly
    body (``AbqFile`` in scoped mode)."""

    def __init__(self):
        self.points = []
        self.point_ids = {}
        self.blocks = []  # (meshio type, conn rows of local point indices, element ids)
        self.sets = []  # (name, is_node, instance, ids, refs)
        self.surfaces = []  # (name, [(who, face)])
        # Placement in the mesh.
        self.path = ""
        self.node = {}
        self.elem = {}
        self.cells = []
        self.point_base = 0
        self.instances = {}


def _data_lines(lines, i):
    rows = []
    while i < len(lines) and not lines[i].startswith("*"):
        row = lines[i].strip()
        i += 1
        if row:
            rows.append(row)
    return rows, i


def _read_set(rows, generate):
    ids, refs = [], []
    for row in rows:
        for tok in _split(row):
            if not tok:
                continue
            if _is_number(tok):
                ids.append(int(tok))
            else:
                refs.append(tok)
    if generate:
        if len(ids) < 3:
            raise ReadError("Abaqus: GENERATE needs first, last, step")
        first, last, step = ids[0], ids[1], ids[2] or 1
        if step > 0 and last >= first:
            count = (last - first) // step + 1
        elif step < 0 and last <= first:
            count = (first - last) // (-step) + 1
        else:
            count = 0
        if count > 1 << 27:
            raise ReadError("Abaqus: GENERATE range of more than 2^27 ids")
        ids = [first + step * k for k in range(count)]
    return ids, refs


def _parse(lines):
    from ._abaqus import abaqus_to_meshio_type

    scope = _Scope()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("**"):
            i += 1
            continue
        head = _split(line)
        if not line.strip():
            i += 1
            continue
        kw = head[0].upper()
        if kw.startswith("*"):
            kw = kw[1:]
        params = _params(line)
        i += 1
        rows, i = _data_lines(lines, i)
        if kw == "NODE":
            for row in rows:
                tok = _split(row)
                scope.point_ids[int(tok[0])] = len(scope.points)
                scope.points.append([float(t) for t in tok[1:] if t])
        elif kw == "ELEMENT":
            etype = params.get("TYPE", "")
            if not etype:
                raise ReadError("Abaqus ELEMENT without TYPE")
            mtype = abaqus_to_meshio_type.get(
                etype.upper()
            ) or abaqus_to_meshio_type.get(etype)
            if mtype is None:
                raise ReadError(f"Abaqus element type not supported: {etype}")
            n = num_nodes_per_cell.get(mtype, 0)
            if n == 0:
                raise ReadError(f"Abaqus: unknown node count for {mtype}")
            vals = [int(t) for row in rows for t in _split(row) if t]
            if len(vals) % (n + 1):
                raise ReadError("Abaqus: bad element data")
            table = np.asarray(vals, dtype=np.int64).reshape(-1, n + 1)
            try:
                conn = [[scope.point_ids[v] for v in r[1:]] for r in table.tolist()]
            except KeyError:
                raise ReadError("Abaqus: unknown node id") from None
            ids = table[:, 0].tolist()
            scope.blocks.append((mtype, conn, ids))
            if params.get("ELSET"):
                scope.sets.append((params["ELSET"], False, "", list(ids), []))
        elif kw in ("NSET", "ELSET"):
            name = params.get(kw, "")
            if not name:
                raise ReadError(f"Abaqus {kw} without a name")
            ids, refs = _read_set(rows, "GENERATE" in params)
            scope.sets.append(
                (name, kw == "NSET", params.get("INSTANCE", ""), ids, refs)
            )
        elif kw == "SURFACE":
            name = params.get("NAME", "")
            stype = params.get("TYPE", "").upper()
            if not name or (stype and stype != "ELEMENT"):
                continue
            members = []
            for row in rows:
                tok = _split(row)
                if len(tok) >= 2 and tok[0] and tok[1]:
                    members.append((tok[0], tok[1].upper()))
            scope.surfaces.append((name, members))
    return scope


def _placement(name, header):
    rot = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    rows = []
    for line in header:
        v = [float(t) for t in _split(line) if t]
        if v:
            rows.append(v)
    if not rows:
        return rot, [0.0, 0.0, 0.0], False
    t = (rows[0] + [0.0, 0.0, 0.0])[:3]
    if len(rows) < 2:
        return rot, t, True
    r = rows[1]
    if len(r) < 7:
        raise ReadError(
            f"Abaqus: *INSTANCE '{name}' rotation needs 7 values "
            "(two axis points and an angle)"
        )
    dx, dy, dz = r[3] - r[0], r[4] - r[1], r[5] - r[2]
    length = math.sqrt(dx * dx + dy * dy + dz * dz)
    if not length > 0.0:
        raise ReadError(f"Abaqus: *INSTANCE '{name}' rotation axis has no length")
    kx, ky, kz = dx / length, dy / length, dz / length
    theta = r[6] * 3.141592653589793 / 180.0
    c, s = math.cos(theta), math.sin(theta)
    C = 1.0 - c
    rot = [
        c + kx * kx * C,
        kx * ky * C - kz * s,
        kx * kz * C + ky * s,
        ky * kx * C + kz * s,
        c + ky * ky * C,
        ky * kz * C - kx * s,
        kz * kx * C - ky * s,
        kz * ky * C + kx * s,
        c + kz * kz * C,
    ]
    # Translation first, then the rotation about the axis through a.
    a = r[:3]
    off = [
        rot[3 * i] * (t[0] - a[0])
        + rot[3 * i + 1] * (t[1] - a[1])
        + rot[3 * i + 2] * (t[2] - a[2])
        + a[i]
        for i in range(3)
    ]
    return rot, off, True


def _instance(scope, name):
    inst = scope.instances.get(name.upper())
    if inst is None:
        raise ReadError(f"Abaqus: unknown instance '{name}'")
    return inst


def _has_set(scope, node, name):
    key = name.upper()
    return any(s[1] == node and s[0].upper() == key for s in scope.sets)


def _map_id(scope, node, ident, out):
    g = (scope.node if node else scope.elem).get(ident)
    if g is not None:
        out.append(g)


def _collect(scope, raw, out, depth):
    _, node, instance, ids, refs = raw
    own = _instance(scope, instance) if instance else scope
    for ident in ids:
        _map_id(own, node, ident, out)
    for ref in refs:
        dot = ref.find(".")
        if dot >= 0 and not instance and scope.instances:
            inst = _instance(scope, ref[:dot])
            rest = ref[dot + 1 :]
            if _is_number(rest):
                _map_id(inst, node, int(rest), out)
            else:
                _named(inst, node, rest, out, depth + 1)
        else:
            _named(own, node, ref, out, depth + 1)


def _named(scope, node, name, out, depth):
    if depth > 32:
        raise ReadError(f"Abaqus: set '{name}' references nest too deeply (a cycle?)")
    key = name.upper()
    found = False
    for raw in scope.sets:
        if raw[1] == node and raw[0].upper() == key:
            found = True
            _collect(scope, raw, out, depth)
    if not found:
        raise ReadError(f"Abaqus: unknown {'NSET' if node else 'ELSET'} '{name}'")


def _scope_regions(regions, scope, block_types, bases):
    from .._regions import Region
    from ._abaqus import _face_index

    for node in (True, False):
        seen = set()
        for raw in scope.sets:
            if raw[1] != node or raw[0].upper() in seen:
                continue
            seen.add(raw[0].upper())
            idx = []
            _named(scope, node, raw[0], idx, 0)
            regions.append(
                Region(
                    f"{scope.path}/{raw[0]}",
                    "point" if node else "cell",
                    np.asarray(idx, dtype=np.int64),
                )
            )
    for name, members in scope.surfaces:
        pairs = []
        for who, face in members:
            cells = []
            dot = who.find(".")
            if dot >= 0 and scope.instances:
                inst = _instance(scope, who[:dot])
                rest = who[dot + 1 :]
                if _is_number(rest):
                    _map_id(inst, False, int(rest), cells)
                elif _has_set(inst, False, rest):
                    _named(inst, False, rest, cells, 0)
            elif _has_set(scope, False, who):
                _named(scope, False, who, cells, 0)
            elif _is_number(who):
                _map_id(scope, False, int(who), cells)
            for g in cells:
                b = int(np.searchsorted(bases, g, side="right")) - 1
                if b < 0 or b >= len(block_types):
                    continue
                facet = _face_index(block_types[b], face)
                if facet is not None:
                    pairs.append((g, facet))
        entries = (
            np.asarray(pairs, dtype=np.int64) if pairs else np.empty((0, 2), np.int64)
        )
        regions.append(Region(f"{scope.path}/{name}", "side", entries))


def read_assembly_lines(lines):
    """The mesh of an expanded (``*INCLUDE``-free) part-based input deck."""
    parts, instances, assemblies = [], [], []
    state, before = "top", "top"
    for line in lines:
        if line.startswith("**"):
            continue
        kw = _keyword(line)
        if state == "top":
            if kw == "PART":
                name = _params(line).get("NAME", "")
                if not name:
                    raise ReadError("Abaqus: *PART without NAME")
                parts.append((name, []))
                state = "part"
            elif kw == "ASSEMBLY":
                assemblies.append((_params(line).get("NAME") or "Assembly", []))
                state = "assembly"
            elif kw == "INSTANCE":
                if not assemblies:
                    assemblies.append(("Assembly", []))
                before, state = "top", "instance"
        elif state == "part":
            if kw == "END PART":
                state = "top"
            else:
                parts[-1][1].append(line)
        elif state == "assembly":
            if kw == "END ASSEMBLY":
                state = "top"
            elif kw == "INSTANCE":
                before, state = "assembly", "instance"
            else:
                assemblies[-1][1].append(line)
        else:
            if kw == "END INSTANCE":
                state = before
            elif instances[-1]["body"] or kw:
                instances[-1]["body"].append(line)
            else:
                instances[-1]["header"].append(line)
        if state == "instance" and kw == "INSTANCE":
            params = _params(line)
            name = params.get("NAME", "")
            if not name:
                raise ReadError("Abaqus: *INSTANCE without NAME")
            instances.append(
                {
                    "name": name,
                    "part": params.get("PART", ""),
                    "assembly": assemblies[-1][0],
                    "header": [],
                    "body": [],
                }
            )
    if state == "part":
        raise ReadError(f"Abaqus: *PART '{parts[-1][0]}' has no *END PART")
    if state == "instance":
        raise ReadError(
            f"Abaqus: *INSTANCE '{instances[-1]['name']}' has no *END INSTANCE"
        )

    part_scopes = {}
    part_list = []
    for name, body in parts:
        part_list.append((name, body))
        part_scopes.setdefault(name.upper(), body)

    # What is placed: each instance (its own mesh data, else its part's);
    # without any instance, every part under its own name.
    placed = []  # (body, path, part name, placement)
    for inst in instances:
        path = f"{inst['assembly']}/{inst['name']}"
        placement = _placement(inst["name"], inst["header"])
        if any(_keyword(line) == "NODE" for line in inst["body"]):
            placed.append((inst["body"], path, inst["part"], placement))
            continue
        body = part_scopes.get(inst["part"].upper())
        if body is None:
            raise ReadError(
                f"Abaqus: *INSTANCE '{inst['name']}' names unknown part "
                f"'{inst['part']}'"
            )
        placed.append((body, path, inst["part"], placement))
    if not instances:
        identity = ([1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], [0.0] * 3, False)
        placed = [(body, name, name, identity) for name, body in part_list]

    scopes = []
    for body, path, _, _ in placed:
        scope = _parse(body)
        scope.path = path
        scopes.append(scope)
    for name, body in assemblies:
        scope = _parse(body)
        scope.path = name
        scope.instances = {
            inst["name"].upper(): scopes[k]
            for k, inst in enumerate(instances)
            if inst["assembly"] == name
        }
        scopes.append(scope)

    # Points, in placement order, then the assemblies' own nodes.
    chunks, dim, total = [], 0, 0
    for k, scope in enumerate(scopes):
        scope.point_base = total
        scope.node = {i: total + local for i, local in scope.point_ids.items()}
        x = np.zeros((len(scope.points), 3))
        for r, row in enumerate(scope.points):
            row = row[:3]
            x[r, : len(row)] = row
            dim = max(dim, len(row))
        if k < len(placed) and placed[k][3][2]:
            rot, off, _ = placed[k][3]
            x = np.stack(
                [
                    rot[3 * i] * x[:, 0]
                    + rot[3 * i + 1] * x[:, 1]
                    + rot[3 * i + 2] * x[:, 2]
                    + off[i]
                    for i in range(3)
                ],
                axis=1,
            )
        chunks.append(x)
        total += len(x)
    points = np.concatenate(chunks) if chunks else np.zeros((0, 3))
    dim = dim or 3
    if dim < 3 and np.any(points[:, dim:] != 0.0):
        dim = 3
    points = np.ascontiguousarray(points[:, :dim])

    cells, block_types, glob = [], [], 0
    for scope in scopes:
        for mtype, conn, ids in scope.blocks:
            data = np.asarray(conn, dtype=np.int64) + scope.point_base
            cells.append(CellBlock(mtype, data))
            block_types.append(mtype)
            for c, ident in enumerate(ids):
                scope.elem[ident] = glob + c
                scope.cells.append(glob + c)
            glob += len(ids)
    bases = np.cumsum([0] + [len(c.data) for c in cells])

    from .._regions import Region

    regions, field_data = [], {}
    for k, (_, path, part, (rot, off, _)) in enumerate(placed):
        scope = scopes[k]
        regions.append(Region(path, "cell", np.asarray(scope.cells, dtype=np.int64)))
        _scope_regions(regions, scope, block_types, bases)
        transform = np.eye(4)
        transform[:3, :3] = np.asarray(rot).reshape(3, 3)
        transform[:3, 3] = off
        field_data[f"abaqus:transform:{path}"] = transform
        if part:
            field_data[f"abaqus:part:{path}"] = np.frombuffer(
                part.encode("utf-8"), dtype=np.uint8
            ).copy()
    for scope in scopes[len(placed) :]:
        _scope_regions(regions, scope, block_types, bases)

    mesh = Mesh(points, cells, field_data=field_data)
    mesh.regions = regions
    return mesh


def read_assembly(filename):
    """Read a part-based Abaqus input deck from a path or a text buffer."""
    lines = []
    if hasattr(filename, "read"):
        filename.seek(0)
        _expand_text(
            filename.read(), pathlib.Path(getattr(filename, "name", ".")), lines, 0
        )
    else:
        _expand_lines(filename, lines, 0)
    return read_assembly_lines(lines)
