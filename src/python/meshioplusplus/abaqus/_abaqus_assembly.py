"""Reading Abaqus input decks: flat ones, and parts, assembly and instances.

A file with ``*PART``s is a set of templates placed by the ``*INSTANCE``s of
its ``*ASSEMBLY``: each instance copies its part's nodes (moved by the
instance's translation, then its rotation) and elements. Node, element and set
names are local to a part; an assembly-level set reaches an instance's through
``INSTANCE=`` or ``<instance>.<id or set>``. Regions are ``/`` paths
(``doc/regions.md``): ``<assembly>/<instance>`` holds the instance's cells,
``<assembly>/<instance>/<set>`` a part set, ``<assembly>/<set>`` an assembly
set. ``field_data["abaqus:transform:<assembly>/<instance>"]`` is the 4x4
placement and ``field_data["abaqus:part:<assembly>/<instance>"]`` the part's
name. Without any instance, every part is placed under its own name. A deck
without parts is one scope, whose names have no path.

The Python twin of ``read_abaqus`` in ``src/cpp/src/formats/abaqus.cpp``.
"""

from __future__ import annotations

import math
import pathlib
import re

import numpy as np

from .._common import num_nodes_per_cell
from .._exceptions import ReadError
from .._mesh import CellBlock, Mesh
from ._types import abaqus_named_cell_type


def _split(line):
    """The words between the commas that stand outside quotes."""
    if '"' not in line:
        return [t.strip() for t in line.split(",")]
    return [t.strip() for t in re.split(r',(?=(?:[^"]*"[^"]*")*[^"]*$)', line)]


def _unquote(name):
    """A name without the quotes that let it hold blanks, commas and ``=``."""
    return name[1:-1] if len(name) > 1 and name[0] == name[-1] == '"' else name


def _params(line):
    """``KEY``/``KEY=VALUE`` parameters of a keyword line, keys upper-cased
    (the keyword itself is kept with its ``*``, as the C++ ``abq_param_map``)."""
    out = {}
    for word in _split(line):
        key, eq, value = word.partition("=")
        out[key.strip().upper()] = _unquote(value.strip()) if eq else ""
    return out


def _keyword(line):
    if len(line) < 2 or line[0] != "*" or line[1] == "*":
        return ""
    return _split(line)[0].upper()[1:]


def _number(tok):
    """A real value, with Fortran's ``D`` exponent too."""
    try:
        return float(tok)
    except ValueError:
        try:
            return float(tok.upper().replace("D", "E"))
        except ValueError:
            raise ReadError(f"Abaqus: bad number '{tok}'") from None


def _integer(tok):
    try:
        return int(tok)
    except ValueError:
        raise ReadError(f"Abaqus: bad integer '{tok}'") from None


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
        self.sets = []  # (name, is_node, instance, ids, refs, elset)
        self.surfaces = []  # (name, [(who, face)])
        # Placement in the mesh.
        self.path = ""
        self.elem = {}
        self.cells = []
        self.point_base = 0
        self.instances = {}
        self.resolved = {}  # (is_node, upper-cased name) -> global indices

    def path_of(self, name):
        return f"{self.path}/{name}" if self.path else name


def _data_lines(lines, i):
    """The data lines from ``i`` to the next keyword; ``**`` comments may stand
    between them."""
    rows = []
    while i < len(lines) and (lines[i][:1] != "*" or lines[i].startswith("**")):
        row = lines[i].strip()
        i += 1
        if row and not row.startswith("**"):
            rows.append(row)
    return rows, i


def _read_set(rows, generate):
    ids, refs = [], []
    for row in rows:
        for tok in _split(row):
            if not tok:
                continue
            if _is_number(tok):
                ids.append(_integer(tok))
            else:
                refs.append(_unquote(tok))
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
            system = params.get("SYSTEM", "").upper()
            if system not in ("", "R", "C"):
                raise ReadError(
                    f"Abaqus: *NODE, SYSTEM={system} is not read, only R and C"
                )
            ids = []
            for row in rows:
                tok = _split(row)
                x = [_number(t) for t in tok[1:] if t]
                if system == "C":  # R, theta in degrees, Z
                    radius, theta = (x + [0.0, 0.0])[:2]
                    theta = theta * math.pi / 180.0
                    x[:2] = [radius * math.cos(theta), radius * math.sin(theta)]
                ids.append(_integer(tok[0]))
                scope.point_ids[ids[-1]] = len(scope.points)
                scope.points.append(x)
            if params.get("NSET"):
                scope.sets.append((params["NSET"], True, "", ids, [], ""))
        elif kw == "SYSTEM":
            if rows:
                raise ReadError(
                    "Abaqus: nodes in the local axes of a *SYSTEM are not read"
                )
        elif kw == "ELEMENT":
            etype = params.get("TYPE", "")
            if not etype:
                raise ReadError("Abaqus ELEMENT without TYPE")
            mtype = abaqus_named_cell_type(etype.upper())
            if mtype is None:
                raise ReadError(f"Abaqus element type not supported: {etype}")
            n = num_nodes_per_cell.get(mtype, 0)
            if n == 0:
                raise ReadError(f"Abaqus: unknown node count for {mtype}")
            vals = [_integer(t) for row in rows for t in _split(row) if t]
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
                scope.sets.append((params["ELSET"], False, "", list(ids), [], ""))
        elif kw in ("NSET", "ELSET"):
            name = params.get(kw, "")
            if not name:
                raise ReadError(f"Abaqus {kw} without a name")
            ids, refs = _read_set(rows, "GENERATE" in params)
            node = kw == "NSET"
            elset = params.get("ELSET", "") if node else ""
            scope.sets.append(
                (name, node, params.get("INSTANCE", ""), ids, refs, elset)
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
                    members.append((_unquote(tok[0]), tok[1].upper()))
            scope.surfaces.append((name, members))
    return scope


def _placement(name, header):
    rot = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    rows = []
    for line in header:
        v = [_number(t) for t in _split(line) if t]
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
    theta = r[6] * math.pi / 180.0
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


def _has_set(scope, name):
    key = name.upper()
    return any(not s[1] and s[0].upper() == key for s in scope.sets)


def _map_id(scope, node, ident, out):
    g = (scope.point_ids if node else scope.elem).get(ident)
    if g is not None:
        out.append(g + scope.point_base if node else g)


class _Sets:
    """Resolves the sets of a deck's scopes (``AbqSetResolver``)."""

    def __init__(self, cells, bases):
        self.cells = cells
        self.bases = bases

    def _collect(self, scope, raw, out, depth):
        """One definition's ids, then each set it references, then an element
        set's nodes."""
        name, node, instance, ids, refs, elset = raw
        own = _instance(scope, instance) if instance and scope.path else scope
        for ident in ids:
            _map_id(own, node, ident, out)
        for ref in refs:
            dot = ref.find(".")
            source = own
            if dot >= 0 and not instance and scope.instances:
                source, ref = _instance(scope, ref[:dot]), ref[dot + 1 :]
                if _is_number(ref):
                    _map_id(source, node, _integer(ref), out)
                    continue
            if source is scope and ref.upper() == name.upper():
                continue  # adding a set to itself
            out.extend(self.named(source, node, ref, depth + 1))
        if elset:
            for g in self.named(own, False, elset, depth + 1):
                b = int(np.searchsorted(self.bases, g, side="right")) - 1
                out.extend(self.cells[b].data[g - self.bases[b]].tolist())

    def named(self, scope, node, name, depth=0):
        """The members of every set of ``scope`` with this name (in any case) as
        global indices, each once: a later definition adds to an earlier one."""
        key = (node, name.upper())
        if key in scope.resolved:
            members = scope.resolved[key]
            if members is None or depth > 32:
                raise ReadError(
                    f"Abaqus: set '{name}' references nest too deeply (a cycle?)"
                )
            return members
        raws = [s for s in scope.sets if s[1] == node and s[0].upper() == key[1]]
        if not raws:
            raise ReadError(f"Abaqus: unknown {'NSET' if node else 'ELSET'} '{name}'")
        if depth > 32:
            raise ReadError(
                f"Abaqus: set '{name}' references nest too deeply (a cycle?)"
            )
        scope.resolved[key] = None
        out = []
        for raw in raws:
            self._collect(scope, raw, out, depth)
        scope.resolved[key] = out = list(dict.fromkeys(out))
        return out


def _scope_regions(regions, scope, cells, bases):
    from .._regions import Region
    from ._abaqus import _face_index

    sets = _Sets(cells, bases)
    for node in (True, False):
        seen = set()
        for raw in scope.sets:
            if raw[1] != node or raw[0].upper() in seen:
                continue
            seen.add(raw[0].upper())
            members = np.asarray(sets.named(scope, node, raw[0]), dtype=np.int64)
            kind = "point" if node else "cell"
            regions.append(Region(scope.path_of(raw[0]), kind, members))
    for name, members in scope.surfaces:
        pairs = []
        for who, face in members:
            dot = who.find(".")
            source = scope
            if dot >= 0 and scope.instances:
                source, who = _instance(scope, who[:dot]), who[dot + 1 :]
            found = []
            if _has_set(source, who):
                found = sets.named(source, False, who)
            elif _is_number(who):
                _map_id(source, False, _integer(who), found)
            for g in found:
                b = int(np.searchsorted(bases, g, side="right")) - 1
                facet = _face_index(cells[b].type, face)
                if facet is not None:
                    pairs.append((g, facet))
        entries = (
            np.asarray(pairs, dtype=np.int64) if pairs else np.empty((0, 2), np.int64)
        )
        regions.append(Region(scope.path_of(name), "side", entries))


def _add_cells(cells, scope):
    """The cells of ``scope``, block by block, after those ``cells`` has."""
    glob = sum(len(c.data) for c in cells)
    for mtype, conn, ids in scope.blocks:
        data = np.asarray(conn, dtype=np.int64).reshape(-1, num_nodes_per_cell[mtype])
        cells.append(CellBlock(mtype, data + scope.point_base))
        scope.elem.update(zip(ids, range(glob, glob + len(ids))))
        scope.cells.extend(range(glob, glob + len(ids)))
        glob += len(ids)


def _flat_mesh(lines):
    """The mesh of a deck without parts."""
    scope = _parse(lines)
    dim = (len(scope.points[0]) or 3) if scope.points else 3
    points = np.zeros((len(scope.points), dim))
    for k, row in enumerate(scope.points):
        row = row[: min(dim, 3)]
        points[k, : len(row)] = row
    cells = []
    _add_cells(cells, scope)
    mesh = Mesh(points, cells)
    regions = []
    bases = np.cumsum([0] + [len(c.data) for c in cells])
    _scope_regions(regions, scope, cells, bases)
    mesh.regions = regions
    return mesh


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

    cells = []
    for scope in scopes:
        _add_cells(cells, scope)
    bases = np.cumsum([0] + [len(c.data) for c in cells])

    from .._regions import Region

    regions, field_data = [], {}
    for k, (_, path, part, (rot, off, _)) in enumerate(placed):
        scope = scopes[k]
        regions.append(Region(path, "cell", np.asarray(scope.cells, dtype=np.int64)))
        _scope_regions(regions, scope, cells, bases)
        transform = np.eye(4)
        transform[:3, :3] = np.asarray(rot).reshape(3, 3)
        transform[:3, 3] = off
        field_data[f"abaqus:transform:{path}"] = transform
        if part:
            field_data[f"abaqus:part:{path}"] = np.frombuffer(
                part.encode("utf-8"), dtype=np.uint8
            ).copy()
    for scope in scopes[len(placed) :]:
        _scope_regions(regions, scope, cells, bases)

    mesh = Mesh(points, cells, field_data=field_data)
    mesh.regions = regions
    return mesh


def read_deck(filename):
    """Read an input deck from a path or a text buffer."""
    lines = []
    if hasattr(filename, "read"):
        _expand_text(
            filename.read(), pathlib.Path(getattr(filename, "name", ".")), lines, 0
        )
    else:
        _expand_lines(filename, lines, 0)
    if any(_keyword(line) in ("PART", "ASSEMBLY", "INSTANCE") for line in lines):
        return read_assembly_lines(lines)
    return _flat_mesh(lines)
