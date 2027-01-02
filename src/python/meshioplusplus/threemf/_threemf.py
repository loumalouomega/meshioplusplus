"""3MF packages: the Python reference of ``formats/threemf.cpp`` (roadmap 2.4.5). See
that header for what is read and written; both engines write the same bytes."""

from __future__ import annotations

import io
import math
import warnings
import xml.etree.ElementTree as ET
import zipfile
import zlib

import numpy as np

from .._exceptions import ReadError, WriteError
from .._mesh import Mesh
from .._read_limits import check_expansion, drain
from .._regions import Region
from .._units import LENGTH_UNIT_KEY, length_unit
from .._zip import ZipWriter

COLOR = "3mf:color"
MODEL_TYPE = "http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"
UNITS = [
    ("micron", 1e-6),
    ("millimeter", 1e-3),
    ("centimeter", 1e-2),
    ("inch", 0.0254),
    ("foot", 0.3048),
    ("meter", 1.0),
]
#: The extensions whose meshes are complete without them.
ADDITIVE = {
    "http://schemas.microsoft.com/3dmanufacturing/material/2015/02",
    "http://schemas.microsoft.com/3dmanufacturing/production/2015/06",
    "http://schemas.microsoft.com/3dmanufacturing/slice/2015/07",
    "http://schemas.microsoft.com/3dmanufacturing/beamlattice/2017/02",
    "http://schemas.microsoft.com/3dmanufacturing/beamlattice/balls/2020/07",
    "http://schemas.microsoft.com/3dmanufacturing/trianglesets/2021/07",
}
_IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0)


def _local(tag):
    return tag.rsplit("}", 1)[-1].rsplit(":", 1)[-1]


def _child(node, name):
    for c in node:
        if _local(c.tag) == name:
            return c
    return None


def _children(node, name):
    return [c for c in (node if node is not None else []) if _local(c.tag) == name]


def _number(node, attr):
    try:
        v = float(node.get(attr, ""))
    except ValueError:
        v = math.nan
    if not math.isfinite(v):
        raise ReadError(f"meshio++: 3mf: <{_local(node.tag)}> has no number '{attr}'")
    return v


def _transform(text):
    if not text:
        return _IDENTITY
    try:
        m = tuple(float(v) for v in text.split()[:12])
    except ValueError:
        m = ()
    if len(m) != 12:
        raise ReadError("meshio++: 3mf: a transform needs twelve numbers")
    return m


def _compose(a, b):
    out = []
    for r in range(4):
        for c in range(3):
            v = b[9 + c] if r == 3 else 0.0
            for k in range(3):
                v += a[r * 3 + k] * b[k * 3 + c]
            out.append(v)
    return tuple(out)


def _colour(text):
    """``#RRGGBB`` or ``#RRGGBBAA``; anything else is opaque black."""
    digits = text[1:].lower()
    if (
        len(text) not in (7, 9)
        or text[0] != "#"
        or not set(digits) <= set("0123456789abcdef")
    ):
        return [0, 0, 0, 255]
    return list(bytes.fromhex(digits.ljust(8, "f")))


def _int(node, attr, default):
    try:
        return int(node.get(attr))
    except (TypeError, ValueError):
        return default


def _attribute(node, name):
    """The attribute called ``name``, whatever its prefix (``p:path``)."""
    return next((v for k, v in node.attrib.items() if _local(k) == name), "")


class _Part:
    """One ``.model`` part of the package: its root and what it declares."""

    def __init__(self, root):
        self.root = root
        self.objects, self.colours, self.unread = {}, {}, {}
        resources = _child(root, "resources")
        for r in resources if resources is not None else []:
            name, id_ = _local(r.tag), _int(r, "id", -1)
            if name == "object":
                self.objects[id_] = r
            elif name == "basematerials":
                self.colours[id_] = [
                    _colour(b.get("displaycolor", "")) for b in _children(r, "base")
                ]
            elif name == "colorgroup":
                self.colours[id_] = [
                    _colour(c.get("color", "")) for c in _children(r, "color")
                ]
            elif name in ("texture2dgroup", "compositematerials", "multiproperties"):
                self.unread[id_] = name


class _Package:
    """The package's model parts, read as the build or a component names them."""

    def __init__(self, archive):
        self.archive = archive
        self.names = set(archive.namelist())
        self.parts = {}
        self.unit = None
        self.stored = 0
        self.instances = 0
        self.skipped = set()
        self.points, self.triangles, self.colours = [], [], []
        self.any = False

    def skip(self, what):
        """One warning for each thing the mesh leaves out."""
        if what not in self.skipped:
            self.skipped.add(what)
            warnings.warn(f"meshio++: 3mf: {what}", stacklevel=2)

    def resolve(self, part, target):
        return self.part(target) if target else part

    def part(self, name):
        name = name[1:] if name.startswith("/") else name
        if name in self.parts:
            return self.parts[name]
        if name not in self.names:
            raise ReadError(f"meshio++: 3mf: the package has no model part '{name}'")
        text = _part(self.archive, name)
        self.stored += len(text)
        prefixes = {}
        try:
            for event, item in ET.iterparse(io.BytesIO(text), ("start-ns", "start")):
                if event == "start":
                    break
                prefixes[item[0]] = item[1]
            root = ET.fromstring(text)
        except ET.ParseError:
            raise ReadError("meshio++: 3mf: the model part is not XML") from None
        if _local(root.tag) != "model":
            raise ReadError("meshio++: 3mf: the model part has no <model> root")
        for prefix in root.get("requiredextensions", "").split():
            uri = prefixes.get(prefix, "")
            if uri not in ADDITIVE:
                raise ReadError(
                    f"meshio++: 3mf: the model requires the extension '{prefix}' "
                    f"({uri or 'no namespace'}), which meshio++ does not read"
                )
        unit = root.get("unit", "millimeter")
        if self.unit is None:
            self.unit = unit
        elif unit != self.unit:
            self.skip(
                "a part in another unit than the root model's is read in the root model's"
            )
        self.parts[name] = _Part(root)
        return self.parts[name]

    def mesh(self, part, obj, mesh, m):
        base = len(self.points)
        verts = _children(_child(mesh, "vertices"), "vertex")
        for v in verts:
            x, y, z = _number(v, "x"), _number(v, "y"), _number(v, "z")
            self.points.append(
                (
                    x * m[0] + y * m[3] + z * m[6] + m[9],
                    x * m[1] + y * m[4] + z * m[7] + m[10],
                    x * m[2] + y * m[5] + z * m[8] + m[11],
                )
            )
        obj_pid = _int(obj, "pid", -1)
        obj_index = _int(obj, "pindex", 0)
        for t in _children(_child(mesh, "triangles"), "triangle"):
            row = []
            for a in ("v1", "v2", "v3"):
                v = _int(t, a, -1)
                if not 0 <= v < len(verts):
                    raise ReadError(
                        f"meshio++: 3mf: a triangle names vertex {v} of {len(verts)}"
                    )
                row.append(base + v)
            self.triangles.append(row)
            pid = _int(t, "pid", obj_pid)
            index = _int(t, "p1", 0 if t.get("pid") is not None else obj_index)
            colours = part.colours.get(pid)
            if colours is not None and 0 <= index < len(colours):
                self.colours.append(colours[index])
                self.any = True
                continue
            if pid in part.unread:
                self.skip(
                    f"the properties of <{part.unread[pid]}> are not read; their "
                    "triangles have no colour"
                )
            self.colours.append([0, 0, 0, 0])
        if _child(mesh, "beamlattice") is not None:
            self.skip("the beams of a <beamlattice> are not read, only its mesh")
        if _attribute(obj, "meshresolution") == "lowres":
            self.skip(
                "the slices of an object are not read, only its low-resolution mesh"
            )

    def instance(self, part, oid, m, depth):
        if depth > 64:
            raise ReadError("meshio++: 3mf: components nest deeper than 64 (a cycle?)")
        self.instances += 1
        numbers = 3 * (len(self.points) + len(self.triangles))
        check_expansion(self.instances * 64 + numbers * 8, self.stored, "a 3MF build")
        if oid not in part.objects:
            raise ReadError(
                f"meshio++: 3mf: the build names object {oid}, which the model does "
                "not have"
            )
        obj = part.objects[oid]
        mesh = _child(obj, "mesh")
        if mesh is not None:
            self.mesh(part, obj, mesh, m)
            return
        for c in _children(_child(obj, "components"), "component"):
            self.instance(
                self.resolve(part, _attribute(c, "path")),
                _int(c, "objectid", -1),
                _compose(_transform(c.get("transform")), m),
                depth + 1,
            )


def _part(archive, name):
    info = archive.getinfo(name)
    try:
        with archive.open(info) as f:
            return drain(f, info.compress_size, f"3mf part '{name}'")
    except (zipfile.BadZipFile, zlib.error, EOFError) as exc:
        raise ReadError(f"meshio++: 3mf: '{name}' is damaged: {exc}") from None


def read(filename):
    try:
        archive = zipfile.ZipFile(str(filename))
    except (zipfile.BadZipFile, OSError) as exc:
        raise ReadError(
            f"meshio++: 3mf: '{filename}' is not a ZIP package: {exc}"
        ) from None
    with archive:
        package = _Package(archive)
        model_name = "3D/3dmodel.model"
        if "_rels/.rels" in package.names:
            try:
                rels = ET.fromstring(_part(archive, "_rels/.rels"))
                for r in rels:
                    if r.get("Type") == MODEL_TYPE:
                        model_name = r.get("Target", "")
                        break
            except ET.ParseError:
                pass
        root = package.part(model_name)
        items, seen = [], {}
        for item in _children(_child(root.root, "build"), "item"):
            oid = _int(item, "objectid", -1)
            first = len(package.triangles)
            part = package.resolve(root, _attribute(item, "path"))
            package.instance(part, oid, _transform(item.get("transform")), 0)
            name = part.objects[oid].get("name", "") or f"object_{oid}"
            n = seen.get(name, 0)
            seen[name] = n + 1
            if n:
                name = f"{name}_{n}"
            items.append((name, first, len(package.triangles)))
    points = np.asarray(package.points, dtype=np.float64).reshape(-1, 3)
    tris = np.asarray(package.triangles, dtype=np.int64).reshape(-1, 3)
    cells = [("triangle", tris)] if len(tris) else []
    cell_data = {}
    if len(tris) and package.any:
        cell_data[COLOR] = [np.asarray(package.colours, dtype=np.uint8)]
    regions = [Region(n, "cell", np.arange(a, b)) for n, a, b in sorted(items)]
    metres = dict(UNITS).get(package.unit, 1e-3)
    return Mesh(
        points,
        cells,
        cell_data=cell_data,
        field_data={LENGTH_UNIT_KEY: np.array([metres])},
        regions=regions,
    )


def _escape(text):
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def write(filename, mesh):
    tris = []
    for block in mesh.cells:
        if block.type != "triangle":
            raise WriteError(
                f"meshio++: 3mf: a '{block.type}' block; 3MF meshes are triangles"
            )
        tris.extend(np.asarray(block.data, dtype=np.int64).tolist())
    owner = [-1] * len(tris)
    names = []
    for r in sorted(
        (r for r in mesh.regions if r.kind == "cell"),
        key=lambda r: (r.name, r.dim, r.tag),
    ):
        used = False
        for c in np.asarray(r.entries, dtype=np.int64).reshape(-1):
            if 0 <= c < len(tris) and owner[c] < 0:
                owner[c] = len(names)
                used = True
        if used:
            names.append(r.name)
    rest = len(names)
    if -1 in owner or not tris:
        names.append("mesh")
    owner = [rest if o < 0 else o for o in owner]
    colours, colour_of = {}, [-1] * len(tris)
    data = mesh.cell_data.get(COLOR)
    if data is not None and len(data) == len(mesh.cells):
        t = 0
        for block, arr in zip(mesh.cells, data):
            arr = np.asarray(arr).reshape(-1)
            if arr.size != len(block.data) * 4:
                raise WriteError(
                    "meshio++: 3mf: 3mf:color needs four uint8 values per triangle"
                )
            for row in arr.reshape(-1, 4).astype(np.int64) & 0xFF:
                c = tuple(int(v) for v in row)
                colour_of[t] = colours.setdefault(c, len(colours))
                t += 1
    unit = "millimeter"
    metres = length_unit(mesh)
    for name, scale in UNITS:
        if metres is not None and abs(metres - scale) <= 1e-12 * scale:
            unit = name
    x = [
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<model unit="{unit}" xml:lang="en-US" '
        'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">\n'
        '<metadata name="Application">meshio++</metadata>\n<resources>\n'
    ]
    next_id = 1
    material_id = -1
    if colours:
        material_id = next_id
        next_id += 1
        x.append(f'<basematerials id="{material_id}">\n')
        for k, c in enumerate(colours):
            x.append(
                f'<base name="color_{k}" displaycolor="#{c[0]:02X}{c[1]:02X}{c[2]:02X}{c[3]:02X}"/>\n'
            )
        x.append("</basematerials>\n")
    pts = np.asarray(mesh.points, dtype=np.float64)
    pd = pts.shape[1]
    ids = []
    parts = [[] for _ in names]
    for t, o in enumerate(owner):
        parts[o].append(t)
    for o, name in enumerate(names):
        oid = next_id
        next_id += 1
        ids.append(oid)
        x.append(
            f'<object id="{oid}" type="model" name="{_escape(name)}">\n<mesh>\n<vertices>\n'
        )
        local, order = {}, []
        for t in parts[o]:
            for v in tris[t]:
                if v not in local:
                    local[v] = len(order)
                    order.append(v)
        for v in order:
            coords = [pts[v, c] if c < pd else 0.0 for c in range(3)]
            x.append(
                "<vertex"
                + "".join(f' {a}="{"%.17g" % c}"' for a, c in zip("xyz", coords))
                + "/>\n"
            )
        x.append("</vertices>\n<triangles>\n")
        for t in parts[o]:
            tri = tris[t]
            row = f'<triangle v1="{local[tri[0]]}" v2="{local[tri[1]]}" v3="{local[tri[2]]}"'
            if material_id > 0:
                row += f' pid="{material_id}" p1="{colour_of[t]}"'
            x.append(row + "/>\n")
        x.append("</triangles>\n</mesh>\n</object>\n")
    x.append("</resources>\n<build>\n")
    x.extend(f'<item objectid="{i}"/>\n' for i in ids)
    x.append("</build>\n</model>\n")
    zip_ = ZipWriter()
    zip_.add(
        "[Content_Types].xml",
        '<?xml version="1.0" encoding="UTF-8"?>\n<Types '
        'xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" '
        'ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="model" '
        'ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>\n',
    )
    zip_.add(
        "_rels/.rels",
        '<?xml version="1.0" encoding="UTF-8"?>\n<Relationships '
        'xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Target="/3D/3dmodel.model" Id="rel0" Type="'
        + MODEL_TYPE
        + '"/></Relationships>\n',
    )
    zip_.add("3D/3dmodel.model", "".join(x))
    with open(filename, "wb") as f:
        f.write(zip_.finish())
