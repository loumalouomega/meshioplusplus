"""Drawing sheets from surface meshes: views, sections, details, breaks,
annotations and vector export (roadmap 20.18).  No Qt.

Sheet coordinates are millimetres with the origin at the bottom left; view
geometry is kept in model units and scaled when drawn, so a DXF export carries
the model's own lengths.  Hidden lines are not removed.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from . import section_drawing as sd

PAGES = {"A4": (297.0, 210.0), "A3": (420.0, 297.0), "A2": (594.0, 420.0)}

#: (right, up) axes of each standard view.
VIEWS = {
    "front": ((1, 0, 0), (0, 0, 1)),
    "top": ((1, 0, 0), (0, 1, 0)),
    "side": ((0, 1, 0), (0, 0, 1)),
    "isometric": ((1, -1, 0), (-0.5, -0.5, 1)),
}
ANNOTATIONS = (
    "dimension",
    "ordinate",
    "hole callout",
    "centreline",
    "fit note",
    "datum",
)


def feature_edges(mesh, angle: float = 30.0):
    """Sharp and boundary edges of the surface of ``mesh`` as ``(n, 2, 3)``."""
    import meshioplusplus as mio

    skin = mesh
    if any(b.dim == 3 for b in mesh.cells):
        skin = mio.extract_surface(mesh)
    points = np.asarray(skin.points, float)
    if points.shape[1] < 3:
        points = np.pad(points, ((0, 0), (0, 3 - points.shape[1])))
    # Join coincident nodes, so that a soup of faces still shares its edges.
    _, first, inverse = np.unique(
        np.round(points, 6), axis=0, return_index=True, return_inverse=True
    )
    points, inverse = points[first], inverse.ravel()
    edges: dict = {}
    for block in skin.cells:
        if block.dim != 2:
            continue
        for row in inverse[np.asarray(block.data)]:
            corners = points[row]
            normal = np.zeros(3)
            for a, b in zip(corners, np.roll(corners, -1, axis=0)):
                normal += np.cross(a, b)
            length = np.linalg.norm(normal)
            if length < 1e-12:
                continue
            normal /= length
            for a, b in zip(row, np.roll(row, -1)):
                edges.setdefault((min(a, b), max(a, b)), []).append(normal)
    cos = math.cos(math.radians(angle))
    keep = [e for e, n in edges.items() if len(n) != 2 or abs(float(n[0] @ n[1])) < cos]
    return points[np.array(keep, int).reshape(-1, 2)]


def view_axes(kind: str, direction=None):
    if kind == "auxiliary":
        if direction is None:
            raise ValueError("an auxiliary view needs its direction")
        d = np.asarray(direction, float)
        d /= np.linalg.norm(d)
        up = np.array([0.0, 0, 1]) if abs(d[2]) < 0.99 else np.array([0.0, 1, 0])
        u = np.cross(up, d)
        u /= np.linalg.norm(u)
        return u, np.cross(d, u)
    if kind not in VIEWS:
        raise ValueError(f"views are {list(VIEWS)} or auxiliary")
    u, v = (np.asarray(a, float) for a in VIEWS[kind])
    u /= np.linalg.norm(u)
    v -= (v @ u) * u
    return u, v / np.linalg.norm(v)


def project(edges3, u, v):
    """Edges seen along ``u x v``, without end-on or repeated segments."""
    flat = np.stack([edges3 @ u, edges3 @ v], axis=-1)
    keep, seen = [], set()
    for a, b in flat:
        if np.linalg.norm(b - a) < 1e-9:
            continue
        key = tuple(sorted([tuple(np.round(a, 6)), tuple(np.round(b, 6))]))
        if key not in seen:
            seen.add(key)
            keep.append((a, b))
    return np.asarray(keep, float).reshape(-1, 2, 2)


def circles(segments, tolerance: float = 0.02) -> list:
    """Closed outlines that are circles, as holes with a stable id."""
    out = []
    for ring in sd.loops(segments, 1e-6):
        centre = ring.mean(axis=0)
        r = np.linalg.norm(ring - centre, axis=1)
        if len(ring) >= 8 and np.ptp(r) <= tolerance * r.mean():
            d = 2 * float(r.mean())
            out.append(
                dict(
                    id=f"hole {centre[0]:.3g},{centre[1]:.3g} d{d:.3g}",
                    centre=centre.tolist(),
                    diameter=d,
                )
            )
    return sorted(out, key=lambda c: c["id"])


def _clip_circle(segments, centre, radius):
    out = []
    centre = np.asarray(centre, float)
    for a, b in segments:
        d, f = b - a, a - centre
        qa, qb, qc = d @ d, 2 * f @ d, f @ f - radius**2
        disc = qb * qb - 4 * qa * qc
        if disc <= 0:
            continue
        root = math.sqrt(disc)
        t0 = max((-qb - root) / (2 * qa), 0.0)
        t1 = min((-qb + root) / (2 * qa), 1.0)
        if t1 - t0 > 1e-9:
            out.append((a + t0 * d, a + t1 * d))
    return np.asarray(out, float).reshape(-1, 2, 2)


def _break(segments, lo, hi, gap):
    """Cut ``lo < x < hi`` out and close the two halves to ``gap``."""
    out = []
    for a, b in segments:
        if a[0] > b[0]:
            a, b = b, a
        for start, stop, shift in ((-np.inf, lo, 0.0), (hi, np.inf, hi - lo - gap)):
            x0, x1 = max(a[0], start), min(b[0], stop)
            if x1 < x0 or (b[0] > a[0] and x1 - x0 < 1e-9):
                continue
            if b[0] == a[0]:
                if not start <= a[0] <= stop:
                    continue
                pts = [a.copy(), b.copy()]
            else:
                pts = [a + (b - a) * (x - a[0]) / (b[0] - a[0]) for x in (x0, x1)]
            out.append([p - (shift, 0) for p in pts])
    return np.asarray(out, float).reshape(-1, 2, 2)


class Sheet:
    def __init__(
        self,
        page="A4",
        *,
        title="",
        revision="A",
        units="mm",
        convention="third angle",
        notes="",
        author="",
    ):
        if page not in PAGES:
            raise ValueError(f"page sizes are {list(PAGES)}")
        if convention not in ("first angle", "third angle"):
            raise ValueError("the convention is first angle or third angle")
        self.page, self.convention = page, convention
        self.title, self.revision, self.units = title, revision, units
        self.notes, self.author = notes, author
        self.views: dict = {}
        self.annotations: list = []
        self.parts: list = []

    # -- views ---------------------------------------------------------------------
    def _add(self, name, segments, scale, at, **extra):
        if name in self.views:
            raise ValueError(f"view {name!r} exists")
        num, den = scale
        if not (num > 0 and den > 0):
            raise ValueError("a scale is two positive numbers, such as (1, 2)")
        self.views[name] = dict(
            segments=segments, scale=(num, den), at=tuple(map(float, at)), **extra
        )
        return self.views[name]

    def add_view(
        self, name, mesh, kind=None, scale=(1, 1), at=None, direction=None, edges=None
    ):
        """A projected view centred ``at`` sheet coordinates; standard views
        are placed about the front view by the projection convention."""
        kind = kind or name
        u, v = view_axes(kind, direction)
        segments = project(edges if edges is not None else feature_edges(mesh), u, v)
        if at is None:
            at = self.default_place(kind)
        return self._add(name, segments, scale, at, kind=kind, axes=(u, v))

    def default_place(self, kind):
        width, height = PAGES[self.page]
        fx, fy = width * 0.35, height * 0.45
        sign = 1 if self.convention == "third angle" else -1
        return {
            "front": (fx, fy),
            "top": (fx, fy + sign * height * 0.28),
            "side": (fx + sign * width * 0.3, fy),
        }.get(kind, (width * 0.75, height * 0.72))

    def add_section(
        self,
        name,
        mesh,
        origin,
        normal,
        scale=(1, 1),
        at=None,
        parent=None,
        parts=None,
        hatch_spacing=2.0,
    ):
        """Cut lines, hatched; separate ``parts`` hatch at different angles."""
        u, v = sd.plane_basis(normal)
        meshes = parts or [mesh]
        segs, hatches = [], []
        for k, part in enumerate(meshes):
            points = np.asarray(part.points, float)
            cells = [r for b in part.cells if b.dim == 2 for r in np.asarray(b.data)]
            cut = sd.section_segments(points, cells, origin, normal)
            segs.extend(cut)
            angle = (45.0, -45.0, 30.0, -60.0)[k % 4]
            for ring in sd.loops(cut, 1e-6):
                hatches.extend(sd.hatch(ring, hatch_spacing, angle))
        if not segs:
            raise ValueError("the plane does not cut the model")
        segs = np.asarray(segs, float).reshape(-1, 2, 2)
        if at is None:
            at = (PAGES[self.page][0] * 0.75, PAGES[self.page][1] * 0.3)
        view = self._add(
            name,
            segs,
            scale,
            at,
            kind="section",
            axes=(u, v),
            hatches=np.asarray(hatches, float).reshape(-1, 2, 2),
            origin=np.asarray(origin, float),
        )
        if parent:
            # Cutting-plane trace with arrows on the parent view.
            pu, pv = self.views[parent]["axes"]
            line = np.cross(np.asarray(normal, float), np.cross(pu, pv))
            direction = np.array([line @ pu, line @ pv])
            direction /= np.linalg.norm(direction)
            o = np.array([view["origin"] @ pu, view["origin"] @ pv])
            self.views[parent].setdefault("arrows", []).append((o, direction, name))
        return view

    def add_detail(self, name, parent, centre, radius, scale=(2, 1), at=None):
        source = self.views[parent]
        segs = _clip_circle(source["segments"], centre, radius)
        if not len(segs):
            raise ValueError("the detail circle holds no geometry")
        source.setdefault("bubbles", []).append((tuple(centre), float(radius), name))
        if at is None:
            at = (PAGES[self.page][0] * 0.78, PAGES[self.page][1] * 0.35)
        return self._add(
            name,
            segs,
            scale,
            at,
            kind="detail",
            axes=source["axes"],
            anchor=tuple(map(float, centre)),
        )

    def add_break(self, view, lo, hi, gap=None):
        v = self.views[view]
        if not hi > lo:
            raise ValueError("give the two break positions in order")
        gap = (hi - lo) * 0.1 if gap is None else gap
        v["segments"] = _break(v["segments"], lo, hi, gap)
        v["breaks"] = v.get("breaks", []) + [(lo, gap)]

    # -- annotations -----------------------------------------------------------------
    def annotate(self, view, kind, **data):
        if view not in self.views:
            raise KeyError(view)
        if kind not in ANNOTATIONS:
            raise ValueError(f"unsupported annotation {kind!r}")
        need = {
            "dimension": ("a", "b"),
            "ordinate": ("origin", "points"),
            "hole callout": ("ref_id",),
            "centreline": ("a", "b"),
            "fit note": ("at", "text"),
            "datum": ("at", "letter"),
        }[kind]
        missing = [k for k in need if k not in data]
        if missing:
            raise ValueError(f"{kind} needs {missing}")
        self.annotations.append(dict(view=view, kind=kind, **data))
        return len(self.annotations) - 1

    def refresh(self, mesh) -> list:
        """Reproject the views from the changed model and flag callouts whose
        hole is gone."""
        edges = feature_edges(mesh)
        for view in self.views.values():
            if view["kind"] in VIEWS or view["kind"] == "auxiliary":
                view["segments"] = project(edges, *view["axes"])
        out = []
        for i, a in enumerate(self.annotations):
            if a["kind"] != "hole callout":
                continue
            found = {c["id"] for c in circles(self.views[a["view"]]["segments"])}
            a["detached"] = a["ref_id"] not in found
            if a["detached"]:
                out.append(i)
        return out

    def parts_list(self, assembly):
        """Definition, quantity and occurrence names of an assembly."""
        self.parts = [
            dict(part=d, qty=len(items), occurrences=[o["name"] for o in items])
            for d, items in assembly.browser().items()
        ]
        return self.parts

    # -- drawing ---------------------------------------------------------------------
    def placed(self, name):
        """``(scale, offset)`` mapping view coordinates to sheet millimetres."""
        v = self.views[name]
        num, den = v["scale"]
        scale = num / den
        lo = v["segments"].reshape(-1, 2).min(axis=0)
        hi = v["segments"].reshape(-1, 2).max(axis=0)
        return scale, np.asarray(v["at"]) - (lo + hi) / 2 * scale

    def primitives(self):
        """``(lines, texts)`` in sheet millimetres: lines as ``(a, b, style)``."""
        lines, texts = [], []
        for name, v in self.views.items():
            s, o = self.placed(name)

            def map_(p, s=s, o=o):
                return np.asarray(p, float) * s + o

            lines += [(map_(a), map_(b), "visible") for a, b in v["segments"]]
            lines += [(map_(a), map_(b), "hatch") for a, b in v.get("hatches", [])]
            lo = map_(v["segments"].reshape(-1, 2).min(axis=0))
            texts.append(
                ((lo[0], lo[1] - 8), f"{name} {v['scale'][0]:g}:{v['scale'][1]:g}", 4)
            )
            for origin, direction, label in v.get("arrows", []):
                span = np.ptp(v["segments"].reshape(-1, 2) @ direction) * 0.6 + 1
                ends = [
                    map_(origin - direction * span),
                    map_(origin + direction * span),
                ]
                lines.append((ends[0], ends[1], "section"))
                for end in ends:
                    texts.append((end, f"{label}>", 4))
            for centre, radius, label in v.get("bubbles", []):
                ring = [
                    map_(centre + radius * np.array([math.cos(t), math.sin(t)]))
                    for t in np.linspace(0, 2 * math.pi, 25)
                ]
                lines += [(a, b, "thin") for a, b in zip(ring[:-1], ring[1:])]
                texts.append((ring[3], label, 4))
            for x, gap in v.get("breaks", []):
                seg = v["segments"].reshape(-1, 2)
                for dx in (0.0, gap):
                    zig = [
                        map_((x + dx + (k % 2) * gap * 0.3, y))
                        for k, y in enumerate(
                            np.linspace(seg[:, 1].min(), seg[:, 1].max(), 7)
                        )
                    ]
                    lines += [(a, b, "thin") for a, b in zip(zig[:-1], zig[1:])]
        for a in self.annotations:
            self._annotation(a, lines, texts)
        y = 6.0
        block = [
            f"{self.title}",
            f"rev {self.revision}  units {self.units}  {self.convention}  {self.author}",
            self.notes,
        ]
        width = PAGES[self.page][0]
        for k, text in enumerate(t for t in block if t):
            texts.append(((width - 100, y + 6 * (2 - k)), text, 4))
        for k, part in enumerate(self.parts):
            texts.append(
                ((10, y + 5 * k), f"{k + 1}  {part['qty']} x {part['part']}", 3.5)
            )
        return lines, texts

    def _annotation(self, a, lines, texts):
        s, o = self.placed(a["view"])

        def map_(p):
            return np.asarray(p, float) * s + o

        kind = a["kind"]
        if kind == "dimension":
            p, q = map_(a["a"]), map_(a["b"])
            lines.append((p, q, "dimension"))
            length = float(np.linalg.norm(np.subtract(a["b"], a["a"])))
            texts.append(((p + q) / 2 + (0, 1), f"{length:.6g}", 3.5))
        elif kind == "ordinate":
            axis = int(a.get("axis", 0))
            for p in [a["origin"], *a["points"]]:
                value = float(p[axis] - a["origin"][axis])
                tip = map_(p)
                end = tip.copy()
                end[1 - axis] += 8
                lines.append((tip, end, "dimension"))
                texts.append((end, f"{value:.6g}", 3))
        elif kind == "hole callout":
            found = {c["id"]: c for c in circles(self.views[a["view"]]["segments"])}
            hole = found.get(a["ref_id"])
            if hole is None:
                texts.append((map_((0, 0)), f"DETACHED {a['ref_id']}", 4))
                return
            c = map_(hole["centre"])
            end = c + (10, 10)
            lines.append((c, end, "thin"))
            texts.append((end, a.get("text") or f"dia {hole['diameter']:.4g}", 3.5))
        elif kind == "centreline":
            lines.append((map_(a["a"]), map_(a["b"]), "centre"))
        elif kind == "fit note":
            texts.append((map_(a["at"]), a["text"], 3.5))
        else:
            c = map_(a["at"])
            box = [c + d for d in ((-3, -3), (3, -3), (3, 3), (-3, 3), (-3, -3))]
            lines.extend((p, q, "thin") for p, q in zip(box[:-1], box[1:]))
            texts.append((c - (1.2, 1.4), a["letter"], 4))

    def check(self) -> list:
        """Problems that stop an export."""
        problems = []
        if not self.views:
            return ["there is no view on the sheet"]
        width, height = PAGES[self.page]
        lines, texts = self.primitives()
        pts = np.array([p for a, b, _ in lines for p in (a, b)] + [t[0] for t in texts])
        if pts.min() < -0.5 or pts[:, 0].max() > width or pts[:, 1].max() > height:
            problems.append("geometry or text runs off the page")
        for a in self.annotations:
            if a.get("detached"):
                problems.append(f"detached callout {a['ref_id']}")
        return problems

    def to_svg(self) -> str:
        width, height = PAGES[self.page]
        lines, texts = self.primitives()
        styles = {
            "visible": 'stroke="black" stroke-width="0.35"',
            "hatch": 'stroke="gray" stroke-width="0.15"',
            "thin": 'stroke="black" stroke-width="0.18"',
            "dimension": 'stroke="blue" stroke-width="0.18"',
            "centre": 'stroke="black" stroke-width="0.18" stroke-dasharray="6 1 1 1"',
            "section": 'stroke="black" stroke-width="0.5" stroke-dasharray="8 2 2 2"',
        }
        out = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:g}mm" '
            f'height="{height:g}mm" viewBox="0 0 {width:g} {height:g}">'
        ]
        for a, b, style in lines:
            out.append(
                f'<line x1="{a[0]:.3f}" y1="{height - a[1]:.3f}" x2="{b[0]:.3f}" '
                f'y2="{height - b[1]:.3f}" {styles[style]}/>'
            )
        for p, text, size in texts:
            safe = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            out.append(
                f'<text x="{p[0]:.3f}" y="{height - p[1]:.3f}" '
                f'font-size="{size:g}">{safe}</text>'
            )
        return "\n".join(out) + "\n</svg>\n"

    def to_pdf(self) -> bytes:
        """A one-page vector PDF with Helvetica text."""
        width, height = PAGES[self.page]
        k = 72 / 25.4
        lines, texts = self.primitives()
        content = []
        dash = {"centre": "[12 2 2 2] 0 d", "section": "[16 4 4 4] 0 d"}
        for a, b, style in lines:
            w = {"visible": 0.35, "section": 0.5, "hatch": 0.15}.get(style, 0.18)
            content.append(
                f"{dash.get(style, '[] 0 d')} {w * k:.3f} w "
                f"{a[0] * k:.2f} {a[1] * k:.2f} m {b[0] * k:.2f} {b[1] * k:.2f} l S"
            )
        for p, text, size in texts:
            safe = text.replace("\\", r"\\").replace("(", r"\(").replace(")", r"\)")
            content.append(
                f"BT /F1 {size * k:.2f} Tf {p[0] * k:.2f} {p[1] * k:.2f} Td "
                f"({safe}) Tj ET"
            )
        stream = "\n".join(content).encode("latin-1", "replace")
        objects = [
            b"<< /Type /Catalog /Pages 2 0 R >>",
            b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {width * k:.2f} "
            f"{height * k:.2f}] /Contents 4 0 R /Resources << /Font << /F1 5 0 R "
            ">> >> >>".encode(),
            b"<< /Length %d >>\nstream\n" % len(stream) + stream + b"\nendstream",
            b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
        ]
        out = bytearray(b"%PDF-1.4\n")
        offsets = []
        for i, obj in enumerate(objects, 1):
            offsets.append(len(out))
            out += b"%d 0 obj\n" % i + obj + b"\nendobj\n"
        xref = len(out)
        out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objects) + 1)
        out += b"".join(b"%010d 00000 n \n" % o for o in offsets)
        out += b"trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (
            len(objects) + 1,
            xref,
        )
        return bytes(out)

    def export(self, path, view=None) -> Path:
        """``.svg`` and ``.pdf`` of the sheet, or ``.dxf`` of one view's
        model-space curves; refused while :meth:`check` reports problems."""
        path = Path(path)
        ext = path.suffix.lower()
        if ext == ".dxf":
            if view not in self.views:
                raise ValueError("name the view to export as DXF")
            sd.export_dxf_segments(self.views[view]["segments"], path)
            return path
        problems = self.check()
        if problems:
            raise ValueError("; ".join(problems))
        if ext == ".svg":
            path.write_text(self.to_svg(), encoding="utf-8")
        elif ext == ".pdf":
            path.write_bytes(self.to_pdf())
        else:
            raise ValueError("export to .svg, .pdf or .dxf")
        return path


__all__ = ["ANNOTATIONS", "PAGES", "Sheet", "circles", "feature_edges", "view_axes"]
