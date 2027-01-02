"""The format conformance matrix: what each writable format keeps.

One canonical mesh -- every linear cell type, float64/int32/vector point and
cell data, field data and one region of each kind -- is written to and read
back from every format in ``meshioplusplus.formats()["writable"]``. What
survives is *observed* (:func:`observe`) and compared, exactly, with the
declaration in :data:`SPEC`; ``tests/python/test_conformance.py`` fails in both
directions, so a format that starts losing something and a format that starts
keeping something both show up as a diff to review. The same table renders
``doc/conformance.md`` and the "Round trip" column of ``doc/formats.md``
(``tools/gen_conformance_table.py``), and ``benchmark/bench.py`` uses
:func:`canonical_mesh` restricted to a format's cells as its input.

Observed values, per format:

``cells``
    ``{cell type: outcome}`` for every cell type the writer accepts on its own
    (a type the writer refuses is absent). ``"exact"``: the same cells, node
    for node (compared by coordinates, so point renumbering is fine);
    ``"reordered"``: the same node sets in another order; ``"as <types>"``:
    written as other cell types; ``"lost"``: silently dropped.
``points``
    ``"exact"``, ``"approx"`` (within 1e-6: single precision), ``"2d"`` (the
    z coordinate dropped), ``"subset"`` (the points of lost cells are gone,
    the rest exact), ``"none"`` (a field-only format) or ``"changed"``.
``point_data`` / ``cell_data``
    ``{array: outcome}``: ``"missing"``, or the dtype read back, suffixed
    ``"~"`` when the values are only approximately equal.
``field_data``
    ``True`` when ``fd`` survives.
``regions``
    The region kinds (``point``/``cell``/``side``) whose region came back
    under its name and kind; ``doc/regions.md`` and
    ``test_region_roundtrip.py`` check membership in depth.
``error``
    Set instead of the rest when the full mesh cannot be written or read back
    at all (with the exception type), or ``"write-only"``.

To refresh after an intended change: ``python tools/gen_conformance_table.py
--observe`` prints the observed table in :data:`SPEC`'s syntax.
"""

from __future__ import annotations

import gc
import pathlib
import tempfile

import numpy as np

import meshioplusplus

# ----------------------------------------------------------------------------
# The canonical mesh
# ----------------------------------------------------------------------------

# Disjoint cells, each positively oriented in VTK node order, on coordinates
# that are exact in binary -- except the vertex, whose 0.1 shows single
# precision up as "approx".
_BLOCKS = {
    "vertex": [[0.1, 0.2, 0.3]],
    "line": [[2, 0, 0], [3, 0, 0]],
    "triangle": [[0, 2, 0], [1, 2, 0], [0, 3, 0]],
    "quad": [[2, 2, 0], [3, 2, 0], [3, 3, 0], [2, 3, 0]],
    "tetra": [[0, 0, 4], [1, 0, 4], [0, 1, 4], [0, 0, 5]],
    "hexahedron": [
        [2, 0, 4],
        [3, 0, 4],
        [3, 1, 4],
        [2, 1, 4],
        [2, 0, 5],
        [3, 0, 5],
        [3, 1, 5],
        [2, 1, 5],
    ],
    "wedge": [[0, 2, 4], [1, 2, 4], [0, 3, 4], [0, 2, 5], [1, 2, 5], [0, 3, 5]],
    "pyramid": [[2, 2, 4], [3, 2, 4], [3, 3, 4], [2, 3, 4], [2.5, 2.5, 5]],
}
CELL_TYPES = tuple(_BLOCKS)
DATA_NAMES = {
    "point_data": ("p_f64", "p_i32", "p_vec"),
    "cell_data": ("c_f64", "c_i32"),
}


_PLANAR = ("vertex", "line", "triangle", "quad")

# The formats that draw a mesh rather than store it (roadmap non-goals, "Pure
# 2-D drawings"): their readers return the drawing as planar
# (z = 0), so they are observed on the planar part of the canonical mesh.
DRAWINGS = ("svg", "tikz")


def canonical_mesh(cell_types=CELL_TYPES, data=True, regions=True, planar=False):
    """The canonical mesh restricted to ``cell_types`` (in canonical order).

    ``planar`` drops the z column, for the formats that only take 2-D points
    (every planar cell lies in z = 0 except the vertex, which moves onto it).
    """
    points, cells = [], []
    for ctype in CELL_TYPES:
        if ctype not in cell_types:
            continue
        corners = _BLOCKS[ctype]
        start = len(points)
        points.extend(corners)
        cells.append((ctype, np.array([range(start, start + len(corners))])))
    points = np.array(points, dtype=float)
    if planar:
        points = points[:, :2].copy()
    n = len(points)
    kw = {}
    if data:
        kw["point_data"] = {
            "p_f64": np.arange(n, dtype=np.float64) * 0.5,
            "p_i32": np.arange(n, dtype=np.int32) + 7,
            "p_vec": np.column_stack([np.arange(n) * 0.25, np.ones(n), -np.arange(n)]),
        }
        kw["cell_data"] = {
            "c_f64": [np.array([1.5 + i]) for i in range(len(cells))],
            "c_i32": [np.array([10 + i], dtype=np.int32) for i in range(len(cells))],
        }
        kw["field_data"] = {"fd": np.array([1.5, 2.5])}
    if regions:
        cell_ids = {ctype: i for i, (ctype, _) in enumerate(cells)}
        regs = [meshioplusplus.Region("rp", "point", [0, n - 1])]
        top = [c for c in ("tetra", "hexahedron", "wedge", "pyramid") if c in cell_ids]
        solid = top[0] if top else (cells[-1][0] if cells else None)
        if solid is not None:
            regs.append(meshioplusplus.Region("rc", "cell", [cell_ids[solid]]))
        if "tetra" in cell_ids:
            regs.append(
                meshioplusplus.Region("rs", "side", [[cell_ids["tetra"], 0]], dim=2)
            )
        kw["regions"] = regs
    return meshioplusplus.Mesh(points, cells, **kw)


# ----------------------------------------------------------------------------
# Observation
# ----------------------------------------------------------------------------

_EXTENSION = {
    "abaqus": ".inp",
    "ansysInp": ".inp",
    "dolfin-xml": ".xml",
    "elmer": "",
    "gmsh22": ".msh",
    "laz": ".laz",
    "lsdyna": ".k",
    "openfoam": "",
    "vtk42": ".vtk",
    "vtk51": ".vtk",
    "z88": "",
}
# Writers whose files the registry reads under another name.
_READ_AS = {"vtk42": "vtk", "vtk51": "vtk", "gmsh22": "gmsh", "laz": "las"}


def _target(tmp: pathlib.Path, fmt: str) -> pathlib.Path:
    from meshioplusplus._helpers import extension_to_filetypes

    ext = _EXTENSION.get(fmt)
    if ext is None:
        ext = next((e for e, t in extension_to_filetypes.items() if fmt in t), ".dat")
    if fmt == "z88":
        return tmp / "z88i1.txt"
    return tmp / f"mesh{ext}"


# Writer options a row is observed with. The SVG writer keeps three decimals of a
# drawing scaled to 100 units wide, so its default output moves every corner by up
# to 1.5e-5 of the drawing width and no cell would match its written corners; the
# row is observed at full precision, and its note states the limit of the default.
_WRITE_OPTIONS = {"svg": {"float_fmt": ".17g"}}


def round_trip(fmt: str, mesh, tmp: pathlib.Path):
    """Write ``mesh`` as ``fmt`` into ``tmp`` and read it back."""
    path = _target(tmp, fmt)
    if path.suffix == "" and fmt in ("elmer", "openfoam"):
        path.mkdir(parents=True, exist_ok=True)
    meshioplusplus.write(path, mesh, file_format=fmt, **_WRITE_OPTIONS.get(fmt, {}))
    return meshioplusplus.read(path, file_format=_READ_AS.get(fmt, fmt))


def _key(p, nd=6):
    return tuple(round(float(x), nd) for x in p)


def _point_index(points):
    pts = np.asarray(points, dtype=float)
    if pts.ndim != 2 or pts.shape[1] == 0:
        # A field-only format (MFF, DEX without geometry) reads no coordinates.
        pts = np.zeros((0, 3))
    if pts.ndim == 2 and pts.shape[1] == 2:
        pts = np.column_stack([pts, np.zeros(len(pts))])
    return {_key(p, 5): i for i, p in enumerate(pts)}, pts


def _values_outcome(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    tag = str(b.dtype)
    if b.size != a.size:
        return tag + "?"
    b = b.reshape(a.shape)
    if np.array_equal(a.astype(np.float64), b.astype(np.float64)):
        return tag
    if np.allclose(a.astype(np.float64), b.astype(np.float64), atol=1e-6):
        return tag + "~"
    return tag + "?"


def observe(fmt: str, cell_types=None, planar=None) -> dict:
    """Round-trip the canonical mesh through ``fmt`` and describe what survives.

    ``cell_types`` is the set to write; ``None`` probes each type on its own
    first (what :data:`SPEC` records as the format's accepted cells). A format
    that takes no 3-D mesh at all is retried with the planar cells in 2-D
    (``planar``; the result then carries ``"input": "2d"``). The 2-D drawings
    (:data:`DRAWINGS`) are only ever observed that way: a 3-D mesh is drawn
    projected, so nothing of it comes back at its own coordinates.
    """
    formats = meshioplusplus.formats()
    if (
        fmt not in formats["readable"]
        and _READ_AS.get(fmt, fmt) not in formats["readable"]
    ):
        return {"error": "write-only"}
    if planar is None and fmt in DRAWINGS:
        planar = True
    if planar is None:
        out = observe(fmt, cell_types, planar=False)
        if out.get("error") == "no cell type round-trips":
            flat = observe(fmt, cell_types, planar=True)
            if "points" in flat:
                return flat
        return out
    with tempfile.TemporaryDirectory() as tmp:
        out = _observe_in(pathlib.Path(tmp), fmt, cell_types, planar)
        # Every mesh read back died with _observe_in's frame; collect any cycle
        # still holding one before the directory goes. A lazy reader (pmsh
        # memory-maps its arrays) keeps its files open, and Windows cannot
        # delete an open file.
        gc.collect()
    return out


def _observe_in(tmp: pathlib.Path, fmt: str, cell_types, planar: bool) -> dict:
    """:func:`observe`'s round trips, inside the scratch directory ``tmp``."""
    candidates = [t for t in CELL_TYPES if not planar or t in _PLANAR]
    errors = []
    wrote_something = False
    if cell_types is None:
        cell_types = []
        for i, ctype in enumerate(candidates):
            # Bare first; then with data, which some writers require (DEX
            # writes a nodal field and nothing else).
            for data in (False, True):
                sub = tmp / f"probe{i}{int(data)}"
                sub.mkdir()
                try:
                    back = round_trip(
                        fmt, canonical_mesh([ctype], data, False, planar), sub
                    )
                except Exception as exc:
                    errors.append(type(exc).__name__)
                    continue
                wrote_something = True
                if sum(len(b.data) for b in back.cells):
                    cell_types.append(ctype)
                break
        if not cell_types and wrote_something:
            # A points-only format: it takes the cells and keeps none.
            cell_types = list(candidates)
    if not cell_types:
        if errors and all(e == "ImportError" for e in errors):
            return {"error": "ImportError"}
        return {"error": "no cell type round-trips"}
    mesh = canonical_mesh(cell_types, planar=planar)
    full = tmp / "full"
    full.mkdir()
    try:
        back = round_trip(fmt, mesh, full)
    except Exception as exc:
        return {"cells": {c: "?" for c in cell_types}, "error": type(exc).__name__}
    out = _describe(mesh, back)
    if planar:
        out["input"] = "2d"
    return out


def _describe(mesh, back) -> dict:
    index, pts = _point_index(back.points)
    _, src = _point_index(mesh.points)
    # Points: nearest read point for every written point.
    if pts.shape[0] == 0:
        points = "none"
    else:
        devs = np.array([np.min(np.linalg.norm(pts - p, axis=1)) for p in src])
        flat = np.asarray(back.points).shape[1] == 2 or np.allclose(pts[:, 2], 0)
        if devs.max() == 0:
            points = "exact"
        elif devs.max() < 1e-6:
            points = "approx"
        elif flat and not np.allclose(src[:, 2], 0):
            points = "2d"
        elif (devs < 1e-6).any():
            points = "subset"
        else:
            points = "changed"

    def keys_of(m, pts_):
        out = {}
        for bi, block in enumerate(m.cells):
            for ci, row in enumerate(np.asarray(block.data)):
                out.setdefault(block.type, []).append(
                    (tuple(_key(pts_[j], 5) for j in row), bi, ci)
                )
        return out

    written = keys_of(mesh, src)
    read_p = pts if pts.size else np.zeros((0, 3))
    read = keys_of(back, read_p)
    where = {}  # written cell key (sorted) -> (read block, read cell)
    for t, rows in read.items():
        for k, bi, ci in rows:
            where[tuple(sorted(k))] = (t, k, bi, ci)
    cells = {}
    for t, rows in written.items():
        k = rows[0][0]
        hit = where.get(tuple(sorted(k)))
        if hit is None:
            # Split into other cells (e.g. quads as triangles)?
            corners = set(k)
            parts = sorted(
                {
                    rt
                    for rt, rk, _, _ in where.values()
                    if set(rk) <= corners and rt != t
                }
            )
            cells[t] = "as " + "+".join(parts) if parts else "lost"
        elif hit[0] != t:
            cells[t] = "as " + hit[0]
        else:
            cells[t] = "exact" if hit[1] == k else "reordered"

    point_data = {}
    for name in DATA_NAMES["point_data"]:
        if name not in back.point_data:
            point_data[name] = "missing"
            continue
        if pts.size == 0:  # no coordinates to match on: compare in order
            point_data[name] = _values_outcome(
                mesh.point_data[name], back.point_data[name]
            )
            continue
        order = [index.get(_key(p, 5)) for p in src]
        if any(o is None for o in order):
            point_data[name] = "missing"
            continue
        point_data[name] = _values_outcome(
            mesh.point_data[name], np.asarray(back.point_data[name])[order]
        )

    cell_data = {}
    for name in DATA_NAMES["cell_data"]:
        if name not in back.cell_data:
            cell_data[name] = "missing"
            continue
        a, b = [], []
        for t, rows in written.items():
            k, bi, ci = rows[0]
            hit = where.get(tuple(sorted(k)))
            if hit is None or hit[2] >= len(back.cell_data[name]):
                continue
            a.append(np.asarray(mesh.cell_data[name][bi])[ci])
            b.append(np.asarray(back.cell_data[name][hit[2]])[hit[3]])
        cell_data[name] = _values_outcome(a, np.array(b)) if a else "missing"

    regions = sorted(
        r.kind
        for r in mesh.regions
        if any(q.name == r.name and q.kind == r.kind for q in back.regions)
    )
    return {
        "cells": cells,
        "points": points,
        "point_data": point_data,
        "cell_data": cell_data,
        "field_data": "fd" in back.field_data,
        "regions": regions,
    }


# ----------------------------------------------------------------------------
# The declarations
# ----------------------------------------------------------------------------

SPEC: dict[str, dict] = {
    "3mf": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "3MF's core specification holds triangle objects, a unit and base-material colours (`3mf:color`); a cell region is an object.",
    },
    "abaqus": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
    },
    "adcirc": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A fort.14 grid holds triangles, a depth per node and named boundary strings (`open_boundary_*`, `land_boundary_*`); results are separate fort.63/64 files, which meshio++ reads but does not write.",
    },
    "ansys": {
        "cells": {
            "triangle": "lost",
            "quad": "lost",
            "tetra": "reordered",
            "hexahedron": "reordered",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "A Fluent mesh stores volume cells and the faces that bound them; "
        "lower-dimensional cells that are not boundary faces of a volume cell are "
        "dropped with a warning.",
    },
    "ansysInp": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point"],
    },
    "avsucd": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "cad_json": {
        "cells": {"line": "exact", "quad": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "Kratos IGA geometry: without a B-rep side channel, quads are written as "
        "bilinear NURBS faces and lines as edges.",
    },
    "cae": {
        "cells": {
            "triangle": "lost",
            "quad": "lost",
            "tetra": "as triangle",
            "hexahedron": "as triangle",
            "wedge": "as triangle",
            "pyramid": "as triangle",
        },
        "points": "subset",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "The physics-ML `.npz` stores the surface of the volume cells.",
    },
    "cgns": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64?", "c_i32": "float64?"},
        "field_data": True,
        "regions": ["cell", "point"],
        "note": "Cell values on `vertex` cells read back as NaN; those of faces and edges are written as `ZoneSubRegion_t` nodes. A side region is written as a boundary condition when it has a type (`cgns:bc_type:<region>`), exactly for polyhedra and as its facets' points for other cells.",
    },
    "code_aster": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point"],
    },
    "dex": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "lost",
            "hexahedron": "lost",
            "wedge": "lost",
            "pyramid": "lost",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "DEX stores one nodal field over a node set: cells are not kept.",
    },
    "dolfin-xml": {
        "cells": {"triangle": "lost", "tetra": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int64", "p_vec": "missing"},
        "cell_data": {"c_f64": "float64", "c_i32": "int64"},
        "field_data": False,
        "regions": [],
    },
    "elmer": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
    },
    "ensight": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": [],
    },
    "exodus": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
    },
    "febio": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64?", "c_i32": "float64?"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
    },
    "femap": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "missing"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell", "point"],
    },
    "flac3d": {
        "cells": {
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "reordered",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "flux": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "freefem": {
        "cells": {"triangle": "exact", "tetra": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "freesurfer": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A FreeSurfer surface holds vertices and triangles; overlays live in their own curv and annot files, which meshio++ reads but does not write.",
    },
    "gid": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": [],
    },
    "frd": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "Nodal, with no sets: cell data, regions and other field data are dropped "
        "with a warning, and values print at six digits (`E12.5`). No vertex or pyramid "
        "element exists. Only `frd:group` and `frd:material` come back as cell data.",
    },
    "gltf": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "as triangle",
            "tetra": "as triangle",
            "hexahedron": "as triangle",
            "wedge": "as triangle",
            "pyramid": "as triangle",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "A surface export: volume and 2-D cells come back as their triangulated "
        "skin, positions are `float32`, and `weld=True` merges the vertices split per "
        "smooth fan.",
    },
    "gifti": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "float32", "p_i32": "int32", "p_vec": "float32"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A GIFTI surface is one triangle set with per-vertex arrays in float32 or int32; a point region is written only as a LabelTable entry (a non-negative tag).",
    },
    "gmsh": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": True,
        "regions": ["cell"],
    },
    "gmsh22": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": True,
        "regions": ["cell"],
    },
    "h5m": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": ["cell", "point"],
    },
    "hmf": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": [],
    },
    "ip": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "lost",
            "hexahedron": "lost",
            "wedge": "lost",
            "pyramid": "lost",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "An integration-point cloud: points and nodal values, no cells.",
    },
    "libmesh": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
        "note": "A `.xda`/`.xdr` holds geometry, subdomains, p-levels, boundaries and the refinement tree, and no data arrays; `libmesh:level` is derived from the tree.",
    },
    "lsdyna": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
    },
    "marc_t19": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell", "point"],
        "note": "Reals are `e13.6`, six digits, and integers come back as float64; the model "
        "is the input deck's, so a `vertex` has no type, side regions are dropped, and "
        "Herrmann, bubble and generalized plane strain types come back as the default type "
        "of their shape. A post file is checked against meshio++'s own reader only, until a "
        "Mentat run (roadmap §1.2.11).",
    },
    "marc": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point"],
        "note": "A deck holds no data arrays; Marc's face and edge numbering is not "
        "mapped to facets, so side regions are dropped (roadmap §1.2.11); a `vertex` has "
        "no type; Herrmann, bubble and generalized plane strain types come back as the "
        "default type of their shape.",
    },
    "mdpa": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "med": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": ["cell", "point"],
    },
    "medit": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "medit_sol": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "lost",
            "hexahedron": "lost",
            "wedge": "lost",
            "pyramid": "lost",
        },
        "points": "none",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "Fields without geometry: the float data comes back renamed "
        "`medit:sol:<i>`, element fields only through `medit.read(path, sol=...)`.",
    },
    "mfem": {
        "cells": {
            "line": "lost",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
    },
    "mff": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "lost",
            "hexahedron": "lost",
            "wedge": "lost",
            "pyramid": "lost",
        },
        "points": "none",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A field without geometry: one array of values, no points or cells.",
    },
    "mfm": {
        "cells": {
            "line": "?",
            "triangle": "?",
            "quad": "?",
            "tetra": "?",
            "hexahedron": "?",
            "wedge": "?",
        },
        "error": "WriteError",
        "note": "MFM holds one element type per file, so the mixed canonical mesh is refused; "
        "each type alone round-trips.",
    },
    "vtx": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": [],
        "note": "A mesh of several cell types is one block per type, each with the points it "
        "uses and the ghost arrays that let the reader weld the shared points back, so the "
        "mixed canonical mesh round-trips exactly (DOLFINx and ParaView read a single type "
        "only); the file holds the mesh and its arrays, with no regions or field data other "
        "than the time.",
    },
    "mphbin": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
    },
    "mphtxt": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "A Selection selects elements, so point and side regions (which address "
        "points and facets, not elements) have no form in the file; several Mesh objects "
        "merge into one mesh on read and are written as one.",
    },
    "nastran": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
    },
    "netgen": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": True,
        "regions": [],
        "note": "Field data is interpreted as Netgen name tables ([id, dimension]), not arbitrary numeric arrays; periodic tables use reserved netgen:* keys.",
    },
    "neuroglancer": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "obj": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "A cell region is a `usemtl` material (the faces in none get one more, `material0`).",
    },
    "off": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "openfoam": {
        "cells": {
            "tetra": "reordered",
            "hexahedron": "reordered",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
        "note": "Fields are written to time directory 0 as volume and point fields (float64); "
        "OpenFOAM has no field_data.",
    },
    "patran": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point"],
    },
    "las": {
        "cells": {
            "vertex": "exact",
            "line": "as vertex",
            "triangle": "as vertex",
            "quad": "as vertex",
            "tetra": "as vertex",
            "hexahedron": "as vertex",
            "wedge": "as vertex",
            "pyramid": "as vertex",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A LAS file is a point cloud with a fixed set of per-point fields (intensity, returns, classification, GPS time, colour); every node is kept as a vertex, and other arrays have no field to go in.",
    },
    "laz": {
        "cells": {
            "vertex": "exact",
            "line": "as vertex",
            "triangle": "as vertex",
            "quad": "as vertex",
            "tetra": "as vertex",
            "hexahedron": "as vertex",
            "wedge": "as vertex",
            "pyramid": "as vertex",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A LAZ file is a compressed LAS point cloud with a fixed set of per-point fields (intensity, returns, classification, GPS time, colour); every node is kept as a vertex, and other arrays have no field to go in.",
    },
    "pcd": {
        "cells": {
            "vertex": "exact",
            "line": "as vertex",
            "triangle": "as vertex",
            "quad": "as vertex",
            "tetra": "as vertex",
            "hexahedron": "as vertex",
            "wedge": "as vertex",
            "pyramid": "as vertex",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A point cloud: every node is kept as a vertex, cells are not.",
    },
    "permas": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "ply": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "as triangle",
            "hexahedron": "as quad",
            "wedge": "as quad+triangle",
            "pyramid": "as quad+triangle",
        },
        "points": "subset",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "PLY stores faces: volume cells are written as their skin.",
    },
    "pmsh": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "exact",
            "hexahedron": "as tetra",
            "wedge": "as tetra",
            "pyramid": "as tetra",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": [],
        "note": "The physics-ML mesh stores tetrahedra: other volume cells are simplexified, "
        "and non-volume blocks dropped.",
    },
    "pvd": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
    },
    "plot3d": {
        "error": "no cell type round-trips",
        "note": "PLOT3D holds lattice blocks (`plot3d:dims`); the canonical mesh is not one, so the writer refuses it by name.",
    },
    "grdecl": {
        "error": "no cell type round-trips",
        "note": "A corner-point grid is `nx * ny * nz` hexahedra on straight pillars; the canonical mesh is not one, so the writer refuses it by name.",
    },
    "egrid": {
        "error": "no cell type round-trips",
        "note": "A corner-point grid is `nx * ny * nz` hexahedra on straight pillars; the canonical mesh is not one, so the writer refuses it by name.",
    },
    "amrex": {
        "error": "no cell type round-trips",
        "note": "An AMReX plotfile holds levels of lattices of hexahedra or quads; the canonical mesh is not one, so the writer refuses it by name.",
    },
    "pvtp": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point"],
    },
    "pvtu": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
    },
    "radioss": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
        "note": "A starter deck holds no data arrays; a `vertex` has no element card.",
    },
    "radioss_th": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "lost",
            "hexahedron": "lost",
            "wedge": "lost",
            "pyramid": "lost",
        },
        "points": "none",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A time-history file holds `radioss_th:*` field data only: points, "
        "cells, regions and other data are not kept (a warning names the field data "
        "dropped); the canonical `fd` is not a `radioss_th:` name.",
    },
    "ansys_rst": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point"],
        "note": "A results file holds the solution MAPDL names: point data called `U`, "
        "`ROT`, `TEMP` ... (and `RF` reactions) and cell data `S`, `EPEL`, `EPPL`, "
        "`EPCR`, `EPTH` come back; arbitrary arrays such as the probe's are not "
        "kept. Side regions are dropped with a warning.",
    },
    "lsdyna_d3plot": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "approx",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "Single-precision words, so coordinates and data come back rounded to "
        "float32. Only what the state layout names is kept: the nodal variables "
        "(`displacement`, `velocity`, `temperature` ...), the element variables "
        "(`stress`, `strain`, `history_variables`, the shell and beam resultants ...), "
        "`lsdyna:alive` and the `global_*` field data; the probe's arrays are not. "
        "Blocks come back by family (solids, beams, shells, SPH particles; a vertex is an "
        "SPH particle), and a cell belongs to one part, so only the first cell region holding it "
        "survives.",
    },
    "xplt": {
        "cells": {
            "vertex": "lost",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
        "note": "Everything is stored as 32-bit floats and comes back as float64 (the "
        "probe's coordinates are exact in float32, general ones are not); a plot file "
        "has no vertex element. A side region is a facet set.",
    },
    "radioss_anim": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell"],
        "note": "Everything is stored as 32-bit floats, so coordinates and data are "
        "approximate and integers come back as float64; the animation holds one state, "
        "so the data are the state's and field data other than the time are not kept.",
    },
    "szplt": {
        "cells": {
            "vertex": "lost",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "as hexahedron",
            "pyramid": "as hexahedron",
        },
        "points": "subset",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell"],
        "note": "SZL has no wedge or pyramid zone type: both are written as degenerate bricks "
        "and come back as hexahedra, and a zone has no vertex element. TecIO shares a variable "
        "between zones only with their connectivity, so with several blocks each zone holds the "
        "points its cells use (a point several blocks use is repeated: the mixed mesh reads back "
        "with more points, and its point data with them); one block alone round-trips exactly.",
    },
    "nastran_h5": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "Results are the schema's own tables: point data is nodal tables (float64), "
        "cell data only `<G>:<M>` centre values, so the canonical cell arrays, field data "
        "and regions (derived from property ids on read) have no place.",
    },
    "nastran_op2": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "approx",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "Single precision; results are the OP2 tables' own point and cell data "
        "(`DISPLACEMENT`, `STRESS:<M>`...), so the canonical arrays have no place; the "
        "property and material values are field data (`nastran:<CARD>_<id>:<MEMBER>`), "
        "and the regions come from the property ids; cells come back ordered by element "
        "card.",
    },
    "lsdyna_binout": {
        "cells": {
            "vertex": "exact",
            "line": "as vertex",
            "triangle": "as vertex",
            "quad": "as vertex",
            "tetra": "as vertex",
            "hexahedron": "as vertex",
            "wedge": "as vertex",
            "pyramid": "as vertex",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A binout holds `nodout`'s nodes, not elements: the points come back as a "
        "`vertex` cloud, single precision, and only `nodout`'s own vectors "
        "(`displacement`...) are `(n, 3)`; per-point scalars come back as float64 "
        "(an integer one is stored as `int32`, and the reader widens every per-point "
        "array to float64), and the canonical `fd` is not a `binout:` name.",
    },
    "abaqus_fil": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point", "side"],
        "note": "A results file holds the model and the results Abaqus names: only point "
        "data named like a nodal result (`U`, `RF`...) and cell data named like an element "
        "result (`S`, `E`...) are written, so the canonical arrays and `fd` have no place; "
        "a `vertex` has no Abaqus element. Side regions are contact surfaces.",
    },
    "step": {
        "cells": {
            "tetra": "as triangle",
            "hexahedron": "as triangle",
            "wedge": "as triangle",
            "pyramid": "as triangle",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A B-rep solid for CAD tools (coplanar facets merged into one face), "
        "read back through OpenCASCADE as its triangulation: volume cells come back "
        "as their skin, and data is not kept. Checked only in a build with "
        "OpenCASCADE (the meshioplusplus-occt wheel carries it).",
    },
    "selafin": {
        "cells": {"triangle": "?", "quad": "?"},
        "error": "WriteError",
        "note": "A Selafin mesh has one element shape (NDP): the writer takes one triangle or quad block, so the canonical triangle-and-quad mesh is refused by name.",
    },
    "stl": {
        "cells": {
            "triangle": "lost",
            "tetra": "as triangle",
            "hexahedron": "as triangle",
            "wedge": "as triangle",
            "pyramid": "as triangle",
        },
        "points": "subset",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "STL stores triangles: volume cells are written as their skin, and other "
        "blocks are dropped when volume cells are present.",
    },
    "su2": {
        "cells": {
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "SU2 holds volume cells and boundary markers: a volume region has no slot (separate meshes are `NZONE` zones, `su2:zone`), and data arrays are not stored.",
    },
    "dxf": {
        "cells": {"line": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A drawing exchange file: a line mesh is written as one `LINE` per "
        "segment, a `fit_curves` sketch as `LINE`, `ARC` and `CIRCLE` entities, and "
        "only the drawing comes back (`dxf:entity`, `dxf:type`). Vertex cells are "
        "skipped and surface or volume cells are refused by name.",
    },
    "svg": {
        "cells": {"line": "exact", "triangle": "exact", "quad": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "input": "2d",
        "note": "A 2-D drawing, read back as planar (z = 0) from the scale and offset "
        'meshio++ records in a comment. Observed with `float_fmt=".17g"`: the default '
        "`.3f` keeps three decimals of a drawing 100 units wide, so corners come back to "
        "about 1.5e-5 of its width. A 3-D mesh is drawn projected, and what comes back is "
        "that picture. Data arrays are not drawn; a colour comes back as an RGB "
        "`svg:fill`.",
    },
    "tecplot": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "as hexahedron",
            "pyramid": "as hexahedron",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "missing"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell"],
        "note": "Tecplot has no wedge or pyramid zone type: both are written as degenerate "
        "bricks and come back as hexahedra.",
    },
    "tetgen": {
        "cells": {"tetra": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "tikz": {
        "cells": {"line": "exact", "triangle": "exact", "quad": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "input": "2d",
        "note": "A 2-D drawing, read back as planar (z = 0) with its coordinates verbatim, "
        "to the digits `float_fmt` kept. A 3-D mesh is drawn projected, and what comes "
        "back is that picture. Data arrays are not drawn; a colour comes back as an RGB "
        "`tikz:fill`.",
    },
    "triangle": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "input": "2d",
        "note": "Triangle reads and writes 2-D triangulations only, so this row is observed "
        "on the planar part of the canonical mesh.",
    },
    "fluent_h5": {
        "cells": {
            "triangle": "lost",
            "quad": "lost",
            "tetra": "reordered",
            "hexahedron": "reordered",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell"],
        "note": "The cells of a legacy `.msh` (see `ansys`), and the values of the data "
        "file beside a `.cas.h5`, which are floating point.",
    },
    "pyfr": {
        "cells": {
            "triangle": "lost",
            "quad": "lost",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["side"],
        "note": "PyFR .pyfrm holds the cells of the highest dimension and the name of every boundary side, so a side in no region becomes one of `boundary`; solutions live in companion .pyfrs files.",
    },
    "nek5000": {
        "cells": {"quad": "?", "hexahedron": "?"},
        "error": "WriteError",
        "note": "Nek5000 .re2 holds 2-D quad or 3-D hexahedron meshes and side BC tags, one element type per file, so the mixed canonical mesh is refused; #std .fld files carry high-order GLL spectral-element fields.",
    },
    "e57": {
        "cells": {"vertex": "exact"},
        "points": "approx",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "E57 is a terrestrial LiDAR point-cloud format: every node is kept as a vertex, with optional intensity and RGB point data; the pye57 twin stores coordinates in single precision.",
    },
    "ugrid_nc": {
        "cells": {"line": "exact", "triangle": "exact", "quad": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": [],
        "note": "UGRID holds 1-D and 2-D topologies: the volume cells are refused, so the observation uses the linear 1-D and 2-D cells.",
    },
    "ugrid": {
        "cells": {
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "unv": {
        "cells": {
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "float64"},
        "field_data": False,
        "regions": ["cell", "point"],
        "note": "Entities a dataset does not list are NaN, and NaN rows are not written back.",
    },
    "usd": {
        "cells": {
            "triangle": "lost",
            "quad": "lost",
            "tetra": "as triangle",
            "hexahedron": "as quad",
            "wedge": "as quad+triangle",
            "pyramid": "as quad+triangle",
        },
        "points": "subset",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell"],
        "note": "A UsdGeom mesh stores faces: volume cells are written as their skin.",
    },
    "openvdb": {
        "error": "no cell type round-trips",
        "note": "OpenVDB holds sparse 3D uniform lattices (and requires the optional "
        "`meshioplusplus-openvdb` provider); the canonical mesh is not a lattice "
        "([OpenVDB](./formats/openvdb.md)).",
    },
    "vti": {
        "error": "no cell type round-trips",
        "note": "Structured-only (ImageData regular hexahedral lattice); the canonical "
        "unstructured mesh is not one. Round-trip verified by "
        "`test_structured_vtk_round_trip` ([VTI](./formats/vti.md)).",
    },
    "vtk": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": [],
    },
    "vtk42": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": [],
    },
    "vtk51": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": [],
    },
    "vtkhdf": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": [],
    },
    "vtm": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": False,
        "regions": ["cell"],
    },
    "vtpc": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
    },
    "vtpd": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
    },
    "vtp": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point"],
    },
    "vtr": {
        "error": "no cell type round-trips",
        "note": "Structured-only (RectilinearGrid axis-aligned lattice); the canonical "
        "unstructured mesh is not one. Round-trip verified by "
        "`test_structured_vtk_round_trip` ([VTR](./formats/vtr.md)).",
    },
    "pvti": {
        "error": "no cell type round-trips",
        "note": "Parallel ImageData holds one regular hexahedral lattice split into axis-aligned pieces; the canonical mesh is not one ([PVTS](./formats/pvts.md)).",
    },
    "pvtr": {
        "error": "no cell type round-trips",
        "note": "Parallel RectilinearGrid holds one axis-aligned lattice split into box pieces; the canonical mesh is not one ([PVTS](./formats/pvts.md)).",
    },
    "pvts": {
        "error": "no cell type round-trips",
        "note": "Parallel StructuredGrid holds one curvilinear lattice split into box pieces; the canonical mesh is not one ([PVTS](./formats/pvts.md)).",
    },
    "vts": {
        "error": "no cell type round-trips",
        "note": "Structured-only (StructuredGrid curvilinear lattice); the canonical "
        "unstructured mesh is not one. Round-trip verified by "
        "`test_structured_vtk_round_trip` ([VTS](./formats/vts.md)).",
    },
    "vtu": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
    },
    "wkt": {
        "cells": {"triangle": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
    },
    "xdmf": {
        "cells": {
            "vertex": "exact",
            "line": "exact",
            "triangle": "exact",
            "quad": "exact",
            "tetra": "exact",
            "hexahedron": "exact",
            "wedge": "exact",
            "pyramid": "exact",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": ["cell", "point", "side"],
    },
    "xyz": {
        "cells": {
            "vertex": "exact",
            "line": "as vertex",
            "triangle": "as vertex",
            "quad": "as vertex",
            "tetra": "as vertex",
            "hexahedron": "as vertex",
            "wedge": "as vertex",
            "pyramid": "as vertex",
        },
        "points": "exact",
        "point_data": {"p_f64": "float64", "p_i32": "float64", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": [],
        "note": "A point cloud: every node is kept as a vertex, cells are not.",
    },
    "z88": {
        "cells": {"line": "exact", "tetra": "exact", "hexahedron": "exact"},
        "points": "exact",
        "point_data": {"p_f64": "missing", "p_i32": "missing", "p_vec": "missing"},
        "cell_data": {"c_f64": "missing", "c_i32": "missing"},
        "field_data": False,
        "regions": ["cell", "point"],
        "note": "A deck has no slot for an arbitrary array, and `z88o2`/`z88o3`/`z88o4` are "
        "what Z88R writes from the deck, so none is written; Aurora's sets hold elements "
        "and nodes only, so `side` regions are dropped.",
    },
    "zarr": {
        "cells": {
            "vertex": "lost",
            "line": "lost",
            "triangle": "lost",
            "quad": "lost",
            "tetra": "exact",
            "hexahedron": "as tetra",
            "wedge": "as tetra",
            "pyramid": "as tetra",
        },
        "points": "approx",
        "point_data": {"p_f64": "float64", "p_i32": "int32", "p_vec": "float64"},
        "cell_data": {"c_f64": "float64", "c_i32": "int32"},
        "field_data": True,
        "regions": [],
        "note": "As `pmsh`: tetrahedra only, other volume cells simplexified.",
    },
}


# ----------------------------------------------------------------------------
# Formats missing a direction, each with the roadmap item that closes the gap
# ----------------------------------------------------------------------------

# Every registered format reads and writes (roadmap section 3, "Reader and
# writer parity"). A format that reads without writing is a tracked gap: it
# must be declared here with the item that closes it, and nothing else may be
# (test_conformance.py checks it against both registries). When the writer
# lands, the entry goes and the format gets a SPEC declaration. The reasons
# render into doc/conformance.md, and the formats table links each row there.
_GAP = "Tracked gap, roadmap §{item}: no writer yet. {why}"
_RESULT = "{tool}'s result file; the writer is the physics-ML loop's missing half."
READ_ONLY = {
    "iges": (
        "Exempt, not a gap: a CAD exchange format read through "
        "OpenCASCADE (roadmap non-goals: every format reads and writes); STEP is the CAD format meshio++ writes."
    ),
    "openscad": (
        "Exempt, not a gap: an OpenSCAD script/CSG input CAD format read through "
        "OpenCASCADE (roadmap non-goals: every format reads and writes); STEP is the CAD format meshio++ writes."
    ),
    "ansys_rst_cyclic": (
        "Exempt, not a gap: not a file of its own but the full rotor that a static "
        "cyclic-symmetry `.rst` expands to, read from `ansys_rst`'s file. Its write "
        "side is `ansys_rst`'s cyclic option (roadmap non-goals: every format reads and writes)."
    ),
}

# The mirror: formats that write without reading. `svg`, `tikz` and `gltf` left it
# when their readers landed (`svg`/`tikz` are 2-D drawings, read back as planar); `step` is
# an exemption, like `ansys_rst_cyclic` above, not a gap.
WRITE_ONLY = {}


def read_only_drift(readable, writable, declared=None):
    """The formats that read without writing but are not declared read-only
    (``undeclared``), and the declared ones that write or no longer read
    (``stale``)."""
    declared = READ_ONLY if declared is None else declared
    read_only = set(readable) - set(writable)
    return {
        "undeclared": sorted(read_only - set(declared)),
        "stale": sorted(set(declared) - read_only),
    }


def write_only_drift(readable, writable, declared=None):
    """The formats that write without reading but are not declared
    (``undeclared``), and the declared ones that read or no longer write
    (``stale``)."""
    declared = WRITE_ONLY if declared is None else declared
    # `vtk42` and the like write what the registry reads under `vtk`.
    readable = set(readable) | {n for n, r in _READ_AS.items() if r in readable}
    write_only = set(writable) - readable
    return {
        "undeclared": sorted(write_only - set(declared)),
        "stale": sorted(set(declared) - write_only),
    }


# Engine parity per direction (roadmap 3.4). A format that the core serves reads
# and writes in its Python twin too, so it still works where the compiled core
# does not load. A direction one engine lacks is declared here with the reason;
# test_conformance.py scans each format package for its twin (`_py_read`,
# `_py_write`, `_main_*`) and fails on a gap that is not declared, or a
# declaration whose gap has closed. Formats the core does not serve at all (the
# Python-only layers `pmsh`, `zarr`, `cae`, `usd`) have no pair to compare, and
# the read-only result files are the READ_ONLY gaps above, whose Python writer
# lands with the native one (see AGENTS.md, "Adding a new format or operation").
ENGINE_EXEMPT = {
    ("gid", "read"): (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): GiD is served by the core alone -- "
        "gidpost, Gauss points and result groups are implemented once, and the "
        "Python entry points raise naming the missing core rather than guess."
    ),
    ("gid", "write"): (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): written through the vendored gidpost "
        "C library, whose node-ordering permutations a second implementation would "
        "risk silently contradicting; the HDF5 flavour is core-only by nature."
    ),
    ("iges", "read"): (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): reading a CAD model needs the "
        "OpenCASCADE kernel, which only the core links."
    ),
    ("openscad", "read"): (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): reading an OpenSCAD CAD model needs the "
        "OpenCASCADE kernel, which only the core links."
    ),
    ("step", "read"): (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): reading the B-rep of a CAD model needs the "
        "OpenCASCADE kernel, which only the core links; the Python twin reads the triangles an AP242 file stores."
    ),
    ("openfoam", "write"): (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): the OpenFOAM case writer (polyMesh, "
        "zones, fields, multi-region and decomposed layouts) is implemented once, "
        "in the core; the Python reader is the portable subset."
    ),
}

# Parts of a format that one engine handles and the other deliberately does not,
# short of a whole direction. Each names the page that explains it.
PARTIAL_ENGINE_EXEMPT = {
    "cgns": (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): the face-based NGON_n/NFACE_n sections "
        "are core-only; the h5py twin raises naming the core, because the writer's "
        "winding repair is a discrete branch two implementations could resolve "
        "differently (doc/formats/cgns.md)."
    ),
    "openfoam": (
        "Exempt, not a gap (roadmap non-goals: every format reads and writes): zone, field and multi-region reading "
        "are core-only; the Python reader covers the single-region polyMesh "
        "(doc/formats/openfoam.md)."
    ),
}
